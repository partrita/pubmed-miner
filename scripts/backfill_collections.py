#!/usr/bin/env python3
"""Backfill publication_date, citation_count and score in data/collections.csv.

The original collector stored every row with ``publication_date=2000-01-01``
because PubMed ``ArticleDate`` values were parsed incorrectly, and older rows
were saved with ``citation_count=0``. This script:

1. Fetches the real publication date for every unique PMID from PubMed (efetch),
   using the fixed ``PaperCollectionService`` date parser.
2. Fetches citation counts through ``CitationService`` (Crossref, with Semantic
   Scholar fallback), keyed by DOI.
3. Recalculates the ``score`` with the repository's ``ScoringEngine`` and the
   scoring weights from ``config/settings.yaml`` / topic queries from
   ``config/topics.yaml``.
4. Rewrites only ``publication_date``, ``citation_count`` and ``score`` while
   preserving the 12-column schema, row order, and historical rank/topic rows.

The default mode is a dry run; pass ``--apply`` to write the CSV atomically.
Running the script again is safe and repeats the same lookups (idempotent for
the data that has not changed upstream).
"""

from __future__ import annotations

import argparse
import csv
import logging
import os
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from pubmed_miner.models import Paper, ScoringWeights
from pubmed_miner.scoring.engine import ScoringEngine
from pubmed_miner.services.citation_service import CitationService
from pubmed_miner.services.paper_collection import (
    UNKNOWN_PUBLICATION_DATE,
    PaperCollectionService,
)
from pubmed_miner.utils.csv_manager import CSVManager

logger = logging.getLogger("backfill_collections")

UPDATED_FIELDS = ("publication_date", "citation_count", "score")


def load_collection(csv_path: Path) -> tuple[list[str], list[dict[str, str]]]:
    """Load the collection CSV and validate its schema."""
    with csv_path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = list(reader.fieldnames or [])
        rows = [dict(row) for row in reader]

    expected = CSVManager.SCORED_HEADERS
    if fieldnames != expected:
        raise SystemExit(
            f"Unexpected CSV columns in {csv_path}: {fieldnames} != {expected}"
        )
    return fieldnames, rows


def load_scoring_config(
    settings_path: Path, topics_path: Path
) -> tuple[ScoringWeights, dict[str, str], str]:
    """Load scoring weights, topic queries, and the PubMed contact email."""
    with settings_path.open("r", encoding="utf-8") as handle:
        settings = yaml.safe_load(handle) or {}
    with topics_path.open("r", encoding="utf-8") as handle:
        topics_config = yaml.safe_load(handle) or {}

    weights = ScoringWeights(**settings["scoring_weights"])
    queries = {
        str(topic["name"]): str(topic["query"])
        for topic in topics_config.get("topics", [])
    }
    email = (
        os.getenv("PUBMED_EMAIL")
        or os.getenv("CROSSREF_EMAIL")
        or str(settings.get("pubmed", {}).get("email", "pubmed.miner@example.com"))
    )
    return weights, queries, email


def fetch_publication_dates(pmids: list[str], email: str) -> dict[str, datetime]:
    """Fetch publication dates for PMIDs using the fixed PubMed date parser."""
    service = PaperCollectionService(email=email, rate_limit=3.0)
    papers = service.get_paper_details(pmids)
    dates = {paper.pmid: paper.publication_date for paper in papers}

    missing = [pmid for pmid in pmids if pmid not in dates]
    if missing:
        logger.warning(
            "PubMed did not return records for %d PMIDs: %s", len(missing), missing[:10]
        )
    unknown = [
        pmid for pmid, value in dates.items() if value == UNKNOWN_PUBLICATION_DATE
    ]
    if unknown:
        logger.warning(
            "No usable date was parsed for %d PMIDs: %s", len(unknown), unknown[:10]
        )
    return dates


def fetch_citation_counts(rows: list[dict[str, str]], email: str) -> dict[str, int]:
    """Fetch citation counts for each unique PMID via CitationService."""
    dois: dict[str, str] = {}
    pmids: list[str] = []
    for row in rows:
        pmid = row["pmid"]
        if pmid not in dois:
            dois[pmid] = row.get("doi", "")
            pmids.append(pmid)

    service = CitationService(crossref_email=email)
    counts: dict[str, int] = {}
    for index, pmid in enumerate(pmids, start=1):
        doi = dois.get(pmid) or None
        try:
            counts[pmid] = service.get_citation_count(pmid, doi)
        except Exception as exc:  # pragma: no cover - defensive network boundary
            logger.warning("Citation lookup failed for PMID %s: %s", pmid, exc)
            continue
        if index % 20 == 0:
            logger.info("Fetched citation counts for %d/%d PMIDs", index, len(pmids))
    return counts


def build_scored_row(
    row: dict[str, str],
    publication_date: datetime,
    citation_count: int,
    engine: ScoringEngine,
    queries: dict[str, str],
) -> dict[str, str]:
    """Return a copy of ``row`` with date, citations, and score updated."""
    updated = dict(row)
    authors = [
        name.strip() for name in row.get("authors", "").split(";") if name.strip()
    ]
    if not authors:
        authors = ["Unknown"]
    paper = Paper(
        pmid=row["pmid"],
        title=row.get("title") or "Untitled",
        authors=authors,
        journal=row.get("journal") or "Unknown Journal",
        publication_date=publication_date,
        abstract=row.get("abstract") or None,
        doi=row.get("doi") or None,
        topic=row.get("topic") or None,
    )
    impact_factor = float(row.get("impact_factor") or 0.0)
    query = queries.get(row.get("topic", ""))
    score = engine.calculate_paper_score(paper, citation_count, impact_factor, query)

    updated["publication_date"] = publication_date.isoformat()
    updated["citation_count"] = str(citation_count)
    updated["score"] = str(score)
    return updated


def write_csv_atomic(
    csv_path: Path, fieldnames: list[str], rows: list[dict[str, str]]
) -> None:
    """Write rows to a temporary file and atomically replace the CSV."""
    fd, temp_name = tempfile.mkstemp(
        dir=str(csv_path.parent), prefix=f"{csv_path.name}.", suffix=".tmp"
    )
    temp_path = Path(temp_name)
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        temp_path.replace(csv_path)
    except Exception:
        temp_path.unlink(missing_ok=True)
        raise


def summarize(
    before: list[dict[str, str]],
    after: list[dict[str, str]],
    dates: dict[str, datetime],
) -> dict[str, Any]:
    """Compute before/after statistics for the backfill report."""
    total = len(before)
    unique_pmids = len({row["pmid"] for row in before})

    date_changed_rows = sum(
        1
        for old, new in zip(before, after)
        if old["publication_date"] != new["publication_date"]
    )
    date_changed_pmids = len(
        {
            old["pmid"]
            for old, new in zip(before, after)
            if old["publication_date"] != new["publication_date"]
        }
    )
    still_placeholder = sum(
        1 for row in after if row["publication_date"].startswith("2000-01-01")
    )
    fallback_dates = sum(
        1 for row in after if row["publication_date"].startswith("1900-01-01")
    )
    nonzero_citations_before = sum(
        1 for row in before if int(row["citation_count"] or 0) > 0
    )
    nonzero_citations_after = sum(
        1 for row in after if int(row["citation_count"] or 0) > 0
    )
    nonzero_pmids_after = len(
        {row["pmid"] for row in after if int(row["citation_count"] or 0) > 0}
    )
    score_changed = sum(
        1 for old, new in zip(before, after) if old["score"] != new["score"]
    )
    old_scores = [float(row["score"]) for row in before]
    new_scores = [float(row["score"]) for row in after]

    example = next((row for row in after if row["pmid"] == "42056544"), None)
    example_before = next((row for row in before if row["pmid"] == "42056544"), None)

    untouched_ok = all(
        old[key] == new[key]
        for old, new in zip(before, after)
        for key in CSVManager.SCORED_HEADERS
        if key not in UPDATED_FIELDS
    )
    order_ok = [row["pmid"] for row in before] == [row["pmid"] for row in after]

    year_counts: dict[int, int] = {}
    for value in dates.values():
        if value != UNKNOWN_PUBLICATION_DATE:
            year_counts[value.year] = year_counts.get(value.year, 0) + 1

    return {
        "rows_before": total,
        "rows_after": len(after),
        "unique_pmids": unique_pmids,
        "date_changed_rows": date_changed_rows,
        "date_changed_unique_pmids": date_changed_pmids,
        "rows_still_2000_placeholder": still_placeholder,
        "rows_with_fallback_date": fallback_dates,
        "nonzero_citation_rows_before": nonzero_citations_before,
        "nonzero_citation_rows_after": nonzero_citations_after,
        "nonzero_citation_unique_pmids_after": nonzero_pmids_after,
        "score_changed_rows": score_changed,
        "mean_score_before": round(sum(old_scores) / total, 4) if total else 0.0,
        "mean_score_after": round(sum(new_scores) / total, 4) if total else 0.0,
        "max_score_before": max(old_scores) if total else 0.0,
        "max_score_after": max(new_scores) if total else 0.0,
        "dates_by_year": dict(sorted(year_counts.items())),
        "example_42056544_before": example_before,
        "example_42056544_after": example,
        "other_columns_unchanged": untouched_ok,
        "row_order_unchanged": order_ok,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv",
        type=Path,
        default=ROOT / "data" / "collections.csv",
        help="Path to collections.csv (default: data/collections.csv)",
    )
    parser.add_argument(
        "--settings",
        type=Path,
        default=ROOT / "config" / "settings.yaml",
        help="Path to settings.yaml",
    )
    parser.add_argument(
        "--topics",
        type=Path,
        default=ROOT / "config" / "topics.yaml",
        help="Path to topics.yaml",
    )
    parser.add_argument(
        "--apply",
        action="store_true",
        help="Write the updated CSV (default is a dry run).",
    )
    parser.add_argument(
        "--skip-citations",
        action="store_true",
        help="Reuse existing citation_count values instead of querying APIs.",
    )
    parser.add_argument(
        "--skip-dates",
        action="store_true",
        help="Reuse existing publication_date values instead of querying PubMed.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    args = parse_args(argv)

    csv_path: Path = args.csv
    fieldnames, rows = load_collection(csv_path)
    weights, queries, email = load_scoring_config(args.settings, args.topics)
    engine = ScoringEngine(weights)

    unique_pmids = list(dict.fromkeys(row["pmid"] for row in rows))

    if args.skip_dates:
        dates: dict[str, datetime] = {}
        logger.info("Skipping PubMed date lookups; reusing existing dates")
    else:
        logger.info(
            "Fetching publication dates for %d PMIDs from PubMed", len(unique_pmids)
        )
        dates = fetch_publication_dates(unique_pmids, email)

    if args.skip_citations:
        citations: dict[str, int] = {}
        logger.info("Skipping citation lookups; reusing existing citation counts")
    else:
        logger.info("Fetching citation counts for %d PMIDs", len(unique_pmids))
        citations = fetch_citation_counts(rows, email)

    after: list[dict[str, str]] = []
    unresolved_dates = 0
    unresolved_citations = 0
    for row in rows:
        pmid = row["pmid"]
        try:
            existing_date = datetime.fromisoformat(row["publication_date"])
        except ValueError:
            existing_date = UNKNOWN_PUBLICATION_DATE

        if args.skip_dates:
            publication_date = existing_date
        else:
            fetched_date = dates.get(pmid)
            if fetched_date is None or fetched_date == UNKNOWN_PUBLICATION_DATE:
                unresolved_dates += 1
                publication_date = existing_date
            else:
                publication_date = fetched_date

        if args.skip_citations:
            citation_count = int(row["citation_count"] or 0)
        else:
            fetched_citations = citations.get(pmid)
            if fetched_citations is None:
                unresolved_citations += 1
                citation_count = int(row["citation_count"] or 0)
            else:
                citation_count = fetched_citations

        after.append(
            build_scored_row(row, publication_date, citation_count, engine, queries)
        )

    summary = summarize(rows, after, dates)
    summary["unresolved_date_rows"] = unresolved_dates
    summary["unresolved_citation_rows"] = unresolved_citations

    # Safety checks: schema, row count, row order, and untouched columns.
    if len(after) != len(rows):
        raise SystemExit("Row count changed; refusing to write")
    if not summary["row_order_unchanged"] or not summary["other_columns_unchanged"]:
        raise SystemExit("Row order or untouched columns changed; refusing to write")
    if any(set(row) != set(fieldnames) for row in after):
        raise SystemExit("Column schema changed; refusing to write")

    print("Backfill summary:")
    for key, value in summary.items():
        if key.startswith("example_42056544") and isinstance(value, dict):
            print(f"  {key}:")
            for field in (
                "publication_date",
                "citation_count",
                "score",
                "impact_factor",
                "rank",
                "topic",
            ):
                print(f"    {field}: {value.get(field)}")
        else:
            print(f"  {key}: {value}")

    if args.apply:
        write_csv_atomic(csv_path, fieldnames, after)
        print(f"Updated {csv_path} ({len(after)} rows).")
    else:
        print("Dry run only. Re-run with --apply to write changes.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
