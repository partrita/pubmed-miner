"""
Paper collection service for PubMed data retrieval.
"""

import logging
import re
import time
from datetime import date as date_type
from datetime import datetime
from typing import Any, cast

from Bio import Entrez

from ..models import Paper
from ..utils.error_handler import APIError

logger = logging.getLogger(__name__)

# Sentinel used only when a PubMed record contains no usable date at all.
# A real publication date is never silently pinned to 2000-01-01.
UNKNOWN_PUBLICATION_DATE = datetime(1900, 1, 1)

_MONTH_NAME_TO_NUMBER: dict[str, int] = {
    "jan": 1,
    "january": 1,
    "feb": 2,
    "february": 2,
    "mar": 3,
    "march": 3,
    "apr": 4,
    "april": 4,
    "may": 5,
    "jun": 6,
    "june": 6,
    "jul": 7,
    "july": 7,
    "aug": 8,
    "august": 8,
    "sep": 9,
    "sept": 9,
    "september": 9,
    "oct": 10,
    "october": 10,
    "nov": 11,
    "november": 11,
    "dec": 12,
    "december": 12,
}

_SEASON_TO_MONTH: dict[str, int] = {
    "winter": 1,
    "spring": 4,
    "summer": 7,
    "fall": 10,
    "autumn": 10,
}

_MONTH_TOKEN_PATTERN = re.compile(
    r"\b(january|jan|february|feb|march|mar|april|apr|may|june|jun|july|jul|"
    r"august|aug|september|sept|sep|october|oct|november|nov|december|dec|"
    r"winter|spring|summer|autumn|fall)\b",
    re.IGNORECASE,
)

_HISTORY_STATUS_PRIORITY: dict[str, int] = {
    "pubmed": 0,
    "epublish": 1,
    "ppublish": 2,
    "medline": 3,
    "entrez": 4,
}


class PaperCollectionService:
    """Service for collecting paper data from PubMed."""

    def __init__(
        self, email: str = "pubmed.miner@example.com", rate_limit: float = 3.0
    ):
        """Initialize the paper collection service.

        Args:
            email: Email address for Entrez API (required by NCBI)
            rate_limit: Maximum requests per second to PubMed
        """
        self.email = email
        self.rate_limit = rate_limit
        self.last_request_time = 0.0

        self._total_searches = 0
        self._total_papers_fetched = 0
        self._total_api_calls = 0
        self._average_response_time = 0.0
        self._error_count = 0
        self._rate_limit_hits = 0

        Entrez.email = self.email  # type: ignore[assignment]

        logger.info(f"Initialized PaperCollectionService with email: {email}")

    def search_papers(
        self,
        query: str,
        max_results: int = 1000,
        date_from: str | None = None,
        date_to: str | None = None,
    ) -> list[str]:
        """Search PubMed for papers matching the query.

        Args:
            query: PubMed search query string
            max_results: Maximum number of papers to retrieve

        Returns:
            List of PMIDs as strings

        Raises:
            ValueError: If query is empty or max_results is invalid
            APIError: If PubMed API call fails
        """
        if not query.strip():
            raise ValueError("Query cannot be empty")

        if max_results <= 0:
            raise ValueError("Max results must be positive")

        self._rate_limit()

        self._total_searches += 1

        max_retries = 3
        for attempt in range(max_retries):
            try:
                logger.info(f"Searching PubMed for: '{query}' (max: {max_results})")

                term_parts = [query]
                if date_from:
                    term_parts.append(f"({date_from}:{date_to}[Date - Publication])")
                full_term = " AND ".join(term_parts)

                handle = Entrez.esearch(
                    db="pubmed",
                    term=full_term,
                    retmax=max_results,
                    sort="pub+date",
                    retmode="xml",
                )

                records = Entrez.read(handle)
                handle.close()

                pmids = records.get("IdList", [])
                logger.info(f"Found {len(pmids)} papers for query: '{query}'")

                return cast(list[str], pmids)
            except Exception as e:
                if attempt == max_retries - 1:
                    logger.error(f"Error searching PubMed for query '{query}': {e}")
                    raise APIError(f"PubMed search failed: {e}")
                logger.warning(
                    f"Retry {attempt + 1}/{max_retries} for query '{query}': {e}"
                )
                continue

        # Should not reach here
        raise APIError("PubMed search failed: max retries exceeded")

    def get_paper_details(
        self, pmids: list[str], topic: str | None = None
    ) -> list[Paper]:
        """Retrieve detailed information for a list of PMIDs.

        Args:
            pmids: List of PubMed IDs
            topic: Optional topic name to associate with papers

        Returns:
            List of Paper objects with detailed metadata

        Raises:
            ValueError: If PMID list contains invalid values
            APIError: If PubMed API call fails
        """
        if not pmids:
            return []

        for pmid in pmids:
            if not pmid or not isinstance(pmid, str):
                raise ValueError("All PMIDs must be non-empty strings")

        batches: list[list[str]] = []
        for i in range(0, len(pmids), 100):
            batches.append(pmids[i : i + 100])

        all_papers: list[Paper] = []
        for batch in batches:
            batch_papers = self._fetch_paper_batch(batch, topic=topic)
            all_papers.extend(batch_papers)

        return all_papers

    def _fetch_paper_batch(
        self, pmids: list[str], topic: str | None = None
    ) -> list[Paper]:
        """Fetch a batch of paper details from PubMed.

        Args:
            pmids: List of PubMed IDs (max 100)
            topic: Optional topic name to associate with papers

        Returns:
            List of Paper objects
        """
        self._rate_limit()

        try:
            handle = Entrez.efetch(
                db="pubmed",
                id=",".join(pmids),
                rettype="medline",
                retmode="xml",
            )

            records = Entrez.read(handle)
            handle.close()

            papers = []
            for record in records["PubmedArticle"]:
                try:
                    paper = self._parse_paper_record(record, topic=topic)
                    if paper:
                        papers.append(paper)
                except Exception as e:
                    pmid = record.get("MedlineCitation", {}).get("PMID", "Unknown")
                    logger.warning(f"Error parsing paper {pmid}: {e}")
                    continue

            self._total_papers_fetched += len(papers)
            return papers

        except Exception as e:
            logger.error(f"Error fetching paper batch {pmids[:3]}...: {e}")
            raise APIError(f"Failed to fetch paper details: {e}")

    def _parse_paper_record(
        self, record: dict, topic: str | None = None
    ) -> Paper | None:
        """Parse a PubMed record into a Paper object.

        Args:
            record: PubMed XML record as dictionary
            topic: Optional topic name to associate with the paper

        Returns:
            Paper object or None if parsing fails
        """
        try:
            citation = record["MedlineCitation"]
            article = citation["Article"]

            pmid = str(citation["PMID"])

            title = article.get("ArticleTitle", "No Title")

            authors = self._parse_authors(article.get("AuthorList", []))

            journal = article.get("Journal", {}).get("Title", "Unknown Journal")

            pub_date = self._extract_publication_date(article, record)

            abstract = self._extract_abstract(record)

            doi = self._extract_doi(record)

            return Paper(
                pmid=pmid,
                title=title,
                authors=authors,
                journal=journal,
                publication_date=pub_date,
                abstract=abstract,
                doi=doi,
                topic=topic,
            )

        except Exception as e:
            logger.warning(f"Error parsing paper record: {e}")
            return None

    def _parse_authors(self, author_list: Any) -> list[str]:
        """Parse author list from XML.

        Args:
            author_list: Author list from PubMed record (dict list, XML string, or XML element)

        Returns:
            List of author full names
        """
        # If it's an XML string, parse it first
        if isinstance(author_list, str):
            from xml.etree import ElementTree as ET

            try:
                root = ET.fromstring(author_list)
                author_list = []
                for author in root.findall("Author"):
                    author_dict = {}
                    last = author.findtext("LastName")
                    fore = author.findtext("ForeName")
                    if last:
                        author_dict["LastName"] = last
                    if fore:
                        author_dict["ForeName"] = fore
                    if author_dict:
                        author_list.append(author_dict)
            except Exception:
                return []

        authors = []
        for author in author_list:
            last_name = author.get("LastName", "")
            fore_name = author.get("ForeName", "")
            if last_name and fore_name:
                authors.append(f"{fore_name} {last_name}")
            elif last_name:
                authors.append(last_name)
        return authors

    def _extract_abstract(self, record: dict) -> str | None:
        """Extract abstract from PubMed record.

        Args:
            record: PubMed XML record as dictionary

        Returns:
            Abstract text or None
        """
        try:
            citation = record["MedlineCitation"]
            article = citation["Article"]
            abstract_text = article.get("Abstract", {}).get("AbstractText", "")
            if abstract_text:
                return str(abstract_text)
        except (KeyError, AttributeError):
            pass
        return None

    def _extract_doi(self, record: dict) -> str | None:
        """Extract DOI from PubMed record.

        Args:
            record: PubMed XML record as dictionary

        Returns:
            DOI string or None
        """
        try:
            if "PubmedData" in record:
                article_ids = record["PubmedData"].get("ArticleIdList", [])
                for article_id in article_ids:
                    if isinstance(article_id, dict) and article_id.get("IdType") == "doi":
                        return article_id.get("value")
                    if hasattr(article_id, "attributes") and article_id.attributes.get(
                        "IdType"
                    ) == "doi":
                        return str(article_id)
        except (KeyError, AttributeError):
            pass
        return None

    def _rate_limit(self) -> None:
        """Apply rate limiting between API calls."""
        current_time = time.time()
        time_since_last = current_time - self.last_request_time
        min_interval = 1.0 / self.rate_limit

        if time_since_last < min_interval:
            sleep_time = min_interval - time_since_last
            logger.debug(f"Rate limiting: sleeping {sleep_time:.2f}s")
            time.sleep(sleep_time)

        self.last_request_time = time.time()

    def _validate_pmid(self, pmid: str | None) -> bool:
        """Validate PMID format.

        Args:
            pmid: PubMed ID to validate

        Returns:
            True if valid, False otherwise
        """
        return bool(pmid and isinstance(pmid, str) and pmid.isdigit() and len(pmid) <= 8)

    def reset_statistics(self) -> None:
        """Reset all statistics counters to zero."""
        self._total_searches = 0
        self._total_papers_fetched = 0
        self._total_api_calls = 0
        self._average_response_time = 0.0
        self._error_count = 0
        self._rate_limit_hits = 0
        self.last_request_time = 0.0

    def get_statistics(self) -> dict[str, Any]:
        """Get current statistics for the service.

        Returns:
            Dictionary with statistic names and values.
        """
        return {
            "total_searches": self._total_searches,
            "total_papers_fetched": self._total_papers_fetched,
            "total_api_calls": self._total_api_calls,
            "average_response_time": self._average_response_time,
            "error_count": self._error_count,
            "rate_limit_hits": self._rate_limit_hits,
        }

    def _parse_authors_from_xml(self, author_data: Any) -> str:
        """Parse author information from XML data.

        Args:
            author_data: XML element or data structure containing author information.

        Returns:
            String containing formatted author names.
        """
        if isinstance(author_data, str):
            return author_data

        if hasattr(author_data, "findall") and callable(
            getattr(author_data, "findall", None)
        ):
            authors = []
            for author in author_data.findall("Author"):
                last_name = author.findtext("LastName", "")
                fore_name = author.findtext("ForeName", "")
                if last_name and fore_name:
                    authors.append(f"{fore_name} {last_name}")
                elif last_name:
                    authors.append(last_name)
            return ", ".join(authors)

        if isinstance(author_data, dict):
            last_name = author_data.get("LastName", "")
            fore_name = author_data.get("ForeName", "")
            if last_name and fore_name:
                return f"{fore_name} {last_name}"
            return last_name or fore_name or ""

        return str(author_data)

    def _extract_publication_date(
        self, article: Any, record: dict | None = None
    ) -> datetime:
        """Extract the publication date using PubMed's date hierarchy.

        Sources are checked in this order:
        1. ``Article.ArticleDate`` (electronic/print publication date; a list in
           ``Entrez.read`` output, occasionally a single mapping).
        2. ``Article.Journal.JournalIssue.PubDate`` (Year/Month/Day/Season/
           MedlineDate; Month is often a three-letter name such as ``Apr``).
        3. ``PubmedData.History`` entries (``pubmed``, ``epublish``, ...).

        Returns:
            Parsed datetime, or ``UNKNOWN_PUBLICATION_DATE`` when no source has a
            usable date.
        """
        if isinstance(article, dict):
            article_date = self._first_parsed_date(article.get("ArticleDate"))
            if article_date is not None:
                return article_date

            journal = article.get("Journal") or {}
            journal_issue = (
                journal.get("JournalIssue") if isinstance(journal, dict) else None
            )
            pub_date = (
                journal_issue.get("PubDate")
                if isinstance(journal_issue, dict)
                else None
            )
            parsed_pub_date = self._parse_date_parts(pub_date)
            if parsed_pub_date is not None:
                return parsed_pub_date

        if isinstance(record, dict):
            pubmed_data = record.get("PubmedData") or {}
            if isinstance(pubmed_data, dict):
                history = pubmed_data.get("History")
                if history:
                    entries = (
                        list(history)
                        if isinstance(history, (list, tuple))
                        else [history]
                    )
                    entries.sort(key=self._history_status_rank)
                    for entry in entries:
                        parsed_history = self._parse_date_parts(entry)
                        if parsed_history is not None:
                            return parsed_history

        logger.warning(
            "No usable publication date in PubMed record; "
            f"using fallback {UNKNOWN_PUBLICATION_DATE.date().isoformat()}"
        )
        return UNKNOWN_PUBLICATION_DATE

    @staticmethod
    def _history_status_rank(entry: Any) -> int:
        """Rank PubmedData.History entries by publication relevance."""
        status = ""
        attributes = getattr(entry, "attributes", None)
        if isinstance(attributes, dict):
            status = str(attributes.get("PubStatus", ""))
        elif isinstance(entry, dict):
            status = str(entry.get("PubStatus", ""))
        return _HISTORY_STATUS_PRIORITY.get(status.lower(), 99)

    def _first_parsed_date(self, date_value: Any) -> datetime | None:
        """Parse the first valid date from a single value or a list of dates."""
        if not date_value:
            return None
        items = (
            list(date_value) if isinstance(date_value, (list, tuple)) else [date_value]
        )
        # Prefer Electronic ArticleDate entries when several are present.
        items.sort(key=lambda item: 0 if self._is_electronic_date(item) else 1)
        for item in items:
            parsed = self._parse_date_parts(item)
            if parsed is not None:
                return parsed
        return None

    @staticmethod
    def _is_electronic_date(item: Any) -> bool:
        """Return True when an ArticleDate entry is marked Electronic."""
        attributes = getattr(item, "attributes", None)
        if attributes is None and isinstance(item, dict):
            attributes = item.get("attributes")
        if not isinstance(attributes, dict):
            return False
        return str(attributes.get("DateType", "")).lower() == "electronic"

    def _parse_date_parts(self, date_value: Any) -> datetime | None:
        """Parse a date mapping/XML value into a datetime, or None."""
        if date_value is None:
            return None
        if isinstance(date_value, datetime):
            return date_value
        if isinstance(date_value, date_type):
            return datetime(date_value.year, date_value.month, date_value.day)
        if isinstance(date_value, (list, tuple)):
            for item in date_value:
                parsed = self._parse_date_parts(item)
                if parsed is not None:
                    return parsed
            return None

        # XML element (ElementTree / Biopython)
        findtext = getattr(date_value, "findtext", None)
        if callable(findtext):
            parts = {
                "Year": date_value.findtext("Year"),
                "Month": date_value.findtext("Month"),
                "Day": date_value.findtext("Day"),
                "Season": date_value.findtext("Season"),
                "MedlineDate": date_value.findtext("MedlineDate"),
            }
            return self._date_from_mapping(parts)

        if isinstance(date_value, str):
            text = date_value.strip()
            if not text:
                return None
            if text.startswith("<"):
                try:
                    from xml.etree import ElementTree as ET

                    root = ET.fromstring(text)
                except Exception:
                    logger.debug("Failed to parse date as XML")
                else:
                    parts = {
                        "Year": root.findtext("Year"),
                        "Month": root.findtext("Month"),
                        "Day": root.findtext("Day"),
                        "Season": root.findtext("Season"),
                        "MedlineDate": root.findtext("MedlineDate"),
                    }
                    return self._date_from_mapping(parts)
            try:
                parsed_iso = datetime.fromisoformat(text)
                return parsed_iso.replace(tzinfo=None)
            except (ValueError, TypeError):
                return self._parse_medline_date(text)

        if isinstance(date_value, dict) or hasattr(date_value, "get"):
            parts = {
                "Year": date_value.get("Year"),
                "Month": date_value.get("Month"),
                "Day": date_value.get("Day"),
                "Season": date_value.get("Season"),
                "MedlineDate": date_value.get("MedlineDate"),
            }
            return self._date_from_mapping(parts)

        return None

    def _date_from_mapping(self, parts: dict[str, Any]) -> datetime | None:
        """Build a datetime from PubMed date fields (Year/Month/Day/Season/MedlineDate)."""
        year = self._parse_year(parts.get("Year"))
        medline_date = parts.get("MedlineDate")

        if year is None:
            return self._parse_medline_date(medline_date)

        month = self._parse_month(parts.get("Month"))
        day = self._parse_day(parts.get("Day"))

        if month is None or day is None:
            medline_parsed = self._parse_medline_date(medline_date)
            if medline_parsed is not None:
                if month is None:
                    month = medline_parsed.month
                if day is None and medline_parsed.day != 1:
                    day = medline_parsed.day

        if month is None:
            month = self._parse_month(parts.get("Season"))
        if month is None:
            month = 1
        if day is None:
            day = 1

        return self._build_datetime(year, month, day)

    @staticmethod
    def _build_datetime(year: int, month: int, day: int) -> datetime | None:
        """Construct a datetime, clamping impossible day/month values safely."""
        for candidate_month, candidate_day in ((month, day), (month, 1), (1, 1)):
            try:
                return datetime(year, candidate_month, candidate_day)
            except ValueError:
                continue
        return None

    @staticmethod
    def _parse_year(value: Any) -> int | None:
        """Extract a four-digit year from a value."""
        if value is None:
            return None
        match = re.search(r"(\d{4})", str(value))
        if not match:
            return None
        year = int(match.group(1))
        if 1000 <= year <= 2999:
            return year
        return None

    @staticmethod
    def _parse_month(value: Any) -> int | None:
        """Parse a numeric month, month name/abbreviation, or season."""
        if value is None:
            return None
        text = str(value).strip().lower()
        if not text:
            return None
        if text.isdigit():
            month = int(text)
            return month if 1 <= month <= 12 else None
        token_match = re.search(r"[a-z]+", text)
        if not token_match:
            return None
        token = token_match.group(0)
        if token in _MONTH_NAME_TO_NUMBER:
            return _MONTH_NAME_TO_NUMBER[token]
        return _SEASON_TO_MONTH.get(token)

    @staticmethod
    def _parse_day(value: Any) -> int | None:
        """Parse a day of month from a numeric or ranged value."""
        if value is None:
            return None
        match = re.search(r"\d{1,2}", str(value))
        if not match:
            return None
        day = int(match.group(0))
        return day if 1 <= day <= 31 else None

    def _parse_medline_date(self, value: Any) -> datetime | None:
        """Parse free-form MedlineDate values such as ``2026 Jan-Feb``."""
        if value is None:
            return None
        text = str(value).strip()
        if not text:
            return None
        year = self._parse_year(text)
        if year is None:
            return None
        year_match = re.search(r"(?:1[0-9]{3}|2[0-9]{3})", text)
        remainder = text[year_match.end() :] if year_match else text

        month: int | None = None
        day: int | None = None
        month_match = _MONTH_TOKEN_PATTERN.search(remainder)
        if month_match:
            token = month_match.group(1).lower()
            month = _MONTH_NAME_TO_NUMBER.get(token) or _SEASON_TO_MONTH.get(token)
            day_match = re.search(r"\b(\d{1,2})\b", remainder[month_match.end() :])
            if day_match:
                day = self._parse_day(day_match.group(1))
        return self._build_datetime(year, month or 1, day or 1)

    def _parse_date(self, date_dict: Any) -> datetime:
        """Parse publication date from XML/dict/string.

        Args:
            date_dict: Date dictionary, list of dates, XML string, or XML element
                from a PubMed record.

        Returns:
            datetime object, or ``UNKNOWN_PUBLICATION_DATE`` if nothing is parseable
        """
        parsed = self._parse_date_parts(date_dict)
        if parsed is not None:
            return parsed
        logger.warning(
            "Could not parse publication date; "
            f"using fallback {UNKNOWN_PUBLICATION_DATE.date().isoformat()}"
        )
        return UNKNOWN_PUBLICATION_DATE

    def _parse_date_from_xml(self, date_dict: Any) -> datetime:
        """Parse publication date from XML string or element.

        Args:
            date_dict: XML string or element with date info

        Returns:
            datetime object
        """
        return self._parse_date(date_dict)

    def _parse_date_from_element(self, date_element: Any) -> datetime:
        """Parse date from XML element."""
        return self._parse_date(date_element)

    def _clean_text(self, text: str) -> str:
        """Clean text by unescaping HTML entities and collapsing whitespace.

        Args:
            text: Text to clean

        Returns:
            Cleaned text
        """
        import html as _html

        cleaned = _html.unescape(text)
        cleaned = " ".join(cleaned.split())
        return cleaned
