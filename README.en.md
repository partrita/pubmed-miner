# PubMed Miner — essential paper discovery

[한국어](./README.md) | [English](./README.en.md)

[![CI](https://github.com/partrita/pubmed-miner/actions/workflows/tests.yml/badge.svg)](https://github.com/partrita/pubmed-miner/actions/workflows/tests.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/downloads/)
[![License](https://img.shields.io/github/license/partrita/pubmed-miner.svg)](https://github.com/partrita/pubmed-miner/blob/main/LICENSE)
[![Live demo](https://img.shields.io/badge/live%20demo-visit-2ea44f)](https://partrita.github.io/pubmed-miner/)

`pubmed-miner` searches PubMed for the research topics you care about, scores every paper it finds, and publishes the ones that matter as a browsable MdBook site that it rebuilds and redeploys on its own.

The goal is simple: stop checking PubMed by hand. Configure a topic once, and every day you get a short list of papers that are highly cited, published in serious journals, recent, and actually relevant to your query.

**Live example:** <https://partrita.github.io/pubmed-miner/>

## How it works

1. **Search** — for each topic in `config/topics.yaml`, papers are fetched through BioPython's Entrez (PubMed) API.
2. **Enrich** — citation counts (PMC LinkOut and Crossref), journal impact factor, publication date and query relevance are collected and cached in SQLite so repeat runs stay cheap.
3. **Score & rank** — all four signals are normalised to 0–1 and combined with configurable weights.
4. **Select** — the top `essential_count` papers per topic become that topic's essential list.
5. **Publish** — `data/collections.csv` accumulates everything for change tracking, `book_src/` is regenerated, MdBook builds the site, and GitHub Actions deploys it to GitHub Pages (optionally opening or updating a GitHub issue with the list).

```
final score = (citation × 0.4) + (impact factor × 0.3) + (recency × 0.2) + (relevance × 0.1)
```

Weights, filters (`min_citation_count`, `min_impact_factor`, `date_range`) and API delays are all plain YAML.

## Features

- **Topic-driven collection** — any PubMed query, including full MeSH syntax, with per-topic paper caps and essential-paper counts.
- **Multi-factor scoring** — citations, journal impact, exponential recency decay and title/abstract relevance, with per-query weight tuning.
- **MdBook publishing** — per-topic and per-month pages generated automatically, deployed to GitHub Pages.
- **Change tracking** — new entries and rank movements over time, not just a fresh list every day.
- **CSV data store** — `CSVManager` keeps `data/collections.csv` append-only and de-duplicated.
- **Caching** — citation, impact factor and metadata caches with independent TTLs.
- **Mock mode** — everything runs locally without a GitHub token; the GitHub issue manager detects an empty token and switches to a mock automatically.
- **Zero infrastructure** — GitHub Actions does the daily run, Pages does the hosting.

## Requirements

- Python 3.10+
- Git
- A GitHub account (only for the issue/automation part)

## Install

```bash
git clone https://github.com/partrita/pubmed-miner.git
cd pubmed-miner
uv sync
```

## Quick start

```bash
# 1. create config/ with default topics.yaml and settings.yaml
uv run python scripts/setup_automation.py

# 2. edit config/topics.yaml
#    topics:
#      - name: "cancer-immunotherapy"
#        query: "cancer AND immunotherapy"
#        max_papers: 800
#        essential_count: 20
#        enabled: true

# 3. (optional) GitHub integration in config/settings.yaml
#    github:
#      repository: "your-username/your-repo"
#      issue_labels: ["essential-papers", "automated"]

# 4. credentials
export GITHUB_TOKEN="your_github_token"          # only needed for issue sync
export PUBMED_EMAIL="you@example.com"            # recommended by NCBI

# 5. run one collection cycle
uv run python scripts/automated_collection.py
```

One cycle searches PubMed, enriches and scores the papers, appends to `data/collections.csv`, regenerates `book_src/` and, if configured, updates the GitHub issue.

## Automation

Fork the repository, add `GITHUB_TOKEN` (and optionally `PUBMED_EMAIL`) under *Settings → Secrets and variables → Actions*, and `.github/workflows/collect-papers.yml` runs daily at 06:00 UTC, on pushes to `main`, and on manual dispatch. The scheduled run collects, rebuilds the MdBook site and deploys to Pages.

## Configuration reference

`config/settings.yaml` (excerpt):

```yaml
github:
  repository: "username/repository-name"
  issue_labels: ["essential-papers", "automated", "research"]

scoring_weights:
  citation_weight: 0.4      # 0.0 - 1.0
  impact_factor_weight: 0.3
  recency_weight: 0.2
  relevance_weight: 0.1

rate_limits:
  pubmed_delay: 0.5         # seconds between PubMed calls
  citation_delay: 1.0
  github_delay: 0.5

cache_settings:
  citation_cache_days: 30
  impact_factor_cache_days: 365
  paper_metadata_cache_days: 7
```

Environment variables take precedence over the file.

## Project layout

```
pubmed-miner/
├── book_src/                  # MdBook sources (per-topic / per-month pages)
├── src/pubmed_miner/          # package
│   ├── models/                # data models and configuration
│   ├── services/              # collection, enrichment, GitHub issues
│   ├── scoring/               # scoring algorithms
│   ├── utils/                 # CSV, cache, config helpers
│   └── data/                  # static data and databases
├── tests/{unit,integration}/
├── config/{topics,settings}.yaml
├── data/collections.csv       # accumulated paper data
├── scripts/automated_collection.py
└── scripts/setup_automation.py
```

## Tests

```bash
uv run pytest                          # everything
uv run pytest tests/unit/              # unit only
uv run pytest -m "not slow"            # skip slow integration tests
uv run pytest --cov=src/pubmed_miner --cov-report=html
```

Local runs never need a GitHub token: without one the GitHub integration runs in mock mode.

## FAQ

- **No papers found** — check that the topic's `query` is valid for PubMed and that `enabled: true`.
- **Citation numbers missing** — PMC LinkOut and Crossref coverage is incomplete for older or very new papers; caches may also still hold an empty result (see `cache_settings`).
- **Rate limit errors** — raise `rate_limits.pubmed_delay` and set `PUBMED_EMAIL`.
- **No GitHub issue** — verify the token has `repo` and `issues` scope and that `github.repository` is set.

## License

MIT — see [LICENSE](LICENSE).
