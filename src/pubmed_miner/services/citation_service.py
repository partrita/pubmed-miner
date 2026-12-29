"""
Citation information collection service.
"""

import logging
import os
import threading
import time
from collections.abc import Callable
from datetime import datetime, timedelta
from typing import Any, cast
from urllib.parse import quote

import requests

from ..models.cache import CitationCache

logger = logging.getLogger(__name__)

try:
    from Bio import Entrez as BioEntrez

    HAS_BIOENTRZ = True
except ImportError:
    BioEntrez = None  # type: ignore[assignment]
    HAS_BIOENTRZ = False


class _TokenBucket:
    """Thread-safe token bucket rate limiter."""

    def __init__(self, rate_per_second: float) -> None:
        self.rate = max(float(rate_per_second), 0.001)
        self.capacity = max(1.0, self.rate)
        self.tokens = self.capacity
        self.updated_at = time.monotonic()
        self._lock = threading.Lock()

    def acquire(self) -> None:
        """Wait until one request token is available."""
        with self._lock:
            now = time.monotonic()
            elapsed = max(0.0, now - self.updated_at)
            self.updated_at = now
            self.tokens = min(self.capacity, self.tokens + elapsed * self.rate)
            if self.tokens >= 1.0:
                self.tokens -= 1.0
                wait = 0.0
            else:
                # Reserve a future token and wait for it.
                wait = (1.0 - self.tokens) / self.rate
                self.tokens -= 1.0
        if wait > 0:
            time.sleep(wait)

    def credit_wait(self, seconds: float) -> None:
        """Refill tokens after the caller already waited for a retry."""
        if seconds <= 0:
            return
        with self._lock:
            self.updated_at = time.monotonic()
            self.tokens = min(self.capacity, self.tokens + seconds * self.rate)


class CacheManager:
    """Manages citation count caching."""

    def __init__(self, cache_expiry_days: int = 7, max_cache_size: int = 5000):
        self.cache_expiry_days = cache_expiry_days
        self.max_cache_size = max_cache_size
        self.cache: dict[str, CitationCache] = {}

    def get_citation(self, pmid: str, doi: str | None = None) -> CitationCache | None:
        key = pmid
        if doi:
            key = f"{pmid}:{doi}"
        return self.cache.get(key)

    def save_citation(
        self, pmid: str, count: int, source: str, doi: str | None = None
    ) -> None:
        key = pmid
        if doi:
            key = f"{pmid}:{doi}"
        self.cache[key] = CitationCache(
            pmid=pmid,
            citation_count=count,
            last_updated=datetime.now(),
            source=source,
        )

    def is_expired(self, citation: CitationCache) -> bool:
        return citation.is_expired(self.cache_expiry_days)

    def clear_expired(self) -> int:
        expired_keys = [k for k, v in self.cache.items() if self.is_expired(v)]
        for k in expired_keys:
            del self.cache[k]
        return len(expired_keys)

    clear_expired_citations = clear_expired

    def get_all_papers(self) -> list[CitationCache]:
        return list(self.cache.values())

    def cleanup_unused(self, max_age_days: int = 30) -> int:
        cutoff = datetime.now() - timedelta(days=max_age_days)
        old_keys = [k for k, v in self.cache.items() if v.last_updated < cutoff]
        for k in old_keys:
            del self.cache[k]
        return len(old_keys)


class CitationService:
    """Service for collecting citation information for papers."""

    def __init__(
        self,
        cache_expiry_days: int = 7,
        max_cache_size: int = 5000,
        retry_attempts: int = 3,
        retry_delay: float = 1.0,
        crossref_email: str | None = None,
        cache_manager: CacheManager | None = None,
        request_timeout: float = 10.0,
        crossref_rate_limit: float = 5.0,
        semantic_scholar_rate_limit: float = 1.0,
        max_retry_after: float = 10.0,
        rate_limit_retries: int = 2,
        rate_limit_cooldown: float = 30.0,
    ):
        self.logger = logging.getLogger(__name__)
        self.cache_manager = cache_manager or CacheManager(
            cache_expiry_days=cache_expiry_days,
            max_cache_size=max_cache_size,
        )
        self.crossref_base_url = "https://api.crossref.org/works"
        self.semantic_scholar_base_url = (
            "https://api.semanticscholar.org/graph/v1/paper"
        )
        self.retry_attempts = retry_attempts
        self.retry_delay = retry_delay
        self.crossref_email = (
            crossref_email or os.getenv("CROSSREF_EMAIL") or os.getenv("PUBMED_EMAIL")
        )
        self.request_timeout = request_timeout
        self.max_retry_after = max_retry_after
        self.rate_limit_retries = max(1, rate_limit_retries)
        self.rate_limit_cooldown = rate_limit_cooldown
        self.session = None

        self._rate_limiters: dict[str, _TokenBucket] = {
            "crossref": _TokenBucket(crossref_rate_limit),
            "semantic_scholar": _TokenBucket(semantic_scholar_rate_limit),
        }
        self._cooldown_until: dict[str, float] = {
            "crossref": 0.0,
            "semantic_scholar": 0.0,
        }

        self._total_requests = 0
        self._cache_hits = 0
        self._cache_misses = 0
        self._api_calls = 0
        self._crossref_calls = 0
        self._semantic_scholar_calls = 0
        self._rate_limit_hits = 0
        self._error_count = 0
        self._total_response_time = 0.0

        self.logger.info("Initialized CitationService")

    def get_citation_count(self, pmid: str, doi: str | None = None) -> int:
        """Get citation count for a paper using PMID or DOI."""
        if not pmid:
            raise ValueError("PMID cannot be empty")
        if not pmid.isdigit():
            raise ValueError("PMID must be numeric")

        normalized_doi = self._normalize_doi(doi)
        cache_doi = (
            normalized_doi
            if normalized_doi and self._validate_doi(normalized_doi)
            else None
        )

        self._total_requests += 1
        self._api_calls += 1

        cached = self.cache_manager.get_citation(pmid, cache_doi)
        if cached and not self._is_cache_expired(cached):
            self._cache_hits += 1
            return cached.citation_count

        self._cache_misses += 1

        for attempt in range(self.retry_attempts):
            try:
                count, source = self._fetch_from_apis(pmid, cache_doi)
                if count is not None:
                    self.cache_manager.save_citation(pmid, count, source, cache_doi)
                    return count
            except requests.exceptions.HTTPError as e:
                if e.response is not None and e.response.status_code == 429:
                    sleep_time = self._get_retry_after(e.response, attempt)
                    time.sleep(sleep_time)
                    if attempt >= 1:
                        self.logger.warning(
                            f"Consecutive rate limit (429) hit for PMID {pmid}. "
                            "Falling back immediately."
                        )
                        break
                    continue
                self._error_count += 1
            except Exception as e:
                self._error_count += 1
                self.logger.error(
                    f"Failed to fetch citation count for PMID {pmid}: {e}"
                )

            # A rate-limited provider is paused. Do not retry at once.
            if self._has_active_cooldown():
                break

        return 0

    def _fetch_from_apis(
        self, pmid: str, doi: str | None = None
    ) -> tuple[int | None, str]:
        """Try Crossref with a DOI. Fall back to Semantic Scholar."""
        if doi and self._validate_doi(doi):
            count = self._fetch_provider("crossref", self._fetch_from_crossref, doi)
            if count is not None:
                return count, "crossref"

        count = self._fetch_provider(
            "semantic_scholar",
            self._fetch_from_semantic_scholar,
            pmid,
            doi,
        )
        if count is not None:
            return count, "semantic_scholar"

        return None, ""

    def _fetch_provider(
        self,
        provider: str,
        fetch_fn: Callable[..., int | None],
        *args: Any,
    ) -> int | None:
        """Fetch from one provider. Retry 429 responses with a short backoff."""
        if self._is_cooling_down(provider):
            self.logger.debug(
                f"Skipping {provider} for {args[0]}: provider is cooling down"
            )
            return None

        for attempt in range(self.rate_limit_retries):
            try:
                return fetch_fn(*args)
            except requests.exceptions.HTTPError as e:
                response = e.response
                if response is None or response.status_code != 429:
                    self._error_count += 1
                    return None

                self._rate_limit_hits += 1
                retry_after = self._get_retry_after(response, attempt)
                if attempt + 1 < self.rate_limit_retries:
                    self.logger.warning(
                        f"Rate limit (429) from {provider} for {args[0]}. "
                        f"Retrying in {retry_after:.1f}s."
                    )
                    time.sleep(retry_after)
                    self._rate_limiters[provider].credit_wait(retry_after)
                    continue

                self.logger.warning(
                    f"Consecutive rate limit (429) from {provider} for {args[0]}. "
                    f"Pausing {provider} for {self.rate_limit_cooldown:.1f}s."
                )
                self._start_cooldown(provider)
                return None
            except Exception as e:
                self._error_count += 1
                self.logger.error(
                    f"Failed to fetch citation count from {provider} "
                    f"for {args[0]}: {e}"
                )
                return None

        return None

    def _fetch_from_crossref(self, doi: str) -> int | None:
        if not self._validate_doi(doi):
            return None
        try:
            self._rate_limiters["crossref"].acquire()
            url = f"{self.crossref_base_url}/{quote(doi, safe='/')}"
            params = {"mailto": self.crossref_email} if self.crossref_email else None
            response = requests.get(
                url,
                params=params,
                headers=self._make_headers(),
                timeout=self.request_timeout,
            )
            response.raise_for_status()
            data = response.json()
            if isinstance(data, dict) and isinstance(data.get("message"), dict):
                count = data["message"].get("is-referenced-by-count", 0)
            elif isinstance(data, dict):
                count = data.get("is-referenced-by-count", 0)
            else:
                count = 0
            self._crossref_calls += 1
            return int(count)
        except requests.exceptions.HTTPError as e:
            if e.response is not None and e.response.status_code == 429:
                raise
            return None
        except requests.exceptions.RequestException:
            return None
        except Exception:
            return None

    def _fetch_from_semantic_scholar(
        self, pmid: str, doi: str | None = None
    ) -> int | None:
        try:
            self._rate_limiters["semantic_scholar"].acquire()
            if doi and self._validate_doi(doi):
                identifier = doi
            else:
                identifier = f"pubmed:{pmid}"
            url = (
                f"{self.semantic_scholar_base_url}/"
                f"{quote(identifier, safe='/:')}?fields=citationCount"
            )
            headers = self._make_headers()
            api_key = os.getenv("SEMANTIC_SCHOLAR_API_KEY")
            if api_key:
                headers["x-api-key"] = api_key
            response = requests.get(
                url,
                headers=headers,
                timeout=self.request_timeout,
            )
            response.raise_for_status()
            data = response.json()
            count = data.get("citationCount", 0)
            self._semantic_scholar_calls += 1
            return int(count)
        except requests.exceptions.HTTPError as e:
            if e.response is not None and e.response.status_code == 429:
                raise
            return None
        except requests.exceptions.RequestException:
            return None
        except Exception:
            return None

    def _is_cache_expired(self, citation: CitationCache) -> bool:
        return self.cache_manager.is_expired(citation)

    def batch_get_citation_counts(
        self,
        pmids: list[str],
        skip_errors: bool = False,
        dois: dict[str, str] | None = None,
    ) -> dict[str, int]:
        results = {}
        for pmid in pmids:
            try:
                doi = dois.get(pmid) if dois else None
                if doi:
                    count = self.get_citation_count(pmid, doi)
                else:
                    count = self.get_citation_count(pmid)
                results[pmid] = count
            except (ValueError, Exception):
                if skip_errors:
                    continue
                else:
                    raise
        return results

    def update_cache_settings(self, settings: dict) -> None:
        if "cache_expiry_days" in settings:
            self.cache_manager.cache_expiry_days = settings["cache_expiry_days"]
        if "max_cache_size" in settings:
            self.cache_manager.max_cache_size = settings["max_cache_size"]

    def get_cached_papers(self) -> list[CitationCache]:
        return self.cache_manager.get_all_papers()

    def clear_expired_cache(self) -> int:
        return self.cache_manager.clear_expired()

    def get_statistics(self) -> dict:
        return {
            "total_requests": self._total_requests,
            "cache_hits": self._cache_hits,
            "cache_misses": self._cache_misses,
            "api_calls": self._api_calls,
            "crossref_calls": self._crossref_calls,
            "semantic_scholar_calls": self._semantic_scholar_calls,
            "rate_limit_hits": self._rate_limit_hits,
            "error_count": self._error_count,
            "average_response_time": self._total_response_time,
        }

    def _make_headers(self) -> dict[str, str]:
        user_agent = "pubmed-miner/0.1.0"
        if self.crossref_email:
            user_agent = f"{user_agent} (mailto:{self.crossref_email})"
        return {"User-Agent": user_agent}

    def _get_retry_after(self, response: Any, attempt: int = 0) -> float:
        """Get retry delay from Retry-After. Otherwise use backoff."""
        raw_value = None
        headers = getattr(response, "headers", None)
        if headers is not None:
            raw_value = headers.get("Retry-After")
        if raw_value is not None:
            try:
                seconds: float = float(raw_value)
                if seconds >= 0:
                    return float(min(seconds, self.max_retry_after))
            except (TypeError, ValueError):
                pass
        backoff: float = float(self.retry_delay) * (2**attempt)
        return float(min(backoff, self.max_retry_after))

    def _is_cooling_down(self, provider: str) -> bool:
        return time.monotonic() < self._cooldown_until.get(provider, 0.0)

    def _start_cooldown(self, provider: str) -> None:
        self._cooldown_until[provider] = time.monotonic() + self.rate_limit_cooldown

    def _has_active_cooldown(self) -> bool:
        now = time.monotonic()
        return any(until > now for until in self._cooldown_until.values())

    @staticmethod
    def _normalize_doi(doi: str | None) -> str | None:
        if not doi or not isinstance(doi, str):
            return None
        value = doi.strip()
        prefixes = (
            "https://doi.org/",
            "http://doi.org/",
            "https://dx.doi.org/",
            "http://dx.doi.org/",
            "doi:",
        )
        for prefix in prefixes:
            if value.lower().startswith(prefix):
                value = value[len(prefix) :].strip()
                break
        return value or None

    def _validate_doi(self, doi: str) -> bool:
        if not doi or not isinstance(doi, str):
            return False
        return doi.startswith("10.") and "/" in doi

    def _get_doi_from_pmid(self, pmid: str) -> str | None:
        try:
            if not HAS_BIOENTRZ:
                self.logger.warning(
                    f"Bio.Entrez not available, cannot get DOI for PMID {pmid}"
                )
                return None

            Entrez = cast(Any, BioEntrez)
            assert Entrez is not None
            Entrez.email = "pubmed.miner@example.com"
            handle = Entrez.esearch(db="pubmed", term=pmid, retmode="xml")
            record = Entrez.read(handle)
            handle.close()

            pmids = record.get("IdList", [])
            if not pmids:
                return None

            fetch_handle = Entrez.efetch(
                db="pubmed",
                id=pmid,
                rettype="medline",
                retmode="xml",
            )
            article_data = Entrez.read(fetch_handle)
            fetch_handle.close()

            article_ids = article_data.get("PubmedArticleSet", [])
            if isinstance(article_ids, dict):
                article_ids = [article_ids]
            for article in article_ids:
                id_list = article.get("PubmedData", {}).get("ArticleIdList", [])
                if isinstance(id_list, dict):
                    id_list = [id_list]
                for id_elem in id_list:
                    if isinstance(id_elem, dict) and id_elem.get("IdType") == "doi":
                        doi_value = str(id_elem.get("Id") or id_elem.get("#text", ""))
                        if doi_value:
                            return doi_value

            return None
        except Exception as e:
            self.logger.warning(f"Failed to get DOI for PMID {pmid}: {e}")
            return None

    def _clean_html(self, text: str) -> str:
        import re

        clean = re.sub(r"<[^>]+>", "", text)
        clean = clean.replace("&nbsp;", " ")
        clean = clean.replace("&amp;", "&")
        clean = clean.replace("&lt;", "<")
        clean = clean.replace("&gt;", ">")
        clean = clean.replace("&quot;", '"')
        clean = clean.strip()
        return clean

    def cleanup_unused_cache_entries(self, max_age_days: int = 30) -> int:
        return self.cache_manager.cleanup_unused(max_age_days)
