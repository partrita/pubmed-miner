"""
Unit tests for CitationService.
"""

from datetime import datetime, timedelta
from unittest.mock import Mock, patch
from urllib.parse import urlparse

import pytest
import requests

from src.pubmed_miner.models.cache import CitationCache
from src.pubmed_miner.services.citation_service import CitationService


class TestCitationService:
    """Test cases for CitationService class."""

    def setup_method(self):
        """Set up test fixtures."""
        self.service = CitationService()

    def test_initialization(self):
        """Test service initialization."""
        assert self.service.cache_manager is not None
        assert hasattr(self.service, "crossref_base_url")
        assert hasattr(self.service, "semantic_scholar_base_url")

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_crossref_success(self, mock_get):
        """Test successful citation count retrieval from Crossref."""
        mock_response = Mock()
        mock_response.status_code = 200
        mock_response.json.return_value = {"message": {"is-referenced-by-count": 150}}
        mock_get.return_value = mock_response

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = None

            with patch.object(
                self.service.cache_manager, "save_citation"
            ) as mock_cache_save:
                count = self.service.get_citation_count(
                    "12345", doi="10.1038/nature12345"
                )

                assert count == 150
                mock_cache_save.assert_called_once()

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_semantic_scholar_fallback(self, mock_get):
        """Test fallback to Semantic Scholar when Crossref fails."""
        crossref_response = Mock()
        crossref_response.status_code = 404
        crossref_response.raise_for_status.side_effect = requests.exceptions.HTTPError(
            "404 Not Found"
        )

        semantic_response = Mock()
        semantic_response.status_code = 200
        semantic_response.json.return_value = {"citationCount": 75}

        mock_get.side_effect = [crossref_response, semantic_response]

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = None

            count = self.service.get_citation_count("12345", doi="10.1038/nature12345")
            assert count == 75

    def test_get_citation_count_from_cache(self):
        """Test citation count retrieval from cache."""
        cached_citation = CitationCache(
            pmid="12345",
            citation_count=100,
            last_updated=datetime.now(),
            source="crossref",
        )

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = cached_citation

            count = self.service.get_citation_count("12345")
            assert count == 100

    def test_get_citation_count_expired_cache(self):
        """Test citation count with expired cache entry."""
        expired_citation = CitationCache(
            pmid="12345",
            citation_count=100,
            last_updated=datetime.now() - timedelta(days=10),
            source="crossref",
        )

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = expired_citation

            with patch.object(self.service, "_fetch_from_apis") as mock_fetch:
                mock_fetch.return_value = (150, "crossref")

                count = self.service.get_citation_count("12345")
                assert count == 150

    def test_get_citation_count_invalid_pmid(self):
        """Test citation count with invalid PMID."""
        with pytest.raises(ValueError, match="PMID cannot be empty"):
            self.service.get_citation_count("")

        with pytest.raises(ValueError, match="PMID must be numeric"):
            self.service.get_citation_count("abc123")

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_api_failure(self, mock_get):
        """Test citation count when all APIs fail."""
        mock_response = Mock()
        mock_response.status_code = 500
        mock_get.return_value = mock_response

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = None

            count = self.service.get_citation_count("12345")
            assert count == 0

    def test_batch_get_citation_counts(self):
        """Test batch citation count retrieval."""
        pmids = ["12345", "67890", "11111"]

        with patch.object(self.service, "get_citation_count") as mock_get:
            mock_get.side_effect = [100, 50, 200]

            counts = self.service.batch_get_citation_counts(pmids)

            assert len(counts) == 3
            assert counts["12345"] == 100
            assert counts["67890"] == 50
            assert counts["11111"] == 200

    def test_batch_get_citation_counts_with_errors(self):
        """Test batch citation count retrieval with some errors."""
        pmids = ["12345", "67890", "invalid"]

        def mock_get_side_effect(pmid, **kwargs):
            if pmid == "invalid":
                raise ValueError("Invalid PMID")
            return {"12345": 100, "67890": 50}[pmid]

        with patch.object(self.service, "get_citation_count") as mock_get:
            mock_get.side_effect = mock_get_side_effect

            counts = self.service.batch_get_citation_counts(pmids, skip_errors=True)

            assert len(counts) == 2
            assert counts["12345"] == 100
            assert counts["67890"] == 50
            assert "invalid" not in counts

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_crossref_api_rate_limiting(self, mock_get):
        """Test Crossref API rate limiting handling."""
        mock_response = Mock()
        mock_response.status_code = 429
        mock_response.headers = {"Retry-After": "10"}
        mock_response.raise_for_status.side_effect = requests.exceptions.HTTPError(
            "429 Too Many Requests", response=mock_response
        )
        mock_get.return_value = mock_response

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = None

            with patch("time.sleep") as mock_sleep:
                count = self.service.get_citation_count("12345", doi="10.1038/test")

                mock_sleep.assert_called_with(10)
                assert mock_sleep.call_count == 2
                assert count == 0

    def test_doi_validation(self):
        """Test DOI format validation."""
        assert self.service._validate_doi("10.1038/nature12345") is True
        assert self.service._validate_doi("10.1001/jama.2023.12345") is True

        assert self.service._validate_doi("") is False
        assert self.service._validate_doi("invalid-doi") is False
        assert self.service._validate_doi("10.invalid") is False
        assert self.service._validate_doi(None) is False

    def test_pmid_to_doi_lookup(self):
        """Test PMID to DOI lookup functionality."""
        with patch(
            "src.pubmed_miner.services.citation_service.BioEntrez"
        ) as mock_entrez:
            search_handle = Mock()
            fetch_handle = Mock()
            mock_entrez.esearch.return_value = search_handle
            mock_entrez.efetch.return_value = fetch_handle

            # First Entrez.read call parses esearch results,
            # second parses efetch results.
            mock_entrez.read.side_effect = [
                {"IdList": [{"Id": "12345"}]},
                {
                    "PubmedArticleSet": [
                        {
                            "PubmedData": {
                                "ArticleIdList": [
                                    {
                                        "IdType": "doi",
                                        "Id": "10.1038/nature12345",
                                    }
                                ]
                            }
                        }
                    ]
                },
            ]

            doi = self.service._get_doi_from_pmid("12345")
            assert doi == "10.1038/nature12345"

    def test_pmid_to_doi_lookup_no_doi(self):
        """Test PMID to DOI lookup when no DOI is found."""
        with patch(
            "src.pubmed_miner.services.citation_service.BioEntrez"
        ) as mock_entrez:
            search_handle = Mock()
            mock_entrez.esearch.return_value = search_handle
            # Empty search result -> no DOI can be looked up
            mock_entrez.read.return_value = {"IdList": []}

            doi = self.service._get_doi_from_pmid("12345")
            assert doi is None

    def test_cache_expiry_check(self):
        """Test cache expiry checking."""
        recent_cache = CitationCache(
            pmid="12345",
            citation_count=100,
            last_updated=datetime.now() - timedelta(hours=1),
            source="crossref",
        )
        assert not self.service._is_cache_expired(recent_cache)

        old_cache = CitationCache(
            pmid="12345",
            citation_count=100,
            last_updated=datetime.now() - timedelta(days=10),
            source="crossref",
        )
        assert self.service._is_cache_expired(old_cache)

    def test_get_statistics(self):
        """Test statistics collection."""
        stats = self.service.get_statistics()

        required_keys = [
            "total_requests",
            "cache_hits",
            "cache_misses",
            "api_calls",
            "crossref_calls",
            "semantic_scholar_calls",
            "error_count",
            "average_response_time",
        ]

        for key in required_keys:
            assert key in stats
            assert isinstance(stats[key], (int, float))

    def test_clear_expired_cache(self):
        """Test clearing expired cache entries."""
        with patch.object(self.service.cache_manager, "clear_expired") as mock_clear:
            mock_clear.return_value = 5

            cleared_count = self.service.clear_expired_cache()
            assert cleared_count == 5
            mock_clear.assert_called_once()

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_semantic_scholar_api_format(self, mock_get):
        """Test Semantic Scholar API response format handling."""
        mock_response = Mock()
        mock_response.status_code = 200
        mock_response.json.return_value = {
            "paperId": "test123",
            "citationCount": 42,
            "title": "Test Paper",
        }
        mock_get.return_value = mock_response

        with patch.object(self.service.cache_manager, "get_citation") as mock_cache_get:
            mock_cache_get.return_value = None

            count = self.service._fetch_from_semantic_scholar("12345")
            assert count == 42

    def test_concurrent_requests_thread_safety(self):
        """Test thread safety of concurrent requests."""
        import threading

        results = []
        errors = []

        def make_request(pmid):
            try:
                with patch.object(self.service, "_fetch_from_apis") as mock_fetch:
                    mock_fetch.return_value = (100, "test")
                    result = self.service.get_citation_count(pmid)
                    results.append(result)
            except Exception as e:
                errors.append(e)

        threads = []
        for i in range(10):
            thread = threading.Thread(target=make_request, args=(f"1234{i}",))
            threads.append(thread)
            thread.start()

        for thread in threads:
            thread.join()

        assert len(errors) == 0
        assert len(results) == 10

    def test_retry_mechanism(self):
        """Test retry mechanism for failed API calls."""
        with patch(
            "src.pubmed_miner.services.citation_service.requests.get"
        ) as mock_get:
            # Both providers fail on the first attempt, Crossref succeeds
            # on the retry.
            failure_response = Mock()
            failure_response.status_code = 500
            failure_response.raise_for_status.side_effect = (
                requests.exceptions.HTTPError(
                    "500 Server Error", response=failure_response
                )
            )

            success_response = Mock()
            success_response.status_code = 200
            success_response.json.return_value = {
                "message": {"is-referenced-by-count": 100}
            }

            mock_get.side_effect = [
                failure_response,
                failure_response,
                success_response,
            ]

            with patch.object(
                self.service.cache_manager, "get_citation"
            ) as mock_cache_get:
                mock_cache_get.return_value = None

                count = self.service.get_citation_count("12345", doi="10.1038/test")
                assert count == 100
                # Attempt 1: Crossref + Semantic Scholar both fail,
                # attempt 2: Crossref succeeds -> 3 calls total.
                assert mock_get.call_count == 3

    def test_malformed_api_response(self):
        """Test handling of malformed API responses."""
        with patch(
            "src.pubmed_miner.services.citation_service.requests.get"
        ) as mock_get:
            mock_response = Mock()
            mock_response.status_code = 200
            mock_response.json.side_effect = ValueError("Invalid JSON")
            mock_get.return_value = mock_response

            with patch.object(
                self.service.cache_manager, "get_citation"
            ) as mock_cache_get:
                mock_cache_get.return_value = None

                count = self.service.get_citation_count("12345", doi="10.1038/test")
                assert count == 0

    def test_update_cache_settings(self):
        """Test updating cache settings."""
        new_settings = {"cache_expiry_days": 14, "max_cache_size": 10000}

        self.service.update_cache_settings(new_settings)

        assert self.service.cache_manager.cache_expiry_days == 14
        assert self.service.cache_manager.max_cache_size == 10000

    @staticmethod
    def _make_response(status_code=200, json_data=None, headers=None):
        """Create a mock requests response."""
        response = Mock()
        response.status_code = status_code
        response.headers = headers or {}
        response.json.return_value = json_data if json_data is not None else {}
        if status_code >= 400:
            response.raise_for_status.side_effect = requests.exceptions.HTTPError(
                f"{status_code} Error", response=response
            )
        else:
            response.raise_for_status.return_value = None
        return response

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_uses_doi_for_crossref(self, mock_get):
        """A DOI must route the lookup to Crossref only."""
        mock_get.return_value = self._make_response(
            200, {"message": {"is-referenced-by-count": 97}}
        )

        count = self.service.get_citation_count(
            "42056544", doi="10.1038/s41586-026-10328-7"
        )

        assert count == 97
        assert mock_get.call_count == 1
        parsed = urlparse(mock_get.call_args[0][0])
        assert parsed.netloc == "api.crossref.org"
        assert parsed.path.startswith("/works/10.1038/")

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_without_doi_uses_pmid_identifier(self, mock_get):
        """Without a DOI the lookup falls back to Semantic Scholar by PMID."""
        mock_get.return_value = self._make_response(200, {"citationCount": 12})

        count = self.service.get_citation_count("12345")

        assert count == 12
        assert mock_get.call_count == 1
        parsed = urlparse(mock_get.call_args[0][0])
        assert parsed.netloc == "api.semanticscholar.org"
        assert "pubmed:12345" in parsed.path
        assert mock_get.call_args.kwargs["timeout"] == self.service.request_timeout

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_invalid_doi_skips_crossref(self, mock_get):
        """An invalid DOI must not go to Crossref or to the DOI identifier."""
        mock_get.return_value = self._make_response(200, {"citationCount": 5})

        count = self.service.get_citation_count("12345", doi="not-a-doi")

        assert count == 5
        assert mock_get.call_count == 1
        parsed = urlparse(mock_get.call_args[0][0])
        assert parsed.netloc == "api.semanticscholar.org"
        assert "pubmed:12345" in parsed.path

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_get_citation_count_normalizes_doi_url(self, mock_get):
        """A DOI URL form must become a plain DOI."""
        mock_get.return_value = self._make_response(
            200, {"message": {"is-referenced-by-count": 8}}
        )

        count = self.service.get_citation_count(
            "12345", doi=" https://doi.org/10.1038/test "
        )

        assert count == 8
        parsed = urlparse(mock_get.call_args[0][0])
        assert parsed.netloc == "api.crossref.org"
        assert parsed.path == "/works/10.1038/test"

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_crossref_request_uses_mailto_and_timeout(self, mock_get):
        """Crossref requests must use the polite pool and a timeout."""
        service = CitationService(crossref_email="cite@example.com")
        mock_get.return_value = self._make_response(
            200, {"message": {"is-referenced-by-count": 3}}
        )

        count = service.get_citation_count("12345", doi="10.1038/test")

        assert count == 3
        kwargs = mock_get.call_args.kwargs
        assert kwargs["params"] == {"mailto": "cite@example.com"}
        assert kwargs["timeout"] == service.request_timeout
        assert "cite@example.com" in kwargs["headers"]["User-Agent"]

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    @patch("time.sleep")
    def test_crossref_consecutive_429_falls_back_to_semantic_scholar(
        self, mock_sleep, mock_get
    ):
        """Two Crossref 429 replies must fall back to Semantic Scholar."""
        crossref_429 = self._make_response(429, headers={"Retry-After": "1"})
        semantic_ok = self._make_response(200, {"citationCount": 42})
        mock_get.side_effect = [crossref_429, crossref_429, semantic_ok]

        count = self.service.get_citation_count("12345", doi="10.1038/test")

        assert count == 42
        assert mock_get.call_count == 3
        assert mock_sleep.call_count == 1
        assert mock_sleep.call_args[0][0] == 1.0

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    @patch("time.sleep")
    def test_provider_cooldown_skips_next_request(self, mock_sleep, mock_get):
        """After consecutive 429 replies, the next paper skips the provider."""
        mock_get.return_value = self._make_response(429, headers={"Retry-After": "1"})

        first = self.service.get_citation_count("11111")
        calls_after_first = mock_get.call_count
        second = self.service.get_citation_count("22222")

        assert first == 0
        assert second == 0
        assert calls_after_first == 2
        assert mock_get.call_count == calls_after_first
        assert mock_sleep.call_count == 1

    @patch("src.pubmed_miner.services.citation_service.requests.get")
    def test_crossref_rate_limiter_waits_between_requests(self, mock_get):
        """The Crossref rate limiter must wait when its burst is empty."""
        service = CitationService(crossref_rate_limit=1.0)
        mock_get.return_value = self._make_response(
            200, {"message": {"is-referenced-by-count": 1}}
        )

        with patch("time.sleep") as mock_sleep:
            service.get_citation_count("11111", doi="10.1038/one")
            service.get_citation_count("22222", doi="10.1038/two")

        mock_sleep.assert_called_once()
        assert mock_sleep.call_args[0][0] > 0

    def test_batch_get_citation_counts_passes_dois(self):
        """Batch lookups must forward DOIs to the citation service."""
        with patch.object(
            self.service, "get_citation_count", return_value=7
        ) as mock_get:
            counts = self.service.batch_get_citation_counts(
                ["12345"], dois={"12345": "10.1038/test"}
            )

        mock_get.assert_called_once_with("12345", "10.1038/test")
        assert counts == {"12345": 7}
