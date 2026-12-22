"""Tests for the SPARQL GET request helper."""

from __future__ import annotations

import os
import unittest
from unittest.mock import call, patch

import requests_mock

from smartclass.config import get_config, reset_config
from smartclass.exceptions import NetworkError
from smartclass.helpers.get_request import get_request

URL = "https://example.org/sparql"
QLEVER_URL = "https://qlever.example.org/api/wikidata"
QUERY = "SELECT * WHERE { ?s ?p ?o } LIMIT 1"

_OK_BODY = {"results": {"bindings": [{"x": {"value": "1"}}, {"x": {"value": "2"}}]}}


class TestGetRequest(unittest.TestCase):
    """Test cases for get_request."""

    def tearDown(self) -> None:
        """Reset the global config so env overrides do not leak between tests."""
        reset_config()

    def test_successful_request_headers_params_and_empty_body(self) -> None:
        """Verify request headers, query params, timeout, and empty JSON fallback."""
        with (
            requests_mock.Mocker() as mock,
            patch(
                "smartclass.helpers.get_request.requests.get",
                wraps=__import__("requests").get,
            ) as spy_get,
        ):
            mock.get(URL, json=_OK_BODY)
            results = get_request(URL, QUERY, timeout=17)

            self.assertEqual(results, [{"x": "1"}, {"x": "2"}])
            self.assertEqual(spy_get.call_args.kwargs["timeout"], 17)
            self.assertEqual(
                spy_get.call_args.kwargs["headers"],
                {
                    "User-Agent": get_config().user_agent,
                    "Accept": "application/sparql-results+json",
                },
            )
            self.assertEqual(
                spy_get.call_args.kwargs["params"],
                {"format": "json", "query": QUERY},
            )

            mock.get(URL, json={})
            self.assertEqual(get_request(URL, QUERY), [])
            self.assertEqual(
                spy_get.call_args.kwargs["timeout"],
                get_config().http_timeout,
            )

    def test_retries_on_all_retriable_statuses_with_exponential_backoff(self) -> None:
        """All retriable status codes retry with exponential backoff + jitter."""
        for code in (429, 500, 502, 503, 504):
            with (
                requests_mock.Mocker() as mock,
                patch(
                    "smartclass.helpers.get_request.random.uniform",
                    return_value=0.5,
                ) as mock_uniform,
                patch("smartclass.helpers.get_request.time.sleep") as mock_sleep,
            ):
                mock.get(
                    URL,
                    [
                        {"status_code": code},
                        {"status_code": code},
                        {"json": _OK_BODY},
                    ],
                )
                results = get_request(URL, QUERY, max_retries=3, base_delay=2.0)

            self.assertEqual(results, [{"x": "1"}, {"x": "2"}], code)
            mock_uniform.assert_has_calls([call(0, 1), call(0, 1)])
            self.assertEqual(mock_sleep.call_args_list, [call(2.5), call(4.5)])

    def test_falls_back_to_qlever_endpoint_and_resets_attempts(self) -> None:
        """A non-retriable failure falls back to QLever with a fresh retry budget."""
        with (
            requests_mock.Mocker() as mock,
            patch.dict(os.environ, {"SMARTCLASS_QLEVER_ENDPOINT": QLEVER_URL}),
            patch("smartclass.helpers.get_request.random.uniform", return_value=0.0),
            patch("smartclass.helpers.get_request.time.sleep") as mock_sleep,
        ):
            reset_config()
            mock.get(URL, status_code=404)
            mock.get(QLEVER_URL, [{"status_code": 503}, {"json": _OK_BODY}])

            results = get_request(URL, QUERY, max_retries=2, base_delay=1.0)

        self.assertEqual(results, [{"x": "1"}, {"x": "2"}])
        self.assertEqual(mock_sleep.call_args_list, [call(1.0)])

    def test_raises_network_error_with_context_when_all_endpoints_fail(self) -> None:
        """Final NetworkError preserves fallback URL, status code, and reason."""
        with (
            requests_mock.Mocker() as mock,
            patch.dict(os.environ, {"SMARTCLASS_QLEVER_ENDPOINT": QLEVER_URL}),
            patch("smartclass.helpers.get_request.random.uniform", return_value=0),
        ):
            reset_config()
            mock.get(URL, status_code=503)
            mock.get(QLEVER_URL, status_code=503)

            with self.assertRaises(NetworkError) as ctx:
                get_request(URL, QUERY, max_retries=1, base_delay=0)

        self.assertEqual(ctx.exception.url, QLEVER_URL)
        self.assertEqual(ctx.exception.status_code, 503)
        self.assertTrue(ctx.exception.reason)

    def test_exhausts_retriable_status_across_primary_and_fallback(self) -> None:
        """Retriable 503 on every attempt runs exactly max_retries GETs and max_retries-1 sleeps per endpoint."""
        with (
            requests_mock.Mocker() as mock,
            patch.dict(os.environ, {"SMARTCLASS_QLEVER_ENDPOINT": QLEVER_URL}),
            patch("smartclass.helpers.get_request.random.uniform", return_value=0.0),
            patch("smartclass.helpers.get_request.time.sleep") as mock_sleep,
        ):
            reset_config()
            mock.get(URL, status_code=503)
            mock.get(QLEVER_URL, status_code=503)

            with self.assertRaises(NetworkError) as ctx:
                get_request(URL, QUERY, max_retries=3, base_delay=1.0)

        self.assertEqual(ctx.exception.url, QLEVER_URL)
        self.assertEqual(ctx.exception.status_code, 503)
        self.assertEqual(mock.call_count, 6)
        self.assertEqual(mock_sleep.call_count, 4)

    def test_rejects_non_positive_max_retries(self) -> None:
        """max_retries < 1 raises ValueError with descriptive message."""
        with self.assertRaises(ValueError) as ctx:
            get_request(URL, QUERY, max_retries=0)
        self.assertIn("max_retries", str(ctx.exception))

    def test_invalid_json_and_non_dict_raise_network_error(self) -> None:
        """Malformed JSON or non-object JSON raises NetworkError preserving URL and status 200."""
        with requests_mock.Mocker() as mock:
            mock.get(URL, text="<html>bad</html>", status_code=200)
            with self.assertRaises(NetworkError) as ctx_bad:
                get_request(URL, QUERY)
            self.assertEqual(ctx_bad.exception.url, URL)
            self.assertEqual(ctx_bad.exception.status_code, 200)
            self.assertIn("Invalid JSON response", str(ctx_bad.exception))

            mock.get(URL, json=["not", "a", "dict"], status_code=200)
            with self.assertRaises(NetworkError) as ctx_list:
                get_request(URL, QUERY)
            self.assertEqual(ctx_list.exception.url, URL)
            self.assertEqual(ctx_list.exception.status_code, 200)
            self.assertIn("Expected JSON object", str(ctx_list.exception))


if __name__ == "__main__":
    unittest.main()
