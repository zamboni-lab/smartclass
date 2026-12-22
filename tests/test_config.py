"""Tests for the configuration module."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from smartclass.config import Config, get_config, reset_config


class TestConfig(unittest.TestCase):
    """Test cases for Config class."""

    def setUp(self) -> None:
        """Reset config before each test."""
        reset_config()

    def tearDown(self) -> None:
        """Clean up after each test."""
        reset_config()

    def test_default_values(self) -> None:
        """Test that Config has sensible defaults."""
        config = Config()

        self.assertEqual(config.wikidata_endpoint, "https://query.wikidata.org/sparql")
        self.assertEqual(config.http_timeout, 60)
        self.assertEqual(config.http_max_retries, 3)
        self.assertEqual(config.chembl_fp_length, 2048)
        self.assertEqual(config.mcs_threshold, 0.7)
        self.assertEqual(config.log_level, "INFO")

    def test_get_config_singleton(self) -> None:
        """Test that get_config returns the same instance."""
        config1 = get_config()
        config2 = get_config()

        self.assertIs(config1, config2)

    def test_reset_config(self) -> None:
        """Test that reset_config clears the singleton."""
        config1 = get_config()
        reset_config()
        config2 = get_config()

        self.assertIsNot(config1, config2)

    def test_all_env_var_overrides(self) -> None:
        """Test every SMARTCLASS_* environment variable overrides its Config field."""
        env = {
            "SMARTCLASS_OUTPUT_DIR": "/tmp/sc_out",
            "SMARTCLASS_CACHE_DIR": "/tmp/sc_cache",
            "SMARTCLASS_WIKIDATA_ENDPOINT": "https://wd.example/sparql",
            "SMARTCLASS_QLEVER_ENDPOINT": "https://ql.example/sparql",
            "SMARTCLASS_HTTP_TIMEOUT": "120",
            "SMARTCLASS_HTTP_MAX_RETRIES": "5",
            "SMARTCLASS_HTTP_BASE_DELAY": "3.5",
            "SMARTCLASS_CHEMBL_FP_LENGTH": "1024",
            "SMARTCLASS_CHEMBL_MAX_ATOMS": "75",
            "SMARTCLASS_CHEMBL_REPORT_INTERVAL": "1000",
            "SMARTCLASS_CHEMBL_TAUTOMER_FINGERPRINTS": "false",
            "SMARTCLASS_MCS_TIMEOUT": "90",
            "SMARTCLASS_MCS_THRESHOLD": "0.85",
            "SMARTCLASS_LOG_LEVEL": "DEBUG",
            "SMARTCLASS_USER_AGENT": "TestBot/2.0",
        }
        with patch.dict(os.environ, env):
            cfg = Config()

        self.assertEqual(cfg.output_dir, Path("/tmp/sc_out"))
        self.assertEqual(cfg.cache_dir, Path("/tmp/sc_cache"))
        self.assertEqual(cfg.wikidata_endpoint, "https://wd.example/sparql")
        self.assertEqual(cfg.qlever_endpoint, "https://ql.example/sparql")
        self.assertEqual(cfg.http_timeout, 120)
        self.assertEqual(cfg.http_max_retries, 5)
        self.assertEqual(cfg.http_base_delay, 3.5)
        self.assertEqual(cfg.chembl_fp_length, 1024)
        self.assertEqual(cfg.chembl_max_atoms, 75)
        self.assertEqual(cfg.chembl_report_interval, 1000)
        self.assertFalse(cfg.chembl_tautomer_fingerprints)
        self.assertEqual(cfg.mcs_timeout, 90)
        self.assertEqual(cfg.mcs_threshold, 0.85)
        self.assertEqual(cfg.log_level, "DEBUG")
        self.assertEqual(cfg.user_agent, "TestBot/2.0")

    def test_env_var_bool_parsing(self) -> None:
        """Test all truthy, falsy, and invalid boolean environment strings."""
        from smartclass.config import _parse_bool

        for truthy in ("1", "true", "yes", "on", "TRUE", "YES", "ON", " yes "):
            self.assertIs(_parse_bool(truthy), True, truthy)
            with patch.dict(
                os.environ,
                {"SMARTCLASS_CHEMBL_TAUTOMER_FINGERPRINTS": truthy},
            ):
                self.assertTrue(Config().chembl_tautomer_fingerprints, truthy)

        for falsy in ("0", "false", "no", "off", "FALSE", "NO", "OFF", " no "):
            self.assertIs(_parse_bool(falsy), False, falsy)
            with patch.dict(
                os.environ,
                {"SMARTCLASS_CHEMBL_TAUTOMER_FINGERPRINTS": falsy},
            ):
                self.assertFalse(Config().chembl_tautomer_fingerprints, falsy)

        with (
            patch.dict(
                os.environ,
                {"SMARTCLASS_CHEMBL_TAUTOMER_FINGERPRINTS": "maybe"},
            ),
            self.assertLogs("smartclass.config", level="WARNING") as logs,
        ):
            self.assertTrue(Config().chembl_tautomer_fingerprints)
        self.assertIn("SMARTCLASS_CHEMBL_TAUTOMER_FINGERPRINTS", logs.output[0])

    def test_output_and_cache_path_helpers_create_nested_dirs(self) -> None:
        """Path helpers create nested parent directories idempotently."""
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir) / "nested" / "output"
            cache_dir = Path(tmpdir) / "nested" / "cache"
            config = Config(output_dir=out_dir, cache_dir=cache_dir)

            self.assertEqual(config.get_output_path("test.tsv"), out_dir / "test.tsv")
            self.assertEqual(config.get_output_path("test2.tsv"), out_dir / "test2.tsv")
            self.assertTrue(out_dir.is_dir())

            self.assertEqual(config.get_cache_path("data.pkl"), cache_dir / "data.pkl")
            self.assertEqual(
                config.get_cache_path("data2.pkl"),
                cache_dir / "data2.pkl",
            )
            self.assertTrue(cache_dir.is_dir())


if __name__ == "__main__":
    unittest.main()
