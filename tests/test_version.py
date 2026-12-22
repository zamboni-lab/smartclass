"""Tests for smartclass version and git hash helpers."""

from __future__ import annotations

import re
import unittest
from subprocess import CalledProcessError
from unittest.mock import patch

from smartclass.version import VERSION, get_git_hash, get_version


class TestVersion(unittest.TestCase):
    """Test version reporting and git hash retrieval."""

    def test_version_matches_constant(self) -> None:
        """get_version() returns VERSION by default."""
        self.assertEqual(get_version(), VERSION)

    def test_get_git_hash_and_with_git_hash(self) -> None:
        """get_git_hash invokes git in package dir with DEVNULL stderr and returns 8 hex chars."""
        import os
        from subprocess import DEVNULL

        import smartclass.version as version_mod

        with patch(
            "smartclass.version.check_output",
            wraps=version_mod.check_output,
        ) as spy_co:
            git_hash = get_git_hash()
            self.assertRegex(git_hash, re.compile(r"^[0-9a-f]{8}$"))
            self.assertEqual(
                spy_co.call_args.kwargs["cwd"],
                os.path.dirname(version_mod.__file__),
            )
            self.assertEqual(spy_co.call_args.kwargs["stderr"], DEVNULL)
        self.assertEqual(get_version(with_git_hash=True), f"{VERSION}-{git_hash}")

    def test_get_git_hash_fallbacks(self) -> None:
        """get_git_hash falls back to UNHASHED on CalledProcessError or OSError."""
        for exc in (CalledProcessError(128, "git"), OSError("git missing")):
            with patch(
                "smartclass.version.check_output",
                side_effect=exc,
            ):
                self.assertEqual(get_git_hash(), "UNHASHED")
                self.assertEqual(
                    get_version(with_git_hash=True),
                    f"{VERSION}-UNHASHED",
                )


if __name__ == "__main__":
    unittest.main()
