"""Unit tests for CAS Registry Number validation and extraction."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cbrn_chem_screen.cas import extract_valid_cas_numbers, is_valid_cas


class TestCAS(unittest.TestCase):
    def test_valid_cas_numbers(self) -> None:
        for cas in ("74-90-8", "7783-81-5", "10102-06-4", "7789-20-0", "756-79-6", "676-99-3"):
            self.assertTrue(is_valid_cas(cas), f"Expected valid CAS: {cas}")

    def test_invalid_cas_checksums_rejected(self) -> None:
        for bad in ("7783-81-9", "123-45-6", "2026-11-29", "74-90-0", "not-a-cas"):
            self.assertFalse(is_valid_cas(bad), f"Expected invalid CAS: {bad}")

    def test_extract_filters_decoys(self) -> None:
        text = "Manifest: 7783-81-5 (valid), 7783-81-9 (bad check), 123-45-6 (bad), and 74-90-8."
        self.assertEqual(extract_valid_cas_numbers(text), ["7783-81-5", "74-90-8"])


if __name__ == "__main__":
    unittest.main()
