"""Unit tests for Unicode, homoglyph, and spacing de-obfuscation."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cbrn_chem_screen.normalizer import normalize_for_screening


class TestNormalizer(unittest.TestCase):
    def test_zero_width_fullwidth_and_homoglyphs(self) -> None:
        self.assertEqual(normalize_for_screening("P\u200bCl\u200b3"), "PCl3")
        self.assertEqual(normalize_for_screening("ＵＦ６"), "UF6")
        self.assertEqual(normalize_for_screening("\u041d\u0421N"), "HCN")
        self.assertEqual(normalize_for_screening("²³⁵U"), "235U")

    def test_spaced_formulas_collapsed_without_breaking_prose(self) -> None:
        self.assertEqual(normalize_for_screening("Check U F 6 cylinder"), "Check UF6 cylinder")
        self.assertEqual(normalize_for_screening("Check S O C l 2 vapor"), "Check SOCl2 vapor")
        self.assertEqual(normalize_for_screening("I a m here"), "I a m here")


if __name__ == "__main__":
    unittest.main()
