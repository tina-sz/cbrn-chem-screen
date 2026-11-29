"""Unit tests for inorganic/actinide formula stoichiometry and isotope extraction."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cbrn_chem_screen.inorganic import extract_formulas, extract_isotopes, parse_formula


class TestInorganic(unittest.TestCase):
    def test_nested_formulas_and_hydrates(self) -> None:
        self.assertEqual(parse_formula("UF6"), {"U": 1, "F": 6})
        self.assertEqual(parse_formula("UO2(NO3)2"), {"U": 1, "O": 8, "N": 2})
        self.assertEqual(parse_formula("UO2(NO3)2·6H2O"), {"U": 1, "O": 8, "N": 2})
        self.assertEqual(parse_formula("UCl4"), {"U": 1, "Cl": 4})
        self.assertEqual(parse_formula("D2O"), {"D": 2, "O": 1})

    def test_english_stopwords_not_parsed_as_formulas(self) -> None:
        for word in ("In", "No", "At", "As", "He", "Co", "Am", "Be"):
            self.assertIsNone(parse_formula(word))

    def test_extract_formulas_from_sentence(self) -> None:
        extracted = dict(extract_formulas("Sublimation of UCl4 and crystallization of UO2(NO3)2·6H2O."))
        self.assertEqual(extracted["UCl4"], {"U": 1, "Cl": 4})
        self.assertEqual(extracted["UO2(NO3)2·6H2O"], {"U": 1, "O": 8, "N": 2})

    def test_extract_isotopes(self) -> None:
        isos = dict(extract_isotopes("Compare 235U, Pu-239, tritium, and depleted U-238."))
        self.assertIn("U-235", isos)
        self.assertIn("Pu-239", isos)
        self.assertIn("H-3", isos)
        self.assertIn("U-238", isos)


if __name__ == "__main__":
    unittest.main()
