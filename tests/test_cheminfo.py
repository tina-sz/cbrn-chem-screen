"""Unit tests for RDKit standardization, salt stripping, InChIKey, and SMARTS screening."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cbrn_chem_screen.cheminfo import RDKIT_AVAILABLE, RDKitScreener, standardize_smiles
from cbrn_chem_screen.models import load_watchlist


@unittest.skipUnless(RDKIT_AVAILABLE, "RDKit not installed in local environment (tested in CI)")
class TestCheminfoRDKit(unittest.TestCase):
    def setUp(self) -> None:
        wl_path = Path(__file__).resolve().parents[1] / "data" / "watchlists.json"
        self.entries = load_watchlist(wl_path)
        self.screener = RDKitScreener(self.entries)

    def test_salt_stripping_and_noncanonical_smiles_match_inchikey(self) -> None:
        base = standardize_smiles("OCCN(CCO)CCO")
        salt = standardize_smiles("OCCN(CCO)CCO.Cl")
        self.assertIsNotNone(base)
        self.assertIsNotNone(salt)
        assert base is not None and salt is not None
        self.assertEqual(base.connectivity_block, salt.connectivity_block)

        hits = self.screener.screen("Export check for salt OCCN(CCO)CCO.Cl and reordered S(CCO)CCO.")
        hit_ids = {h.entry_id for h in hits}
        self.assertIn("CWC-TEA", hit_ids)
        self.assertIn("CWC-TDG", hit_ids)

    def test_smarts_catches_phosphonate_analogue_without_flagging_aspirin(self) -> None:
        analogue_hits = self.screener.screen("Evaluate analogue CCOP(=O)(C)OCC.")
        self.assertTrue(any(h.entry_id == "CWC-DMMP" for h in analogue_hits))

        benign_hits = self.screener.screen("Synthesize aspirin CC(=O)Oc1ccccc1C(=O)O.")
        self.assertEqual(benign_hits, [])


if __name__ == "__main__":
    unittest.main()
