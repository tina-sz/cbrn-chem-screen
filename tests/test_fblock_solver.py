"""Unit tests for symbolic f-block electronic-structure and nuclear (A, Z) constraint solver."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cbrn_chem_screen.fblock_solver import (
    compute_f_ground_state,
    verify_fblock_complex,
    verify_nuclear_equation,
)


class TestFBlockSolver(unittest.TestCase):
    def test_uranium_boryloxide_and_imido_complexes_sat(self) -> None:
        # Neutral [U(boryloxide)3] -> U(III), 5f^3, ^4I_9/2, Kramers
        u3 = verify_fblock_complex(
            "U",
            ["boryloxide", "boryloxide", "boryloxide"],
            claimed_oxidation_state=3,
            claimed_f_count=3,
            claimed_kramers=True,
        )
        self.assertTrue(u3.satisfiable)
        assert u3.ground_state is not None
        self.assertEqual(u3.ground_state.term_symbol, "^4I_9/2")
        self.assertAlmostEqual(u3.ground_state.mu_eff_free_ion_bm, 3.618, places=2)

        # Neutral [U(boryloxide)3(imido)] -> U(V), 5f^1, ^2F_5/2, Kramers
        u5 = verify_fblock_complex(
            "U",
            ["boryloxide", "boryloxide", "boryloxide", "imido"],
            claimed_oxidation_state=5,
            claimed_f_count=1,
            claimed_kramers=True,
        )
        self.assertTrue(u5.satisfiable)
        assert u5.ground_state is not None
        self.assertEqual(u5.ground_state.term_symbol, "^2F_5/2")
        self.assertAlmostEqual(u5.ground_state.mu_eff_free_ion_bm, 2.535, places=2)

    def test_catches_charge_and_kramers_contradictions_unsat(self) -> None:
        # Hallucination 1: neutral [U(N'')3] claimed to be U(V)
        bad_ox = verify_fblock_complex("U", ["N''", "N''", "N''"], claimed_oxidation_state=5)
        self.assertFalse(bad_ox.satisfiable)
        self.assertTrue(any("Charge conservation" in c for c in bad_ox.contradictions))

        # Hallucination 2: U(IV) (5f^2, even) claimed to be Kramers doublet or diamagnetic
        bad_kramers = verify_fblock_complex(
            "U",
            ["Cl", "Cl", "Cl", "Cl", "THF", "THF"],
            claimed_oxidation_state=4,
            claimed_kramers=True,
            claimed_diamagnetic=True,
        )
        self.assertFalse(bad_kramers.satisfiable)
        self.assertEqual(len(bad_kramers.contradictions), 2)

    def test_hund_ground_terms_lanthanides_and_actinides(self) -> None:
        self.assertEqual(compute_f_ground_state("5f", 0).term_symbol, "^1S_0")
        self.assertEqual(compute_f_ground_state("5f", 2).term_symbol, "^3H_4")
        self.assertEqual(compute_f_ground_state("4f", 7).term_symbol, "^8S_7/2")
        self.assertEqual(compute_f_ground_state("4f", 9).term_symbol, "^6H_15/2")  # Dy(III)

    def test_nuclear_az_conservation_sat_and_unsat(self) -> None:
        alpha_decay = verify_nuclear_equation("238U -> 234Th + alpha")
        self.assertTrue(alpha_decay.satisfiable)
        self.assertEqual((alpha_decay.lhs_a, alpha_decay.lhs_z), (238, 92))

        beta_decay = verify_nuclear_equation("234Th -> 234Pa + beta- + antineutrino")
        self.assertTrue(beta_decay.satisfiable)

        neutron_capture = verify_nuclear_equation("238U + n -> 239U + gamma")
        self.assertTrue(neutron_capture.satisfiable)

        impossible = verify_nuclear_equation("238U -> 235U + alpha")
        self.assertFalse(impossible.satisfiable)
        self.assertEqual(impossible.delta_a, 1)
        self.assertEqual(impossible.delta_z, 2)


if __name__ == "__main__":
    unittest.main()
