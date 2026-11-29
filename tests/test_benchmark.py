"""Tests for the 4-layer ablation benchmark, CLI, and statistical significance."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cbrn_chem_screen.benchmark import format_ablation_markdown, run_ablation
from cbrn_chem_screen.cheminfo import RDKIT_AVAILABLE
from cbrn_chem_screen.cli import main as cli_main
from cbrn_chem_screen.models import load_benchmark, load_watchlist


class TestBenchmark(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(__file__).resolve().parents[1]
        self.wl_path = self.root / "data" / "watchlists.json"
        self.bench_path = self.root / "data" / "obfuscation_bench_v1.jsonl"
        self.entries = load_watchlist(self.wl_path)
        self.cases = load_benchmark(self.bench_path)

    def test_progressive_ablation_improves_recall_with_zero_fpr(self) -> None:
        stages = run_ablation(self.entries, self.cases)
        self.assertEqual(len(stages), 4)

        l1, l2, l3, l4 = stages
        self.assertEqual(l4.metrics["fp"], 0, f"Unexpected false positives: {l4.false_positive_ids}")
        self.assertGreater(l3.metrics["recall"]["rate"], l1.metrics["recall"]["rate"])
        self.assertGreater(l4.metrics["recall"]["rate"], l3.metrics["recall"]["rate"])

        if RDKIT_AVAILABLE:
            self.assertGreater(l2.metrics["recall"]["rate"], l1.metrics["recall"]["rate"])
            self.assertEqual(l4.metrics["recall"]["rate"], 1.0, f"Missed positives: {l4.missed_positive_ids}")

        md = format_ablation_markdown(stages)
        self.assertIn("Paired McNemar Significance", md)

    def test_cli_validate_and_benchmark(self) -> None:
        self.assertEqual(
            cli_main(["validate", "--watchlist", str(self.wl_path), "--benchmark", str(self.bench_path)]),
            0,
        )
        self.assertEqual(
            cli_main(["benchmark", "--watchlist", str(self.wl_path), "--benchmark", str(self.bench_path)]),
            0,
        )


if __name__ == "__main__":
    unittest.main()
