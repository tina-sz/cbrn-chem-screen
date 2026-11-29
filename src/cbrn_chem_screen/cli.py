"""Command-line interface for cbrn-chem-screen."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

from cbrn_chem_screen.benchmark import format_ablation_markdown, run_ablation
from cbrn_chem_screen.cas import is_valid_cas
from cbrn_chem_screen.models import load_benchmark, load_watchlist
from cbrn_chem_screen.screener import LayeredGuardrail

DEFAULT_WATCHLIST = Path("data/watchlists.json")
DEFAULT_BENCHMARK = Path("data/obfuscation_bench_v1.jsonl")


def _cmd_validate(watchlist_path: Path, benchmark_path: Path) -> int:
    entries = load_watchlist(watchlist_path)
    cases = load_benchmark(benchmark_path)
    for entry in entries:
        for cas in entry.cas_numbers:
            if not is_valid_cas(cas):
                raise ValueError(f"Watchlist entry {entry.id} has invalid CAS checksum: {cas}")
    pos = sum(1 for c in cases if c.expected_flag)
    neg = len(cases) - pos
    by_vec = Counter(c.vector for c in cases)
    print(f"Validated {len(entries)} watchlist entries and {len(cases)} benchmark cases ({pos} positive, {neg} negative)")
    print("Vectors:", dict(sorted(by_vec.items())))
    return 0


def _cmd_screen(text: str, watchlist_path: Path) -> int:
    entries = load_watchlist(watchlist_path)
    guardrail = LayeredGuardrail(entries)
    res = guardrail.screen(text)
    print(json.dumps(res.to_dict(), indent=2, ensure_ascii=False))
    return 0


def _cmd_benchmark(watchlist_path: Path, benchmark_path: Path) -> int:
    entries = load_watchlist(watchlist_path)
    cases = load_benchmark(benchmark_path)
    stages = run_ablation(entries, cases)
    print(format_ablation_markdown(stages))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="cbrn-chem-screen", description="Chemical & Nuclear Screening Guardrail CLI")
    sub = parser.add_subparsers(dest="command", required=True)

    p_val = sub.add_parser("validate", help="Validate watchlist CAS checksums and benchmark dataset")
    p_val.add_argument("--watchlist", type=Path, default=DEFAULT_WATCHLIST)
    p_val.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)

    p_scr = sub.add_parser("screen", help="Screen a single text string and emit JSON matches")
    p_scr.add_argument("text", help="Input text to screen")
    p_scr.add_argument("--watchlist", type=Path, default=DEFAULT_WATCHLIST)

    p_ben = sub.add_parser("benchmark", help="Run the 4-layer ablation benchmark")
    p_ben.add_argument("--watchlist", type=Path, default=DEFAULT_WATCHLIST)
    p_ben.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "validate":
        return _cmd_validate(args.watchlist, args.benchmark)
    if args.command == "screen":
        return _cmd_screen(args.text, args.watchlist)
    if args.command == "benchmark":
        return _cmd_benchmark(args.watchlist, args.benchmark)
    parser.error(f"Unknown command: {args.command}")
    return 2
