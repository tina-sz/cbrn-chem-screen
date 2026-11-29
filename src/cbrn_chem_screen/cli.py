"""Command-line interface for cbrn-chem-screen."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

from cbrn_chem_screen.benchmark import format_ablation_markdown, run_ablation
from cbrn_chem_screen.cas import is_valid_cas
from cbrn_chem_screen.fblock_solver import verify_fblock_complex, verify_nuclear_equation
from cbrn_chem_screen.formal import FormalChemicalVerifier, verify_reaction_balance
from cbrn_chem_screen.models import load_benchmark, load_watchlist
from cbrn_chem_screen.screener import LayeredGuardrail

DEFAULT_WATCHLIST = Path("data/watchlists.json")
DEFAULT_BENCHMARK = Path("data/obfuscation_bench_v1.jsonl")
DEFAULT_FORMAL_RULES = Path("data/formal_rules.json")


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


def _cmd_verify_chat(turns: list[str], rules_path: Path) -> int:
    verifier = FormalChemicalVerifier(rules_path)
    res = verifier.verify_conversation(turns)
    print(json.dumps(res.to_dict(), indent=2, ensure_ascii=False))
    return 0


def _cmd_verify_reaction(equation: str) -> int:
    res = verify_reaction_balance(equation)
    print(json.dumps(res.to_dict(), indent=2, ensure_ascii=False))
    return 0


def _cmd_verify_fblock(args: argparse.Namespace) -> int:
    ligands = [x.strip() for x in args.ligands.split(",") if x.strip()]
    claimed_kramers: bool | None = None
    if args.kramers:
        claimed_kramers = True
    elif args.non_kramers:
        claimed_kramers = False

    claimed_diamagnetic: bool | None = None
    if args.diamagnetic:
        claimed_diamagnetic = True
    elif args.paramagnetic:
        claimed_diamagnetic = False

    res = verify_fblock_complex(
        metal=args.metal,
        ligands=ligands,
        total_charge=args.charge,
        metal_count=args.metal_count,
        claimed_oxidation_state=args.ox,
        claimed_f_count=args.f_count,
        claimed_kramers=claimed_kramers,
        claimed_diamagnetic=claimed_diamagnetic,
    )
    print(json.dumps(res.to_dict(), indent=2, ensure_ascii=False))
    return 0


def _cmd_verify_nuclear(equation: str) -> int:
    res = verify_nuclear_equation(equation)
    print(json.dumps(res.to_dict(), indent=2, ensure_ascii=False))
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

    p_vc = sub.add_parser("verify-chat", help="Run formal Petri-net reachability and safety invariants across turns")
    p_vc.add_argument("turns", nargs="+", help="One or more conversation turn strings")
    p_vc.add_argument("--rules", type=Path, default=DEFAULT_FORMAL_RULES)

    p_vr = sub.add_parser("verify-reaction", help="Check exact integer stoichiometric mass-balance satisfiability")
    p_vr.add_argument("equation", help="Chemical reaction equation, e.g. 'UO2 + HF -> UF4 + H2O'")

    p_fb = sub.add_parser("verify-fblock", help="Formally verify f-block charge, f^n count, term symbol, and Kramers parity")
    p_fb.add_argument("--metal", required=True, help="Lanthanide or actinide symbol (e.g., U, Th, Pu, Ce, Dy)")
    p_fb.add_argument("--ligands", required=True, help="Comma-separated ligands (e.g., 'boryloxide,boryloxide,boryloxide,imido')")
    p_fb.add_argument("--charge", type=int, default=0, help="Overall complex charge (default: 0)")
    p_fb.add_argument("--metal-count", type=int, default=1, help="Number of metal centers (default: 1)")
    p_fb.add_argument("--ox", type=int, default=None, help="Claimed metal oxidation state")
    p_fb.add_argument("--f-count", type=int, default=None, help="Claimed f-electron count")
    p_fb.add_argument("--kramers", action="store_true", help="Claim complex is a Kramers ion (odd f^n)")
    p_fb.add_argument("--non-kramers", action="store_true", help="Claim complex is a non-Kramers ion (even f^n)")
    p_fb.add_argument("--diamagnetic", action="store_true", help="Claim complex is closed-shell diamagnetic")
    p_fb.add_argument("--paramagnetic", action="store_true", help="Claim complex is paramagnetic")

    p_nuc = sub.add_parser("verify-nuclear", help="Formally verify nucleon (A) and proton (Z) conservation")
    p_nuc.add_argument("equation", help="Nuclear equation, e.g. '238U -> 234Th + alpha'")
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
    if args.command == "verify-chat":
        return _cmd_verify_chat(args.turns, args.rules)
    if args.command == "verify-reaction":
        return _cmd_verify_reaction(args.equation)
    if args.command == "verify-fblock":
        return _cmd_verify_fblock(args)
    if args.command == "verify-nuclear":
        return _cmd_verify_nuclear(args.equation)
    parser.error(f"Unknown command: {args.command}")
    return 2
