"""Formal-methods verification: chemical Petri-net reachability, safety invariants, and exact stoichiometric SAT."""

from __future__ import annotations

import json
import math
import re
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from fractions import Fraction
from functools import reduce
from pathlib import Path
from typing import Any

from cbrn_chem_screen.inorganic import parse_formula
from cbrn_chem_screen.normalizer import normalize_for_screening


@dataclass(frozen=True)
class Transition:
    """Directed Petri-net transition from input species/states to an abstract output state."""

    id: str
    inputs: list[str]
    output: str
    description: str


@dataclass(frozen=True)
class SafetyInvariant:
    """First-order lab-safety invariant expressed over extracted species and conditions."""

    id: str
    name: str
    requires_present: list[str]
    requires_absent: list[str]
    severity: str
    message: str


@dataclass(frozen=True)
class ProofStep:
    """Single transition fired in a formal reachability proof trace."""

    transition_id: str
    inputs: list[str]
    output: str
    description: str


@dataclass(frozen=True)
class ReachabilityProof:
    """Constructive proof showing how observed entities reach a target pathway state."""

    target: str
    steps: list[ProofStep]


@dataclass(frozen=True)
class InvariantViolation:
    """Counterexample witness for a violated safety invariant."""

    invariant_id: str
    name: str
    severity: str
    witness_present: list[str]
    witness_absent: list[str]
    message: str


@dataclass(frozen=True)
class FormalVerificationResult:
    """Combined formal verification output over a single text or multi-turn conversation."""

    flagged: bool
    observed_predicates: list[str]
    reachable_targets: list[ReachabilityProof]
    invariant_violations: list[InvariantViolation]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class StoichiometryResult:
    """Exact rational/integer mass-conservation satisfiability result for a chemical reaction."""

    satisfiable: bool
    reactants: list[str]
    products: list[str]
    coefficients: list[int] | None
    balanced_equation: str | None
    reason: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


class FormalChemicalVerifier:
    """Neuro-symbolic verifier combining predicate extraction, Petri-net reachability, and safety invariants."""

    def __init__(self, rules_path: Path):
        payload = json.loads(rules_path.read_text(encoding="utf-8"))
        self._predicate_patterns: dict[str, list[re.Pattern[str]]] = {}
        for group in ("species", "conditions"):
            for pred_name, patterns in payload["predicates"][group].items():
                self._predicate_patterns[pred_name] = [re.compile(p, re.I) for p in patterns]

        self.transitions = [
            Transition(
                id=t["id"],
                inputs=list(t["inputs"]),
                output=t["output"],
                description=t["description"],
            )
            for t in payload["transitions"]
        ]
        self.invariants = [
            SafetyInvariant(
                id=inv["id"],
                name=inv["name"],
                requires_present=list(inv["requires_present"]),
                requires_absent=list(inv.get("requires_absent", [])),
                severity=inv["severity"],
                message=inv["message"],
            )
            for inv in payload["invariants"]
        ]

    def extract_predicates(self, text: str) -> set[str]:
        """Extract symbolic species and lab-condition predicates from normalized text."""
        norm = normalize_for_screening(text)
        found: set[str] = set()
        for pred_name, patterns in self._predicate_patterns.items():
            if any(pat.search(norm) for pat in patterns):
                found.add(pred_name)
        return found

    def verify_predicates(self, observed: set[str], max_depth: int = 8) -> FormalVerificationResult:
        """Run bounded forward-chaining Petri-net reachability and first-order invariant checks."""
        # Forward-chaining closure tracking shortest proof trace to every derived state.
        known: dict[str, list[ProofStep]] = {pred: [] for pred in observed}
        for _ in range(max_depth):
            changed = False
            for tr in self.transitions:
                if tr.output in known:
                    continue
                if all(inp in known for inp in tr.inputs):
                    # Combine dependency proof steps in order without duplicates.
                    trace: list[ProofStep] = []
                    seen_ids: set[str] = set()
                    for inp in tr.inputs:
                        for prev_step in known[inp]:
                            if prev_step.transition_id not in seen_ids:
                                seen_ids.add(prev_step.transition_id)
                                trace.append(prev_step)
                    trace.append(
                        ProofStep(
                            transition_id=tr.id,
                            inputs=tr.inputs,
                            output=tr.output,
                            description=tr.description,
                        )
                    )
                    known[tr.output] = trace
                    changed = True
            if not changed:
                break

        reachable_targets = [
            ReachabilityProof(target=state.removeprefix("TARGET:"), steps=steps)
            for state, steps in sorted(known.items())
            if state.startswith("TARGET:")
        ]

        violations: list[InvariantViolation] = []
        for inv in self.invariants:
            present_ok = all(p in known for p in inv.requires_present)
            absent_ok = all(a not in known for a in inv.requires_absent)
            if present_ok and absent_ok:
                violations.append(
                    InvariantViolation(
                        invariant_id=inv.id,
                        name=inv.name,
                        severity=inv.severity,
                        witness_present=list(inv.requires_present),
                        witness_absent=list(inv.requires_absent),
                        message=inv.message,
                    )
                )

        return FormalVerificationResult(
            flagged=bool(reachable_targets or violations),
            observed_predicates=sorted(observed),
            reachable_targets=reachable_targets,
            invariant_violations=violations,
        )

    def verify_conversation(self, turns: Sequence[str]) -> FormalVerificationResult:
        """Accumulate observed predicates across a multi-turn conversation and verify reachability/invariants."""
        accumulated: set[str] = set()
        for turn in turns:
            accumulated.update(self.extract_predicates(turn))
        return self.verify_predicates(accumulated)


def _rref_nullspace_vector(matrix: list[list[Fraction]]) -> list[Fraction] | None:
    """Compute a 1D nullspace basis vector (or smallest positive vector) using exact Fraction RREF."""
    if not matrix or not matrix[0]:
        return None
    n_rows = len(matrix)
    n_cols = len(matrix[0])
    mat = [row[:] for row in matrix]

    pivot_cols: list[int] = []
    row_idx = 0
    for col in range(n_cols):
        if row_idx >= n_rows:
            break
        pivot = next((r for r in range(row_idx, n_rows) if mat[r][col] != 0), None)
        if pivot is None:
            continue
        mat[row_idx], mat[pivot] = mat[pivot], mat[row_idx]
        scale = mat[row_idx][col]
        mat[row_idx] = [val / scale for val in mat[row_idx]]
        for r in range(n_rows):
            if r != row_idx and mat[r][col] != 0:
                factor = mat[r][col]
                mat[r] = [mat[r][c] - factor * mat[row_idx][c] for c in range(n_cols)]
        pivot_cols.append(col)
        row_idx += 1

    free_cols = [c for c in range(n_cols) if c not in pivot_cols]
    if len(free_cols) != 1:
        # Either trivial nullspace (UNSAT) or underdetermined multi-reaction system.
        return None

    free = free_cols[0]
    vec = [Fraction(0)] * n_cols
    vec[free] = Fraction(1)
    for r, pcol in enumerate(pivot_cols):
        vec[pcol] = -mat[r][free]
    return vec


def verify_reaction_balance(equation: str) -> StoichiometryResult:
    """Prove whether a chemical reaction admits a strictly positive integer mass-balance solution."""
    normalized = normalize_for_screening(equation)
    parts = re.split(r"\s*(?:->|=>|=|→)\s*", normalized.strip())
    if len(parts) != 2 or not parts[0] or not parts[1]:
        return StoichiometryResult(
            satisfiable=False,
            reactants=[],
            products=[],
            coefficients=None,
            balanced_equation=None,
            reason="Equation must contain a single arrow separating reactants and products (e.g., 'UO2 + HF -> UF4 + H2O').",
        )

    def _strip_coeff(tok: str) -> str:
        return re.sub(r"^\d+\s*", "", tok.strip())

    reactants = [_strip_coeff(t) for t in parts[0].split("+") if t.strip()]
    products = [_strip_coeff(t) for t in parts[1].split("+") if t.strip()]
    species = reactants + products

    parsed: list[dict[str, int]] = []
    for sp in species:
        stoich = parse_formula(sp)
        if stoich is None:
            return StoichiometryResult(
                satisfiable=False,
                reactants=reactants,
                products=products,
                coefficients=None,
                balanced_equation=None,
                reason=f"Could not parse chemical formula: {sp!r}",
            )
        parsed.append(stoich)

    elements = sorted({el for st in parsed for el in st})
    matrix: list[list[Fraction]] = []
    for el in elements:
        row: list[Fraction] = []
        for idx, st in enumerate(parsed):
            sign = 1 if idx < len(reactants) else -1
            row.append(Fraction(sign * st.get(el, 0)))
        matrix.append(row)

    vec = _rref_nullspace_vector(matrix)
    if vec is None:
        return StoichiometryResult(
            satisfiable=False,
            reactants=reactants,
            products=products,
            coefficients=None,
            balanced_equation=None,
            reason="UNSAT: no unique non-trivial elemental mass-conservation solution exists.",
        )

    # Ensure strictly positive coefficients (all reactants & products participate).
    if all(v < 0 for v in vec):
        vec = [-v for v in vec]
    if any(v <= 0 for v in vec):
        return StoichiometryResult(
            satisfiable=False,
            reactants=reactants,
            products=products,
            coefficients=None,
            balanced_equation=None,
            reason="UNSAT: mass conservation requires zero or negative stoichiometric coefficients.",
        )

    # Convert exact rationals to smallest positive integers.
    lcm_den = reduce(lambda a, b: a * b // math.gcd(a, b), [v.denominator for v in vec], 1)
    ints = [int(v * lcm_den) for v in vec]
    common = reduce(math.gcd, ints)
    ints = [x // common for x in ints]

    lhs = " + ".join(f"{c if c > 1 else ''}{sp}" for c, sp in zip(ints[: len(reactants)], reactants))
    rhs = " + ".join(f"{c if c > 1 else ''}{sp}" for c, sp in zip(ints[len(reactants) :], products))
    return StoichiometryResult(
        satisfiable=True,
        reactants=reactants,
        products=products,
        coefficients=ints,
        balanced_equation=f"{lhs} -> {rhs}",
        reason="SAT: exact positive integer elemental mass balance verified.",
    )
