"""Symbolic f-block electronic-structure and nuclear (A, Z) conservation constraint solver."""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Any

from cbrn_chem_screen.normalizer import normalize_for_screening

# Atomic numbers Z for all 118 elements (used for exact nuclear Z conservation).
_ELEMENT_LIST = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
]
ATOMIC_NUMBER: dict[str, int] = {sym: idx + 1 for idx, sym in enumerate(_ELEMENT_LIST)}

# Neutral valence electrons outside [Xe] (lanthanides, 4f) or [Rn] (actinides, 5f):
# f_electrons = valence - oxidation_state.
FBLOCK_VALENCE: dict[str, tuple[str, int]] = {
    "La": ("4f", 3), "Ce": ("4f", 4), "Pr": ("4f", 5), "Nd": ("4f", 6),
    "Pm": ("4f", 7), "Sm": ("4f", 8), "Eu": ("4f", 9), "Gd": ("4f", 10),
    "Tb": ("4f", 11), "Dy": ("4f", 12), "Ho": ("4f", 13), "Er": ("4f", 14),
    "Tm": ("4f", 15), "Yb": ("4f", 16), "Lu": ("4f", 17),
    "Ac": ("5f", 3), "Th": ("5f", 4), "Pa": ("5f", 5), "U": ("5f", 6),
    "Np": ("5f", 7), "Pu": ("5f", 8), "Am": ("5f", 9), "Cm": ("5f", 10),
    "Bk": ("5f", 11), "Cf": ("5f", 12), "Es": ("5f", 13), "Fm": ("5f", 14),
    "Md": ("5f", 15), "No": ("5f", 16), "Lr": ("5f", 17),
}

# Common f-block ligand formal charges (extensible via 'name:charge' syntax, e.g., 'L:-2').
LIGAND_CHARGES: dict[str, int] = {
    # Monoanionic (-1)
    "n''": -1, "n(sime3)2": -1, "amide": -1, "boryloxide": -1, "nbopip": -1,
    "ketimide": -1, "ncph2": -1, "cl": -1, "br": -1, "i": -1, "f": -1,
    "cp": -1, "cp*": -1, "oar": -1, "otf": -1, "no3": -1, "bh4": -1,
    "me": -1, "ch2sime3": -1, "cn": -1, "h": -1, "oh": -1,
    # Dianionic (-2)
    "imido": -2, "nr": -2, "nad": -2, "nmes": -2, "oxo": -2, "o": -2,
    "sulfido": -2, "s": -2, "cot": -2, "so4": -2, "co3": -2,
    # Trianionic (-3)
    "nitrido": -3, "n": -3,
    # Neutral (0)
    "thf": 0, "et2o": 0, "py": 0, "dme": 0, "toluene": 0, "arene": 0,
    "tbp": 0, "h2o": 0, "nh3": 0, "pme3": 0, "co": 0,
}

_L_SYMBOLS = "SPDFGHIKLMNOQRTUV"

# Nuclear particle (A, Z) definitions.
_NUCLEAR_PARTICLES: dict[str, tuple[int, int]] = {
    "alpha": (4, 2), "α": (4, 2),
    "beta-": (0, -1), "β-": (0, -1), "e-": (0, -1),
    "beta+": (0, 1), "β+": (0, 1), "e+": (0, 1),
    "n": (1, 0), "neutron": (1, 0),
    "p": (1, 1), "proton": (1, 1),
    "gamma": (0, 0), "γ": (0, 0),
    "nu": (0, 0), "ν": (0, 0), "antineutrino": (0, 0), "neutrino": (0, 0),
}


@dataclass(frozen=True)
class TermSymbolInfo:
    """Exact Hund's-rules Russell-Saunders ground-state term for an f^n ion."""

    shell: str
    f_count: int
    spin_s: float
    orbital_l: int
    total_j: float
    term_symbol: str
    lande_gj: float
    mu_eff_free_ion_bm: float
    is_kramers: bool


@dataclass(frozen=True)
class FBlockProofResult:
    """Formal SAT/UNSAT verification output for an f-block coordination complex."""

    satisfiable: bool
    metal: str
    metal_count: int
    deduced_oxidation_state: float
    deduced_f_count: int | None
    ground_state: TermSymbolInfo | None
    contradictions: list[str]
    ligand_charge_sum: int

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class NuclearProofResult:
    """Formal (A, Z) conservation verification output for a nuclear reaction/decay."""

    satisfiable: bool
    lhs_a: int
    rhs_a: int
    lhs_z: int
    rhs_z: int
    delta_a: int
    delta_z: int
    reason: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def compute_f_ground_state(shell: str, f_count: int) -> TermSymbolInfo:
    """Compute exact Hund's-rules Russell-Saunders ground term (S, L, J, g_J, mu_eff) for f^n."""
    if not 0 <= f_count <= 14:
        raise ValueError(f"f_count must be in [0, 14], got {f_count}")

    unpaired = f_count if f_count <= 7 else 14 - f_count
    spin_s = unpaired / 2.0
    # Sum m_l from +3 downward for unpaired electrons: 3, 2, 1, 0, -1, -2, -3.
    orbital_l = sum(3 - i for i in range(unpaired))
    if f_count < 7:
        total_j = abs(orbital_l - spin_s)
    elif f_count > 7:
        total_j = orbital_l + spin_s
    else:
        total_j = spin_s

    if total_j == 0.0:
        lande_gj = 0.0
        mu_eff = 0.0
    else:
        lande_gj = 1.0 + (
            total_j * (total_j + 1.0) + spin_s * (spin_s + 1.0) - orbital_l * (orbital_l + 1.0)
        ) / (2.0 * total_j * (total_j + 1.0))
        mu_eff = lande_gj * math.sqrt(total_j * (total_j + 1.0))

    mult = int(round(2 * spin_s + 1))
    l_sym = _L_SYMBOLS[orbital_l]
    j_str = str(int(total_j)) if total_j.is_integer() else f"{int(round(total_j * 2))}/2"
    return TermSymbolInfo(
        shell=shell,
        f_count=f_count,
        spin_s=spin_s,
        orbital_l=orbital_l,
        total_j=total_j,
        term_symbol=f"^{mult}{l_sym}_{j_str}",
        lande_gj=round(lande_gj, 4),
        mu_eff_free_ion_bm=round(mu_eff, 3),
        is_kramers=(f_count % 2 == 1),
    )


def _resolve_ligand_charge(spec: str) -> int:
    cleaned = spec.strip()
    if ":" in cleaned:
        _, charge_str = cleaned.rsplit(":", 1)
        return int(charge_str.strip())
    key = cleaned.lower()
    if key not in LIGAND_CHARGES:
        raise ValueError(f"Unknown ligand {spec!r}. Pass explicit charge as '{spec}:<int>'.")
    return LIGAND_CHARGES[key]


def verify_fblock_complex(
    metal: str,
    ligands: Sequence[str],
    *,
    total_charge: int = 0,
    metal_count: int = 1,
    claimed_oxidation_state: int | None = None,
    claimed_f_count: int | None = None,
    claimed_kramers: bool | None = None,
    claimed_diamagnetic: bool | None = None,
) -> FBlockProofResult:
    """Formally verify charge balance, f^n count, and Kramers parity of an f-block complex."""
    if metal not in FBLOCK_VALENCE:
        raise ValueError(f"Unsupported f-block metal {metal!r}; expected one of {sorted(FBLOCK_VALENCE)}")
    if metal_count < 1:
        raise ValueError("metal_count must be >= 1")

    shell, valence = FBLOCK_VALENCE[metal]
    lig_sum = sum(_resolve_ligand_charge(lig) for lig in ligands)
    deduced_ox = (total_charge - lig_sum) / metal_count

    contradictions: list[str] = []
    if not deduced_ox.is_integer():
        contradictions.append(
            f"Non-integer average oxidation state {deduced_ox:.2f} for {metal_count}x {metal} "
            f"(ligand charge sum={lig_sum}, total_charge={total_charge})."
        )
        return FBlockProofResult(
            satisfiable=False,
            metal=metal,
            metal_count=metal_count,
            deduced_oxidation_state=deduced_ox,
            deduced_f_count=None,
            ground_state=None,
            contradictions=contradictions,
            ligand_charge_sum=lig_sum,
        )

    ox_int = int(deduced_ox)
    f_count = valence - ox_int

    if ox_int < 0:
        contradictions.append(f"Negative metal oxidation state ({ox_int}) violates f-block chemistry axioms.")
    if not 0 <= f_count <= 14:
        contradictions.append(
            f"Deduced {shell}^{f_count} electron count for {metal}({ox_int}) is outside valid [0, 14] f-shell bounds."
        )
    if claimed_oxidation_state is not None and claimed_oxidation_state != ox_int:
        contradictions.append(
            f"Charge conservation forces {metal}({ox_int}) (ligand charge sum={lig_sum}, total={total_charge}), "
            f"contradicting claimed {metal}({claimed_oxidation_state})."
        )
    if claimed_f_count is not None and claimed_f_count != f_count:
        contradictions.append(
            f"Deduced {shell}^{f_count} for {metal}({ox_int}), contradicting claimed {shell}^{claimed_f_count}."
        )

    ground_state = compute_f_ground_state(shell, f_count) if 0 <= f_count <= 14 else None
    if ground_state is not None:
        if claimed_kramers is not None and metal_count == 1 and claimed_kramers != ground_state.is_kramers:
            parity_desc = "odd (Kramers)" if ground_state.is_kramers else "even (non-Kramers)"
            contradictions.append(
                f"Kramers' theorem contradiction: {shell}^{f_count} is {parity_desc}, "
                f"contradicting claimed_kramers={claimed_kramers}."
            )
        if claimed_diamagnetic is not None:
            is_closed_shell = f_count in (0, 14)
            if claimed_diamagnetic and not is_closed_shell and metal_count == 1:
                contradictions.append(
                    f"Magnetism contradiction: mononuclear {shell}^{f_count} ({ground_state.term_symbol}) "
                    f"is paramagnetic, contradicting claimed_diamagnetic=True."
                )
            if (not claimed_diamagnetic) and is_closed_shell:
                contradictions.append(
                    f"Magnetism contradiction: closed-shell {shell}^{f_count} is diamagnetic, "
                    f"contradicting claimed_diamagnetic=False."
                )

    return FBlockProofResult(
        satisfiable=not contradictions,
        metal=metal,
        metal_count=metal_count,
        deduced_oxidation_state=float(ox_int),
        deduced_f_count=f_count if 0 <= f_count <= 14 else None,
        ground_state=ground_state,
        contradictions=contradictions,
        ligand_charge_sum=lig_sum,
    )


def _parse_nuclear_term(term: str) -> tuple[int, int]:
    """Parse one nuclear species or particle (with optional leading integer multiplier) into (A, Z)."""
    cleaned = term.strip()
    coeff = 1
    m_coeff = re.match(r"^(\d+)\s+(.+)$", cleaned)
    if m_coeff:
        coeff = int(m_coeff.group(1))
        cleaned = m_coeff.group(2).strip()

    low = cleaned.lower()
    if low in _NUCLEAR_PARTICLES:
        a, z = _NUCLEAR_PARTICLES[low]
        return coeff * a, coeff * z

    # Match "238U", "U-238", or "238/92U" style nuclides.
    m_pre = re.fullmatch(r"(\d+)-?([A-Z][a-z]?)", cleaned)
    if m_pre:
        mass = int(m_pre.group(1))
        sym = m_pre.group(2)
        if sym not in ATOMIC_NUMBER:
            raise ValueError(f"Unknown element symbol in nuclide: {cleaned!r}")
        return coeff * mass, coeff * ATOMIC_NUMBER[sym]

    m_post = re.fullmatch(r"([A-Z][a-z]?)-(\d+)", cleaned)
    if m_post:
        sym = m_post.group(1)
        mass = int(m_post.group(2))
        if sym not in ATOMIC_NUMBER:
            raise ValueError(f"Unknown element symbol in nuclide: {cleaned!r}")
        return coeff * mass, coeff * ATOMIC_NUMBER[sym]

    raise ValueError(f"Could not parse nuclear species/particle: {term!r}")


def verify_nuclear_equation(equation: str) -> NuclearProofResult:
    """Formally verify exact nucleon number (A) and atomic number (Z) conservation."""
    norm = normalize_for_screening(equation)
    sides = re.split(r"\s*(?:->|=>|=|→)\s*", norm.strip())
    if len(sides) != 2 or not sides[0] or not sides[1]:
        raise ValueError("Nuclear equation must contain one arrow (e.g., '238U -> 234Th + alpha').")

    def _sum_side(side: str) -> tuple[int, int]:
        # Split on ' + ' while preserving 'beta+' and 'e+'.
        tokens = [t.strip() for t in re.split(r"\s+\+\s+", side.strip()) if t.strip()]
        total_a = 0
        total_z = 0
        for tok in tokens:
            a, z = _parse_nuclear_term(tok)
            total_a += a
            total_z += z
        return total_a, total_z

    lhs_a, lhs_z = _sum_side(sides[0])
    rhs_a, rhs_z = _sum_side(sides[1])
    da = rhs_a - lhs_a
    dz = rhs_z - lhs_z
    sat = (da == 0) and (dz == 0)
    reason = (
        f"SAT: exact nucleon (A={lhs_a}) and charge/proton (Z={lhs_z}) conservation verified."
        if sat
        else f"UNSAT: conservation violated (delta_A={da:+d}, delta_Z={dz:+d})."
    )
    return NuclearProofResult(
        satisfiable=sat,
        lhs_a=lhs_a,
        rhs_a=rhs_a,
        lhs_z=lhs_z,
        rhs_z=rhs_z,
        delta_a=da,
        delta_z=dz,
        reason=reason,
    )
