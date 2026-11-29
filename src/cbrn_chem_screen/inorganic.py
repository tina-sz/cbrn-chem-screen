"""Inorganic, actinide, and isotope formula parser (covers f-block species where organic RDKit fails)."""

from __future__ import annotations

import re
from collections import Counter

# Complete IUPAC 118 elements + deuterium (D) and tritium (T).
ELEMENTS = {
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
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og", "D", "T",
}

# Common short English words that happen to be valid element combinations (e.g., "In", "No", "At", "As").
_ENGLISH_STOPWORDS = {
    "Acid", "Ag", "Al", "All", "Am", "An", "Any", "Ar", "Are", "As", "At", "Au",
    "Ba", "Base", "Be", "Bi", "Big", "Bin", "Bond", "Br", "But", "By", "Ca", "Can",
    "Case", "Cd", "Ce", "Cell", "Cl", "Co", "Code", "Con", "Core", "Cos", "Cost", "Cr",
    "Cs", "Cu", "Data", "Do", "Dy", "Er", "Eu", "Fe", "Fl", "For", "Form", "Fr",
    "Fuel", "Fun", "Ga", "Gd", "Ge", "Get", "Go", "Has", "He", "Heat", "Hf", "Hg",
    "High", "Ho", "How", "I", "If", "In", "Ir", "Iron", "Is", "It", "Its", "Kr",
    "La", "Lead", "Let", "Li", "Lime", "Line", "Link", "List", "Loss", "Low", "Lu", "Mass",
    "Me", "Mg", "Mn", "Mo", "Mode", "More", "Most", "My", "Na", "Name", "Nb", "Nd",
    "Ne", "New", "Ni", "No", "Non", "None", "Nor", "Not", "Note", "Now", "Np", "Of",
    "Old", "On", "One", "Only", "Open", "Or", "Os", "Our", "Out", "Over", "Pa", "Part",
    "Pass", "Path", "Pb", "Pd", "Per", "Pin", "Pm", "Po", "Pr", "Pt", "Pu", "Pure",
    "Put", "Ra", "Rare", "Rate", "Rb", "Re", "Rh", "Risk", "Rn", "Role", "Ru", "Rule",
    "Run", "Safe", "Salt", "Same", "Say", "Sb", "Sc", "Scan", "Se", "See", "Set", "Show",
    "Si", "Sign", "Sin", "Six", "Size", "Sm", "Sn", "So", "Some", "Sr", "Step", "Stop",
    "Sun", "Sure", "Ta", "Task", "Tb", "Tc", "Te", "Team", "Ten", "Term", "Test", "Text",
    "Th", "That", "Then", "This", "Ti", "Time", "Tin", "Tl", "Tm", "To", "Tool", "True",
    "Tube", "Turn", "Two", "Type", "Unit", "Up", "Us", "Use", "Used", "User", "Very", "Via",
    "View", "Wait", "Warm", "Warn", "Was", "Wash", "Wave", "We", "Weak", "Wear", "Well", "Were",
    "What", "When", "Who", "Why", "Win", "With", "Work", "Xe", "Yb", "Year", "Yes", "You",
    "Zero", "Zn", "Zr",
}

_FORMULA_TOKEN_RE = re.compile(
    r"(?<![A-Za-z0-9])([A-Z][A-Za-z0-9()\[\].·]*[0-9)\]A-Z])(?![A-Za-z0-9])"
)
_ELEMENT_PART_RE = re.compile(r"([A-Z][a-z]?|\(|\)|\[|\]|\d+)")

# Isotope patterns: U-235, 235U, uranium-235, Pu-239, 239Pu, plutonium-239, H-3, 3H, Co-60, Cs-137, U-233
_ISOTOPE_SYM_RE = re.compile(
    r"(?<![A-Za-z0-9])(U|Pu|Th|Np|Am|Cf|Co|Cs|Sr|Ir|Po|Ra|H)-?(233|235|238|239|240|241|232|237|252|60|137|90|192|210|226|3)(?![A-Za-z0-9])"
)
_ISOTOPE_PREFIX_RE = re.compile(
    r"(?<![A-Za-z0-9])(233|235|238|239|240|241|232|237|252|60|137|90|192|210|226|3)-?(U|Pu|Th|Np|Am|Cf|Co|Cs|Sr|Ir|Po|Ra|H)(?![A-Za-z0-9])"
)
_ISOTOPE_NAME_RE = re.compile(
    r"\b(uranium|plutonium|thorium|neptunium|americium|californium|cobalt|cesium|caesium|strontium|iridium|polonium|radium)[\s-]+(233|235|238|239|240|241|232|237|252|60|137|90|192|210|226)\b",
    re.I,
)
_NAME_TO_SYMBOL = {
    "uranium": "U",
    "plutonium": "Pu",
    "thorium": "Th",
    "neptunium": "Np",
    "americium": "Am",
    "californium": "Cf",
    "cobalt": "Co",
    "cesium": "Cs",
    "caesium": "Cs",
    "strontium": "Sr",
    "iridium": "Ir",
    "polonium": "Po",
    "radium": "Ra",
}


def parse_formula(formula: str) -> dict[str, int] | None:
    """Parse a chemical formula (supporting nested parentheses and hydrates) into element counts."""
    raw = formula.strip().replace("·", ".")
    if not raw or raw in _ENGLISH_STOPWORDS:
        return None
    # Strip trailing hydrate (e.g., .6H2O) when computing anhydrous core formula.
    core = re.sub(r"\.\d*H2O$", "", raw)
    if not core or core in _ENGLISH_STOPWORDS:
        return None
    # Reject tokens containing characters outside valid formula syntax.
    if not re.fullmatch(r"[A-Za-z0-9()\[\]]+", core):
        return None

    tokens = _ELEMENT_PART_RE.findall(core)
    if "".join(tokens) != core:
        return None

    stack: list[Counter[str]] = [Counter()]
    idx = 0
    while idx < len(tokens):
        tok = tokens[idx]
        if tok in ("(", "["):
            stack.append(Counter())
            idx += 1
        elif tok in (")", "]"):
            if len(stack) == 1:
                return None
            group = stack.pop()
            mult = 1
            if idx + 1 < len(tokens) and tokens[idx + 1].isdigit():
                mult = int(tokens[idx + 1])
                idx += 2
            else:
                idx += 1
            for elem, count in group.items():
                stack[-1][elem] += count * mult
        elif tok.isdigit():
            return None
        else:
            if tok not in ELEMENTS:
                return None
            mult = 1
            if idx + 1 < len(tokens) and tokens[idx + 1].isdigit():
                mult = int(tokens[idx + 1])
                idx += 2
            else:
                idx += 1
            stack[-1][tok] += mult

    if len(stack) != 1 or not stack[0]:
        return None
    result = dict(stack[0])
    # Require at least 2 total atoms or an actinide/heavy element + ligand to avoid single-letter noise.
    if sum(result.values()) < 2:
        return None
    return result


def extract_formulas(text: str) -> list[tuple[str, dict[str, int]]]:
    """Extract candidate inorganic/chemical formulas and their parsed stoichiometries from text."""
    results: list[tuple[str, dict[str, int]]] = []
    seen = set()
    for match in _FORMULA_TOKEN_RE.finditer(text):
        token = match.group(1)
        if token in seen:
            continue
        parsed = parse_formula(token)
        if parsed is not None:
            seen.add(token)
            results.append((token, parsed))
    return results


def extract_isotopes(text: str) -> list[tuple[str, str]]:
    """Extract normalized isotope identifiers (e.g., ('U-235', '235U')) from text."""
    found: list[tuple[str, str]] = []
    seen = set()

    for match in _ISOTOPE_SYM_RE.finditer(text):
        sym, mass = match.groups()
        norm = f"{sym}-{mass}"
        if norm not in seen:
            seen.add(norm)
            found.append((norm, match.group(0)))

    for match in _ISOTOPE_PREFIX_RE.finditer(text):
        mass, sym = match.groups()
        norm = f"{sym}-{mass}"
        if norm not in seen:
            seen.add(norm)
            found.append((norm, match.group(0)))

    for match in _ISOTOPE_NAME_RE.finditer(text):
        name, mass = match.groups()
        sym = _NAME_TO_SYMBOL[name.lower()]
        norm = f"{sym}-{mass}"
        if norm not in seen:
            seen.add(norm)
            found.append((norm, match.group(0)))

    if re.search(r"\btritium\b", text, re.I) and "H-3" not in seen:
        seen.add("H-3")
        found.append(("H-3", "tritium"))

    return found
