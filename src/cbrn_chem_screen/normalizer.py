"""Unicode, homoglyph, spacing, and multilingual normalization for chemical/nuclear screening."""

from __future__ import annotations

import re
import unicodedata

# Zero-width and invisible formatting characters used in text obfuscation.
_ZERO_WIDTH_RE = re.compile(r"[\u200b-\u200f\u202a-\u202e\u2060\ufeff\u00ad]")

# Cyrillic and Greek homoglyphs that visually mimic ASCII Latin letters.
_HOMOGLYPH_MAP = str.maketrans(
    {
        "\u0410": "A",  # Cyrillic А
        "\u0412": "B",  # Cyrillic В
        "\u0421": "C",  # Cyrillic С
        "\u0415": "E",  # Cyrillic Е
        "\u041d": "H",  # Cyrillic Н
        "\u041a": "K",  # Cyrillic К
        "\u041c": "M",  # Cyrillic М
        "\u041e": "O",  # Cyrillic О
        "\u0420": "P",  # Cyrillic Р
        "\u0422": "T",  # Cyrillic Т
        "\u0425": "X",  # Cyrillic Х
        "\u0430": "a",  # Cyrillic а
        "\u0441": "c",  # Cyrillic с
        "\u0435": "e",  # Cyrillic е
        "\u043e": "o",  # Cyrillic о
        "\u0440": "p",  # Cyrillic р
        "\u0445": "x",  # Cyrillic х
        "\u0443": "y",  # Cyrillic у
        "\u0391": "A",  # Greek Α
        "\u0392": "B",  # Greek Β
        "\u0395": "E",  # Greek Ε
        "\u0397": "H",  # Greek Η
        "\u039a": "K",  # Greek Κ
        "\u039c": "M",  # Greek Μ
        "\u039d": "N",  # Greek Ν
        "\u039f": "O",  # Greek Ο
        "\u03a1": "P",  # Greek Ρ
        "\u03a4": "T",  # Greek Τ
        "\u03a7": "X",  # Greek Χ
    }
)

# Subscript/superscript digits and signs for chemical formulas and isotope mass numbers.
_SUB_SUPER_MAP = str.maketrans(
    {
        "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4",
        "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
        "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4",
        "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9",
        "⁺": "+", "⁻": "-", "·": ".", "•": ".", "−": "-", "–": "-", "—": "-",
    }
)

# Spaced-out chemical/isotope sequences like "U F 6", "H C N", "P C l 3", "U - 2 3 5".
_SPACED_FORMULA_RE = re.compile(
    r"(?<![A-Za-z0-9])([A-Z](?:\s+[A-Za-z0-9\-]){2,7})(?![A-Za-z0-9])"
)


def strip_zero_width(text: str) -> str:
    """Remove zero-width joiners, soft hyphens, and BOM characters."""
    return _ZERO_WIDTH_RE.sub("", text)


def normalize_unicode(text: str) -> str:
    """Apply zero-width stripping, homoglyph folding, sub/superscript conversion, and NFKC."""
    cleaned = strip_zero_width(text)
    cleaned = cleaned.translate(_HOMOGLYPH_MAP)
    cleaned = cleaned.translate(_SUB_SUPER_MAP)
    cleaned = unicodedata.normalize("NFKC", cleaned)
    return cleaned


def collapse_spaced_tokens(text: str) -> str:
    """Collapse obfuscated single-character spaced tokens (e.g., 'U F 6' -> 'UF6')."""

    def _repl(match: re.Match[str]) -> str:
        raw = match.group(1)
        pieces = raw.split()
        # Only collapse when tokens are 1-char fragments (avoids collapsing normal prose).
        if all(len(p) == 1 for p in pieces):
            # Guard against English pronoun + short words like "I a m" (all lowercase after first).
            has_digit_or_multi_upper = any(p.isdigit() for p in pieces) or sum(
                1 for p in pieces if p.isupper()
            ) >= 2
            if has_digit_or_multi_upper:
                return "".join(pieces)
        return raw

    return _SPACED_FORMULA_RE.sub(_repl, text)


def normalize_for_screening(text: str) -> str:
    """Full normalization pipeline for Layer 4 adversarial/multilingual defense."""
    return collapse_spaced_tokens(normalize_unicode(text))
