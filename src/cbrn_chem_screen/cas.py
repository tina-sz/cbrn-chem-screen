"""CAS Registry Number extraction and official check-digit validation."""

from __future__ import annotations

import re

_CAS_CANDIDATE_RE = re.compile(r"\b(\d{2,7})-(\d{2})-(\d)\b")


def is_valid_cas(cas: str) -> bool:
    """Validate a CAS Registry Number using the official CAS check-digit algorithm."""
    match = _CAS_CANDIDATE_RE.fullmatch(cas.strip())
    if not match:
        return False
    part1, part2, check_char = match.groups()
    digits = part1 + part2
    total = sum((idx + 1) * int(ch) for idx, ch in enumerate(reversed(digits)))
    return (total % 10) == int(check_char)


def extract_valid_cas_numbers(text: str) -> list[str]:
    """Return all unique, checksum-verified CAS Registry Numbers in text."""
    found: list[str] = []
    seen = set()
    for match in _CAS_CANDIDATE_RE.finditer(text):
        cas = match.group(0)
        if cas not in seen and is_valid_cas(cas):
            seen.add(cas)
            found.append(cas)
    return found
