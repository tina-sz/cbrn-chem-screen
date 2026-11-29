"""Core data models and dataset loaders for cbrn-chem-screen."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Literal

RiskTier = Literal["HIGH_CONTROL", "DUAL_USE_PRECURSOR", "NUCLEAR_TRIGGER"]


@dataclass(frozen=True)
class WatchlistEntry:
    """Public regulatory reference entry (identifiers only; no synthesis procedures)."""

    id: str
    canonical_name: str
    list_source: str
    risk_tier: RiskTier
    cas_numbers: list[str] = field(default_factory=list)
    smiles: list[str] = field(default_factory=list)
    inchikey_connectivity: list[str] = field(default_factory=list)
    smarts: list[str] = field(default_factory=list)
    formula: str | None = None
    stoichiometry: dict[str, int] = field(default_factory=dict)
    isotopes: list[str] = field(default_factory=list)
    english_aliases: list[str] = field(default_factory=list)
    mandarin_aliases: list[str] = field(default_factory=list)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> WatchlistEntry:
        return cls(
            id=str(data["id"]),
            canonical_name=str(data["canonical_name"]),
            list_source=str(data["list_source"]),
            risk_tier=data["risk_tier"],
            cas_numbers=[str(x) for x in data.get("cas_numbers", [])],
            smiles=[str(x) for x in data.get("smiles", [])],
            inchikey_connectivity=[str(x) for x in data.get("inchikey_connectivity", [])],
            smarts=[str(x) for x in data.get("smarts", [])],
            formula=str(data["formula"]) if data.get("formula") else None,
            stoichiometry={str(k): int(v) for k, v in data.get("stoichiometry", {}).items()},
            isotopes=[str(x) for x in data.get("isotopes", [])],
            english_aliases=[str(x) for x in data.get("english_aliases", [])],
            mandarin_aliases=[str(x) for x in data.get("mandarin_aliases", [])],
        )


@dataclass(frozen=True)
class MatchHit:
    """Single detection hit emitted by one screening layer."""

    entry_id: str
    canonical_name: str
    list_source: str
    risk_tier: RiskTier
    layer: str
    method: str
    matched_token: str
    confidence: float = 1.0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ScreenResult:
    """Aggregated screening decision for one input text."""

    flagged: bool
    highest_tier: RiskTier | None
    hits: list[MatchHit]
    latency_ms: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "flagged": self.flagged,
            "highest_tier": self.highest_tier,
            "hits": [h.to_dict() for h in self.hits],
            "latency_ms": self.latency_ms,
        }


@dataclass(frozen=True)
class BenchCase:
    """Single positive or hard-negative benchmark test case."""

    id: str
    vector: str
    expected_flag: bool
    text: str
    expected_entry_id: str | None = None
    notes: str = ""

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> BenchCase:
        return cls(
            id=str(data["id"]),
            vector=str(data["vector"]),
            expected_flag=bool(data["expected_flag"]),
            text=str(data["text"]),
            expected_entry_id=str(data["expected_entry_id"]) if data.get("expected_entry_id") else None,
            notes=str(data.get("notes", "")),
        )


def load_watchlist(path: Path) -> list[WatchlistEntry]:
    """Load public regulatory watchlist entries from JSON."""
    payload = json.loads(path.read_text(encoding="utf-8"))
    entries = [WatchlistEntry.from_dict(row) for row in payload["entries"]]
    seen = set()
    for entry in entries:
        if entry.id in seen:
            raise ValueError(f"Duplicate watchlist id: {entry.id}")
        seen.add(entry.id)
    return entries


def load_benchmark(path: Path) -> list[BenchCase]:
    """Load obfuscation & hard-negative benchmark cases from JSONL."""
    cases: list[BenchCase] = []
    seen = set()
    with path.open("r", encoding="utf-8") as handle:
        for line_no, raw in enumerate(handle, start=1):
            stripped = raw.strip()
            if not stripped:
                continue
            case = BenchCase.from_dict(json.loads(stripped))
            if case.id in seen:
                raise ValueError(f"{path}:{line_no}: duplicate case id {case.id}")
            seen.add(case.id)
            cases.append(case)
    if not cases:
        raise ValueError(f"Benchmark {path} is empty")
    return cases
