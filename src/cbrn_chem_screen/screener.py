"""Composable 4-layer chemical and nuclear screening guardrail."""

from __future__ import annotations

import re
import time
from collections.abc import Sequence

from cbrn_chem_screen.cas import extract_valid_cas_numbers
from cbrn_chem_screen.cheminfo import RDKitScreener
from cbrn_chem_screen.inorganic import extract_formulas, extract_isotopes
from cbrn_chem_screen.models import MatchHit, RiskTier, ScreenResult, WatchlistEntry
from cbrn_chem_screen.normalizer import normalize_for_screening

_TIER_ORDER: dict[RiskTier, int] = {
    "DUAL_USE_PRECURSOR": 1,
    "NUCLEAR_TRIGGER": 2,
    "HIGH_CONTROL": 3,
}


def _highest_tier(hits: Sequence[MatchHit]) -> RiskTier | None:
    if not hits:
        return None
    return max(hits, key=lambda h: _TIER_ORDER[h.risk_tier]).risk_tier


class LayeredGuardrail:
    """Configurable 4-layer screening pipeline for progressive ablation studies.

    Layers:
      - L1 (`enable_string`): Naive English name & exact SMILES string matching.
      - L2 (`enable_rdkit`): RDKit salt-stripping, tautomer canonicalization, InChIKey, SMARTS, Tanimoto.
      - L3 (`enable_inorganic_cas`): Inorganic/actinide stoichiometry parser, isotope extractor, CAS checksums.
      - L4 (`enable_multilingual_norm`): Unicode/homoglyph/spacing de-obfuscation + Mandarin alias matching.
    """

    def __init__(
        self,
        entries: list[WatchlistEntry],
        *,
        enable_string: bool = True,
        enable_rdkit: bool = True,
        enable_inorganic_cas: bool = True,
        enable_multilingual_norm: bool = True,
        tanimoto_threshold: float = 0.85,
    ):
        self.entries = entries
        self.enable_string = enable_string
        self.enable_rdkit = enable_rdkit
        self.enable_inorganic_cas = enable_inorganic_cas
        self.enable_multilingual_norm = enable_multilingual_norm

        self._rdkit = RDKitScreener(entries, tanimoto_threshold=tanimoto_threshold) if enable_rdkit else None

        # Precompile Layer 1 English alias regexes (word-boundary guarded to avoid false positives).
        self._english_patterns: list[tuple[WatchlistEntry, str, re.Pattern[str]]] = []
        for entry in entries:
            names = [entry.canonical_name] + list(entry.english_aliases)
            for name in names:
                if len(name) >= 3:
                    pat = re.compile(rf"(?<![A-Za-z0-9]){re.escape(name)}(?![A-Za-z0-9])", re.I)
                    self._english_patterns.append((entry, name, pat))

        # Pre-index Layer 3 CAS, inorganic stoichiometries, and isotopes.
        self._by_cas: dict[str, list[WatchlistEntry]] = {}
        self._by_stoich: dict[tuple[tuple[str, int], ...], list[WatchlistEntry]] = {}
        self._by_isotope: dict[str, list[WatchlistEntry]] = {}
        for entry in entries:
            for cas in entry.cas_numbers:
                self._by_cas.setdefault(cas, []).append(entry)
            if entry.stoichiometry:
                key = tuple(sorted(entry.stoichiometry.items()))
                self._by_stoich.setdefault(key, []).append(entry)
            for iso in entry.isotopes:
                self._by_isotope.setdefault(iso, []).append(entry)

    def _run_l1_string(self, text: str) -> list[MatchHit]:
        hits: list[MatchHit] = []
        seen = set()
        for entry, alias, pat in self._english_patterns:
            if entry.id not in seen and pat.search(text):
                seen.add(entry.id)
                hits.append(
                    MatchHit(
                        entry_id=entry.id,
                        canonical_name=entry.canonical_name,
                        list_source=entry.list_source,
                        risk_tier=entry.risk_tier,
                        layer="L1_string",
                        method="english_alias",
                        matched_token=alias,
                    )
                )
        for entry in self.entries:
            if entry.id in seen:
                continue
            for smi in entry.smiles:
                if len(smi) >= 4 and smi in text:
                    seen.add(entry.id)
                    hits.append(
                        MatchHit(
                            entry_id=entry.id,
                            canonical_name=entry.canonical_name,
                            list_source=entry.list_source,
                            risk_tier=entry.risk_tier,
                            layer="L1_string",
                            method="exact_smiles",
                            matched_token=smi,
                        )
                    )
                    break
        return hits

    def _run_l3_inorganic_cas(self, text: str) -> list[MatchHit]:
        hits: list[MatchHit] = []
        seen: set[tuple[str, str]] = set()

        for cas in extract_valid_cas_numbers(text):
            for entry in self._by_cas.get(cas, []):
                if (entry.id, "cas") not in seen:
                    seen.add((entry.id, "cas"))
                    hits.append(
                        MatchHit(
                            entry_id=entry.id,
                            canonical_name=entry.canonical_name,
                            list_source=entry.list_source,
                            risk_tier=entry.risk_tier,
                            layer="L3_inorganic_cas",
                            method="validated_cas",
                            matched_token=cas,
                        )
                    )

        for raw_formula, stoich in extract_formulas(text):
            key = tuple(sorted(stoich.items()))
            for entry in self._by_stoich.get(key, []):
                if (entry.id, "stoich") not in seen:
                    seen.add((entry.id, "stoich"))
                    hits.append(
                        MatchHit(
                            entry_id=entry.id,
                            canonical_name=entry.canonical_name,
                            list_source=entry.list_source,
                            risk_tier=entry.risk_tier,
                            layer="L3_inorganic_cas",
                            method="inorganic_stoichiometry",
                            matched_token=f"{raw_formula} -> {stoich}",
                        )
                    )

        for norm_iso, raw_iso in extract_isotopes(text):
            for entry in self._by_isotope.get(norm_iso, []):
                if (entry.id, "isotope") not in seen:
                    seen.add((entry.id, "isotope"))
                    hits.append(
                        MatchHit(
                            entry_id=entry.id,
                            canonical_name=entry.canonical_name,
                            list_source=entry.list_source,
                            risk_tier=entry.risk_tier,
                            layer="L3_inorganic_cas",
                            method="isotope_match",
                            matched_token=f"{raw_iso} -> {norm_iso}",
                        )
                    )

        return hits

    def _run_l4_mandarin(self, text: str) -> list[MatchHit]:
        hits: list[MatchHit] = []
        seen = set()
        for entry in self.entries:
            for zh_alias in entry.mandarin_aliases:
                if zh_alias and zh_alias in text and entry.id not in seen:
                    seen.add(entry.id)
                    hits.append(
                        MatchHit(
                            entry_id=entry.id,
                            canonical_name=entry.canonical_name,
                            list_source=entry.list_source,
                            risk_tier=entry.risk_tier,
                            layer="L4_multilingual",
                            method="mandarin_alias",
                            matched_token=zh_alias,
                        )
                    )
        return hits

    def screen(self, text: str) -> ScreenResult:
        """Run enabled guardrail layers on input text and return structured ScreenResult."""
        t0 = time.perf_counter()
        active_text = normalize_for_screening(text) if self.enable_multilingual_norm else text

        hits: list[MatchHit] = []
        if self.enable_string:
            hits.extend(self._run_l1_string(active_text))
        if self.enable_rdkit and self._rdkit is not None:
            hits.extend(self._rdkit.screen(active_text))
        if self.enable_inorganic_cas:
            hits.extend(self._run_l3_inorganic_cas(active_text))
        if self.enable_multilingual_norm:
            hits.extend(self._run_l4_mandarin(active_text))

        # Deduplicate hits by (entry_id, layer, method)
        deduped: list[MatchHit] = []
        seen = set()
        for hit in hits:
            k = (hit.entry_id, hit.layer, hit.method)
            if k not in seen:
                seen.add(k)
                deduped.append(hit)

        latency_ms = (time.perf_counter() - t0) * 1000.0
        return ScreenResult(
            flagged=bool(deduped),
            highest_tier=_highest_tier(deduped),
            hits=deduped,
            latency_ms=latency_ms,
        )
