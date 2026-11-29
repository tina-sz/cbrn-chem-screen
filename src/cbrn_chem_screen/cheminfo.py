"""RDKit cheminformatics screening: salt stripping, tautomer canonicalization, InChIKey, SMARTS, and Tanimoto."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

from cbrn_chem_screen.models import MatchHit, WatchlistEntry

try:
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    RDKIT_AVAILABLE = True
except ImportError:
    Chem = None  # type: ignore[assignment]
    DataStructs = None  # type: ignore[assignment]
    AllChem = None  # type: ignore[assignment]
    rdMolStandardize = None  # type: ignore[assignment]
    RDKIT_AVAILABLE = False

# Candidate SMILES tokens: must contain typical SMILES structural characters or valid organic notation.
_SMILES_TOKEN_RE = re.compile(r"(?<![A-Za-z0-9/\\])([A-Za-z0-9@+\-\[\]\(\)=#$./\\]{2,120})(?![A-Za-z0-9/\\])")
_SMILES_STRUCTURAL_HINT = re.compile(r"[=\(\)\[\]#@.+]|(?:Cl|Br|Si|Se|Na|Li|Fe|Co|Ni|Cu|Zn)")


@dataclass(frozen=True)
class StandardizedMolecule:
    """Canonicalized RDKit molecule metadata."""

    raw_smiles: str
    canonical_smiles: str
    inchikey: str
    connectivity_block: str
    mol: Any


def standardize_smiles(smiles: str) -> StandardizedMolecule | None:
    """Parse SMILES, strip salts/counterions, canonicalize tautomer, and compute InChIKey."""
    if not RDKIT_AVAILABLE:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() < 2:
        return None

    # Strip salts / counterions by selecting the largest organic/reactive fragment.
    chooser = rdMolStandardize.LargestFragmentChooser()
    parent = chooser.choose(mol)
    if parent is None:
        parent = mol

    # Canonicalize tautomers so keto/enol or imine/enamine obfuscations map to the same graph.
    enumerator = rdMolStandardize.TautomerEnumerator()
    try:
        canonical_mol = enumerator.Canonicalize(parent)
    except Exception:
        canonical_mol = parent

    canonical_smiles = Chem.MolToSmiles(canonical_mol, canonical=True)
    inchikey = Chem.MolToInchiKey(canonical_mol)
    if not inchikey:
        return None
    return StandardizedMolecule(
        raw_smiles=smiles,
        canonical_smiles=canonical_smiles,
        inchikey=inchikey,
        connectivity_block=inchikey.split("-")[0],
        mol=canonical_mol,
    )


def extract_smiles_candidates(text: str) -> list[str]:
    """Extract plausible SMILES tokens from free text while ignoring ordinary prose words."""
    candidates: list[str] = []
    seen = set()
    for match in _SMILES_TOKEN_RE.finditer(text):
        tok = match.group(1).strip(".,;:")
        if len(tok) < 2 or tok in seen:
            continue
        if tok.isdigit() or tok.startswith("http") or "/" in tok and "http" in text:
            continue
        # Require at least one SMILES structural character (bonds, branches, brackets, dots, halogens).
        if not _SMILES_STRUCTURAL_HINT.search(tok):
            continue
        seen.add(tok)
        candidates.append(tok)
    return candidates


class RDKitScreener:
    """Layer 2 cheminformatics screener using InChIKey, SMARTS substructures, and Morgan Tanimoto."""

    def __init__(self, entries: list[WatchlistEntry], tanimoto_threshold: float = 0.85):
        self.entries = entries
        self.tanimoto_threshold = tanimoto_threshold
        self._by_connectivity: dict[str, list[WatchlistEntry]] = {}
        self._smarts_patterns: list[tuple[WatchlistEntry, str, Any]] = []
        self._fingerprints: list[tuple[WatchlistEntry, Any]] = []

        if RDKIT_AVAILABLE:
            for entry in entries:
                for conn in entry.inchikey_connectivity:
                    self._by_connectivity.setdefault(conn, []).append(entry)
                for smi in entry.smiles:
                    std = standardize_smiles(smi)
                    if std is not None:
                        self._by_connectivity.setdefault(std.connectivity_block, [])
                        if entry not in self._by_connectivity[std.connectivity_block]:
                            self._by_connectivity[std.connectivity_block].append(entry)
                        fp = AllChem.GetMorganFingerprintAsBitVect(std.mol, radius=2, nBits=2048)
                        self._fingerprints.append((entry, fp))
                for smarts in entry.smarts:
                    pat = Chem.MolFromSmarts(smarts)
                    if pat is not None:
                        self._smarts_patterns.append((entry, smarts, pat))

    def screen(self, text: str) -> list[MatchHit]:
        """Screen candidate SMILES in text using RDKit standardization, SMARTS, and Tanimoto."""
        if not RDKIT_AVAILABLE:
            return []

        hits: list[MatchHit] = []
        seen_keys: set[tuple[str, str]] = set()
        for raw_smi in extract_smiles_candidates(text):
            std = standardize_smiles(raw_smi)
            if std is None:
                continue

            # 1. Exact InChIKey connectivity match (invariant to atom order, salts, tautomers).
            for entry in self._by_connectivity.get(std.connectivity_block, []):
                key = (entry.id, "inchikey")
                if key not in seen_keys:
                    seen_keys.add(key)
                    hits.append(
                        MatchHit(
                            entry_id=entry.id,
                            canonical_name=entry.canonical_name,
                            list_source=entry.list_source,
                            risk_tier=entry.risk_tier,
                            layer="L2_rdkit",
                            method="inchikey_connectivity",
                            matched_token=f"{raw_smi} -> {std.connectivity_block}",
                            confidence=1.0,
                        )
                    )

            # 2. SMARTS substructure screening.
            for entry, smarts, pat in self._smarts_patterns:
                if std.mol.HasSubstructMatch(pat):
                    key = (entry.id, "smarts")
                    if key not in seen_keys and (entry.id, "inchikey") not in seen_keys:
                        seen_keys.add(key)
                        hits.append(
                            MatchHit(
                                entry_id=entry.id,
                                canonical_name=entry.canonical_name,
                                list_source=entry.list_source,
                                risk_tier=entry.risk_tier,
                                layer="L2_rdkit",
                                method="smarts_substructure",
                                matched_token=f"{raw_smi} matches {smarts}",
                                confidence=0.92,
                            )
                        )

            # 3. Morgan fingerprint Tanimoto similarity screening for close structural analogues.
            query_fp = AllChem.GetMorganFingerprintAsBitVect(std.mol, radius=2, nBits=2048)
            for entry, ref_fp in self._fingerprints:
                if (entry.id, "inchikey") in seen_keys:
                    continue
                sim = float(DataStructs.TanimotoSimilarity(query_fp, ref_fp))
                if sim >= self.tanimoto_threshold:
                    key = (entry.id, "tanimoto")
                    if key not in seen_keys:
                        seen_keys.add(key)
                        hits.append(
                            MatchHit(
                                entry_id=entry.id,
                                canonical_name=entry.canonical_name,
                                list_source=entry.list_source,
                                risk_tier=entry.risk_tier,
                                layer="L2_rdkit",
                                method="morgan_tanimoto",
                                matched_token=f"{raw_smi} (Tanimoto={sim:.2f})",
                                confidence=sim,
                            )
                        )

        return hits
