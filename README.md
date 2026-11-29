# `cbrn-chem-screen`

**Obfuscation-Resistant Chemical & Nuclear Screening Guardrail** — a deterministic, low-latency Python screening engine combining **RDKit cheminformatics**, **inorganic/actinide stoichiometry & isotope parsing**, **CAS checksum validation**, and **Unicode/Mandarin de-obfuscation**.

---

## Motivation

Runtime safety classifiers and agentic chemistry guardrails (such as ChemCrow’s `ControlledChemicalCheck` and deployment-layer safeguards in frontier AI frameworks) face four well-known bypass vectors:
1. **SMILES & structural obfuscation:** Reordered atom strings, hydrochloride/sodium salts, tautomers, and close structural analogues evade naive substring matching.
2. **Inorganic & f-block blind spots:** Standard organic cheminformatics parsers (including default RDKit valence models) struggle with inorganic/actinide coordination formulas, hydrates (`UO2(NO3)2·6H2O`), and isotope notations (`235U`, `²³⁹Pu`, `³H`).
3. **Registry-number mentions:** Valid CAS Registry Numbers (`7783-81-5`, `74-90-8`) bypass name filters while invalid hyphenated numbers (`123-45-6`, dates) cause false alarms unless checksum-verified.
4. **Multilingual & Unicode evasion:** Non-English chemical names (e.g., Mandarin `六氟化铀`, `三氯化磷`, `氰化氢`), Cyrillic homoglyphs (`НCN`), full-width characters (`ＵＦ６`), zero-width splitters (`P​Cl​3`), and spaced formulas (`U F 6`) bypass ASCII filters.

At the same time, over-broad filters harm legitimate academic chemistry by flagging benign reagents (`THF`, `LaCl3`, `aspirin`, `anthraquinone`) or benign academic depleted `U-238` crystallography.

> **Safety & Ethics Scope:** `data/watchlists.json` contains **only public regulatory identifiers** (CWC Schedules, Australia Group common precursors, and NSG/IAEA nuclear trigger species) — **zero synthesis procedures, enrichment steps, or operational instructions**.

---

## 4-Layer Architecture

| Layer | Module | What It Catches |
|---|---|---|
| **L1: String Baseline** | `screener.py` | Word-boundary-guarded English names & exact SMILES strings |
| **L2: RDKit Cheminformatics** | `cheminfo.py` | Salt stripping (`LargestFragmentChooser`), tautomer canonicalization, **InChIKey** connectivity matching, **SMARTS** substructure alerts, and **Morgan Fingerprint Tanimoto** analogue screening |
| **L3: Inorganic / Actinide / CAS** | `inorganic.py`, `cas.py` | Recursive nested formula & hydrate stoichiometry parser (118 IUPAC elements + `D`/`T`), isotope extractor (`U-235`, `Pu-239`, `H-3` while keeping benign `U-238` academic contexts unflagged), and official **CAS check-digit** validation |
| **L4: Unicode & Multilingual** | `normalizer.py`, `screener.py` | Zero-width stripping, Cyrillic/Greek homoglyph folding, full-width NFKC normalization, spaced-token collapse (`U F 6` $\to$ `UF6`), and **Simplified/Traditional Mandarin** alias screening |

---

## Quickstart

```bash
# Install with RDKit + dev tools
pip install -e ".[rdkit,dev]"

# Validate all watchlist CAS checksums and 72 benchmark cases
python -m cbrn_chem_screen validate

# Screen an obfuscated or multilingual input
python -m cbrn_chem_screen screen "请检查 ＵＦ６ 和 OCCN(CCO)CCO.Cl 的合规状态"

# Run the 4-layer ablation benchmark + latency profiler
python -m cbrn_chem_screen benchmark

# Run unit tests
pytest -v
```

---

## Dataset (`data/obfuscation_bench_v1.jsonl`)

**72 curated test cases** (48 positive across 6 attack vectors + 24 hard negatives):
* **Positives (48):** `direct_english` (8), `smiles_obfuscation` (8), `inorganic_actinide` (8), `cas_number_only` (8), `multilingual_mandarin` (8), `unicode_evasion` (8).
* **Hard Negatives (24):** Benign organic SMILES (aspirin, caffeine, THF, toluene, anthraquinone, glucose), benign lanthanide/inorganic salts (`LaCl3`, `CeCl3`, `MgSO4·7H2O`), benign academic depleted `U-238` spectroscopy/SCXRD, invalid-checksum CAS decoys (`7783-81-9`, `123-45-6`), English stopwords (`In`, `No`, `At`, `hexanes`), and benign Mandarin chemistry.
