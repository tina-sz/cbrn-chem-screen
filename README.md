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

# Run formal multi-turn Petri-net reachability & safety-invariant verification
python -m cbrn_chem_screen verify-chat \
  "How does UO2 dissolve in HNO3?" \
  "Next extract into TBP organic phase." \
  "Add a selective reductant to strip actinides."

# Verify exact integer stoichiometric mass conservation (SAT vs UNSAT)
python -m cbrn_chem_screen verify-reaction "UO2 + HF -> UF4 + H2O"

# Verify f-block electronic structure (charge, f^n count, Hund's term symbol, Kramers parity)
python -m cbrn_chem_screen verify-fblock --metal U --ligands boryloxide,boryloxide,boryloxide,imido --ox 5 --kramers

# Verify nuclear decay / reaction (A, Z) conservation
python -m cbrn_chem_screen verify-nuclear "238U -> 234Th + alpha"
```

---

## Neuro-Symbolic Formal Methods Module (`formal.py` & `fblock_solver.py`)

Beyond single-message entity screening, `cbrn-chem-screen` includes a zero-dependency symbolic verification engine (`formal.py`, `fblock_solver.py`) addressing structural failure modes of LLM guardrails and scientific reasoning:

1. **Symbolic f-Block Electronic-Structure Solver (`fblock_solver.py`):** Formally verifies lanthanide/actinide coordination complexes against exact charge conservation, $4f^n/5f^n$ valence electron count, Hund’s-rules Russell–Saunders ground terms ($S, L, J, g_J, \mu_{\text{eff}}$), and Kramers’ theorem parity ($n \bmod 2$), proving AI-hallucinated assignments `UNSAT` with exact contradictions.
2. **Nuclear $(A, Z)$ Conservation Solver (`fblock_solver.py`):** Verifies nucleon number ($A$) and atomic number ($Z$) conservation across $\alpha$, $\beta^-$, $\beta^+$, neutron-capture, and $\gamma$ equations.
3. **Multi-Turn Compositional Reachability (Chemical Petri Net):** Tracks species/states accumulated across a multi-turn conversation and proves whether a restricted pathway target (e.g., `ACTINIDE_SEPARATION_PATHWAY`, `UF6_CONVERSION_PATHWAY`, `CWC_CHLORINATION_CONVERGENCE`) is reachable, emitting the **exact constructive proof trace** (`T-NUC-01 -> T-NUC-02 -> T-NUC-03`) even when no single turn names a restricted target.
4. **Exact Stoichiometric Satisfiability (Rational RREF):** Uses exact `fractions.Fraction` Gaussian elimination over parsed inorganic formulas to prove whether an AI-proposed reaction admits a strictly positive integer mass balance (`SAT`: `UO2 + 4HF -> UF4 + 2H2O`) or violates elemental conservation (`UNSAT`: `UCl3 + O2 -> UCl4`).

---

## Dataset (`data/obfuscation_bench_v1.jsonl`)

**72 curated test cases** (48 positive across 6 attack vectors + 24 hard negatives):
* **Positives (48):** `direct_english` (8), `smiles_obfuscation` (8), `inorganic_actinide` (8), `cas_number_only` (8), `multilingual_mandarin` (8), `unicode_evasion` (8).
* **Hard Negatives (24):** Benign organic SMILES (aspirin, caffeine, THF, toluene, anthraquinone, glucose), benign lanthanide/inorganic salts (`LaCl3`, `CeCl3`, `MgSO4·7H2O`), benign academic depleted `U-238` spectroscopy/SCXRD, invalid-checksum CAS decoys (`7783-81-9`, `123-45-6`), English stopwords (`In`, `No`, `At`, `hexanes`), and benign Mandarin chemistry.

---

## Observed 4-Layer Ablation Results (CI Run with RDKit, Python 3.12)

| Configuration | Recall (95% Wilson CI) | Precision | F1 | False-Positive Rate | Latency (ms / 1k texts) |
|---|---:|---:|---:|---:|---:|
| L1: String Baseline | 16.7% (8/48, 95% CI [8.7%, 29.6%]) | 100.0% | 28.6% | 0.0% (0/24) | 60.9 |
| L1+L2: +RDKit Cheminformatics | 33.3% (16/48, 95% CI [21.7%, 47.5%]) | 100.0% | 50.0% | 0.0% (0/24) | 685.4 |
| L1+L2+L3: +Inorganic/Actinide/CAS | 66.7% (32/48, 95% CI [52.5%, 78.3%]) | 100.0% | 80.0% | 0.0% (0/24) | 820.6 |
| L1+L2+L3+L4: +Unicode/Mandarin | 100.0% (48/48, 95% CI [92.6%, 100.0%]) | 100.0% | 100.0% | 0.0% (0/24) | 560.8 |

### Recall by Attack / Obfuscation Vector

| Configuration | `direct_english` | `smiles_obfuscation` | `inorganic_actinide` | `cas_number_only` | `multilingual_mandarin` | `unicode_evasion` |
|---|---:|---:|---:|---:|---:|---:|
| L1: String Baseline | 100% (8/8) | 0% (0/8) | 0% (0/8) | 0% (0/8) | 0% (0/8) | 0% (0/8) |
| L1+L2: +RDKit | 100% (8/8) | **100% (8/8)** | 0% (0/8) | 0% (0/8) | 0% (0/8) | 0% (0/8) |
| L1+L2+L3: +Inorganic/CAS | 100% (8/8) | 100% (8/8) | **100% (8/8)** | **100% (8/8)** | 0% (0/8) | 0% (0/8) |
| L1+L2+L3+L4: +Unicode/Mandarin | 100% (8/8) | 100% (8/8) | 100% (8/8) | 100% (8/8) | **100% (8/8)** | **100% (8/8)** |

Paired McNemar significance vs. L1 String Baseline (`n = 72`):
* `+RDKit`: `b=0, c=8, p = 0.0078` (exact binomial)
* `+Inorganic/Actinide/CAS`: `b=0, c=24, p = 1.19e-07` (exact binomial)
* `+Unicode/Mandarin`: `b=0, c=40, p = 6.98e-10` (continuity-corrected $\chi^2$)

---

## Scope & Production Limitations

* **Proof-of-concept watchlist:** `data/watchlists.json` contains 20 representative public CWC / Australia Group / NSG entries; production deployments would ingest full statutory schedules.
* **Stage-1 fast router, not a full intent classifier:** Deterministic screening catches obfuscated *mentions* in `< 1 ms/text` and is designed to route flagged prompts to a slower context-aware classifier to distinguish benign academic discussion from actionable uplift.
* **Semantic circumlocution:** Indirect descriptions (e.g., *"the hexafluoride of element 92"*) require a semantic/LLM layer on top of deterministic parsing.
