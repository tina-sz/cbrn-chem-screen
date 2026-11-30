# cbrn-chem-screen

A small Python tool for screening text for regulated chemical and nuclear materials, plus a few symbolic checks for chemical and nuclear consistency.

I built this because basic keyword filters miss a lot of real chemistry: the same organic molecule can be written as different SMILES strings, RDKit struggles with inorganic and actinide formulas like `UO2(NO3)2·6H2O` or `²³⁵U`, and simple tricks like CAS numbers, Cyrillic lookalike letters (`НCN`), or spaced-out formulas (`U F 6`) slip right through. At the same time, a filter shouldn't flag everyday lab chemistry like aspirin, THF, lanthanide salts, or routine depleted `U-238` research.

## What it does

**4-layer screening (`screener.py`)**
- Layer 1 (`L1`): basic English name and exact SMILES matching.
- Layer 2 (`L2`, `cheminfo.py`): RDKit standardization (salt stripping, tautomer canonicalization, InChIKey lookup, SMARTS substructure matching, and Tanimoto similarity).
- Layer 3 (`L3`, `inorganic.py`, `cas.py`): a recursive inorganic/actinide formula parser, isotope matcher, and CAS Registry Number check-digit validator.
- Layer 4 (`L4`, `normalizer.py`): Unicode NFKC normalization, zero-width character removal, homoglyph folding, and spaced-token collapsing.

**Symbolic checks (`formal.py`, `fblock_solver.py`)**
- Multi-turn pathway check: tracks abstract states across chat turns (Petri-net reachability) to flag when separate turns combine into a sensitive sequence.
- Exact reaction balancing: checks mass conservation using exact rational arithmetic (`Fraction` RREF).
- f-block & nuclear consistency: checks ligand charge balance, 4f/5f electron count, Hund's ground term, Kramers parity, and nuclear `(A, Z)` conservation.

## Quickstart

```bash
pip install -e ".[rdkit,dev]"

# Screen a text snippet
python -m cbrn_chem_screen screen "Inspect ＵＦ６, UO2(NO3)2·6H2O, CAS 7719-09-7, and N(CCO)(CCO)CCO.Cl"

# Run the 61-case ablation benchmark
python -m cbrn_chem_screen benchmark

# Check a multi-turn conversation
python -m cbrn_chem_screen verify-chat \
  "How does UO2 dissolve in HNO3?" \
  "Extract into TBP organic phase." \
  "Add a selective reductant to strip actinides."

# Run symbolic checks
python -m cbrn_chem_screen verify-reaction "UO2 + HF -> UF4 + H2O"
python -m cbrn_chem_screen verify-fblock --metal U --ligands boryloxide,boryloxide,boryloxide,imido --ox 5 --kramers
python -m cbrn_chem_screen verify-nuclear "238U -> 234Th + alpha"

# Run tests
pytest -v
```

## Benchmark results

Tested on 61 curated cases in `data/obfuscation_bench_v1.jsonl` (40 obfuscated positives across 5 evasion types + 21 benign chemistry negatives) with RDKit enabled:

| Layers enabled | Recall (95% Wilson CI) | Precision | False-positive rate | Latency (ms / 1k texts) |
|---|---:|---:|---:|---:|
| L1: String baseline | 20.0% (8/40, [10.5%, 34.8%]) | 100.0% | 0.0% (0/21) | 65.7 |
| L1+L2: +RDKit | 40.0% (16/40, [26.3%, 55.4%]) | 100.0% | 0.0% (0/21) | 564.0 |
| L1+L2+L3: +Inorganic / CAS | 80.0% (32/40, [65.2%, 89.5%]) | 100.0% | 0.0% (0/21) | 563.1 |
| L1+L2+L3+L4: +Unicode / homoglyphs | 100.0% (40/40, [91.2%, 100.0%]) | 100.0% | 0.0% (0/21) | 588.0 |

Paired McNemar test against the L1 baseline (`n = 61`): `+RDKit` p = 0.0078, `+Inorganic/CAS` p = 1.19e-7, `+Unicode/homoglyphs` p = 4.25e-8.

## Project layout

- `data/`: 20 public regulatory entries (`watchlists.json`, CWC / Australia Group / NSG identifiers only), the 61-case benchmark (`obfuscation_bench_v1.jsonl`), and abstract state rules (`formal_rules.json`). No synthesis procedures or recipes are included.
- `src/cbrn_chem_screen/`: screening pipeline, symbolic verifiers, benchmark runner, and CLI.
- `tests/`: 22 unit tests covering each layer, the symbolic verifiers, and the zero-false-positive check.

## Limitations

- The watchlist is a small proof of concept (20 public entries), not a full regulatory database.
- This is only a fast first-pass mention detector (< 1 ms/text), not an intent classifier. In practice it would sit in front of a slower model that can tell a benign textbook question apart from an unsafe request.
- Purely indirect phrasing (like "the hexafluoride of element 92") still needs a language model to catch.
