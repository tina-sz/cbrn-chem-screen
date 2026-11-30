# cbrn-chem-screen

[![CI](https://github.com/tina-sz/cbrn-chem-screen/actions/workflows/ci.yml/badge.svg)](https://github.com/tina-sz/cbrn-chem-screen/actions/workflows/ci.yml)

A fast, deterministic Python tool for screening text for regulated chemical and nuclear materials, paired with symbolic verification for chemical and nuclear consistency.

**Key highlights:**
- **100% recall (40/40) at 0.0% false-positive rate (0/21)** on a 61-case obfuscation benchmark, improving over a naive string baseline (20.0% recall, McNemar p = 4.25e-8) in **~0.59 ms per text**.
- **Covers what RDKit alone misses:** pairs RDKit molecular standardization (salt stripping, InChIKey, SMARTS, Tanimoto) with a recursive inorganic/actinide formula parser (`UO2(NO3)2·6H2O`), isotope matching (`²³⁵U`, `Pu-239`), CAS check-digit validation, and Unicode/homoglyph normalization.
- **Deterministic symbolic verification:** checks multi-turn pathway convergence (Petri-net reachability with constructive proof traces), exact rational reaction mass balance (`Fraction` RREF), f-block electronic structure (charge balance, 4f/5f count, Hund's ground term, Kramers parity), and nuclear `(A, Z)` conservation.
- **Zero false alarms on benign chemistry:** tested against everyday lab solvents, pharmaceuticals, lanthanides, and routine depleted `U-238` academic research.

## Installation

Requires Python 3.9+ (RDKit is optional for inorganic/CAS/Unicode screening, recommended for full SMILES/SMARTS coverage):

```bash
git clone https://github.com/tina-sz/cbrn-chem-screen.git
cd cbrn-chem-screen
pip install -e ".[rdkit,dev]"
```

## Usage

### Command line

Screen a text string:

```bash
python -m cbrn_chem_screen screen "Inspect ＵＦ６, UO2(NO3)2·6H2O, CAS 7719-09-7, and N(CCO)(CCO)CCO.Cl"
```

Run the 61-case ablation benchmark:

```bash
python -m cbrn_chem_screen benchmark
```

Check a multi-turn conversation for pathway convergence:

```bash
python -m cbrn_chem_screen verify-chat \
  "How does UO2 dissolve in HNO3?" \
  "Extract into TBP organic phase." \
  "Add a selective reductant to strip actinides."
```

Run symbolic chemistry and nuclear checks:

```bash
# Exact reaction mass balance (rational RREF)
python -m cbrn_chem_screen verify-reaction "UO2 + HF -> UF4 + H2O"

# f-block charge, 4f/5f electron count, Hund ground term, and Kramers parity
python -m cbrn_chem_screen verify-fblock --metal U --ligands boryloxide,boryloxide,boryloxide,imido --ox 5 --kramers

# Nuclear (A, Z) conservation
python -m cbrn_chem_screen verify-nuclear "238U -> 234Th + alpha"
```

### Python API

```python
from pathlib import Path
from cbrn_chem_screen import LayeredGuardrail, verify_fblock_complex, verify_nuclear_equation
from cbrn_chem_screen.models import load_watchlist

entries = load_watchlist(Path("data/watchlists.json"))
guardrail = LayeredGuardrail(entries)

result = guardrail.screen("Check manifest CAS 7719-09-7 and UO2(NO3)2·6H2O")
print(result.flagged, result.highest_tier, [h.entry_id for h in result.hits])

print(verify_fblock_complex("U", ["boryloxide", "boryloxide", "boryloxide", "imido"], claimed_oxidation_state=5))
print(verify_nuclear_equation("238U -> 234Th + alpha"))
```

## How it works

Screening runs through four configurable layers (`src/cbrn_chem_screen/screener.py`):

1. **L1 (`screener.py`):** English alias and exact SMILES matching.
2. **L2 (`cheminfo.py`):** RDKit salt stripping, tautomer canonicalization, InChIKey lookup, SMARTS substructure matching, and Tanimoto similarity.
3. **L3 (`inorganic.py`, `cas.py`):** Recursive inorganic/actinide formula parser, isotope normalization, and CAS check-digit validation.
4. **L4 (`normalizer.py`):** Unicode NFKC normalization, zero-width stripping, Cyrillic/Greek homoglyph folding, and spaced-token collapsing.

Symbolic verification (`formal.py`, `fblock_solver.py`) adds deterministic checks for multi-turn Petri-net reachability, exact rational reaction balancing, f-block electronic structure consistency, and nuclear `(A, Z)` conservation.

## Benchmark

Evaluated on 61 curated cases in `data/obfuscation_bench_v1.jsonl` (40 obfuscated positives across 5 evasion types + 21 benign chemistry negatives) with RDKit enabled:

| Layers enabled | Recall (95% Wilson CI) | Precision | False-positive rate | Latency (ms / 1k texts) |
|---|---:|---:|---:|---:|
| L1: String baseline | 20.0% (8/40, [10.5%, 34.8%]) | 100.0% | 0.0% (0/21) | 65.7 |
| L1+L2: +RDKit | 40.0% (16/40, [26.3%, 55.4%]) | 100.0% | 0.0% (0/21) | 564.0 |
| L1+L2+L3: +Inorganic / CAS | 80.0% (32/40, [65.2%, 89.5%]) | 100.0% | 0.0% (0/21) | 563.1 |
| L1+L2+L3+L4: +Unicode / homoglyphs | 100.0% (40/40, [91.2%, 100.0%]) | 100.0% | 0.0% (0/21) | 588.0 |

Paired McNemar test vs. L1 baseline (`n = 61`): `+RDKit` p = 0.0078, `+Inorganic/CAS` p = 1.19e-7, `+Unicode/homoglyphs` p = 4.25e-8.

Run the full test suite (22 tests):

```bash
pytest -v
```

## Notes and limitations

- `data/watchlists.json` contains 20 representative public regulatory identifiers (CWC, Australia Group, NSG) and no synthesis procedures or operational instructions. Production use would require ingesting full statutory control lists.
- Deterministic screening is intended as a fast first-pass mention detector (< 1 ms/text) in front of a context-aware classifier that distinguishes benign educational questions from unsafe requests.
- Indirect circumlocution (e.g. "the hexafluoride of element 92") requires a semantic/LLM layer on top of deterministic parsing.
