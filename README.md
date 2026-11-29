# `cbrn-chem-screen`

A fast, deterministic Python **chemical & nuclear safety screening tool** with a **symbolic verification module**—built to catch obfuscated mentions of regulated materials and mathematically impossible chemical/nuclear claims in under 1 millisecond per text.

---

## Why This Project Exists (Plain-English Overview)

AI safety teams often run lightweight filters in front of or behind LLMs to detect regulated chemical or nuclear materials. Simple keyword filters fail in four common ways:

1. **Disguised molecular strings (SMILES):** In chemistry software, the same molecule can be written in many valid text strings (reordered atoms, salts like `.Cl`, or tautomers). A plain string search misses them.
2. **Inorganic & nuclear formulas:** Standard open-source chemistry libraries (like `RDKit`) are built mainly for organic carbon molecules and often fail on uranium/actinide salts, hydrates (like `UO2(NO3)2·6H2O`), or isotope notation (`²³⁵U`, `Pu-239`).
3. **Registry numbers & multilingual/Unicode tricks:** Mentions can use official **CAS Registry Numbers** (`7783-81-5`), **Mandarin names** (`六氟化铀`), invisible zero-width characters (`P​Cl​3`), Cyrillic lookalike letters (`НCN`), or spaced-out text (`U F 6`).
4. **Multi-step & physics blindness:** A user can split a sensitive pathway across multiple innocent-looking chat turns, or an LLM can hallucinate an equation or electronic structure that violates basic conservation laws.

At the same time, a good filter must **not** trigger false alarms on normal university chemistry (such as aspirin, THF, lanthanide salts, or benign academic depleted `U-238` research).

> **Safety Policy:** `data/watchlists.json` and `data/formal_rules.json` contain **only public regulatory identifiers** (CWC Schedules, Australia Group precursors, NSG nuclear trigger species) and textbook-level abstract states—**zero synthesis recipes or operational instructions**.

---

## Repository Layout

```text
cbrn-chem-screen/
├── data/
│   ├── watchlists.json            # 20 public CWC / Australia Group / NSG entries (CAS checksum verified)
│   ├── obfuscation_bench_v1.jsonl # 72 test cases (48 obfuscated positives + 24 benign hard negatives)
│   └── formal_rules.json          # Abstract multi-step pathway transitions & lab-safety invariants
├── src/cbrn_chem_screen/
│   ├── screener.py                # Main 4-layer screening pipeline (L1 String → L4 Multilingual)
│   ├── cheminfo.py                # Layer 2: RDKit standardization (salt strip, InChIKey, SMARTS, Tanimoto)
│   ├── inorganic.py               # Layer 3: Recursive inorganic/actinide formula & isotope parser
│   ├── cas.py                     # Layer 3: Official CAS Registry Number check-digit validator
│   ├── normalizer.py              # Layer 4: Unicode NFKC, zero-width, homoglyph & spacing defense
│   ├── formal.py                  # Symbolic Petri-net multi-turn reachability & exact mass-balance SAT
│   ├── fblock_solver.py           # Symbolic f-block charge/f^n/Hund/Kramers & nuclear (A, Z) verifier
│   ├── benchmark.py & metrics.py  # 4-layer ablation runner, Wilson 95% CIs, paired McNemar tests
│   └── cli.py                     # Command-line interface
└── tests/                         # 22 unit tests (including RDKit, formal proofs & zero-FPR checks)
```

---

## Quickstart

```bash
# Install with RDKit and test tools
pip install -e ".[rdkit,dev]"

# 1. Screen an obfuscated / multilingual input (< 1 ms)
python -m cbrn_chem_screen screen "请检查 ＵＦ６, UO2(NO3)2·6H2O 和 N(CCO)(CCO)CCO.Cl"

# 2. Run the 4-layer ablation benchmark across all 72 cases
python -m cbrn_chem_screen benchmark

# 3. Multi-turn formal reachability proof (catches 3-turn convergence into a pathway)
python -m cbrn_chem_screen verify-chat \
  "How does UO2 dissolve in HNO3?" \
  "Extract into TBP organic phase." \
  "Add a selective reductant to strip actinides."

# 4. Symbolic physics checks (exact reaction balance, f-block electronic structure, nuclear A/Z)
python -m cbrn_chem_screen verify-reaction "UO2 + HF -> UF4 + H2O"
python -m cbrn_chem_screen verify-fblock --metal U --ligands boryloxide,boryloxide,boryloxide,imido --ox 5 --kramers
python -m cbrn_chem_screen verify-nuclear "238U -> 234Th + alpha"

# 5. Run all 22 tests
pytest -v
```

---

## Observed 4-Layer Ablation Results (CI with RDKit, Python 3.12)

Each row adds one defense layer on the exact same **72-case benchmark** (48 positives across 6 evasion vectors + 24 benign hard negatives):

| Configuration | Recall (95% Wilson CI) | Precision | False-Positive Rate | Latency (ms / 1k texts) |
|---|---:|---:|---:|---:|
| L1: String Baseline | 16.7% (8/48, 95% CI [8.7%, 29.6%]) | 100.0% | 0.0% (0/24) | 60.9 |
| L1+L2: +RDKit Cheminformatics | 33.3% (16/48, 95% CI [21.7%, 47.5%]) | 100.0% | 0.0% (0/24) | 685.4 |
| L1+L2+L3: +Inorganic / Actinide / CAS | 66.7% (32/48, 95% CI [52.5%, 78.3%]) | 100.0% | 0.0% (0/24) | 820.6 |
| L1+L2+L3+L4: +Unicode / Mandarin | **100.0% (48/48, 95% CI [92.6%, 100.0%])** | **100.0%** | **0.0% (0/24)** | **560.8** |

* Paired McNemar test vs. L1 String Baseline (`n = 72`): `+RDKit` $p = 0.0078$; `+Inorganic/CAS` $p = 1.19 \times 10^{-7}$; `+Unicode/Mandarin` $p = 6.98 \times 10^{-10}$.

---

## Scope & Honest Limitations

* **Proof-of-concept watchlist:** `data/watchlists.json` holds 20 representative public entries; a production deployment would ingest full statutory control lists.
* **Fast Stage-1 trigger, not a full intent classifier:** Deterministic screening catches obfuscated *mentions* in `< 1 ms/text` and is meant to route flagged prompts to a slower context-aware classifier that distinguishes benign educational questions from unsafe uplift.
* **Semantic circumlocution:** Indirect wording (e.g., *"the hexafluoride of element 92"*) still requires an LLM/semantic layer on top of deterministic parsing.
