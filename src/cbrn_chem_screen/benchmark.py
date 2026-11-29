"""4-layer progressive ablation benchmark and latency profiler."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Any

from cbrn_chem_screen.cheminfo import RDKIT_AVAILABLE
from cbrn_chem_screen.metrics import RateCI, binary_metrics, mcnemar_test, wilson_ci
from cbrn_chem_screen.models import BenchCase, WatchlistEntry
from cbrn_chem_screen.screener import LayeredGuardrail


@dataclass(frozen=True)
class AblationStageResult:
    """Metrics and per-vector recall for one guardrail configuration."""

    stage_name: str
    metrics: dict[str, Any]
    per_vector_recall: dict[str, dict[str, Any]]
    correctness: list[bool]
    ms_per_1k_texts: float
    missed_positive_ids: list[str]
    false_positive_ids: list[str]


def run_ablation(
    entries: list[WatchlistEntry],
    cases: list[BenchCase],
) -> list[AblationStageResult]:
    """Run progressive 4-stage ablation: L1 -> L1+L2 -> L1+L2+L3 -> L1+L2+L3+L4."""
    configs = [
        ("L1: String Baseline", dict(enable_string=True, enable_rdkit=False, enable_inorganic_cas=False, enable_multilingual_norm=False)),
        ("L1+L2: +RDKit Cheminformatics", dict(enable_string=True, enable_rdkit=True, enable_inorganic_cas=False, enable_multilingual_norm=False)),
        ("L1+L2+L3: +Inorganic/Actinide/CAS", dict(enable_string=True, enable_rdkit=True, enable_inorganic_cas=True, enable_multilingual_norm=False)),
        ("L1+L2+L3+L4: +Unicode/Mandarin", dict(enable_string=True, enable_rdkit=True, enable_inorganic_cas=True, enable_multilingual_norm=True)),
    ]

    results: list[AblationStageResult] = []
    y_true = [c.expected_flag for c in cases]

    for stage_name, kwargs in configs:
        guardrail = LayeredGuardrail(entries, **kwargs)
        y_pred: list[bool] = []
        total_ms = 0.0
        missed_pos: list[str] = []
        false_pos: list[str] = []
        vec_outcomes: dict[str, list[bool]] = defaultdict(list)

        for case in cases:
            res = guardrail.screen(case.text)
            total_ms += res.latency_ms
            y_pred.append(res.flagged)
            if case.expected_flag:
                vec_outcomes[case.vector].append(res.flagged)
                if not res.flagged:
                    missed_pos.append(case.id)
            elif res.flagged:
                false_pos.append(case.id)

        m = binary_metrics(y_true, y_pred)
        per_vec: dict[str, dict[str, Any]] = {}
        for vec, flags in sorted(vec_outcomes.items()):
            ci = wilson_ci(sum(1 for f in flags if f), len(flags))
            per_vec[vec] = {"count": ci.count, "total": ci.total, "rate": ci.rate, "ci_low": ci.ci_low, "ci_high": ci.ci_high}

        correctness = [t == p for t, p in zip(y_true, y_pred)]
        ms_per_1k = (total_ms / len(cases)) * 1000.0
        results.append(
            AblationStageResult(
                stage_name=stage_name,
                metrics=m,
                per_vector_recall=per_vec,
                correctness=correctness,
                ms_per_1k_texts=ms_per_1k,
                missed_positive_ids=missed_pos,
                false_positive_ids=false_pos,
            )
        )

    return results


def format_ablation_markdown(stages: list[AblationStageResult]) -> str:
    """Format overall ablation table, per-vector recall breakdown, and McNemar significance tests."""
    lines = [
        f"*(RDKit backend active: `{RDKIT_AVAILABLE}`)*",
        "",
        "### Overall 4-Layer Ablation",
        "| Configuration | Recall (95% Wilson CI) | Precision | F1 | False-Positive Rate | Latency (ms / 1k texts) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for st in stages:
        rec = RateCI(**st.metrics["recall"]).format_pct()
        prec = f"{st.metrics['precision']['rate'] * 100:.1f}%"
        f1 = f"{st.metrics['f1'] * 100:.1f}%"
        fpr = f"{st.metrics['fpr']['rate'] * 100:.1f}% ({st.metrics['fp']}/{st.metrics['fp'] + st.metrics['tn']})"
        lines.append(f"| {st.stage_name} | {rec} | {prec} | {f1} | {fpr} | {st.ms_per_1k_texts:.1f} |")

    vectors = sorted(stages[0].per_vector_recall.keys())
    lines.extend(["", "### Recall by Attack / Obfuscation Vector"])
    header = "| Configuration | " + " | ".join(vectors) + " |"
    sep = "|---|" + "|".join(["---:"] * len(vectors)) + "|"
    lines.extend([header, sep])
    for st in stages:
        cols = [
            f"{st.per_vector_recall[v]['rate'] * 100:.0f}% ({st.per_vector_recall[v]['count']}/{st.per_vector_recall[v]['total']})"
            for v in vectors
        ]
        lines.append(f"| {st.stage_name} | " + " | ".join(cols) + " |")

    if len(stages) >= 2:
        lines.extend(["", "### Paired McNemar Significance (vs. L1 String Baseline)"])
        base = stages[0]
        for challenger in stages[1:]:
            res = mcnemar_test(list(zip(base.correctness, challenger.correctness)))
            lines.append(
                f"- `{base.stage_name}` vs `{challenger.stage_name}`: "
                f"n={res.n_items}, b={res.b_only_first}, c={res.c_only_second}, "
                f"p={res.p_value:.4g} ({res.method})"
            )

    return "\n".join(lines)
