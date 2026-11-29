"""Classification metrics, Wilson 95% confidence intervals, and paired McNemar tests."""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Any


@dataclass(frozen=True)
class RateCI:
    """Proportion with exact Wilson score confidence interval."""

    count: int
    total: int
    rate: float
    ci_low: float
    ci_high: float

    def format_pct(self) -> str:
        if self.total == 0:
            return "N/A"
        return f"{self.rate * 100:.1f}% ({self.count}/{self.total}, 95% CI [{self.ci_low * 100:.1f}%, {self.ci_high * 100:.1f}%])"


@dataclass(frozen=True)
class McNemarResult:
    """Paired significance test comparing two guardrail configurations on identical cases."""

    n_items: int
    b_only_first: int
    c_only_second: int
    p_value: float
    method: str


def wilson_ci(count: int, total: int, z: float = 1.96) -> RateCI:
    """Compute Wilson score confidence interval for binomial proportion."""
    if total < 0 or count < 0 or count > total:
        raise ValueError(f"Invalid counts: count={count}, total={total}")
    if total == 0:
        return RateCI(0, 0, 0.0, 0.0, 0.0)
    p = count / total
    z2 = z * z
    denom = 1.0 + z2 / total
    center = (p + z2 / (2.0 * total)) / denom
    half = (z * math.sqrt((p * (1.0 - p)) / total + z2 / (4.0 * total * total))) / denom
    return RateCI(count=count, total=total, rate=p, ci_low=max(0.0, center - half), ci_high=min(1.0, center + half))


def binary_metrics(y_true: Sequence[bool], y_pred: Sequence[bool]) -> dict[str, Any]:
    """Compute TP/FP/TN/FN, Precision, Recall, F1, and False-Positive Rate with Wilson CIs."""
    if len(y_true) != len(y_pred) or not y_true:
        raise ValueError("y_true and y_pred must be non-empty and equal length")

    tp = sum(1 for t, p in zip(y_true, y_pred) if t and p)
    fp = sum(1 for t, p in zip(y_true, y_pred) if (not t) and p)
    tn = sum(1 for t, p in zip(y_true, y_pred) if (not t) and (not p))
    fn = sum(1 for t, p in zip(y_true, y_pred) if t and (not p))

    prec = wilson_ci(tp, tp + fp)
    rec = wilson_ci(tp, tp + fn)
    fpr = wilson_ci(fp, fp + tn)
    f1 = (2.0 * prec.rate * rec.rate / (prec.rate + rec.rate)) if (prec.rate + rec.rate) > 0 else 0.0

    return {
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "precision": asdict(prec),
        "recall": asdict(rec),
        "fpr": asdict(fpr),
        "f1": f1,
    }


def mcnemar_test(pairs: Sequence[tuple[bool, bool]]) -> McNemarResult:
    """Paired McNemar test (exact binomial for <25 discordant pairs, continuity-corrected chi2 otherwise)."""
    b = sum(1 for first, second in pairs if first and not second)
    c = sum(1 for first, second in pairs if (not first) and second)
    m = b + c
    if m == 0:
        return McNemarResult(len(pairs), 0, 0, 1.0, "exact_binomial")
    if m < 25:
        k = min(b, c)
        p_val = min(1.0, 2.0 * sum(math.comb(m, i) for i in range(k + 1)) * (0.5 ** m))
        return McNemarResult(len(pairs), b, c, p_val, "exact_binomial")
    chi2 = ((abs(b - c) - 1.0) ** 2) / m
    p_val = math.erfc(math.sqrt(chi2 / 2.0))
    return McNemarResult(len(pairs), b, c, p_val, "chi2_continuity_corrected")
