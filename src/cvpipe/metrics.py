"""Benchmark metric calculations and hap.py output parsing."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class Counts:
    """Confusion counts for a comparison against a truth set.

    ``tp_truth`` and ``tp_query`` differ for hap.py because a single truth variant may be
    represented by several query records (and vice versa); recall uses truth-side counts and
    precision uses query-side counts, following the GA4GH benchmarking definitions.
    """

    tp_truth: int
    fn: int
    tp_query: int
    fp: int

    @property
    def recall(self) -> float:
        """TP / (TP + FN) on the truth side; NaN when there is no truth variant."""
        denom = self.tp_truth + self.fn
        return self.tp_truth / denom if denom else float("nan")

    @property
    def precision(self) -> float:
        """TP / (TP + FP) on the query side; NaN when nothing was called."""
        denom = self.tp_query + self.fp
        return self.tp_query / denom if denom else float("nan")

    @property
    def f1(self) -> float:
        """Harmonic mean of precision and recall."""
        return f1_score(self.precision, self.recall)


def f1_score(precision: float, recall: float) -> float:
    """Return the F1 score, or NaN if either input is NaN or both are zero.

    >>> round(f1_score(0.9, 0.8), 4)
    0.8471
    """
    if precision != precision or recall != recall:  # NaN check without numpy
        return float("nan")
    if precision + recall == 0:
        return 0.0
    return 2 * precision * recall / (precision + recall)


SUMMARY_COLUMNS = {
    "Type": "type",
    "Filter": "filter",
    "TRUTH.TOTAL": "truth_total",
    "TRUTH.TP": "tp",
    "TRUTH.FN": "fn",
    "QUERY.TOTAL": "query_total",
    "QUERY.FP": "fp",
    "QUERY.UNK": "query_unk",
    "FP.gt": "fp_gt",
    "FP.al": "fp_al",
    "METRIC.Recall": "recall",
    "METRIC.Precision": "precision",
    "METRIC.F1_Score": "f1",
}


def load_happy_summary(path: str | Path, caller: str | None = None) -> pd.DataFrame:
    """Load a hap.py ``*.summary.csv`` into a tidy frame with lower-case column names."""
    df = pd.read_csv(path)
    missing = set(SUMMARY_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"{path} is not a hap.py summary (missing {sorted(missing)})")
    df = df[list(SUMMARY_COLUMNS)].rename(columns=SUMMARY_COLUMNS)
    if caller is not None:
        df.insert(0, "caller", caller)
    return df


def load_happy_extended(
    path: str | Path,
    caller: str | None = None,
    filt: str = "PASS",
) -> pd.DataFrame:
    """Load per-stratification rows from a hap.py ``*.extended.csv``.

    Only whole-subset rows are kept (``Subtype == '*'`` and ``Genotype == '*'``).
    """
    df = pd.read_csv(path, low_memory=False)
    keep = (df["Subtype"] == "*") & (df["Genotype"] == "*") & (df["Filter"] == filt)
    df = df.loc[keep, ["Type", "Subset", "TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.FP",
                       "METRIC.Recall", "METRIC.Precision", "METRIC.F1_Score"]]  # fmt: skip
    df.columns = ["type", "subset", "truth_total", "tp", "fn", "fp", "recall", "precision", "f1"]
    if caller is not None:
        df.insert(0, "caller", caller)
    return df.reset_index(drop=True)


def headline_table(summaries: pd.DataFrame, filt: str = "PASS") -> pd.DataFrame:
    """Return the compact caller x type table used in the README and report."""
    cols = ["caller", "type", "truth_total", "tp", "fn", "fp", "recall", "precision", "f1"]
    out = summaries.loc[summaries["filter"] == filt, cols].copy()
    return out.sort_values(["type", "caller"]).reset_index(drop=True)
