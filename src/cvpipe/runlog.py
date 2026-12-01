"""Aggregate Snakemake ``benchmark:`` files into a per-rule resource table."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def load_benchmarks(bench_dir: str | Path) -> pd.DataFrame:
    """Read every Snakemake benchmark TSV under ``bench_dir``.

    Each file holds one row with ``s`` (wall seconds), ``max_rss`` (MB) and I/O counters.
    The rule name is taken from the file's parent directory and the job from its stem.
    """
    rows = []
    for f in sorted(Path(bench_dir).rglob("*.tsv")):
        df = pd.read_csv(f, sep="\t")
        if df.empty:
            continue
        r = df.iloc[0]
        rows.append(
            {
                "rule": f.parent.name,
                "job": f.stem,
                "wall_s": float(r["s"]),
                "max_rss_mb": pd.to_numeric(r.get("max_rss"), errors="coerce"),
                "cpu_time_s": pd.to_numeric(r.get("cpu_time"), errors="coerce"),
            }
        )
    return pd.DataFrame(rows, columns=["rule", "job", "wall_s", "max_rss_mb", "cpu_time_s"])


def summarise_by_rule(bench: pd.DataFrame) -> pd.DataFrame:
    """Sum wall/CPU time and take peak RSS per rule, sorted by total wall time."""
    if bench.empty:
        return bench
    g = bench.groupby("rule").agg(
        jobs=("job", "count"),
        wall_s_sum=("wall_s", "sum"),
        wall_s_max=("wall_s", "max"),
        cpu_s_sum=("cpu_time_s", "sum"),
        peak_rss_mb=("max_rss_mb", "max"),
    )
    return g.sort_values("wall_s_sum", ascending=False).reset_index()
