"""Parsers for QC tool outputs (fastp, samtools stats, mosdepth, bcftools stats)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def parse_fastp_json(path: str | Path) -> dict[str, float]:
    """Extract headline read metrics from a fastp JSON report."""
    data = json.loads(Path(path).read_text())
    before = data["summary"]["before_filtering"]
    after = data["summary"]["after_filtering"]
    return {
        "reads_before": before["total_reads"],
        "reads_after": after["total_reads"],
        "bases_before": before["total_bases"],
        "bases_after": after["total_bases"],
        "q30_rate_before": before["q30_rate"],
        "q30_rate_after": after["q30_rate"],
        "gc_content": after["gc_content"],
        "mean_read_length_after": after.get("read1_mean_length", float("nan")),
        "duplication_rate": data.get("duplication", {}).get("rate", float("nan")),
        "pass_rate": after["total_reads"] / before["total_reads"] if before["total_reads"] else 0,
    }


def parse_samtools_stats(path: str | Path) -> dict[str, float]:
    """Parse the ``SN`` (summary numbers) section of ``samtools stats`` output."""
    out: dict[str, float] = {}
    with Path(path).open() as fh:
        for line in fh:
            if not line.startswith("SN\t"):
                continue
            _, key, value = line.rstrip("\n").split("\t")[:3]
            key = key.rstrip(":").strip()
            try:
                out[key] = float(value)
            except ValueError:
                continue
    return out


def parse_samtools_insert_sizes(path: str | Path) -> pd.DataFrame:
    """Parse the ``IS`` section (insert size histogram) of ``samtools stats`` output."""
    rows = []
    with Path(path).open() as fh:
        for line in fh:
            if line.startswith("IS\t"):
                parts = line.rstrip("\n").split("\t")
                rows.append((int(parts[1]), int(parts[2])))
    return pd.DataFrame(rows, columns=["insert_size", "pairs"])


def parse_mosdepth_summary(path: str | Path, region: str | None = None) -> dict[str, float]:
    """Return mean depth and length for a contig (or the total row) from mosdepth summary."""
    df = pd.read_csv(path, sep="\t")
    key = region or "total"
    row = df[df["chrom"] == key]
    if row.empty:
        raise ValueError(f"{key!r} not found in {path}")
    r = row.iloc[0]
    return {"length": float(r["length"]), "mean_depth": float(r["mean"]),
            "min": float(r["min"]), "max": float(r["max"])}  # fmt: skip


def parse_mosdepth_dist(path: str | Path, region: str = "total") -> pd.DataFrame:
    """Return the cumulative coverage distribution (fraction of bases at >= depth)."""
    df = pd.read_csv(path, sep="\t", names=["chrom", "depth", "fraction"])
    return df[df["chrom"] == region].sort_values("depth").reset_index(drop=True)


def parse_bcftools_stats(path: str | Path) -> dict[str, float]:
    """Parse the ``SN`` and ``TSTV`` sections of ``bcftools stats`` output."""
    out: dict[str, float] = {}
    with Path(path).open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "SN":
                out[parts[2].rstrip(":").replace("number of ", "")] = float(parts[3])
            elif parts[0] == "TSTV":
                out["ts"], out["tv"], out["ts_tv"] = (
                    float(parts[2]),
                    float(parts[3]),
                    float(parts[4]),
                )
    return out
