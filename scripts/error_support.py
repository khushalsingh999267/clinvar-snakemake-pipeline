"""Evidence for the FP/FN hypotheses in docs/RESULTS.md, computed from a finished full run.

1. Read depth at missed SNVs vs correctly called SNVs outside the GIAB difficult regions
   (`samtools depth` on the pipeline BAM, MAPQ>=20, BQ>=20).
2. Alt-read support for false-positive vs true-positive indels outside the difficult regions,
   per caller (FORMAT/AD from the caller's own VCF).

Usage (from the repo root, in the `cvsm` env):
    python scripts/error_support.py --results results --resources resources --caller gatk
Writes TSVs to <results>/benchmark/support/ and prints them.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cvpipe.intervals import IntervalIndex  # noqa: E402
from cvpipe.vcf import iter_vcf  # noqa: E402


def _pass(filters: tuple[str, ...]) -> bool:
    return all(f in ("PASS", ".", "") for f in filters)


def snv_depth(results: Path, easy: IntervalIndex, caller: str, tp_every: int) -> pd.DataFrame:
    """Depth at FN SNVs (by kind) and at every Nth TP SNV, outside difficult regions."""
    err = pd.read_csv(results / f"benchmark/{caller}/errors.tsv", sep="\t")
    err = err[(err["side"] == "TRUTH") & (err["type"] == "SNP")]
    sites = [
        (r.chrom, int(r.pos), r.kind) for r in err.itertuples() if easy.contains(r.chrom, r.pos)
    ]
    n_tp = 0
    for rec in iter_vcf(results / f"benchmark/{caller}/happy.vcf.gz"):
        t = rec.samples.get("TRUTH", {})
        if t.get("BD") == "TP" and t.get("BVT") == "SNP" and easy.contains(rec.chrom, rec.pos):
            n_tp += 1
            if n_tp % tp_every == 0:
                sites.append((rec.chrom, rec.pos, "TP"))
    s = pd.DataFrame(sites, columns=["chrom", "pos", "kind"]).drop_duplicates(["chrom", "pos"])
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as bed:
        for c, p in s[["chrom", "pos"]].itertuples(index=False):
            bed.write(f"{c}\t{p - 1}\t{p}\n")
    out = subprocess.run(
        ["samtools", "depth", "-a", "-q", "20", "-Q", "20", "-b", bed.name,
         str(results / "align/HG002.bam")],
        check=True, capture_output=True, text=True,
    ).stdout  # fmt: skip
    Path(bed.name).unlink()
    d = pd.DataFrame([ln.split("\t") for ln in out.splitlines()], columns=["chrom", "pos", "dp"])
    d = d.astype({"pos": int, "dp": int})
    m = s.merge(d, on=["chrom", "pos"], how="left").fillna({"dp": 0})
    g = m.groupby("kind")["dp"]
    return (
        pd.DataFrame(
            {
                "n": g.size(),
                "median_depth": g.median(),
                "pct_depth_lt6": g.apply(lambda x: 100 * (x < 6).mean()),
            }
        )
        .round(1)
        .reset_index()
    )


def indel_support(results: Path, easy: IntervalIndex, caller: str) -> pd.DataFrame:
    """Alt-read count and VAF for PASS FP vs TP indels outside difficult regions."""
    label: dict[int, str] = {}
    for rec in iter_vcf(results / f"benchmark/{caller}/happy.vcf.gz"):
        q = rec.samples.get("QUERY", {})
        keep = q.get("BVT") == "INDEL" and q.get("BD") in ("TP", "FP") and _pass(rec.filters)
        if keep and easy.contains(rec.chrom, rec.pos):
            label.setdefault(rec.pos, q["BD"])
    rows = []
    for rec in iter_vcf(results / f"calls/{caller}/HG002.vcf.gz"):
        lab = label.get(rec.pos)
        if lab is None or len(rec.ref) == len(rec.alt):
            continue
        smp = next(iter(rec.samples.values()))
        ad = [int(x) for x in smp.get("AD", "").split(",") if x.isdigit()]
        if len(ad) < 2:
            continue
        rows.append({"decision": lab, "alt": ad[1], "vaf": ad[1] / max(1, sum(ad))})
    d = pd.DataFrame(rows)
    g = d.groupby("decision")
    res = (
        pd.DataFrame(
            {
                "n": g.size(),
                "median_alt_reads": g["alt"].median(),
                "pct_alt_le2": g["alt"].apply(lambda x: 100 * (x <= 2).mean()),
                "median_vaf": g["vaf"].median(),
            }
        )
        .round(2)
        .reset_index()
    )
    res.insert(0, "caller", caller)
    return res


def main() -> None:
    """Compute and write both evidence tables."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default="results", type=Path)
    ap.add_argument("--resources", default="resources", type=Path)
    ap.add_argument("--caller", default="gatk", help="caller for the SNV depth analysis")
    ap.add_argument("--callers", nargs="+", default=["gatk", "bcftools"])
    ap.add_argument("--tp-every", type=int, default=20, help="sample every Nth TP SNV")
    a = ap.parse_args()
    easy = IntervalIndex.from_bed(a.resources / "strata/not_in_all_difficult.bed")
    out = a.results / "benchmark/support"
    out.mkdir(parents=True, exist_ok=True)
    depth = snv_depth(a.results, easy, a.caller, a.tp_every)
    depth.to_csv(out / f"snv_depth_{a.caller}.tsv", sep="\t", index=False)
    support = pd.concat([indel_support(a.results, easy, c) for c in a.callers])
    support.to_csv(out / "indel_support.tsv", sep="\t", index=False)
    print(depth.to_string(index=False))
    print()
    print(support.to_string(index=False))


if __name__ == "__main__":
    main()
