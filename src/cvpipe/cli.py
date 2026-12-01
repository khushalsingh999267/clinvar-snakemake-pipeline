"""Command-line entry points used by the Snakemake rules (``python -m cvpipe.cli ...``)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from cvpipe.errors import collect_errors, summarise_errors
from cvpipe.intervals import IntervalIndex
from cvpipe.prioritise import Thresholds, prioritise
from cvpipe.runlog import load_benchmarks, summarise_by_rule
from cvpipe.vcf import annotated_vcf_to_frame


def _kv(items: list[str]) -> dict[str, str]:
    out = {}
    for item in items:
        key, sep, value = item.partition("=")
        if not sep:
            raise argparse.ArgumentTypeError(f"expected NAME=PATH, got {item!r}")
        out[key] = value
    return out


def cmd_table(a: argparse.Namespace) -> None:
    """Flatten an annotated VCF to TSV."""
    df = annotated_vcf_to_frame(a.vcf, sample=a.sample, af_field=a.af_field)
    df.to_csv(a.out, sep="\t", index=False)


def cmd_prioritise(a: argparse.Namespace) -> None:
    """Apply the rule-based prioritisation to a variant table."""
    text_cols = ["clnsig", "clnrevstat", "clndn", "clnid", "gene", "effect", "hgvs_c", "hgvs_p"]
    df = pd.read_csv(a.variants, sep="\t", dtype=dict.fromkeys(text_cols, str))
    df[text_cols] = df[text_cols].fillna("")
    thresholds = Thresholds.from_dict(json.loads(a.thresholds) if a.thresholds else None)
    out = prioritise(df, thresholds)
    out.to_csv(a.out, sep="\t", index=False)


def cmd_errors(a: argparse.Namespace) -> None:
    """Tabulate FP/FN calls from a hap.py VCF with stratification membership."""
    strata_paths = _kv(a.strata or [])
    strata = {name: IntervalIndex.from_bed(p) for name, p in strata_paths.items()}
    conf = IntervalIndex.from_bed(a.conf_bed)
    conf_bp = conf.total_bp()
    baselines = {n: idx.overlap_bp(conf) / conf_bp for n, idx in strata.items()} if conf_bp else {}
    errors = collect_errors(a.happy_vcf, strata)
    prefix = Path(a.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    errors.to_csv(f"{prefix}.tsv", sep="\t", index=False)
    for name, table in summarise_errors(errors, list(strata), baselines).items():
        table.to_csv(f"{prefix}.{name}.tsv", sep="\t", index=False)


def cmd_runlog(a: argparse.Namespace) -> None:
    """Summarise Snakemake benchmark files per rule."""
    bench = load_benchmarks(a.bench_dir)
    summarise_by_rule(bench).to_csv(a.out, sep="\t", index=False)


def build_parser() -> argparse.ArgumentParser:
    """Create the argument parser."""
    p = argparse.ArgumentParser(prog="cvpipe", description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)

    t = sub.add_parser("table", help="annotated VCF -> TSV")
    t.add_argument("--vcf", required=True)
    t.add_argument("--sample")
    t.add_argument("--af-field", default="gnomAD_AF")
    t.add_argument("--out", required=True)
    t.set_defaults(func=cmd_table)

    pr = sub.add_parser("prioritise", help="rule-based ACMG-style triage")
    pr.add_argument("--variants", required=True)
    pr.add_argument("--thresholds", help="JSON object of threshold overrides")
    pr.add_argument("--out", required=True)
    pr.set_defaults(func=cmd_prioritise)

    e = sub.add_parser("errors", help="FP/FN analysis of a hap.py VCF")
    e.add_argument("--happy-vcf", required=True)
    e.add_argument("--conf-bed", required=True)
    e.add_argument("--strata", nargs="*", help="NAME=BED pairs")
    e.add_argument("--out-prefix", required=True)
    e.set_defaults(func=cmd_errors)

    r = sub.add_parser("runlog", help="summarise Snakemake benchmarks")
    r.add_argument("--bench-dir", required=True)
    r.add_argument("--out", required=True)
    r.set_defaults(func=cmd_runlog)
    return p


def main(argv: list[str] | None = None) -> None:
    """Run the CLI."""
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
