"""Assemble the self-contained HTML report from pipeline outputs."""

from __future__ import annotations

import datetime as dt
import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
from jinja2 import Environment, PackageLoader, select_autoescape

from cvpipe import plots
from cvpipe.errors import benchmark_status
from cvpipe.metrics import headline_table, load_happy_extended, load_happy_summary
from cvpipe.prioritise import TIER_LABELS
from cvpipe.qc import (
    parse_bcftools_stats,
    parse_fastp_json,
    parse_mosdepth_dist,
    parse_mosdepth_summary,
    parse_samtools_insert_sizes,
    parse_samtools_stats,
)


@dataclass
class CallerInputs:
    """Per-caller files consumed by the report."""

    happy_summary: str
    happy_extended: str
    variants: str
    bcftools_stats: str
    errors_prefix: str


@dataclass
class ReportInputs:
    """Everything the report needs; built from the Snakemake rule's inputs."""

    sample: str
    region: str
    primary_caller: str
    fastp_json: str
    samtools_stats: str
    mosdepth_summary: str
    mosdepth_dist: str
    prioritised: str
    callers: dict[str, CallerInputs]
    env_dir: str
    settings: dict[str, str] = field(default_factory=dict)
    primary_happy_vcf: str | None = None


def pinned_versions(env_dir: str | Path) -> pd.DataFrame:
    """Read ``name=version`` pins from the conda environment YAML files."""
    rows = []
    for f in sorted(Path(env_dir).glob("*.yaml")):
        for line in f.read_text().splitlines():
            m = re.match(r"^\s*-\s*([A-Za-z0-9_.\-]+)\s*==?\s*([^\s#]+)", line)
            if m:
                rows.append({"env": f.stem, "package": m.group(1), "version": m.group(2)})
    return pd.DataFrame(rows, columns=["env", "package", "version"])


def _fmt(df: pd.DataFrame, pct: tuple[str, ...] = (), dec: int = 4) -> str:
    """Render a DataFrame as an HTML table with light number formatting."""
    if df.empty:
        return "<p class='muted'>No rows.</p>"
    d = df.copy()
    for col in d.columns:
        if col in pct:
            d[col] = d[col].map(lambda v: "" if pd.isna(v) else f"{100 * v:.2f}%")
        elif pd.api.types.is_float_dtype(d[col]):
            d[col] = d[col].map(lambda v: "" if pd.isna(v) else f"{v:.{dec}f}")
        elif pd.api.types.is_integer_dtype(d[col]):
            d[col] = d[col].map(lambda v: f"{v:,}")
    return d.to_html(index=False, classes="tbl", border=0, escape=True)


def build_context(inp: ReportInputs) -> dict[str, object]:
    """Load all inputs and compute the tables and figures for the template."""
    fastp = parse_fastp_json(inp.fastp_json)
    sstats = parse_samtools_stats(inp.samtools_stats)
    cov = parse_mosdepth_summary(inp.mosdepth_summary, inp.region.split(":")[0])
    dist = parse_mosdepth_dist(inp.mosdepth_dist, "total")
    isz = parse_samtools_insert_sizes(inp.samtools_stats)

    mapped = sstats.get("reads mapped", 0.0)
    total = sstats.get("raw total sequences", 0.0) or 1.0
    align = pd.DataFrame(
        [
            ("Read pairs after trimming", f"{fastp['reads_after'] / 2:,.0f}"),
            ("Q30 bases (after trimming)", f"{100 * fastp['q30_rate_after']:.2f}%"),
            ("Reads passing fastp", f"{100 * fastp['pass_rate']:.2f}%"),
            ("Mapped reads", f"{100 * mapped / total:.2f}%"),
            ("Properly paired", f"{100 * sstats.get('reads properly paired', 0) / total:.2f}%"),
            ("Duplicate reads", f"{100 * sstats.get('reads duplicated', 0) / total:.2f}%"),
            ("Mismatch rate", f"{100 * sstats.get('error rate', 0):.3f}%"),
            ("Mean insert size", f"{sstats.get('insert size average', 0):.0f} bp"),
            ("Mean depth", f"{cov['mean_depth']:.1f}x"),
            ("Bases ≥ 10x", f"{100 * _frac_at(dist, 10):.1f}%"),
        ],
        columns=["Metric", "Value"],
    )

    summaries, extended, type_counts, errors_tables = [], [], [], {}
    call_stats = []
    for caller, ci in inp.callers.items():
        summaries.append(load_happy_summary(ci.happy_summary, caller))
        extended.append(load_happy_extended(ci.happy_extended, caller))
        v = pd.read_csv(ci.variants, sep="\t", low_memory=False)
        v = v[v["filter"].isin(["PASS", "."])]
        tc = v.groupby("vtype").size().rename("n").reset_index()
        tc.insert(0, "caller", caller)
        type_counts.append(tc)
        bs = parse_bcftools_stats(ci.bcftools_stats)
        het = (v["zygosity"] == "HET").sum()
        hom = (v["zygosity"] == "HOM_ALT").sum()
        call_stats.append(
            {
                "caller": caller,
                "pass_variants": len(v),
                "snvs": int((v["vtype"] == "SNV").sum()),
                "indels": int(v["vtype"].isin(["INS", "DEL"]).sum()),
                "ts_tv": bs.get("ts_tv", float("nan")),
                "het_hom_ratio": het / hom if hom else float("nan"),
            }
        )
        errors_tables[caller] = {
            name: _read_tsv(f"{ci.errors_prefix}.{name}.tsv")
            for name in ("by_kind", "by_size", "by_stratum")
        }
        errors_tables[caller]["examples"] = _read_tsv(f"{ci.errors_prefix}.tsv")

    summary = pd.concat(summaries, ignore_index=True)
    headline = headline_table(summary, "PASS")
    strat = pd.concat(extended, ignore_index=True)
    strat = strat[(strat["subset"] != "*") & ~strat["subset"].str.startswith("TS_")]
    counts = pd.concat(type_counts, ignore_index=True)

    primary_vars = pd.read_csv(inp.callers[inp.primary_caller].variants, sep="\t",
                               low_memory=False)  # fmt: skip
    primary_vars = primary_vars[primary_vars["filter"].isin(["PASS", "."])]
    indels = primary_vars.loc[primary_vars["vtype"].isin(["INS", "DEL"])]
    indel_len = indels["alt"].str.len() - indels["ref"].str.len()
    impact = (primary_vars.groupby("impact").size().rename("n")
              .reindex(["HIGH", "MODERATE", "LOW", "MODIFIER"]).fillna(0).astype(int)
              .reset_index())  # fmt: skip

    prio = pd.read_csv(inp.prioritised, sep="\t", keep_default_na=False, na_values=[""])
    tier_counts = (prio.groupby("tier").size().reindex(list(TIER_LABELS)).fillna(0).astype(int)
                   .rename("variants").reset_index())  # fmt: skip
    tier_counts["description"] = tier_counts["tier"].map(TIER_LABELS)
    clinvar_hits = prio[prio["clnsig"].astype(str).str.len() > 0]
    shortlist = prio[prio["tier"] <= 3][
        ["tier", "chrom", "pos", "ref", "alt", "zygosity", "gene", "effect", "hgvs_p",
         "clnsig", "clnrevstat", "pop_af", "evidence"]
    ].copy()  # fmt: skip
    if inp.primary_happy_vcf and not shortlist.empty:
        sites = set(zip(shortlist["chrom"], shortlist["pos"].astype(int), strict=True))
        status = benchmark_status(inp.primary_happy_vcf, sites)
        shortlist["giab_status"] = [
            status.get((c, int(p)), "not scored")
            for c, p in zip(shortlist["chrom"], shortlist["pos"], strict=True)
        ]
    shortlist["pop_af"] = shortlist["pop_af"].map(lambda v: "" if pd.isna(v) else f"{v:.2e}")
    shortlist = shortlist.fillna("")

    figures = {
        "benchmark": plots.benchmark_dots(headline),
        "coverage": plots.coverage_curve(dist),
        "insert": plots.insert_size_curve(isz),
        "types": plots.type_counts_bars(counts),
        "indels": plots.indel_size_bars(indel_len) if len(indel_len) else None,
        "strat_recall": plots.strat_recall_dots(strat, "recall") if not strat.empty else None,
        "strat_precision": (
            plots.strat_recall_dots(strat, "precision") if not strat.empty else None
        ),
    }
    error_sections = []
    for caller, tabs in errors_tables.items():
        bys = tabs["by_stratum"]
        ex = tabs["examples"]
        if not ex.empty:
            ex = ex.sort_values(["decision", "type", "pos"]).groupby(["decision", "type"]).head(8)
            ex = ex[["decision", "type", "kind", "chrom", "pos", "ref", "alt", "genotype",
                     "indel_len"]]  # fmt: skip
        error_sections.append(
            {
                "caller": caller,
                "by_kind": _fmt(tabs["by_kind"]),
                "by_size": _fmt(tabs["by_size"]),
                "by_stratum": _fmt(bys, pct=("fraction", "baseline_fraction"), dec=2),
                "figure": plots.enrichment_dots(bys) if not bys.empty else None,
                "examples": _fmt(ex),
            }
        )

    return {
        "title": f"{inp.sample} {inp.region} variant calling report",
        "generated": dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "inp": inp,
        "settings": inp.settings,
        "align_table": _fmt(align),
        "headline": headline,
        "headline_table": _fmt(headline, pct=("recall", "precision", "f1")),
        "summary_all": _fmt(summary, pct=("recall", "precision", "f1")),
        "strat_table": _fmt(strat, pct=("recall", "precision", "f1")),
        "call_stats": _fmt(pd.DataFrame(call_stats), dec=2),
        "type_counts": _fmt(
            counts.pivot(index="vtype", columns="caller", values="n")
            .fillna(0)
            .astype(int)
            .reset_index()
        ),  # fmt: skip
        "impact_table": _fmt(impact),
        "tier_table": _fmt(tier_counts),
        "n_clinvar": len(clinvar_hits),
        "clinvar_sig": _fmt(
            clinvar_hits.groupby("clnsig")
            .size()
            .rename("n")
            .reset_index()
            .sort_values("n", ascending=False)
        ),  # fmt: skip
        "shortlist": _fmt(shortlist.head(200)),
        "n_shortlist": len(shortlist),
        "figures": figures,
        "errors": error_sections,
        "versions": _fmt(pinned_versions(inp.env_dir)),
    }


def _frac_at(dist: pd.DataFrame, depth: int) -> float:
    row = dist[dist["depth"] == depth]
    return float(row["fraction"].iloc[0]) if not row.empty else float("nan")


def _read_tsv(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(p, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def render_report(inp: ReportInputs, out: str | Path) -> None:
    """Render the HTML report to ``out``."""
    env = Environment(
        loader=PackageLoader("cvpipe", "templates"),
        autoescape=select_autoescape(["html", "j2"]),
    )
    html = env.get_template("report.html.j2").render(**build_context(inp))
    Path(out).write_text(html, encoding="utf-8")
