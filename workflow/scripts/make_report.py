"""Snakemake ``script:`` wrapper that builds the HTML report via :mod:`cvpipe.report`."""

import sys

snakemake = globals()["snakemake"]  # injected by Snakemake
sys.path.insert(0, snakemake.params.src)

from cvpipe.report import CallerInputs, ReportInputs, render_report  # noqa: E402

callers = {}
for i, caller in enumerate(snakemake.params.callers):
    callers[caller] = CallerInputs(
        happy_summary=snakemake.input.summaries[i],
        happy_extended=snakemake.input.extended[i],
        variants=snakemake.input.variants[i],
        bcftools_stats=snakemake.input.bstats[i],
        errors_prefix=snakemake.input.errors[i].removesuffix(".by_stratum.tsv"),
    )

inputs = ReportInputs(
    sample=snakemake.params.sample,
    region=snakemake.params.region,
    primary_caller=snakemake.params.primary,
    fastp_json=snakemake.input.fastp,
    samtools_stats=snakemake.input.stats,
    mosdepth_summary=snakemake.input.mos_summary,
    mosdepth_dist=snakemake.input.mos_dist,
    prioritised=snakemake.input.prioritised,
    callers=callers,
    env_dir=snakemake.params.env_dir,
    settings=dict(snakemake.params.settings),
    primary_happy_vcf=snakemake.input.primary_happy,
)

with open(snakemake.log[0], "w") as log:
    sys.stderr = log
    render_report(inputs, snakemake.output[0])
