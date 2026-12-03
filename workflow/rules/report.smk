# MultiQC, the HTML report and the per-rule resource log.


rule multiqc:
    input:
        f"{OUT}/qc/fastp/{SAMPLE}.fastp.json",
        f"{OUT}/qc/samtools/{SAMPLE}.stats.txt",
        f"{OUT}/qc/samtools/{SAMPLE}.flagstat.txt",
        f"{OUT}/qc/mosdepth/{SAMPLE}.mosdepth.summary.txt",
        expand(f"{OUT}/qc/bcftools/{{caller}}.stats.txt", caller=CALLERS),
        expand(f"{OUT}/qc/snpeff/{{caller}}.snpeff.csv", caller=CALLERS),
    output:
        f"{OUT}/qc/multiqc_report.html",
    params:
        dir=lambda wc, output: str(Path(output[0]).parent),
    log:
        f"{LOGS}/multiqc.log",
    conda:
        f"{ENVS}/qc.yaml"
    shell:
        "multiqc --force --no-ai -o {params.dir} -n multiqc_report.html {params.dir} > {log} 2>&1"


rule report:
    input:
        fastp=f"{OUT}/qc/fastp/{SAMPLE}.fastp.json",
        stats=f"{OUT}/qc/samtools/{SAMPLE}.stats.txt",
        mos_summary=f"{OUT}/qc/mosdepth/{SAMPLE}.mosdepth.summary.txt",
        mos_dist=f"{OUT}/qc/mosdepth/{SAMPLE}.mosdepth.global.dist.txt",
        summaries=expand(f"{OUT}/benchmark/{{caller}}/happy.summary.csv", caller=CALLERS),
        extended=expand(f"{OUT}/benchmark/{{caller}}/happy.extended.csv", caller=CALLERS),
        variants=expand(f"{OUT}/annotate/{{caller}}/variants.tsv", caller=CALLERS),
        bstats=expand(f"{OUT}/qc/bcftools/{{caller}}.stats.txt", caller=CALLERS),
        errors=expand(f"{OUT}/benchmark/{{caller}}/errors.by_stratum.tsv", caller=CALLERS),
        prioritised=f"{OUT}/prioritise/{PRIMARY}/prioritised.tsv",
        primary_happy=f"{OUT}/benchmark/{PRIMARY}/happy.vcf.gz",
    output:
        f"{OUT}/report/report.html",
    params:
        callers=CALLERS,
        primary=PRIMARY,
        sample=SAMPLE,
        region=CONTIG,
        env_dir=ENVS,
        src=SRC,
        settings={
            "truth_label": config["truth"]["label"],
            "reads": config["reads"]["mode"],
            "subsample": str(config["reads"].get("subsample", "n/a")),
            "clinvar": str(config["clinvar"]["source"]).rsplit("/", 1)[-1],
            "gene_models": str(config["annotation"]["gtf"]["source"]).rsplit("/", 1)[-1],
            "gnomad": "remote tabix, candidates only" if GNOMAD else "disabled",
            "scatter_chunks": str(NCHUNKS),
        },
    log:
        f"{LOGS}/report.log",
    conda:
        f"{ENVS}/python.yaml"
    script:
        "../scripts/make_report.py"


rule runlog:
    """Aggregate per-rule wall time and peak RSS from Snakemake benchmark files."""
    input:
        rules.report.output,
        rules.multiqc.output,
    output:
        f"{OUT}/runlog/rule_resources.tsv",
    params:
        bench=BENCH,
        py=PY,
    log:
        f"{LOGS}/runlog.log",
    conda:
        f"{ENVS}/python.yaml"
    shell:
        "{params.py} runlog --bench-dir {params.bench} --out {output} 2> {log}"
