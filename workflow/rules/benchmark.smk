# GA4GH-style benchmarking with hap.py and error analysis.


rule happy:
    input:
        truth=f"{RES}/truth/truth.vcf.gz",
        truth_tbi=f"{RES}/truth/truth.vcf.gz.tbi",
        bed=f"{RES}/truth/confident.bed",
        query=rules.gather_calls.output.vcf,
        fa=f"{RES}/ref/ref.fa",
        fai=f"{RES}/ref/ref.fa.fai",
        strata=f"{RES}/strata/strata.tsv" if STRATA else [],
    output:
        summary=f"{OUT}/benchmark/{{caller}}/happy.summary.csv",
        extended=f"{OUT}/benchmark/{{caller}}/happy.extended.csv",
        vcf=f"{OUT}/benchmark/{{caller}}/happy.vcf.gz",
    params:
        prefix=f"{OUT}/benchmark/{{caller}}/happy",
        strata=lambda wc, input: f"--stratification {input.strata}" if STRATA else "",
    log:
        f"{LOGS}/happy/{{caller}}.log",
    benchmark:
        f"{BENCH}/happy/{{caller}}.tsv"
    threads: config["threads"]["happy"]
    conda:
        f"{ENVS}/happy.yaml"
    shell:
        "HGREF={input.fa} hap.py {input.truth} {input.query} -f {input.bed} -r {input.fa} "
        "-o {params.prefix} {params.strata} --threads {threads} --no-roc > {log} 2>&1"


rule errors:
    """Classify every FP/FN and test which stratifications they concentrate in."""
    input:
        vcf=rules.happy.output.vcf,
        bed=f"{RES}/truth/confident.bed",
        strata=expand(f"{RES}/strata/{{stratum}}.bed", stratum=STRATA),
    output:
        tsv=f"{OUT}/benchmark/{{caller}}/errors.tsv",
        kind=f"{OUT}/benchmark/{{caller}}/errors.by_kind.tsv",
        size=f"{OUT}/benchmark/{{caller}}/errors.by_size.tsv",
        strat=f"{OUT}/benchmark/{{caller}}/errors.by_stratum.tsv",
    params:
        prefix=f"{OUT}/benchmark/{{caller}}/errors",
        strata=lambda wc, input: " ".join(f"{n}={p}" for n, p in zip(STRATA, input.strata)),
        py=PY,
    log:
        f"{LOGS}/errors/{{caller}}.log",
    conda:
        f"{ENVS}/python.yaml"
    shell:
        "{params.py} errors --happy-vcf {input.vcf} --conf-bed {input.bed} "
        "--strata {params.strata} --out-prefix {params.prefix} 2> {log}"
