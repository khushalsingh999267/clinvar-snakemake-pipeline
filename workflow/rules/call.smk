# Scattered variant calling with bcftools and/or GATK HaplotypeCaller, then gather + normalise.


rule call_bcftools:
    input:
        bam=rules.align.output.bam,
        bai=rules.align.output.bai,
        fa=f"{RES}/ref/ref.fa",
        fai=f"{RES}/ref/ref.fa.fai",
        bed=f"{RES}/ref/chunks/{{chunk}}.bed",
    output:
        temp(f"{OUT}/calls/bcftools/chunks/{{chunk}}.vcf.gz"),
    log:
        f"{LOGS}/call_bcftools/{{chunk}}.log",
    benchmark:
        f"{BENCH}/call_bcftools/{{chunk}}.tsv"
    conda:
        f"{ENVS}/bcftools.yaml"
    shell:
        "(bcftools mpileup -f {input.fa} -R {input.bed} -q 20 -Q 20 "
        "-a FORMAT/AD,FORMAT/DP -Ou {input.bam} "
        "| bcftools call -m -v -a FORMAT/GQ -Oz -o {output}) 2> {log}"


rule call_gatk:
    input:
        bam=rules.align.output.bam,
        bai=rules.align.output.bai,
        fa=f"{RES}/ref/ref.fa",
        fai=f"{RES}/ref/ref.fa.fai",
        dict=f"{RES}/ref/ref.dict",
        bed=f"{RES}/ref/chunks/{{chunk}}.bed",
    output:
        vcf=temp(f"{OUT}/calls/gatk/chunks/{{chunk}}.vcf.gz"),
        tbi=temp(f"{OUT}/calls/gatk/chunks/{{chunk}}.vcf.gz.tbi"),
    log:
        f"{LOGS}/call_gatk/{{chunk}}.log",
    benchmark:
        f"{BENCH}/call_gatk/{{chunk}}.tsv"
    resources:
        mem_mb=2500,
    conda:
        f"{ENVS}/gatk.yaml"
    shell:
        "gatk --java-options '-Xmx2g -XX:ParallelGCThreads=1' HaplotypeCaller "
        "-R {input.fa} -I {input.bam} -L {input.bed} -O {output.vcf} "
        "--native-pair-hmm-threads 1 > {log} 2>&1"


def _filter_expr(caller):
    f = config["filters"]
    if caller == "bcftools":
        return f"-s LowQual -e '{f['bcftools']}'"
    return (
        f"-s GATKHard -e '(TYPE=\"snp\" && ({f['gatk_snp']})) || "
        f"(TYPE!=\"snp\" && ({f['gatk_indel']}))'"
    )


rule gather_calls:
    """Concatenate chunks, split multi-allelics, left-align, drop boundary duplicates, soft-filter."""
    input:
        chunks=expand(f"{OUT}/calls/{{{{caller}}}}/chunks/{{chunk}}.vcf.gz", chunk=CHUNKS),
        fa=f"{RES}/ref/ref.fa",
    output:
        vcf=f"{OUT}/calls/{{caller}}/{SAMPLE}.vcf.gz",
        tbi=f"{OUT}/calls/{{caller}}/{SAMPLE}.vcf.gz.tbi",
    params:
        filt=lambda wc: _filter_expr(wc.caller),
    log:
        f"{LOGS}/gather_calls/{{caller}}.log",
    conda:
        f"{ENVS}/bcftools.yaml"
    shell:
        "(bcftools concat {input.chunks} -Ou "
        "| bcftools sort -Ou "
        "| bcftools norm -f {input.fa} -m -any -Ou "
        "| bcftools norm -d exact -Ou "
        "| bcftools filter {params.filt} -Oz -o {output.vcf} --write-index=tbi) 2> {log}"


rule bcftools_stats:
    input:
        vcf=rules.gather_calls.output.vcf,
        fa=f"{RES}/ref/ref.fa",
    output:
        f"{OUT}/qc/bcftools/{{caller}}.stats.txt",
    conda:
        f"{ENVS}/bcftools.yaml"
    shell:
        "bcftools stats -f PASS -F {input.fa} -s - {input.vcf} > {output}"
