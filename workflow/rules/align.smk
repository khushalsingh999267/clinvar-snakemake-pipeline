# Reads -> trimmed FASTQ -> aligned, duplicate-marked BAM -> alignment QC.

READS = config["reads"]


if READS["mode"] == "remote_bam":

    rule fetch_reads:
        """Stream one contig from a remote indexed BAM, subsample pairs and convert to FASTQ.

        `samtools view -s` subsamples by a hash of the read name, so both mates are kept or
        dropped together. Secondary/supplementary records are excluded so each read appears
        once; pairs whose mate maps to another contig are dropped by `samtools fastq`.
        """
        output:
            r1=f"{OUT}/reads/{SAMPLE}_R1.fastq.gz",
            r2=f"{OUT}/reads/{SAMPLE}_R2.fastq.gz",
        params:
            bam=READS["bam"],
            frac=READS["subsample"],
            contig=CONTIG,
            tmp=f"{OUT}/reads/tmp",
            r1=lambda wc, output: os.path.abspath(output.r1),
            r2=lambda wc, output: os.path.abspath(output.r2),
            log=os.path.abspath(f"{LOGS}/fetch_reads.log"),
        log:
            f"{LOGS}/fetch_reads.log",
        benchmark:
            f"{BENCH}/fetch_reads/{SAMPLE}.tsv"
        threads: 2
        retries: 2
        conda:
            f"{ENVS}/align.yaml"
        shell:
            """
            (mkdir -p {params.tmp} && cd {params.tmp}
            samtools view -u -F 0x900 -s {params.frac} '{params.bam}' {params.contig} \
              | samtools collate -u -O -T collate - \
              | samtools fastq -n -s /dev/null -0 /dev/null \
                  -1 {params.r1} -2 {params.r2} -c 6 -
            ) > {params.log} 2>&1
            rm -rf {params.tmp}
            """

else:

    rule fetch_reads:
        """Use local paired FASTQ files (test data or user-supplied reads)."""
        input:
            r1=READS["r1"],
            r2=READS["r2"],
        output:
            r1=f"{OUT}/reads/{SAMPLE}_R1.fastq.gz",
            r2=f"{OUT}/reads/{SAMPLE}_R2.fastq.gz",
        log:
            f"{LOGS}/fetch_reads.log",
        conda:
            f"{ENVS}/align.yaml"
        shell:
            "(cp {input.r1} {output.r1} && cp {input.r2} {output.r2}) 2> {log}"


rule fastp:
    input:
        r1=rules.fetch_reads.output.r1,
        r2=rules.fetch_reads.output.r2,
    output:
        r1=temp(f"{OUT}/trimmed/{SAMPLE}_R1.fastq.gz"),
        r2=temp(f"{OUT}/trimmed/{SAMPLE}_R2.fastq.gz"),
        json=f"{OUT}/qc/fastp/{SAMPLE}.fastp.json",
        html=f"{OUT}/qc/fastp/{SAMPLE}.fastp.html",
    log:
        f"{LOGS}/fastp.log",
    benchmark:
        f"{BENCH}/fastp/{SAMPLE}.tsv"
    threads: config["threads"]["fastp"]
    conda:
        f"{ENVS}/qc.yaml"
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} "
        "--detect_adapter_for_pe --length_required 50 -w {threads} "
        "-j {output.json} -h {output.html} > {log} 2>&1"


rule align:
    """bwa-mem2 -> fixmate -> coordinate sort -> markdup, streamed without intermediate BAMs."""
    input:
        r1=rules.fastp.output.r1,
        r2=rules.fastp.output.r2,
        idx=rules.bwa_index.output,
        fa=f"{RES}/ref/ref.fa",
    output:
        bam=f"{OUT}/align/{SAMPLE}.bam",
        bai=f"{OUT}/align/{SAMPLE}.bam.bai",
        dupstats=f"{OUT}/qc/markdup/{SAMPLE}.markdup.txt",
    params:
        rg=READS["read_group"],
        tmp=f"{OUT}/align/{SAMPLE}.sorttmp",
    log:
        f"{LOGS}/align.log",
    benchmark:
        f"{BENCH}/align/{SAMPLE}.tsv"
    threads: config["threads"]["align"]
    conda:
        f"{ENVS}/align.yaml"
    shell:
        "(bwa-mem2 mem -t {threads} -R '{params.rg}' {input.fa} {input.r1} {input.r2} "
        "| samtools fixmate -m -u - - "
        "| samtools sort -u -m 1G -@ 2 -T {params.tmp} - "
        "| samtools markdup -@ 2 -f {output.dupstats} --write-index - "
        "{output.bam}##idx##{output.bai}) 2> {log}"


rule samtools_stats:
    input:
        bam=rules.align.output.bam,
        fa=f"{RES}/ref/ref.fa",
    output:
        stats=f"{OUT}/qc/samtools/{SAMPLE}.stats.txt",
        flagstat=f"{OUT}/qc/samtools/{SAMPLE}.flagstat.txt",
    log:
        f"{LOGS}/samtools_stats.log",
    conda:
        f"{ENVS}/align.yaml"
    shell:
        "(samtools stats -r {input.fa} {input.bam} > {output.stats} "
        "&& samtools flagstat {input.bam} > {output.flagstat}) 2> {log}"


rule mosdepth:
    input:
        bam=rules.align.output.bam,
        bai=rules.align.output.bai,
    output:
        summary=f"{OUT}/qc/mosdepth/{SAMPLE}.mosdepth.summary.txt",
        dist=f"{OUT}/qc/mosdepth/{SAMPLE}.mosdepth.global.dist.txt",
    params:
        prefix=lambda wc, output: output.summary.removesuffix(".mosdepth.summary.txt"),
    log:
        f"{LOGS}/mosdepth.log",
    threads: 2
    conda:
        f"{ENVS}/mosdepth.yaml"
    shell:
        "mosdepth -n --fast-mode -t {threads} {params.prefix} {input.bam} 2> {log}"
