# Fetch and prepare reference, truth set, stratifications, ClinVar and gene models.


rule download:
    """Download (or copy) one resource and record its MD5."""
    output:
        f=f"{RES}/downloads/{{dl}}",
        md5=f"{RES}/downloads/{{dl}}.md5",
    params:
        src=lambda wc: DOWNLOADS[wc.dl]["source"],
        md5=lambda wc: DOWNLOADS[wc.dl].get("md5") or "null",
    log:
        f"{LOGS}/download/{{dl}}.log",
    retries: 2
    conda:
        f"{ENVS}/python.yaml"
    shell:
        "python {SCRIPTS}/fetch.py '{params.src}' {output.f} --md5 {params.md5} "
        "> {output.md5} 2> {log}"


rule reference:
    """Decompress the contig FASTA and build samtools/GATK indexes."""
    input:
        f"{RES}/downloads/reference.fa.gz",
    output:
        fa=f"{RES}/ref/ref.fa",
        fai=f"{RES}/ref/ref.fa.fai",
        dict=f"{RES}/ref/ref.dict",
    log:
        f"{LOGS}/reference.log",
    conda:
        f"{ENVS}/align.yaml"
    shell:
        "(gzip -cd {input} > {output.fa} && samtools faidx {output.fa} "
        "&& samtools dict {output.fa} -o {output.dict}) 2> {log}"


rule bwa_index:
    input:
        f"{RES}/ref/ref.fa",
    output:
        multiext(f"{RES}/ref/ref.fa", ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"),
    log:
        f"{LOGS}/bwa_index.log",
    benchmark:
        f"{BENCH}/bwa_index/ref.tsv"
    conda:
        f"{ENVS}/align.yaml"
    shell:
        "bwa-mem2 index {input} > {log} 2>&1"


rule scatter_regions:
    """Split the contig into equal-size BED chunks for parallel variant calling."""
    input:
        f"{RES}/ref/ref.fa.fai",
    output:
        expand(f"{RES}/ref/chunks/{{chunk}}.bed", chunk=CHUNKS),
    params:
        n=NCHUNKS,
        contig=CONTIG,
    run:
        length = None
        with open(input[0]) as fh:
            for line in fh:
                name, ln = line.split("\t")[:2]
                if name == params.contig:
                    length = int(ln)
        if length is None:
            raise ValueError(f"{params.contig} not in {input[0]}")
        step = -(-length // params.n)
        for i, path in enumerate(output):
            start, end = i * step, min((i + 1) * step, length)
            Path(path).write_text(f"{params.contig}\t{start}\t{end}\n")


rule truth_set:
    """Restrict the GIAB truth VCF and confident BED to the analysed contig."""
    input:
        vcf=f"{RES}/downloads/truth.vcf.gz",
        bed=f"{RES}/downloads/truth.bed",
    output:
        vcf=f"{RES}/truth/truth.vcf.gz",
        tbi=f"{RES}/truth/truth.vcf.gz.tbi",
        bed=f"{RES}/truth/confident.bed",
    params:
        contig=CONTIG,
    log:
        f"{LOGS}/truth_set.log",
    conda:
        f"{ENVS}/bcftools.yaml"
    shell:
        "(bcftools view -t {params.contig} {input.vcf} -Oz -o {output.vcf} --write-index=tbi "
        "&& gzip -cdf {input.bed} | awk -v c={params.contig} '$1==c' > {output.bed}) 2> {log}"


rule stratification:
    input:
        f"{RES}/downloads/strat_{{stratum}}.bed.gz",
    output:
        f"{RES}/strata/{{stratum}}.bed",
    params:
        contig=CONTIG,
    shell:
        "gzip -cdf {input} | awk -v c={params.contig} '$1==c' > {output}"


rule stratification_tsv:
    """hap.py --stratification file: one NAME<TAB>BED line per stratum."""
    input:
        expand(f"{RES}/strata/{{stratum}}.bed", stratum=STRATA),
    output:
        f"{RES}/strata/strata.tsv",
    run:
        with open(output[0], "w") as fh:
            for name, path in zip(STRATA, input):
                fh.write(f"{name}\t{Path(path).resolve()}\n")


rule clinvar:
    """Subset ClinVar to the contig, rename it to UCSC style and left-normalise against the ref.

    ClinVar VCFs carry no ##contig lines, so `bcftools annotate --rename-chrs` cannot be used;
    the contig is renamed in a text step that also adds the ##contig header from the .fai.
    """
    input:
        vcf=f"{RES}/downloads/clinvar.vcf.gz",
        fa=f"{RES}/ref/ref.fa",
        fai=f"{RES}/ref/ref.fa.fai",
    output:
        vcf=f"{RES}/clinvar/clinvar.vcf.gz",
        tbi=f"{RES}/clinvar/clinvar.vcf.gz.tbi",
    params:
        src=config["clinvar"]["contig"],
        contig=CONTIG,
    log:
        f"{LOGS}/clinvar.log",
    conda:
        f"{ENVS}/bcftools.yaml"
    shell:
        "(gzip -cd {input.vcf} "
        "| awk -v s={params.src} -v c={params.contig} "
        "-v len=$(awk -v c={params.contig} '$1==c{{print $2}}' {input.fai}) "
        "'BEGIN{{OFS=\"\t\"}} /^#CHROM/{{print \"##contig=<ID=\" c \",length=\" len \">\"}} "
        "/^#/{{print; next}} $1==s{{$1=c; print}}' "
        "| bcftools norm -f {input.fa} -c x -m -any -Ou "
        "| bcftools sort -Oz -o {output.vcf} --write-index=tbi) 2> {log}"


rule snpeff_db:
    """Build a contig-only SnpEff database from Ensembl gene models (avoids the GB-scale prebuilt DB)."""
    input:
        gtf=f"{RES}/downloads/genes.gtf.gz",
        fa=f"{RES}/ref/ref.fa",
    output:
        config=f"{RES}/snpeff/snpEff.config",
        db=f"{RES}/snpeff/data/{config['annotation']['snpeff_genome']}/snpEffectPredictor.bin",
    params:
        genome=config["annotation"]["snpeff_genome"],
        src=config["annotation"]["gtf_contig"],
        contig=CONTIG,
        dir=f"{RES}/snpeff",
    log:
        f"{LOGS}/snpeff_db.log",
    benchmark:
        f"{BENCH}/snpeff_db/db.tsv"
    conda:
        f"{ENVS}/snpeff.yaml"
    shell:
        """
        (mkdir -p {params.dir}/data/{params.genome}
        printf 'data.dir = ./data/\\n{params.genome}.genome : Homo_sapiens_{params.contig}\\n' > {output.config}
        gzip -cd {input.gtf} | awk -F'\\t' -v s={params.src} -v c={params.contig} \
            'BEGIN{{OFS="\\t"}} $1==s {{$1=c; print}}' > {params.dir}/data/{params.genome}/genes.gtf
        cp {input.fa} {params.dir}/data/{params.genome}/sequences.fa
        snpEff -Xmx4g build -gtf22 -noCheckCds -noCheckProtein -v \
            -c {output.config} {params.genome}
        rm -f {params.dir}/data/{params.genome}/sequences.fa) > {log} 2>&1
        """
