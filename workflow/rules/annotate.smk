# SnpEff consequences + ClinVar assertions (+ optional gnomAD AF via remote tabix) -> triage.

GENOME = config["annotation"]["snpeff_genome"]


rule snpeff:
    input:
        vcf=rules.gather_calls.output.vcf,
        config=f"{RES}/snpeff/snpEff.config",
        db=f"{RES}/snpeff/data/{GENOME}/snpEffectPredictor.bin",
    output:
        vcf=temp(f"{OUT}/annotate/{{caller}}/snpeff.vcf.gz"),
        tbi=temp(f"{OUT}/annotate/{{caller}}/snpeff.vcf.gz.tbi"),
        csv=f"{OUT}/qc/snpeff/{{caller}}.snpeff.csv",
        html=f"{OUT}/qc/snpeff/{{caller}}.snpeff.html",
    params:
        genome=GENOME,
    log:
        f"{LOGS}/snpeff/{{caller}}.log",
    benchmark:
        f"{BENCH}/snpeff/{{caller}}.tsv"
    conda:
        f"{ENVS}/snpeff.yaml"
    shell:
        "(snpEff -Xmx4g ann -c {input.config} -csvStats {output.csv} -stats {output.html} "
        "-hgvs -canon {params.genome} {input.vcf} | bgzip -c > {output.vcf} "
        "&& tabix -p vcf {output.vcf}) 2> {log}"


rule clinvar_annotate:
    input:
        vcf=rules.snpeff.output.vcf,
        vcf_tbi=rules.snpeff.output.tbi,
        clinvar=f"{RES}/clinvar/clinvar.vcf.gz",
        tbi=f"{RES}/clinvar/clinvar.vcf.gz.tbi",
    output:
        vcf=f"{OUT}/annotate/{{caller}}/snpeff.clinvar.vcf.gz",
        tbi=f"{OUT}/annotate/{{caller}}/snpeff.clinvar.vcf.gz.tbi",
    log:
        f"{LOGS}/clinvar_annotate/{{caller}}.log",
    conda:
        f"{ENVS}/bcftools.yaml"
    shell:
        "bcftools annotate -a {input.clinvar} -c ID,INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN "
        "{input.vcf} -Oz -o {output.vcf} --write-index=tbi 2> {log}"


if GNOMAD:

    rule gnomad_annotate:
        """Query gnomAD remotely only at candidate sites (HIGH/MODERATE or ClinVar-matched).

        Downloading the full gnomAD chr20 sites VCF (~11.8 GB) is avoided; htslib fetches the
        remote .tbi once and then only the BGZF blocks overlapping the candidate positions.
        """
        input:
            vcf=rules.clinvar_annotate.output.vcf,
            tbi=rules.clinvar_annotate.output.tbi,
        output:
            sites=f"{OUT}/annotate/{{caller}}/gnomad_query_sites.tsv",
            subset=f"{OUT}/annotate/{{caller}}/gnomad_subset.vcf.gz",
            vcf=f"{OUT}/annotate/{{caller}}/annotated.vcf.gz",
        params:
            url=config["gnomad"]["source"],
            workdir=f"{OUT}/annotate/{{caller}}/gnomad_tmp",
            sites=lambda wc, output: os.path.abspath(output.sites),
            subset=lambda wc, output: os.path.abspath(output.subset),
        log:
            f"{LOGS}/gnomad/{{caller}}.log",
        benchmark:
            f"{BENCH}/gnomad/{{caller}}.tsv"
        retries: 2
        conda:
            f"{ENVS}/bcftools.yaml"
        shell:
            """
            (bcftools view -i 'INFO/ANN~"|HIGH|" || INFO/ANN~"|MODERATE|" || INFO/CLNSIG!="."' \
                {input.vcf} | bcftools query -f '%CHROM\\t%POS\\n' | sort -u -k2,2n > {output.sites}
            echo "candidate sites: $(wc -l < {output.sites})"
            mkdir -p {params.workdir}
            if [ -s {output.sites} ]; then
              (cd {params.workdir} && bcftools view -R {params.sites} '{params.url}' \
                  -Ou | bcftools annotate -x '^INFO/AF,INFO/AF_grpmax' -Oz -o {params.subset} \
                  --write-index=tbi)
            else
              bcftools view -h {input.vcf} | grep -E '^##fileformat|^#CHROM' | cut -f1-8 \
                | bgzip -c > {output.subset} && bcftools index -t {output.subset}
            fi
            rm -rf {params.workdir}
            bcftools annotate -a {output.subset} \
                -c INFO/gnomAD_AF:=INFO/AF,INFO/gnomAD_AF_grpmax:=INFO/AF_grpmax \
                {input.vcf} -Oz -o {output.vcf} --write-index=tbi) > {log} 2>&1
            """

else:

    rule gnomad_skip:
        input:
            vcf=rules.clinvar_annotate.output.vcf,
        output:
            vcf=f"{OUT}/annotate/{{caller}}/annotated.vcf.gz",
        log:
            f"{LOGS}/gnomad/{{caller}}.log",
        conda:
            f"{ENVS}/bcftools.yaml"
        shell:
            "(cp {input.vcf} {output.vcf} && cp {input.vcf}.tbi {output.vcf}.tbi) 2> {log}"


rule variant_table:
    input:
        f"{OUT}/annotate/{{caller}}/annotated.vcf.gz",
    output:
        f"{OUT}/annotate/{{caller}}/variants.tsv",
    params:
        af=config.get("gnomad", {}).get("af_field", "gnomAD_AF_grpmax"),
        sample=SAMPLE,
        py=PY,
    log:
        f"{LOGS}/variant_table/{{caller}}.log",
    conda:
        f"{ENVS}/python.yaml"
    shell:
        "{params.py} table --vcf {input} --sample {params.sample} --af-field {params.af} "
        "--out {output} 2> {log}"


rule prioritise:
    input:
        rules.variant_table.output,
    output:
        f"{OUT}/prioritise/{{caller}}/prioritised.tsv",
    params:
        t=thresholds_json(),
        py=PY,
    log:
        f"{LOGS}/prioritise/{{caller}}.log",
    conda:
        f"{ENVS}/python.yaml"
    shell:
        "{params.py} prioritise --variants {input} --thresholds '{params.t}' --out {output} "
        "2> {log}"
