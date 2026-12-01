# What I'd change at scale

This pipeline is built to run one sample, one chromosome, on a laptop. A production germline
service (for example an NHS GMS laboratory or a population sequencing programme) works at a
different scale, and these are the changes I would make.

## Workflow engine and packaging

* **Nextflow + nf-core/sarek** (or a DSL2 port of these rules). Sarek already covers
  FASTQ-to-annotated-VCF with community-maintained modules, AWS Batch, Google Batch and Azure
  executors, and per-process containers. Snakemake is a great fit for research and for this
  size of project. At national scale, the nf-core ecosystem, Seqera Platform monitoring and
  `-resume` semantics over object stores are the stronger choice.
* **Containers instead of conda envs**: one pinned image per process, referenced by digest
  (`biocontainers/...@sha256:`), built and scanned in CI. Conda solves are slow and not
  bit-for-bit reproducible across time. The htslib conflict I hit between `samtools 1.25` and
  `mosdepth 0.3.14` is a small example.
* Pipeline releases versioned and validated as a unit (a change to the caller version
  triggers revalidation), with a change log tied to the lab's quality management system.

## Compute and data layout

* **Whole genome**: scatter calling over ~50-100 interval shards (the GATK/ GIAB
  "calling regions" style) rather than 8 equal chunks per contig. Align per read group/lane and
  merge.
* **CRAM** (reference-based compression, substantially smaller than BAM) with the reference pinned by
  MD5, plus a lifecycle policy that moves aligned data to cold storage after N days.
* **GPU or DRAGEN acceleration** for alignment and calling (Parabricks `fq2bam` and
  `deepvariant`, or Illumina DRAGEN on-prem/cloud). This should be benchmarked against the CPU path
  for both accuracy and cost per genome before switching.
* **Spot/preemptible instances** for stateless steps, with automatic retry, and on-demand
  instances only for long single-node steps.

## Variant calling and validation

* **DeepVariant** (or DRAGEN) as the primary caller. Both give clearly higher indel accuracy
  than bcftools or hard-filtered HaplotypeCaller on GIAB benchmarks. For cohorts,
  **GLnexus** or GATK `GenomicsDBImport` + `GenotypeGVCFs` for joint genotyping, gVCFs as the
  per-sample artefact, and VQSR/VETS only where cohort size supports it.
* **Validation on all 7 GIAB samples (HG001-HG007)** and the full genome, stratified with the
  complete v3.x stratification set, plus difficult-medically-relevant-gene benchmarks
  (CMRG) and orthogonal confirmation for reportable variants. Acceptance criteria (e.g. SNV
  recall >= 99.5 % and indel recall >= 99 % in the confident regions) are set before the run
  and then re-checked automatically on every pipeline release.
* **Contamination and sample-swap checks**: VerifyBamID2, sex check, and SNP fingerprinting
  against a genotyping array or a second sample.

## Annotation and interpretation

* **Ensembl VEP** with a local cache (or the Nirvana/Illumina Connected Annotations stack),
  MANE Select transcripts, SpliceAI, REVEL/AlphaMissense, gnomAD v4 (joint exomes+genomes AF
  and filtering AF), and ClinVar refreshed on a schedule with versions recorded per report.
* A **real ACMG/AMP implementation** following ClinGen SVI recommendations and gene-specific
  VCEP rules, integrated with the PanelApp virtual panel for the referral indication (this
  is how the GMS restricts analysis), with clinical scientist review in the loop. The rule
  engine here is a triage demonstration only.
* Structural variants and CNVs (Manta, Canvas/ExomeDepth), repeat expansions
  (ExpansionHunter) and mitochondrial variants as separate callers feeding the same report.

## Batching, cost and operations

* **Sample batching**: one workflow run per sequencing batch or flowcell, with a sample sheet
  as input. Per-sample failures are isolated (`errorStrategy 'ignore'` + a failure report)
  so one bad library doesn't block the batch. Batch-level QC (contamination, coverage
  uniformity, Ti/Tv, het/hom outliers) is reviewed in a single MultiQC report.
* **Cost**: measure cost per sample from the cloud billing export, tagged by pipeline
  version, and don't rely on estimates. Long-term storage of BAM/CRAM usually ends up
  dominating compute, so CRAM, lifecycle rules and deleting intermediates matter more than
  squeezing CPU time.
* **Observability**: run-level metadata (pipeline version, reference, database versions,
  container digests) written to a LIMS or metadata store, with dashboards for turnaround
  time and failure rates. QC metrics are tracked per run to catch drift (for example a new
  library prep that changes indel error profiles).
* **Governance**: data stays in the trusted research environment or cloud region the data
  agreements allow. Access goes through roles, and every reported variant can be traced
  back to the exact inputs and versions.
