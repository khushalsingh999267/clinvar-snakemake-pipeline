# clinvar-snakemake-pipeline

[![CI](https://github.com/khushalsingh999267/clinvar-snakemake-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/khushalsingh999267/clinvar-snakemake-pipeline/actions/workflows/ci.yml)

A reproducible germline short-variant pipeline in the style of a clinical workflow. It goes
from FASTQ to a benchmarked, annotated and triaged variant list, and the full run fits on a
laptop. It runs on GIAB sample **HG002** (chromosome 20, GRCh38, ~12x):

* QC
* alignment
* calling with two callers
* GIAB benchmarking stratified by genome context, with an FP/FN error analysis
* SnpEff + ClinVar + gnomAD annotation
* transparent rule-based prioritisation
* a single HTML report

New to genomics? [`docs/GUIDE.md`](docs/GUIDE.md) explains the biology, every step and tool
choice, and the results from scratch.

> **Not for clinical use.** The prioritisation is a rule-based triage filter inspired by
> ACMG/AMP evidence codes. It is not an ACMG classification and has no clinical validity.
> See [Limitations](#limitations).

## Headline results

Full chr20 run executed on 2026-12-03. PASS calls inside the GIAB NISTv4.2.1 confident
regions, scored with hap.py. Details and every other number are in
[`docs/RESULTS.md`](docs/RESULTS.md).

| Caller | Type | Recall | Precision | F1 |
|---|---|---:|---:|---:|
| GATK HaplotypeCaller 4.6.2.0 (hard filters) | SNV | 92.40 % | 97.80 % | 95.02 % |
| GATK HaplotypeCaller 4.6.2.0 (hard filters) | Indel | 75.75 % | 88.83 % | 81.77 % |
| bcftools 1.25 | SNV | 90.77 % | 98.84 % | 94.64 % |
| bcftools 1.25 | Indel | 72.51 % | 92.14 % | 81.16 % |

Truth: 71,333 SNVs and 11,256 indels on chr20. Mean depth 11.8x.

**These are well below published ~30x HG002 results, and that is expected at 11.8x.** The
error analysis shows where the gap comes from:

* **Depth.** Outside difficult regions, missed SNVs have a median depth of 6 versus 11 for
  correct calls, and 41 % of misses are below 6x (5 % of correct calls).
* **Repeats.** 70 % of chr20 truth indels lie in difficult regions. Missed indels are 10.9x
  enriched in homopolymers >= 7 bp. In easy sequence GATK indel recall is 93.3 %.
* **Low-VAF artefacts.** 94 % of GATK's false-positive indels in easy sequence are supported
  by <= 2 reads (median VAF 0.20).
* **Filters.** At this depth GATK's hard filters drop 8 true SNVs for every false one they
  remove.
* **Triage.** The prioritised shortlist has 6 Tier 2 (predicted LoF) and 5 Tier 3 calls.
  Every Tier 2 call that GIAB can score is a false positive (3 of 3). Tier 3 is 4 of 5 true.
  At low coverage a LoF filter mainly enriches for caller artefacts, which is why tiered
  calls need orthogonal confirmation. The report shows each shortlisted call's GIAB status.

## Workflow

![Snakemake rule graph](docs/dag.png)

| Step | Tools (pinned in `workflow/envs/`) |
|---|---|
| Data | UCSC chr20, GIAB HG002 reads (chr20 streamed from the BAM), GIAB truth + v3.6 stratifications, ClinVar, Ensembl 116 GTF |
| QC | fastp 1.4.0, samtools stats 1.25, mosdepth 0.3.14, MultiQC 1.35 |
| Alignment | bwa-mem2 2.2.1, samtools fixmate/sort/markdup 1.25 |
| Calling | bcftools 1.25, GATK 4.6.2.0 HaplotypeCaller; scattered over 8 regions |
| Benchmark | hap.py 0.3.15 with GIAB stratifications; `cvpipe errors` FP/FN classification |
| Annotation | SnpEff 5.4.0c (local chr20 DB built from Ensembl GTF), ClinVar via bcftools, gnomAD v4.1 AF via remote tabix |
| Prioritisation | `cvpipe prioritise` (ACMG-inspired rules, unit-tested) |
| Report | `cvpipe` + Jinja2 + matplotlib, single self-contained HTML |

Each rule runs in its own conda environment with exact versions. Python logic lives in a
typed, tested package (`src/cvpipe`) rather than inline scripts.

## Quickstart

Requires Linux or WSL2 (x86_64; hap.py has no ARM build), conda/miniforge and network
access.

```bash
git clone https://github.com/khushalsingh999267/clinvar-snakemake-pipeline
cd clinvar-snakemake-pipeline
conda env create -f environment.yml    # driver env: snakemake, pytest, ruff, graphviz
conda activate cvsm

make test         # unit tests (63)
make test-run     # tiny end-to-end run on the committed 3.9 MB test set
make run CORES=8  # full chr20 run: downloads inputs, then writes results/report/report.html
```

Outputs from the full run:

* `results/report/report.html`: QC, benchmark tables and plots, stratified performance,
  variant types, the prioritised shortlist and the FP/FN analysis
* `results/qc/multiqc_report.html`
* `results/benchmark/<caller>/`: hap.py output and error tables
* `results/prioritise/gatk/prioritised.tsv`
* `results/runlog/`: wall time, peak RSS and disk use

`scripts/error_support.py` recomputes the evidence tables quoted in `docs/RESULTS.md`.

## Resources (measured)

Host: Intel i5-1145G7, 4 cores / 8 threads, WSL2 with 15 GB RAM, `CORES=8`.

| | |
|---|---|
| Full pipeline, inputs downloaded | 26 min 50 s (GATK HaplotypeCaller: 53 min of job time over 8 parallel chunks) |
| Read streaming from GIAB | 6 min 29 s |
| First-time downloads | 1 h 53 min, almost all of it ClinVar from NCBI FTP at about 30 KB/s; this varies by network |
| Tiny test run | 35 s locally (after conda environments exist); 2 min 43 s on GitHub Actions including environment setup |
| Peak RAM | 2.74 GB (alignment job) |
| Disk | results 1.2 GB + resources 1.2 GB + conda envs 4.0 GB |

## Tiny test dataset

`.test/data/` (3.9 MB, committed) is a 400 kb window of chr20 (32.05-32.45 Mb, includes
*ASXL1*). Every input has its coordinates shifted so the window is a standalone contig. The
inputs are reads at the same ~12x, truth, four stratifications, ClinVar and gene models.
`scripts/make_test_data.sh` rebuilds it from the public sources. CI runs lint, unit tests
and this dataset end to end with bcftools only (GATK is skipped there for speed).

## Provenance

Every source URL, version, access date, size and MD5 is listed in
[`data/README.md`](data/README.md). Checksums are also pinned in `config/config.yaml` and
verified on download. The full-genome reference, VEP cache, SnpEff GRCh38 database and gnomAD
VCF are never downloaded:

* the reference is chr20 only;
* SnpEff uses a local chr20 database;
* gnomAD AF is read by remote tabix for the 1,101 candidate sites only.

## Limitations

* **Scope.** One sample, one chromosome, ~12x. Low depth is the main limit on accuracy (see
  results). The chr20-only reference has no decoys or paralogues from other chromosomes,
  which inflates FPs in segmental duplications. Read extraction drops pairs whose mate
  mapped to another chromosome.
* **Benchmark.** Metrics apply only to GIAB confident regions. Hard regions (large SVs,
  difficult paralogues) are under-represented in the truth set, so real-world error rates are
  higher.
* **Callers.** GATK runs in single-sample mode with generic hard filters (no VQSR or
  CNNScoreVariants), and bcftools with a simple QUAL/DP filter. Neither filter was tuned on
  this sample.
* **Interpretation.** The tiers use proxies for a handful of ACMG criteria and nothing
  more. There is no gene-disease validity, inheritance, phenotype, in-silico prediction,
  segregation or curation. The QC gate has no allele-balance check, which let low-VAF
  artefacts into Tier 2. I left it unfixed rather than tune it on the benchmark sample. The
  full list is in [`docs/METHODS.md`](docs/METHODS.md#limitations-deliberate-and-documented).
* **ClinVar and gnomAD** are snapshots (2026-11-22 and v4.1). gnomAD AF is only fetched for
  candidate sites.

## What I'd change at scale

Summary below; the reasoning is in [`docs/SCALING.md`](docs/SCALING.md).

* **Workflow and packaging.** Nextflow/nf-core (sarek), or this workflow ported to DSL2.
  Containers pinned by digest instead of conda.
* **Formats and compute.** CRAM. Interval-sharded whole-genome calling. GPU or DRAGEN
  acceleration once benchmarked against the CPU path.
* **Calling and validation.** DeepVariant (and GLnexus for cohorts) as the primary caller.
  Validation on HG001-HG007 plus the CMRG benchmark, with acceptance thresholds fixed before
  each release.
* **Annotation and interpretation.** VEP with MANE Select, SpliceAI/REVEL/AlphaMissense and
  the joint gnomAD v4 AF. Real ACMG/ClinGen rules tied to PanelApp panels, with
  clinical-scientist review.
* **Operations.** Batch-level QC, cost per sample from billing data, contamination and
  sample-swap checks, and full traceability of versions for every reported variant.

## Repository layout

```
config/            config.yaml (full run), config.test.yaml (CI)
workflow/          Snakefile, rules/*.smk, envs/*.yaml, scripts/
src/cvpipe/        VCF parsing, metrics, error analysis, prioritisation, QC parsers, report
tests/             pytest unit tests
scripts/           test-data builder, timed full run, error-evidence script
docs/              GUIDE.md, METHODS.md, RESULTS.md, SCALING.md, dag.png/svg
data/README.md     data provenance (data themselves are not committed)
.test/             tiny committed test dataset
```

## Citation and licence

MIT licence. See [`CITATION.cff`](CITATION.cff) for how to cite this repository and the
GIAB, hap.py, ACMG/AMP and Snakemake papers it builds on.
