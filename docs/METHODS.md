# Methods

This document describes what each step of the workflow does and why. Exact tool versions
are pinned in `workflow/envs/*.yaml`, and data sources, versions and checksums are listed in
[`data/README.md`](../data/README.md). All parameters live in `config/config.yaml`.

## 1. Data preparation

| Input | Source | Processing |
|---|---|---|
| Reference | UCSC hg38 `chr20.fa.gz` (sequence identical to GRCh38 chr20) | decompressed; `samtools faidx`, `samtools dict`, `bwa-mem2 index` |
| Reads | GIAB HG002 Illumina HiSeq 2x250 bp, novoalign GRCh38 BAM | chr20 streamed over HTTPS from GIAB's AWS mirror with `samtools view` (the 131 GB BAM is never downloaded), read pairs subsampled by name hash (`-s 42.172`, about 70x down to a measured 11.8x mean depth), secondary/supplementary records dropped, then `samtools collate` + `samtools fastq` back to paired FASTQ |
| Truth set | GIAB HG002 NISTv4.2.1 GRCh38 benchmark VCF + `noinconsistent` BED | restricted to chr20 |
| Stratifications | GIAB genome-stratifications v3.6 GRCh38 | 8 BEDs restricted to chr20 (all-difficult, not-in-all-difficult, low mappability, segmental duplications, tandem repeats + homopolymers, homopolymers >= 7 bp, GC < 15 %, GC 75-80 %) |
| ClinVar | NCBI ClinVar weekly VCF, dated archive `clinvar_20261122.vcf.gz` | contig `20` renamed to `chr20` in a text step (the ClinVar VCF has no `##contig` lines, so `bcftools annotate --rename-chrs` cannot be used), multi-allelics split, left-normalised against the reference (`bcftools norm -c x` drops records whose REF does not match) |
| Gene models | Ensembl release 116 GTF | chromosome 20 only, used to build a local SnpEff database |
| gnomAD | gnomAD v4.1 genomes chr20 sites VCF (11.8 GB) | never downloaded; queried remotely by tabix at candidate sites only (see 6) |

**Why re-align instead of using the GIAB BAM directly?** Starting from FASTQ makes the pipeline
the same as it would be for a new sample: trimming, alignment, duplicate marking and calling
all happen inside the workflow. The GIAB BAM is only used as a way to get chr20 reads without
downloading whole-genome FASTQs.

**Known artefact of the read extraction.** Pairs where one mate maps outside chr20 in the
original alignment are dropped (`samtools fastq` keeps only complete pairs). This removes some
reads near chr20 segmental duplications and repeats that share sequence with other
chromosomes. Recall in those strata will be a bit lower than for a whole-genome run.

## 2. Read QC

`fastp` automatically detects and trims adapters, does quality trimming with its default
sliding window, and drops reads shorter than 50 bp. MultiQC collects fastp, samtools stats,
mosdepth, bcftools stats and SnpEff summaries into one report.

## 3. Alignment

`bwa-mem2 mem` (with a read group) is piped into `samtools fixmate -m`, then `samtools sort`,
then `samtools markdup`, so no intermediate unsorted BAM is written. Alignment metrics come
from `samtools stats`/`flagstat` and coverage from `mosdepth` (fast mode).

## 4. Variant calling

The contig is split into `scatter` (default 8) equal BED chunks, which are called in parallel.

* **bcftools**: `mpileup -q 20 -Q 20 -a AD,DP` then `call -m -v` (multiallelic caller).
  Soft filter: `QUAL<20 || INFO/DP<5` becomes `LowQual`.
* **GATK HaplotypeCaller** (4.6.2.0): single-sample VCF mode per chunk, 2 GB heap. With one
  sample there is no cohort to train VQSR on, so GATK's documented hard filters are applied:
  SNPs fail on `QD<2, FS>60, MQ<40, SOR>3, MQRankSum<-12.5, ReadPosRankSum<-8`, and indels on
  `QD<2, FS>200, SOR>10, ReadPosRankSum<-20`.

The chunks are concatenated and sorted, then multi-allelic records are split and
left-normalised (`bcftools norm -m -any`). Exact duplicates at chunk boundaries are removed
(`norm -d exact`).

## 5. Benchmarking

`hap.py` 0.3.15 (the GA4GH reference implementation, default `xcmp` engine) compares each
caller's VCF with the GIAB truth set inside the confident BED, using the stratification BEDs listed in `stratifications.use` (a list, so an override config such
as the test config replaces it rather than merging with it).
Recall = TP_truth / (TP_truth + FN). Precision = TP_query / (TP_query + FP). Query calls outside
the confident regions are counted as UNK, not FP. The README reports the `PASS` rows.

hap.py was chosen over rtg-tools `vcfeval` because the host is x86_64 Linux (WSL2), where the
bioconda hap.py build installs cleanly. hap.py's haplotype-aware comparison handles differences
in how complex variants are represented.

### Error analysis

`cvpipe errors` reads the hap.py output VCF (`BD`/`BK`/`BVT`/`BLT` tags) and puts each FP and FN
into one of these classes. It works on PASS calls only, so its totals equal the `PASS` rows of
the hap.py summary: hap.py copies the query FILTER into its output, filtered query records
are dropped, and a truth variant whose only match is a filtered call becomes `FN_filtered`.

* `FN_not_called`: the truth variant is absent from the query.
* `FN_filtered`: the variant was called but the call was removed by the caller's filter
  (bcftools `LowQual`, GATK hard filters).
* `FP_no_truth_variant`: the call has no counterpart in the truth set.
* `*_genotype_or_allele_mismatch` (`BK=am/gm`): the site is found but the genotype or allele
  is wrong (for example a het called as hom-alt, or the wrong indel length).

Each error is also checked against every stratification BED. The report compares the share of
errors that fall in a stratum with that stratum's share of the confident bases
(enrichment = error share / base share). A value well above 1 means errors concentrate in
that kind of sequence.

## 6. Annotation

* **SnpEff** 5.4.0c with a chr20-only database built locally from Ensembl 116 gene models
  (`snpEff build -gtf22`). Building our own avoids downloading the multi-GB prebuilt GRCh38
  database. Run with `-hgvs -canon`, so each variant gets the canonical transcript consequence.
* **ClinVar**: `bcftools annotate` copies the ClinVar ID, `CLNSIG`, `CLNREVSTAT` and `CLNDN` onto
  exact allele matches (same CHROM/POS/REF/ALT after normalisation).
* **gnomAD AF** (optional): candidate sites are SnpEff HIGH or MODERATE impact, or have a ClinVar
  match. Only those positions are queried with `bcftools view -R <sites> <remote URL>`. htslib
  downloads the remote `.tbi` and the BGZF blocks covering those positions, so nothing like the
  11.8 GB file is fetched. `AF` and `AF_grpmax` (the highest frequency across genetic ancestry
  groups) are copied as `gnomAD_AF` and `gnomAD_AF_grpmax`. Non-candidate variants keep a
  missing AF. They are LOW/MODIFIER impact with no ClinVar entry, so they can never reach a
  prioritised tier anyway.

## 7. Rule-based prioritisation (ACMG-inspired, not clinical)

Implemented in `src/cvpipe/prioritise.py` and unit-tested in `tests/test_prioritise.py`.
Thresholds come from `config.prioritisation`.

### Evidence codes

| Code | Rule | Inspired by |
|---|---|---|
| `PVS1_proxy` | SnpEff effect in {stop_gained, frameshift, splice donor/acceptor, start_lost, stop_lost, exon_loss, transcript_ablation} | ACMG PVS1 (null variant) |
| `MODERATE_impact` | SnpEff MODERATE (missense, in-frame indel, ...) | none (triage only) |
| `ClinVar_PLP_starred` | CLNSIG contains Pathogenic/Likely_pathogenic (not "Conflicting"), review status >= 1 star | PS1/PP5-style use of prior assertions |
| `ClinVar_PLP_unstarred` | as above, 0 stars | |
| `ClinVar_BLB` | CLNSIG Benign/Likely_benign | BP6-style |
| `PM2_proxy` | gnomAD AF_grpmax < 0.001 | PM2 (absent/rare in controls) |
| `BS1` | AF_grpmax > 0.01 | BS1 |
| `BA1` | AF_grpmax > 0.05 | BA1 (stand-alone benign) |

### QC gate

A variant is never prioritised if FILTER is not PASS, or QUAL < 30, DP < 8 or GQ < 20.

### Tiers

1. **Tier 1**: passes QC, `ClinVar_PLP_starred`, not BA1.
2. **Tier 2**: passes QC, `PVS1_proxy`, rare or AF unknown, not ClinVar benign, not BS1/BA1.
3. **Tier 3**: passes QC, and either `MODERATE_impact` that is rare or has unknown AF, or
   `ClinVar_PLP_unstarred`. Same benign exclusions.
4. **Tier 4**: everything else.

### Limitations (deliberate and documented)

* This is **not** an ACMG classification. Most criteria are not evaluated: PS2/PM6 (de novo),
  PS3/BS3 (functional), PS4 (case-control), PM1 (hotspots), PM3/BP2 (phasing), PP1/BS4
  (segregation), PP3/BP4 (in-silico predictors), PP4 (phenotype), PM4/BP3 (beyond a crude
  proxy). The proxies have no strength weighting.
* `PVS1_proxy` ignores the ClinGen PVS1 decision tree: it does not consider NMD escape,
  last-exon truncation, alternative transcripts, or whether loss of function is a known
  disease mechanism for the gene.
* No gene-disease validity filter and no inheritance mode. The same AF thresholds are used
  for dominant and recessive disease.
* ClinVar assertions can be outdated or wrong. The 1-star threshold is a convenience, not an
  evidence review.
* AF is only looked up for candidate sites, and gnomAD coverage gaps can make a common
  variant look "rare".
* No allele-balance check: a het call supported by 2 of 9 reads passes the QC gate. On this
  run that let three false-positive frameshifts into Tier 2 (see `docs/RESULTS.md`). I have
  not added a VAF filter, because choosing its threshold on the same benchmark sample would
  overfit; it should be set on a separate validation sample.
* HG002 is a healthy reference individual, so tier 1 and 2 calls are expected to be few. Any
  that appear are most likely carrier, low-penetrance or mis-annotated variants, not
  diagnostic findings.

## 8. Report

`workflow/scripts/make_report.py` calls `cvpipe.report.render_report`, which builds a single
self-contained HTML file (Jinja2 template, matplotlib figures embedded as base64). It contains
QC, the benchmark tables and plots, stratified performance, the variant type breakdown, the
prioritised shortlist and the FP/FN analysis. Because the sample is a GIAB reference, each
shortlisted call is also looked up in the primary caller's hap.py output and labelled TP, FP
or "outside confident regions" (`giab_status`), which shows how far the triage list can be
trusted without orthogonal confirmation. `cvpipe runlog` turns the per-rule Snakemake
`benchmark:` files into a table of wall time and peak RSS.
