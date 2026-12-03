# Results

All numbers below come from one full run of the workflow on GRCh38 chr20 (HG002, GIAB
NISTv4.2.1 truth, confident regions only), executed on 2026-12-03, plus the evidence script
`scripts/error_support.py` run on that output. Nothing here is estimated. The HTML report
(`results/report/report.html`) holds the same tables plus plots; it is not committed because it
is a run output.

* Input: 1,560,497 read pairs after trimming (2x250 bp), mean depth **11.8x**, 67.0 % of chr20
  at >= 10x, 0.47 % duplicates, 99.5 % properly paired, mismatch rate 0.70 %.
* Callers: bcftools 1.25 (`mpileup | call -m`, soft filter `QUAL<20 || DP<5`) and GATK 4.6.2.0
  HaplotypeCaller with GATK's documented hard filters. GATK is the primary caller (annotation,
  prioritisation).

## 1. Headline benchmark (PASS calls, confident regions)

| Caller | Type | Truth | TP | FN | FP | Recall | Precision | F1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| GATK HC | SNV | 71,333 | 65,914 | 5,419 | 1,486 | 92.40 % | 97.80 % | 95.02 % |
| GATK HC | Indel | 11,256 | 8,526 | 2,730 | 1,072 | 75.75 % | 88.83 % | 81.77 % |
| bcftools | SNV | 71,333 | 64,750 | 6,583 | 758 | 90.77 % | 98.84 % | 94.64 % |
| bcftools | Indel | 11,256 | 8,162 | 3,094 | 696 | 72.51 % | 92.14 % | 81.16 % |

**These numbers are low compared with published HG002 results, and that is expected.**
Published HG002 comparisons at ~30x typically show SNV F1 above 99 % for these callers. This run uses 11.8x on
purpose, so it fits on a laptop. At that depth a heterozygous site often has only 2-4 reads
for the alt allele, and both callers lose sensitivity. Section 4 tests that explanation
directly.

### Effect of filtering (ALL vs PASS)

| Caller | Type | Recall ALL -> PASS | Precision ALL -> PASS |
|---|---|---|---|
| GATK | SNV | 93.43 % -> 92.40 % | 97.69 % -> 97.80 % |
| GATK | Indel | 75.77 % -> 75.75 % | 88.72 % -> 88.83 % |
| bcftools | SNV | 95.18 % -> 90.77 % | 93.14 % -> 98.84 % |
| bcftools | Indel | 78.57 % -> 72.51 % | 90.01 % -> 92.14 % |

* The GATK hard filters remove 735 true SNVs to remove 92 false ones (TP 66,649 -> 65,914,
  FP 1,578 -> 1,486). That is 8 true calls lost per false call removed. The thresholds
  (QD, FS, SOR, MQ...) were designed for ~30x data and cost more than they gain here.
* bcftools' `QUAL<20 || DP<5` filter is a real trade-off. It removes 4,247 FP SNVs but
  also 3,147 TP SNVs, which raises precision by 5.7 points and lowers recall by 4.4 points.
  At this depth bcftools without the filter has the best SNV recall of the four call sets
  (95.18 %).

## 2. Stratified performance (PASS)

GIAB v3.6 stratifications, restricted to chr20. "Easy" = not in any difficult region.

| Stratum | GATK SNV recall / precision | GATK indel recall / precision | bcftools indel recall / precision |
|---|---|---|---|
| Not in all-difficult ("easy") | 93.35 % / 98.42 % | 93.30 % / 88.52 % | 89.34 % / 98.54 % |
| All difficult regions | 87.16 % / 94.25 % | 68.19 % / 89.00 % | 65.28 % / 88.74 % |
| Homopolymers >= 7 bp | 88.94 % / 96.61 % | 62.40 % / 89.72 % | 57.21 % / 86.88 % |
| Tandem repeats + homopolymers | 87.48 % / 97.02 % | 66.84 % / 89.26 % | 64.20 % / 88.18 % |
| Low mappability | 76.02 % / 85.57 % | 73.42 % / 78.91 % | 65.19 % / 92.79 % |
| Segmental duplications | 85.83 % / 82.97 % | 83.80 % / 78.81 % | 76.06 % / 92.17 % |

70 % of truth indels on chr20 (7,868 of 11,256) are in a difficult region, and 44 % (4,950)
are in homopolymers of 7 bp or more. The overall indel numbers are therefore mostly a
measure of repeat performance. In easy sequence GATK indel recall is 93.3 %.

## 3. Where the errors are (FP/FN analysis)

Every PASS error is classified by `cvpipe errors`. The class totals add up exactly to the
hap.py PASS FN/FP counts above.

| GATK | SNV | Indel |
|---|---:|---:|
| FN: not called at all | 3,966 | 2,439 |
| FN: called but filtered | 757 | 3 |
| FN: right site, wrong genotype/allele | 696 | 288 |
| FP: no truth variant at the site | 790 | 784 |
| FP: right site, wrong genotype/allele | 696 | 288 |

Enrichment = share of errors in a stratum / share of the confident bases in it (GATK, PASS):

| Stratum | Share of confident bases | FN enrichment | FP enrichment |
|---|---:|---:|---:|
| Homopolymers >= 7 bp | 2.35 % | 10.9x | 7.0x |
| Tandem repeats + homopolymers | 4.86 % | 7.5x | 5.7x |
| Low mappability | 2.26 % | 3.8x | 6.6x |
| Segmental duplications | 1.63 % | 1.8x | 7.1x |
| Easy (not in all-difficult) | 87.42 % | 0.60x | 0.59x |

Missed indels are concentrated in homopolymers and tandem repeats. False SNVs are
concentrated in low-mappability regions and segmental duplications. Of GATK's 1,072 FP
indels, 953 change length by 1-5 bp.

## 4. Hypotheses for the errors, and the evidence

**H1: most misses outside difficult regions are caused by low local depth, not by the
caller.** Read depth (MAPQ >= 20, BQ >= 20) at GATK truth SNVs outside the difficult regions:

| Truth SNV outcome (GATK) | n | Median depth | Depth < 6 |
|---|---:|---:|---:|
| Correctly called (every 20th TP) | 2,817 | 11 | 4.9 % |
| Missed (not called) | 2,890 | 6 | 40.8 % |
| Wrong genotype/allele | 538 | 6 | 49.4 % |
| Called but filtered | 586 | 9 | 16.0 % |

Misses sit at about half the depth of correct calls. 41 % of them have fewer than 6
reads, against 5 % of correct calls. That is consistent with 11.8x Poisson sampling: a
heterozygous site at 5x often has 0-1 alt reads. Wrong-genotype errors look the same, with
hets called hom-ref/hom-alt from too few reads. **Expected fix:** more depth, not a different
caller. Whole-genome 30x would close most of this gap.

**H2: GATK's excess indel FPs in easy sequence are low-VAF calls.** In easy regions GATK
has 410 FP indels against bcftools' 45. Allele depth for PASS indels outside difficult
regions:

| Caller | Decision | n | Median alt reads | Alt reads <= 2 | Median VAF |
|---|---|---:|---:|---:|---:|
| GATK | FP | 408 | 2 | 93.6 % | 0.20 |
| GATK | TP | 3,164 | 7 | 4.6 % | 0.67 |
| bcftools | FP | 47 | 5 | 36.2 % | 0.89 |
| bcftools | TP | 3,027 | 7 | 2.6 % | 0.67 |

(The n differs slightly from the hap.py counts because calls are matched back to the caller's
VCF by position.) Almost all of GATK's easy-region FP indels rest on two reads at about 20 % VAF.
My interpretation is that HaplotypeCaller's local assembly still emits these at low depth,
and none of the indel hard filters (QD, FS, SOR, ReadPosRankSum) tests allele balance.
bcftools' FPs are a different kind: 34 of its 45 easy-region FP indels are allele or local
matches to a real truth variant (`BK=am/lm`), so they are genotype or representation
disagreements, not spurious calls. **Expected fix:**
a minimum alt-read count or VAF filter for het indels, chosen on a separate validation sample
(see section 5), or a caller trained for low coverage such as DeepVariant.

**H3: FP SNVs in segmental duplications and low-mappability regions are mismapped reads.**
FP SNV enrichment is 7.1x in segdups and 6.6x in low mappability, and SNV precision drops to
83-86 % there. The extraction step adds to this. Pairs whose mate mapped to another
chromosome in the source BAM are dropped (see METHODS), and duplicated sequence on other
chromosomes is absent from the chr20-only reference, so reads from paralogues elsewhere
in the genome can only align to chr20. **Expected fix:** align to the whole GRCh38 analysis
set (with decoys and alt-aware handling), which a chr20-only reference cannot offer.

## 5. Variant types and prioritisation (GATK)

107,575 PASS records: 92,181 SNVs, 15,183 indels (8,229 DEL / 6,954 INS) and 211 `*`
spanning-deletion alleles. These are produced when multi-allelic GATK records are split; they
are kept in the table and never prioritised; none of them appears in the hap.py output. Ts/Tv 1.97, het/hom
ratio 2.03. SnpEff impact (PASS): 30 HIGH, 227 MODERATE, 428 LOW, 106,890 MODIFIER.

The prioritisation table holds all 112,130 records, including the 4,555 that fail the GATK
hard filters (these can only be Tier 4). 907 records match a ClinVar allele; 895 of them are Benign/Likely benign, and none is Pathogenic or
Likely pathogenic. gnomAD v4.1 AF was retrieved by remote tabix for 1,091 of the 1,101
candidate sites (HIGH/MODERATE or ClinVar match).

| Tier | Variants |
|---|---:|
| 1. ClinVar P/LP (>= 1 star) | 0 |
| 2. Predicted LoF, rare or AF unknown | 6 |
| 3. Rare missense/in-frame or unstarred ClinVar P/LP | 5 |
| 4. Not prioritised | 112,119 |

Because HG002 is a GIAB sample, the shortlist can be checked against truth (`giab_status`
column in the report):

| Tier | Calls | GIAB TP | GIAB FP | Outside confident regions |
|---|---:|---:|---:|---:|
| 2 (frameshift / splice) | 6 | 0 | 3 | 3 |
| 3 (missense) | 5 | 4 | 1 | 0 |

**Every Tier 2 call that GIAB can score is a false positive.** The three frameshifts
(*NDUFAF5* p.Arg250fs, *EFCAB8* p.Gly268fs and p.Gly548fs) and the *PREX1* missense FP are
all heterozygous calls supported by exactly 2 alt reads at 8-13x depth (VAF 0.15-0.25). They
are the same population of low-VAF artefacts described in H2, and they pass the triage QC gate
because it checks QUAL, DP and GQ but not allele balance. Two of the three Tier 2 splice
variants outside the confident regions (*FRG1DP* and the unnamed Ensembl gene
ENSG00000303040, at 29.09 and 29.11 Mb)
are in segmental duplications at 54-58x depth, about 5x the mean. That pattern points
to collapsed paralogous reads (H3) rather than real variants.

That is the most useful result of this project. **At low coverage, a predicted-LoF filter
mostly enriches for caller artefacts, because real LoF variants are rare and artefacts are
not.** In a clinical setting this is why tiered variants need orthogonal confirmation
(Sanger or a second technology). It is also why allele-balance and mappability checks belong
in the triage QC gate. I have not tuned the gate on this sample: choosing a VAF threshold from
the same benchmark it is evaluated on would overstate its performance.

## 6. Runtime and resources

Host: Intel Core i5-1145G7 (4 cores / 8 threads), WSL2 Ubuntu with 15 GB RAM, `-c 8`.

| Stage | Wall time | Notes |
|---|---:|---|
| Full pipeline, inputs already downloaded | **26 min 50 s** | `make run`; align -> call x2 -> hap.py x2 -> annotate -> report (44 jobs); includes the Ensembl GTF download and SnpEff DB build |
| Streaming chr20 reads from the GIAB BAM | 6 min 29 s | `fetch_reads`, S3 mirror |
| All downloads (first run) | 1 h 53 min | dominated by ClinVar (201 MB) from the NCBI FTP server at about 30 KB/s; reads and truth files (S3 mirror) finished within 12 min and the NCBI stratifications within 17 min |
| Tiny test dataset end to end | 35 s | `make test-run`, conda envs already built (34.6 s measured) |

Per rule (Snakemake `benchmark:` files, summed over scatter jobs):

| Rule | Jobs | Wall time (sum) | CPU time | Peak RSS |
|---|---:|---:|---:|---:|
| GATK HaplotypeCaller | 8 | 53.4 min | 53.8 min | 2.30 GB |
| bcftools mpileup/call | 8 | 14.5 min | 9.3 min | 0.12 GB |
| gnomAD remote tabix | 2 | 11.7 min | 0.8 min | 0.08 GB |
| bwa-mem2 + sort + markdup | 1 | 6.4 min | 33.0 min | 2.74 GB |
| SnpEff DB build | 1 | 2.0 min | 1.9 min | 1.17 GB |
| fastp | 1 | 1.5 min | 3.7 min | 1.28 GB |
| hap.py | 2 | 1.0 min | 0.9 min | 0.62 GB |

* **Peak memory:** 2.74 GB (alignment job); the largest single process seen by GNU time was
  2.34 GB. The pipeline fits comfortably in 8 GB.
* **Disk:** results 1.2 GB, resources (reference, indexes, truth, strata, ClinVar, GTF,
  SnpEff DB) 1.2 GB, conda environments 4.0 GB.
* GATK accounts for most of the compute: its total wall time is 3.7x bcftools' for the same
  chunks. The gnomAD step is network-bound (CPU 0.8 min over 11.7 min).
