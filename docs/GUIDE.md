# A beginner's guide to this project

This guide explains the whole project from scratch: what it is for, the biology and
statistics behind it, every step of the pipeline and why each tool was chosen, what went
wrong along the way, and what the results mean. It assumes no genomics background. If a word
is unfamiliar, check the [glossary](#13-glossary) at the end.

Every number in this guide comes from the real run described in [`RESULTS.md`](RESULTS.md).

---

## Contents

1. [The project in one paragraph](#1-the-project-in-one-paragraph)
2. [The questions it answers](#2-the-questions-it-answers)
3. [Biology you need first](#3-biology-you-need-first)
4. [How we measure whether a pipeline is right](#4-how-we-measure-whether-a-pipeline-is-right)
5. [The brain map: what led to what](#5-the-brain-map-what-led-to-what)
6. [The pipeline step by step](#6-the-pipeline-step-by-step)
7. [Engineering choices](#7-engineering-choices)
8. [Problems hit along the way](#8-problems-hit-along-the-way)
9. [Results in plain English](#9-results-in-plain-english)
10. [Detective work: why the errors happen](#10-detective-work-why-the-errors-happen)
11. [The most important finding](#11-the-most-important-finding)
12. [Limitations and next steps](#12-limitations-and-next-steps)
13. [Glossary](#13-glossary)
14. [Where everything is](#14-where-everything-is)

---

## 1. The project in one paragraph

A hospital genetics lab takes a patient's DNA, sequences it and looks for changes
(**variants**) that could explain a disease. Before such a lab trusts its software, it runs
the software on a sample whose correct answer is already known and counts the mistakes. This
project builds that whole chain on a laptop. It goes from raw sequencing reads, through
finding variants, to annotating them and shortlisting the potentially important ones. Then it
checks the answers against the known truth for a reference person called **HG002** and
explains *why* each kind of mistake happens. It is a learning and portfolio project, not a
clinical tool.

---

## 2. The questions it answers

| Question | Where it is answered |
|---|---|
| Can I turn raw DNA reads into a list of variants, reproducibly, on a laptop? | Pipeline (section 6), runtime (section 9.5) |
| How accurate is that list, compared with a trusted answer key? | Benchmark (section 9.2) |
| Are two popular variant callers (bcftools, GATK) equally good? | Section 9.2 |
| *Where* in the genome do the mistakes happen, and *why*? | Sections 9.3 and 10 |
| Which variants might matter medically, and can that shortlist be trusted? | Section 11 |
| What would have to change to do this for real, at scale? | Section 12 and [`SCALING.md`](SCALING.md) |

---

## 3. Biology you need first

### 3.1 DNA, the genome and the reference

* DNA is a long string written in four letters: **A, C, G, T** (bases).
* A human **genome** is about 3.1 billion letters, split into 23 pairs of chromosomes.
  You get one copy of each chromosome from each parent, so at most positions you carry two
  letters.
* The **reference genome** (here **GRCh38**) is an agreed "standard" human sequence. It is
  a coordinate system, not a "correct" or "healthy" genome. We describe any person by how
  they differ from it.
* This project uses only **chromosome 20** (64,444,167 letters, about 2 % of the genome),
  so it fits on a laptop.

### 3.2 Variants

A **variant** is a position where a person differs from the reference.

| Type | Example (reference -> person) | Meaning |
|---|---|---|
| **SNV** (single-nucleotide variant) | `A -> G` | one letter swapped |
| **Insertion** | `A -> ATT` | extra letters added |
| **Deletion** | `GA -> G` | letters removed |
| **Indel** | insertions and deletions together | |

Because you have two copies of each chromosome, each variant also has a **genotype**:

* **heterozygous (het, 0/1)**: one copy has the variant, the other does not
* **homozygous alternate (hom-alt, 1/1)**: both copies have it

A typical person has about 4-5 million variants across the genome. Almost all are harmless.

### 3.3 How sequencing works (short-read Illumina)

1. DNA is chopped into fragments of a few hundred letters.
2. The machine reads a stretch from **each end** of every fragment (a **read pair**). Here
   each read is 250 letters ("2x250").
3. Every letter gets a **quality score** (Phred scale): Q20 = 1 error in 100, Q30 = 1 error
   in 1,000.
4. The output is a **FASTQ** file: millions of reads with their qualities, in no particular
   order and with no position information.

### 3.4 Coverage (depth)

**Depth** = how many reads cover a given position. This project runs at **11.8x mean depth**,
so each position is read about 12 times on average. Clinical genomes usually run at
30x or more.

Depth matters because reads land randomly (roughly a **Poisson** distribution). At a mean of
12x some positions get only 3-5 reads. At a het site, about half the reads carry the variant,
so with 5 reads you may see only 1 or 2 copies of it. That is hard to tell apart from a
sequencing error. **This one fact explains a large part of the results.**

### 3.5 Why some regions are hard

* **Homopolymers** (`AAAAAAAAA`) and **tandem repeats** (`CACACACA`): the sequencer
  miscounts the length, so it is unclear whether an extra `A` is real.
* **Segmental duplications** and **low-mappability** regions: near-identical copies of the
  same sequence exist elsewhere, so a read could belong to several places.
* **Extreme GC content** (very G/C-rich or very A/T-rich DNA): it sequences unevenly.

GIAB publishes **stratification** files that list these regions, so we can measure accuracy
separately inside and outside them.

---

## 4. How we measure whether a pipeline is right

### 4.1 The answer key: GIAB HG002

**Genome in a Bottle (GIAB)**, run by the US National Institute of Standards and Technology,
sequenced a few reference people with many technologies and carefully built a "truth set"
of their variants. **HG002** is one of them, a son from an Ashkenazi trio. The truth set
(v4.2.1) comes with a **confident regions** file. Inside those regions GIAB is confident it
knows every variant, so a disagreement there is our mistake. Outside them, nobody knows the
answer, so calls there are labelled **UNK** (unknown) and not counted.

### 4.2 Counting mistakes

Compare our calls with the truth inside the confident regions:

| | Truth has a variant | Truth has no variant |
|---|---|---|
| **We called a variant** | **TP** (true positive) | **FP** (false positive) |
| **We did not** | **FN** (false negative) | (true negative, not counted) |

From these:

* **Recall** (sensitivity) = TP / (TP + FN): *of the real variants, how many did we find?*
* **Precision** = TP / (TP + FP): *of what we called, how much is real?*
* **F1** = 2 x precision x recall / (precision + recall): one number that balances both.

A clinical lab cares about both. Missing a disease variant (low recall) is dangerous, and
reporting a fake one (low precision) leads to wrong decisions or wasted follow-up tests.

### 4.3 Why comparing variants is harder than it sounds

The same change can be written in different ways. A deletion in a repeat can be placed at
several equivalent positions, for example. A simple "same position, same letters" match
would wrongly call that a mistake. **hap.py** (the GA4GH standard tool) rebuilds the actual
sequences (haplotypes) on both sides and compares those, so equivalent representations
count as matches.

### 4.4 PASS vs ALL

Callers attach a **FILTER** label to each call. `PASS` means the caller trusts it, and
anything else (for example `LowQual`) means it was flagged. We report the **PASS** numbers
as the headline, because that is what a lab would use. We also report **ALL** to show what
the filters cost and gain.

---

## 5. The brain map: what led to what

Every design decision came from a small set of constraints and goals. The map below shows the
chain of reasoning.

```mermaid
flowchart TD
    G1[Goal: show a clinical-style<br/>variant workflow end to end] --> G2[Need a known answer<br/>to measure accuracy]
    G2 --> T[Use GIAB HG002 + v4.2.1 truth set]
    C1[Constraint: a laptop<br/>15 GB RAM, 8 threads] --> D1[One chromosome: chr20]
    C1 --> D2[~12x depth instead of 30x]
    C1 --> D3[Never download whole files:<br/>stream chr20 reads from the BAM,<br/>query gnomAD remotely]
    C1 --> D4[Local SnpEff DB for chr20<br/>instead of VEP cache]
    D2 --> E1[Expect lower recall,<br/>so explain errors, don't hide them]
    T --> B[Benchmark with hap.py<br/>+ GIAB stratifications]
    B --> E1
    E1 --> E2[Error analysis:<br/>which regions, which sizes,<br/>which kind of mistake]
    E2 --> E3[Test hypotheses with evidence:<br/>depth, alt-read support]
    G1 --> A[Annotate: SnpEff + ClinVar + gnomAD]
    A --> P[Rule-based ACMG-inspired triage]
    P --> V[Check the shortlist against truth]
    V --> F[Key finding: LoF shortlist<br/>is mostly artefacts at low depth]
    G3[Goal: someone else can rerun it] --> R1[Snakemake + pinned conda envs]
    G3 --> R2[Checksums for every download]
    G3 --> R3[Tests + CI + tiny test dataset]
    G4[Goal: compare approaches] --> K[Two callers: bcftools and GATK]
    K --> B
```

The same story in words:

1. **Goal:** demonstrate the workflow a clinical genomics lab runs, and prove it works.
2. **"Prove it works"** needs an answer key, which led to **GIAB HG002**.
3. **The laptop limit** forced **chromosome 20 at ~12x**, and also a rule against
   downloading large files: stream only chr20 reads, build a small annotation database and
   query gnomAD over the network.
4. **Lower depth means lower accuracy.** Instead of hiding that, the project **explains** it:
   stratified benchmarking, then an error analysis, then hypotheses tested with evidence.
5. **"Clinical-style"** means going beyond calling: annotate the variants, shortlist the
   important ones, and (because the truth is known) **check the shortlist itself**. That
   check produced the most important finding.
6. **Someone else must be able to rerun it**, which led to a workflow manager, pinned
   software versions, checksums, tests, a tiny test dataset and automatic CI.

---

## 6. The pipeline step by step

```mermaid
flowchart LR
    A[Download<br/>reference, truth,<br/>strata, ClinVar, GTF] --> B[Stream chr20 reads<br/>from GIAB BAM -> FASTQ]
    B --> C[fastp<br/>trim + QC]
    C --> D[bwa-mem2 align<br/>sort + markdup]
    D --> E1[bcftools call]
    D --> E2[GATK HaplotypeCaller]
    E1 --> F[gather, split,<br/>normalise, filter]
    E2 --> F
    F --> H[hap.py benchmark<br/>+ error analysis]
    F --> I[SnpEff -> ClinVar -> gnomAD]
    I --> J[prioritise]
    D --> Q[samtools stats, mosdepth]
    C --> M[MultiQC]
    Q --> M
    H --> R[HTML report]
    J --> R
    M --> R
```

Each step below covers what it does, how it works, why this tool was chosen, and what to
check in its output.

### Step 1: Get the data (`rule download`, `rule fetch_reads`)

**What:** fetch the chr20 reference sequence, the GIAB truth files, the GIAB stratification
files, ClinVar and the Ensembl gene models. Each download is checked against an **MD5
checksum**, a fingerprint that changes if even one byte differs.

**Reads, the clever part:** GIAB provides HG002 as a 131 GB aligned file (BAM).
Downloading it was not an option. A BAM with an index supports **range queries**, so
`samtools view` can stream *only the chr20 portion* over HTTPS. While streaming, it keeps
17.2 % of read pairs (`-s 42.172` means random seed 42 and fraction 0.172), which
brings ~70x down to ~12x. It then converts them back to FASTQ, so the pipeline starts from
raw reads like a real new sample.

**Why re-align at all?** To exercise the whole workflow (trimming, alignment, duplicate
marking) instead of trusting someone else's alignment.

**Choices:** GIAB's AWS mirror instead of the NCBI server. Measured from this machine, NCBI
gave about 31 KB/s and the mirror about 6.3 MB/s.

### Step 2: Read QC (`fastp`, `MultiQC`)

**What:** fastp removes adapter sequences (artificial DNA added during library preparation)
and low-quality ends, and drops reads shorter than 50 letters. It also reports quality
statistics.

**Why fastp:** a single fast program that does trimming and QC together. It replaces the
older FastQC + Trimmomatic pair.

**MultiQC** collects the QC output of every tool into one HTML page.

**Result here:** 1,560,497 read pairs passed, and 89.84 % of bases were Q30 or better.

### Step 3: Alignment (`bwa-mem2`, `samtools`)

**What:** work out where in the reference each read came from.

**How it works:** bwa-mem2 builds an index of the reference (an FM-index, a compressed
structure that allows very fast exact-substring lookups). For each read it finds short exact
**seeds**, then **extends** them into a full alignment that allows mismatches and small
gaps. Each alignment gets a **mapping quality (MAPQ)**, the confidence that the position is
right. It is low when the read fits equally well in several places.

**Then:**

* `samtools fixmate` + `sort`: order reads by position.
* `samtools markdup`: flag **duplicates**, copies of the same original fragment made by PCR
  amplification. Counting them would fake extra evidence. Here only 0.47 % were duplicates.
* `samtools stats` and `mosdepth`: alignment statistics and depth.

**Why bwa-mem2:** the standard short-read aligner, about 2-3x faster than the original
bwa-mem with identical results.

**Result here:** 99.97 % of reads mapped, 99.5 % properly paired, mean depth 11.8x, and
67.0 % of chr20 covered at 10x or more.

### Step 4: Variant calling (`bcftools`, `GATK HaplotypeCaller`)

**What:** at each position, decide whether the reads show a variant and what the genotype is.

**How bcftools works:** it stacks the reads at each position (a **pileup**). It uses the base
qualities to calculate how likely each genotype is (0/0, 0/1, 1/1), then picks the most
likely one. It is fast and simple, and it looks at each position more or less on its own.

**How GATK HaplotypeCaller works:** it finds "active regions" where reads disagree with
the reference and re-assembles the reads there into candidate **haplotypes** (local de-novo
assembly). It then scores every read against every haplotype with a pair-HMM (a probability
model of sequencing errors). Because it looks at whole stretches, it usually handles indels
better.

**Why two callers?** Comparing them shows how much results depend on the tool, and it is
something a lab would do before choosing one.

**Scatter-gather:** chr20 is split into 8 chunks that are called in parallel and then joined.
This is how real pipelines go fast.

**Clean-up after calling:**

* **split multi-allelic records**: one line per alternative allele
* **left-normalise**: write each indel in its standard leftmost form, so comparisons are fair
* **soft filter**:
  * bcftools: label `LowQual` if QUAL < 20 or depth < 5
  * GATK: the "hard filters" GATK recommends when there are too few samples for its machine-learning filter

### Step 5: Benchmarking (`hap.py` + `cvpipe errors`)

**What:** compare each caller's PASS calls with the GIAB truth inside the confident regions,
overall and inside each stratification (homopolymers, segmental duplications and so on).

**Why hap.py:** it is the GA4GH reference tool, it compares haplotypes (section 4.3), and
it does stratification natively. rtg vcfeval was the fallback if hap.py could not be
installed.

**Error analysis:** this project's own code (`src/cvpipe/errors.py`) sorts every mistake into:

| Class | Meaning |
|---|---|
| `FN_not_called` | real variant, caller said nothing |
| `FN_filtered` | caller found it, but its own filter removed it |
| `*_genotype_or_allele_mismatch` | right place, wrong genotype or wrong allele |
| `FP_no_truth_variant` | caller invented a variant |

It then calculates **enrichment**: the share of errors inside a region type divided by that
region's share of the genome. Enrichment of 10x means errors are 10 times more common there
than you would expect by chance.

### Step 6: Annotation (`SnpEff`, ClinVar, gnomAD)

A raw variant is just "position 13,801,585: GA -> G". Annotation adds meaning.

* **SnpEff** uses gene models (where genes, exons and coding sequence are) to predict the
  **effect** on each gene. For example *frameshift* (shifts the protein's reading frame,
  usually destroying it), *missense* (changes one amino acid) or *intron* (between exons,
  usually harmless). It also rates the **impact**: HIGH, MODERATE, LOW or MODIFIER.
  * *Why SnpEff instead of VEP:* VEP's offline cache is many GB. SnpEff can build a small
    chr20-only database from the Ensembl gene file, which fits the laptop constraint.
* **ClinVar** is NCBI's public database of what labs have reported about variants
  (Pathogenic, Likely pathogenic, Uncertain, Likely benign, Benign). Each entry has a
  **review status in stars** that shows how well supported it is. Variants are matched by
  exact position and allele.
* **gnomAD** records how common each variant is in large population datasets (this
  pipeline uses the gnomAD v4.1 *genomes* release, tens of thousands of whole genomes). A variant
  that is common in healthy people is very unlikely to cause a rare disease. The **grpmax
  AF** is the highest frequency across ancestry groups, the strictest test. The file for
  chr20 alone is 11.8 GB. Instead of downloading it, the pipeline asks the server for just the
  ~1,100 positions it needs (**remote tabix**: the index tells htslib which small blocks of
  the remote file to fetch).

### Step 7: Prioritisation (`cvpipe prioritise`)

Clinical labs classify variants with the **ACMG/AMP guidelines**: 28 evidence criteria
such as *PVS1 (null variant in a gene where loss of function causes disease)*, *PM2 (absent
or very rare in population databases)* and *BA1 (too common to cause disease)*. A trained
scientist weighs these together.

This project uses a **simplified, transparent rule set inspired by a few of those
criteria**. It is for triage only:

1. **QC gate:** ignore calls that are not PASS, or have QUAL < 30, depth < 8 or genotype
   quality < 20.
2. **Tier 1:** ClinVar Pathogenic/Likely pathogenic with at least 1 review star.
3. **Tier 2:** predicted loss of function (frameshift, stop-gained, splice-site, and so on)
   that is rare or has no frequency data.
4. **Tier 3:** rare missense / in-frame changes, or ClinVar P/LP with no stars.
5. **Tier 4:** everything else.

Common variants (AF > 5 %, BA1-like) and ClinVar Benign variants are excluded.

### Step 8: Report

One self-contained HTML file contains the QC tables, the benchmark tables and dot plots,
stratified performance, variant counts, the shortlist with each call's GIAB status, and the
error analysis. MultiQC produces a second report for per-tool QC.

---

## 7. Engineering choices

| Choice | Why | What it replaces / avoids |
|---|---|---|
| **Snakemake** workflow | Steps are rules with inputs and outputs. Snakemake works out the order, runs independent steps in parallel, and reruns only what changed. | A fragile shell script that reruns everything |
| **One conda environment per step, exact versions** (e.g. `samtools=1.25`) | The same versions are installed everywhere. Separate environments avoid conflicts (mosdepth and samtools 1.25 wanted different library versions). | "Works on my machine" |
| **MD5 checksums** for every download | Proves the input is exactly the file that was used | Silent changes to remote files |
| **A Python package (`src/cvpipe`) with type hints and docstrings** | Logic is testable and reusable outside Snakemake | Big inline scripts nobody can test |
| **63 unit tests (pytest)** | Each parser and rule is checked on small hand-made examples | Bugs found only after a 30-minute run |
| **ruff** | One fast linter + formatter for consistent code | Style debates, simple bugs |
| **Tiny test dataset (3.9 MB)** | A 400 kb slice of chr20, with coordinates shifted into a standalone contig, runs end to end in about 35 s | Testing only on the 30-minute full run |
| **GitHub Actions CI** | Every push runs lint, tests and the tiny pipeline on a clean machine | Breaking changes going unnoticed |
| **`Makefile`** | `make run`, `make test-run`, `make lint` | Remembering long commands |
| **Results written by the pipeline, then copied into docs** | Every number in the docs is traceable to a run | Hand-typed or estimated numbers |

---

## 8. Problems hit along the way

Real projects hit problems. These are the ones that happened here, and what they taught.

| Problem | Cause | Fix | Lesson |
|---|---|---|---|
| Downloads crawling at ~31 KB/s | NCBI FTP server speed from this network | Switched GIAB files to their AWS mirror (~6.3 MB/s) | Check mirrors. The same data is often hosted in several places. |
| ClinVar processing produced an empty file | ClinVar's VCF has no `##contig` header lines, so the rename tool silently failed | Rename the chromosome in a simple text step and add the header line | Inspect file headers. Assumptions about formats break pipelines. |
| Test run tried to download full-size files | Snakemake **merges** an override config into the default one, so the full list of stratifications leaked in | Select stratifications with a **list** (lists are replaced, not merged) | Know how your tools combine configuration. |
| ClinVar annotation failed | `bcftools annotate` needs an indexed input file | Index the SnpEff output | Indexes are part of the data contract. |
| Error counts did not match hap.py's PASS numbers | Filtered calls were being counted as errors | Ignore filtered calls and add an explicit `FN_filtered` class. Totals now match hap.py exactly. | Always reconcile your own numbers against the reference tool. |
| First CI run failed | `snakemake --lint` treats style suggestions as failures | Fixed all 31 suggestions (logs for every rule, parameters instead of globals, scripts instead of inline code) | CI catches what your laptop forgives. |

---

## 9. Results in plain English

### 9.1 Did the input look healthy?

Yes. 99.97 % of reads mapped, 0.47 % were duplicates, and the mismatch rate was 0.70 %, all
normal for good Illumina data. The weak point is depth: a mean of 11.8x, with only 67 % of
the chromosome at 10x or more. That is a deliberate choice that shapes everything below.

### 9.2 How accurate were the calls?

Inside the confident regions of chr20 the truth has **71,333 SNVs** and **11,256 indels**.

| Caller | Type | Recall | Precision | F1 |
|---|---|---:|---:|---:|
| GATK | SNV | 92.40 % | 97.80 % | 95.02 % |
| GATK | Indel | 75.75 % | 88.83 % | 81.77 % |
| bcftools | SNV | 90.77 % | 98.84 % | 94.64 % |
| bcftools | Indel | 72.51 % | 92.14 % | 81.16 % |

**How to read this:**

* Out of every 100 real SNVs, GATK found about 92. Out of every 100 SNVs it reported, about
  98 were real.
* Indels are much harder for both callers.
* These numbers are **well below** published results at 30x (SNV F1 above 99 %). That is
  expected at 12x, and the next sections show it is mostly a depth and repeat effect.
* GATK finds slightly more (higher recall) and bcftools makes fewer false calls (higher
  precision). Their F1 scores are close.

**Filters are a trade-off, not free quality:**

* GATK's hard filters removed 735 true SNVs to remove 92 false ones, about **8 true calls lost
  per false call removed**. The filter thresholds were designed for ~30x data.
* bcftools' `QUAL<20 || DP<5` filter removed 4,247 false SNVs and 3,147 true ones. That
  raised precision by 5.7 points but lowered recall by 4.4.

### 9.3 Where are the mistakes?

| Region | GATK indel recall |
|---|---:|
| "Easy" (not in any difficult region) | 93.30 % |
| All difficult regions | 68.19 % |
| Homopolymers >= 7 bp | 62.40 % |

70 % of chr20's truth indels (7,868 of 11,256) sit in difficult regions, and 44 % (4,950)
in long homopolymers. So the overall indel score mostly measures performance in repeats. In
easy sequence GATK finds 93 % of indels.

Error **enrichment** for GATK (1 = as expected by chance):

| Region | Missed variants (FN) | False calls (FP) |
|---|---:|---:|
| Homopolymers >= 7 bp | 10.9x | 7.0x |
| Tandem repeats + homopolymers | 7.5x | 5.7x |
| Low mappability | 3.8x | 6.6x |
| Segmental duplications | 1.8x | 7.1x |
| Easy regions | 0.60x | 0.59x |

**Plain English:** misses pile up in repeats, false calls pile up where reads can be
misplaced (duplicated or low-mappability sequence), and easy regions have fewer errors than
average.

### 9.4 What did the variant list look like?

For GATK there were 107,575 PASS calls: 92,181 SNVs and 15,183 indels.

* **Ts/Tv ratio:** 1.97. Transitions (A<->G, C<->T) are about twice as common as
  transversions in real human variation. A value near 2 for a whole genome is a common
  sanity check, and a value far lower would suggest lots of random errors.
* **Het/hom ratio:** 2.03, a typical value for one person.
* **SnpEff impact:** 30 HIGH, 227 MODERATE, 428 LOW, 106,890 MODIFIER. Most variants are
  outside coding sequence, as expected.
* **ClinVar:** 907 calls match a ClinVar entry. 895 of them are Benign/Likely benign, and
  none are Pathogenic. That fits HG002, a healthy reference person.

### 9.5 How long and how big?

* **Full pipeline** (inputs already downloaded): **26 min 50 s** on an Intel i5 laptop
  (8 threads, 15 GB RAM in WSL2).
* **Peak memory:** 2.74 GB (the alignment step).
* **Biggest compute cost:** GATK, 53 minutes of job time spread over 8 parallel chunks,
  about 3.7x bcftools.
* **First-time downloads:** 1 h 53 min, almost all of it ClinVar from a slow FTP server.
* **Disk:** 1.2 GB results + 1.2 GB resources + 4.0 GB of software environments.

---

## 10. Detective work: why the errors happen

Saying "accuracy is lower at low depth" is a guess until you test it. The script
`scripts/error_support.py` tested three hypotheses with evidence.

### Hypothesis 1: misses in easy regions are caused by low depth

**Test:** measure read depth at GATK's correctly called SNVs and at the ones it missed, outside
difficult regions.

| Outcome | Median depth | Positions with depth < 6 |
|---|---:|---:|
| Correctly called | 11 | 4.9 % |
| Missed | 6 | 40.8 % |
| Wrong genotype | 6 | 49.4 % |

**Verdict: supported.** Missed variants sit at half the depth of correct ones. At 5-6 reads a
het variant may show only 1-2 supporting reads, which looks just like a sequencing error.
The fix is more depth, not a different caller.

### Hypothesis 2: GATK's extra false indels are weakly supported calls

**Observation:** in easy regions GATK had 410 false indels, against 45 for bcftools.

**Test:** count how many reads support each called indel (alt reads) and the variant allele
fraction (**VAF** = alt reads / all reads).

| Caller | Call type | Median alt reads | Alt reads <= 2 | Median VAF |
|---|---|---:|---:|---:|
| GATK | false | 2 | 93.6 % | 0.20 |
| GATK | true | 7 | 4.6 % | 0.67 |

**Verdict: supported.** Almost all of GATK's false indels rest on just 2 reads at about 20 %
VAF, while a real het should be near 50 %. None of GATK's indel filters checks allele
balance, so these pass. The fix would be a minimum alt-read count or VAF filter, chosen
on a *different* validation sample.

### Hypothesis 3: false SNVs in duplicated regions come from misplaced reads

**Evidence:** false SNVs are 7.1x enriched in segmental duplications and 6.6x in
low-mappability regions, and SNV precision drops to 83-86 % there. The pipeline aligns only
to chr20, so reads that really belong to a near-identical copy on another chromosome have
nowhere else to go.

**Verdict: consistent with the data.** It would be tested properly by aligning to the whole
genome.

---

## 11. The most important finding

The shortlist (Tiers 1-3) had **11 variants**: 6 in Tier 2 (predicted loss of function) and
5 in Tier 3 (rare missense). Because HG002's truth is known, each could be checked:

| Tier | Calls | Real (TP) | False (FP) | Outside confident regions |
|---|---:|---:|---:|---:|
| 2 (loss of function) | 6 | 0 | 3 | 3 |
| 3 (missense) | 5 | 4 | 1 | 0 |

* **Every Tier 2 call that could be checked was false.** All three were frameshifts called as
  het with exactly **2 supporting reads** at 8-13x depth (VAF 0.15-0.25), the same pattern
  as Hypothesis 2.
* Two of the three uncheckable Tier 2 calls sit in segmental duplications at 54-58x depth,
  about 5x the average. Piled-up reads from paralogous copies (Hypothesis 3) are the likely
  explanation.
* Tier 3 held up well: 4 of 5 were real.

**Why this matters:** real loss-of-function variants are rare in any person, but sequencing
artefacts are everywhere. A filter for "dramatic" changes therefore pulls artefacts to the
top, especially at low depth. That is exactly why clinical labs:

1. confirm reportable variants with a second method (orthogonal confirmation, e.g. Sanger
   sequencing), and
2. check allele balance and mapping quality before a variant reaches a report.

**A deliberate non-fix:** adding a VAF filter would have removed these false calls. But
choosing the threshold *by looking at this sample's errors* and then reporting accuracy *on
the same sample* is **overfitting**: the numbers would look better than they really are. The
right way is to set it on a separate validation sample, so it is documented as a limitation
instead.

---

## 12. Limitations and next steps

**Limitations:**

* One person, one chromosome, ~12x. Accuracy is limited by depth.
* Aligning to chr20 only inflates errors in duplicated regions.
* GIAB confident regions leave out the hardest parts of the genome, so real-world error rates
  are higher.
* The triage covers a handful of ACMG criteria in simplified form. There is no gene-disease
  knowledge, inheritance pattern, patient phenotype, splice or missense prediction scores,
  or expert review. **It is not clinical classification.**

**What would change for real use** (detail in [`SCALING.md`](SCALING.md)):

* 30x whole genome, aligned to the full GRCh38 analysis set.
* A stronger caller (DeepVariant) and validation on all seven GIAB samples, with accuracy
  targets set before testing.
* VEP with MANE transcripts, SpliceAI, REVEL/AlphaMissense and full gnomAD.
* Real ACMG/ClinGen rules tied to gene panels, plus clinical scientist review.
* Containers, cloud execution, cost tracking, sample-swap and contamination checks.

---

## 13. Glossary

| Term | Meaning |
|---|---|
| **Allele** | One version of the sequence at a position (reference allele vs alternate allele) |
| **Alignment / mapping** | Placing each read at its position in the reference |
| **BAM / CRAM** | Binary file of aligned reads (CRAM is a smaller compressed form) |
| **Benchmark** | Comparing results with a known truth to measure accuracy |
| **ClinVar** | Public database of clinical interpretations of variants |
| **Confident regions** | Parts of the genome where GIAB's truth is reliable |
| **Coverage / depth** | Number of reads covering a position |
| **Duplicate reads** | PCR copies of the same DNA fragment; flagged so they are not double-counted |
| **F1** | Balance of precision and recall (their harmonic mean) |
| **FASTQ** | Text file of raw reads plus base quality scores |
| **FN / FP / TP** | Missed variant / false call / correct call |
| **GIAB** | Genome in a Bottle: reference samples with carefully built truth sets |
| **gnomAD** | Large database of variant frequencies in the general population |
| **Haplotype** | The sequence on one copy of a chromosome |
| **Het / hom-alt** | Variant on one copy / on both copies |
| **Homopolymer** | A run of the same letter, e.g. `AAAAAAAA` |
| **Indel** | Insertion or deletion |
| **LoF (loss of function)** | A change predicted to destroy the gene's product (e.g. frameshift, stop-gained) |
| **MAPQ** | Confidence that a read is placed correctly |
| **Phred quality** | Error probability as a score: Q20 = 1 % error, Q30 = 0.1 % |
| **Precision** | Share of reported variants that are real |
| **Recall / sensitivity** | Share of real variants that were found |
| **Reference genome** | The standard sequence used as coordinates (GRCh38) |
| **SNV** | Single-letter change |
| **Stratification** | Splitting the genome into region types to measure accuracy separately |
| **Ts/Tv** | Ratio of transitions to transversions; ~2 suggests real variation |
| **VAF** | Variant allele fraction = reads with the variant / all reads at that position |
| **VCF** | Standard text format for variant calls |

---

## 14. Where everything is

**On this machine:** `/home/khushal/projects/clinvar-snakemake-pipeline` inside WSL (Ubuntu).
From Windows File Explorer open
`\\wsl.localhost\Ubuntu\home\khushal\projects\clinvar-snakemake-pipeline`.

**Online:** https://github.com/khushalsingh999267/clinvar-snakemake-pipeline

| Path | What is there |
|---|---|
| `README.md` | Short overview and headline results |
| `docs/GUIDE.md` | This guide |
| `docs/METHODS.md` | Exact technical method for each step |
| `docs/RESULTS.md` | All results with every number |
| `docs/SCALING.md` | What would change at production scale |
| `docs/runlog/` | Raw outputs of the run that the numbers come from |
| `docs/dag.png` | Diagram of how the pipeline steps connect |
| `config/config.yaml` | All settings for the full run (sources, versions, thresholds) |
| `workflow/` | The Snakemake pipeline: rules, software environments, helper scripts |
| `src/cvpipe/` | The project's own Python code (parsing, metrics, errors, triage, report) |
| `tests/` | Unit tests |
| `.test/data/` | The tiny 3.9 MB test dataset |
| `data/README.md` | Where every input file came from, with checksums |
| `results/` *(not on GitHub)* | Everything the full run produced, including `report/report.html` |
| `resources/` *(not on GitHub)* | Downloaded and prepared reference data |

**To rerun it yourself:**

```bash
conda env create -f environment.yml
conda activate cvsm
make test-run      # ~35 s once software is installed
make run CORES=8   # full chr20 run
```

Then open `results/report/report.html` in a browser.
