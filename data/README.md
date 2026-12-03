# Data provenance

No data is committed except the tiny test set in `.test/data/`. All inputs are public and are
fetched by the workflow (`rule download` / `rule fetch_reads`) into `resources/` and
`results/`. Each URL was checked by hand before use (HTTP 200, size and directory listings),
and every download is MD5-checked: against a published checksum where one exists, otherwise
the computed MD5 is recorded below and in `resources/downloads/*.md5` so later runs can pin it
in `config/config.yaml`.

Accessed: 2026-11-30 / 2026-12-01.

## Sources

| Resource | Version | URL | Size | Checksum (MD5) |
|---|---|---|---|---|
| GRCh38 chr20 reference | UCSC hg38 `chr20.fa.gz` (2014-01-24) | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz | 20,350,590 B | `1d42fbb5014b165373aca053f4f24061` (published in UCSC `md5sum.txt`; verified) |
| HG002 reads | GIAB NIST Illumina HiSeq 2x250 bp, novoalign 3.02.07 GRCh38 BAM (re-merged Feb 2019) | https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam | 130,770,531,934 B (streamed, chr20 only) | GIAB-published `56c30eaa4e2f25ff0ac80ef30e09d78e` (whole file; cannot be verified when streaming a region) |
| Truth VCF | GIAB HG002 NISTv4.2.1 GRCh38 | https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz | 156,252,944 B | `dc750b3807d4af1f7ffec852e9c2f771` (computed; pinned in config) |
| Confident regions | GIAB HG002 NISTv4.2.1 GRCh38 `noinconsistent` BED | https://giab.s3.amazonaws.com/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed | 11,494,021 B | `97265e922a97c69a0391cf3f92a89b8b` (computed; pinned in config) |
| Stratifications | GIAB genome-stratifications v3.6, GRCh38 | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/ | 8 BED.gz files | published `GRCh38-genome-stratifications-md5s.txt`, pinned in config and verified |
| ClinVar | weekly release 2026-11-22 (dated archive) | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz | 201,647,329 B | `540346003685c8bb4e89577f9b905aa6` (computed; pinned in config) |
| Gene models | Ensembl release 116 GTF | https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.chr.gtf.gz | 141,042,687 B | `303c328c550765475caa06f641a6e6b4` (computed; pinned in config) |
| gnomAD | v4.1 genomes, chr20 sites VCF | https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr20.vcf.bgz | 11,838,569,571 B (not downloaded; remote tabix queries at candidate sites only) | n/a |

### Mirrors

GIAB reads and truth files come from GIAB's AWS Open Data mirror (`giab.s3.amazonaws.com`),
which uses the same paths as `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab`. From the test
machine the NCBI host served about 31 KB/s and the S3 mirror about 6.3 MB/s, which turns a
multi-hour chr20 stream into minutes. The S3 mirror only holds stratifications up to v3.3, so
v3.6 stratifications are fetched from NCBI.

## Derived data

| File | Derivation |
|---|---|
| `resources/ref/ref.fa` | decompressed chr20 FASTA, indexed (faidx, dict, bwa-mem2) |
| `results/reads/HG002_R{1,2}.fastq.gz` | chr20 reads streamed from the BAM, `samtools view -F 0x900 -s 42.172`, `collate`, `fastq` (complete pairs only) |
| `resources/truth/*` | truth VCF and BED restricted to chr20 |
| `resources/strata/*.bed` | stratification BEDs restricted to chr20 |
| `resources/clinvar/clinvar.vcf.gz` | ClinVar contig 20, renamed `chr20`, split + left-normalised, REF-mismatched records dropped |
| `resources/snpeff/` | SnpEff DB `GRCh38_chr20_ens116`, built from the Ensembl 116 GTF (contig 20, renamed) |

## Tiny test set (`.test/data/`, committed)

Built by `scripts/make_test_data.sh` from the same sources. It is a 400 kb window,
chr20:32,050,001-32,450,000 (GRCh38, includes *ASXL1*), with every coordinate shifted so the
window becomes a standalone `chr20` contig of 400,000 bp. Reads are the HG002 pairs that
overlap the window at the same ~12x subsampling. Checksums are in `.test/MD5SUMS`.

## Licences and terms

GIAB data are produced by NIST and are public domain. ClinVar is a public NCBI resource.
Ensembl data are freely available without restriction. gnomAD data are released under
CC0 (see gnomad.broadinstitute.org/terms). UCSC hg38 sequence downloads are freely available.
