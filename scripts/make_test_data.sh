#!/usr/bin/env bash
# Build the tiny CI dataset in .test/ from the same public sources as the full run.
# Window: chr20:32,050,001-32,450,000 (GRCh38, 400 kb, includes ASXL1), reads at ~12x.
# Requires samtools/bcftools/bgzip on PATH (the `cvsm` dev env) and network access.
# Files already downloaded (and MD5-checked) by the full run in resources/downloads/ are reused.
set -euo pipefail

START=32050001
END=32450000
FRAC=42.172
OUT=.test/data
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
cd "$(dirname "$0")/.."
mkdir -p "$OUT"
SHIFT="python scripts/shift_coords.py"
GIAB=https://giab.s3.amazonaws.com  # AWS Open Data mirror of ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
GIAB_NCBI=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
BAM=$GIAB/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam
TRUTH=$GIAB/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark
STRAT=$GIAB_NCBI/release/genome-stratifications/v3.6/GRCh38@all
CLINVAR=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz
GTF=https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.chr.gtf.gz
CACHE=resources/downloads

# get NAME URL -> prints a local path: the full run's cached copy if present, else a download.
get() {
  if [ -s "$CACHE/$1" ]; then echo "$CACHE/$1"; return; fi
  curl -sSfL --retry 8 --retry-all-errors --retry-delay 10 -o "$TMP/$1" "$2"
  echo "$TMP/$1"
}

echo "reference window"
gzip -cd "$(get reference.fa.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz)" > "$TMP/chr20.fa"
samtools faidx "$TMP/chr20.fa"
samtools faidx "$TMP/chr20.fa" "chr20:$START-$END" | sed "1s/.*/>chr20/" | bgzip -c > "$OUT/ref.fa.gz"

echo "reads (remote region query, ~12x)"
if [ ! -s "$OUT/reads_R1.fastq.gz" ]; then
(cd "$TMP" && samtools view -u -F 0x900 -s "$FRAC" "$BAM" "chr20:$START-$END" \
  | samtools collate -u -O -T "$TMP/col" - \
  | samtools fastq -n -s /dev/null -0 /dev/null -1 "$PWD/r1.fq" -2 "$PWD/r2.fq" -)
gzip -9 -c "$TMP/r1.fq" > "$OUT/reads_R1.fastq.gz"
gzip -9 -c "$TMP/r2.fq" > "$OUT/reads_R2.fastq.gz"
fi

echo "truth VCF + confident BED"
bcftools view -t "chr20:$START-$END" "$(get truth.vcf.gz "$TRUTH.vcf.gz")" -o "$TMP/truth.vcf"
$SHIFT vcf "$TMP/truth.vcf" "$TMP/truth.shift.vcf" --start $START --end $END
bgzip -c "$TMP/truth.shift.vcf" > "$OUT/truth.vcf.gz"
awk '$1=="chr20"' "$(get truth.bed "${TRUTH}_noinconsistent.bed")" > "$TMP/conf.bed"
$SHIFT bed "$TMP/conf.bed" "$OUT/confident.bed" --start $START --end $END

echo "stratifications"
for pair in all_difficult:Union/GRCh38_alldifficultregions             not_in_all_difficult:Union/GRCh38_notinalldifficultregions             low_mappability:Mappability/GRCh38_lowmappabilityall             tandem_repeats_homopolymers:LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5; do
  key=${pair%%:*}; s=${pair#*:}; n=$(basename "$s")
  gzip -cd "$(get "strat_$key.bed.gz" "$STRAT/$s.bed.gz")" | awk '$1=="chr20"' > "$TMP/$n.bed"
  $SHIFT bed "$TMP/$n.bed" "$TMP/$n.shift.bed" --start $START --end $END
  gzip -9 -c "$TMP/$n.shift.bed" > "$OUT/strat_$n.bed.gz"
done

echo "ClinVar (keeps Ensembl-style contig '20' so the rename step is exercised)"
bcftools view -t "20:$START-$END" "$(get clinvar.vcf.gz "$CLINVAR")" -o "$TMP/clinvar.vcf"
$SHIFT vcf "$TMP/clinvar.vcf" "$TMP/clinvar.shift.vcf" --start $START --end $END
bgzip -c "$TMP/clinvar.shift.vcf" > "$OUT/clinvar.vcf.gz"

echo "gene models (genes fully inside the window)"
gzip -cd "$(get genes.gtf.gz "$GTF")" | awk -F'\t' '$1=="20"' > "$TMP/genes.gtf"
$SHIFT gtf "$TMP/genes.gtf" "$TMP/genes.shift.gtf" --start $START --end $END
gzip -9 -c "$TMP/genes.shift.gtf" > "$OUT/genes.gtf.gz"

md5sum "$OUT"/* | sed "s#$OUT/##" > .test/MD5SUMS
du -ch "$OUT"/* | tail -1
