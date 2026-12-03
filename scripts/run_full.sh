#!/usr/bin/env bash
# Run the full chr20 workflow and write a run log: wall time, peak RSS, disk used.
# Usage: bash scripts/run_full.sh [CORES]
set -euo pipefail
cd "$(dirname "$0")/.."
CORES=${1:-4}
LOG=results/runlog
mkdir -p "$LOG"

{
  echo "date_start: $(date -Is)"
  echo "host_cpu: $(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}')"
  echo "host_threads: $(nproc)"
  echo "host_mem_gb: $(free -g | awk '/Mem:/{print $2}')"
  echo "cores_used: $CORES"
} > "$LOG/run_info.txt"

# GNU time reports the peak RSS of the largest single process in the tree; per-rule peaks come
# from Snakemake benchmark files (results/runlog/rule_resources.tsv).
/usr/bin/time -v -o "$LOG/time_v.txt" \
  snakemake --use-conda --conda-frontend conda --printshellcmds -c "$CORES" \
  --configfile config/config.yaml 2>&1 | tee "$LOG/snakemake.log"

{
  echo "date_end: $(date -Is)"
  grep -E "Elapsed \(wall clock\)|Maximum resident set size" "$LOG/time_v.txt" | sed 's/^\s*//'
  echo "disk_results: $(du -sh results | cut -f1)"
  echo "disk_resources: $(du -sh resources | cut -f1)"
  echo "disk_conda_envs: $(du -sh .snakemake/conda 2>/dev/null | cut -f1)"
} >> "$LOG/run_info.txt"
cat "$LOG/run_info.txt"
