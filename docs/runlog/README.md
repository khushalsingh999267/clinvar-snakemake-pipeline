# Run log (full chr20 run, 2026-12-03)

Raw outputs copied from `results/` after the run behind the numbers in
[`../RESULTS.md`](../RESULTS.md):

* `run_info.txt`: host, cores, wall time and peak RSS (GNU `time -v`), disk use
* `rule_resources.tsv`: per-rule wall time, CPU time and peak RSS (Snakemake `benchmark:`)
* `happy.summary.<caller>.csv`: hap.py summary
* `errors.by_kind.<caller>.tsv`, `errors.by_stratum.<caller>.tsv`: `cvpipe errors` tables
* `snv_depth_gatk.tsv`, `indel_support.tsv`: output of `scripts/error_support.py`

`rule_resources.tsv` also includes `fetch_reads` and `bwa_index` from the earlier download
session. In the timed run their outputs were already present.
