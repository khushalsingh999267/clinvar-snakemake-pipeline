"""Snakemake ``script:`` for ``rule stratification_tsv``: hap.py ``--stratification`` file.

hap.py expects one ``NAME<TAB>BED`` line per stratum, with paths it can resolve from its own
working directory, so absolute paths are written.
"""

from pathlib import Path

snakemake = globals()["snakemake"]  # injected by Snakemake

names = list(snakemake.params.names)
beds = list(snakemake.input)
if len(names) != len(beds):
    raise ValueError(f"{len(names)} stratum names but {len(beds)} BED files")
with open(snakemake.output[0], "w") as fh:
    for name, path in zip(names, beds, strict=True):
        fh.write(f"{name}\t{Path(path).resolve()}\n")
with open(snakemake.log[0], "w") as log:
    log.write(f"{len(names)} strata written\n")
