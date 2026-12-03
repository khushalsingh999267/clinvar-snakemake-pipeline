"""Snakemake ``script:`` for ``rule scatter_regions``: split one contig into equal BED chunks."""

from pathlib import Path

snakemake = globals()["snakemake"]  # injected by Snakemake


def contig_length(fai: str, contig: str) -> int:
    """Return the length of ``contig`` from a samtools ``.fai`` index."""
    with open(fai) as fh:
        for line in fh:
            name, length = line.split("\t")[:2]
            if name == contig:
                return int(length)
    raise ValueError(f"{contig} not in {fai}")


def write_chunks(contig: str, length: int, outputs: list[str]) -> None:
    """Write ``len(outputs)`` contiguous, non-overlapping BED intervals covering the contig."""
    step = -(-length // len(outputs))
    for i, path in enumerate(outputs):
        start, end = i * step, min((i + 1) * step, length)
        Path(path).write_text(f"{contig}\t{start}\t{end}\n")


contig = snakemake.params.contig
length = contig_length(snakemake.input[0], contig)
write_chunks(contig, length, list(snakemake.output))
with open(snakemake.log[0], "w") as log:
    log.write(f"{contig}: {length} bp in {len(snakemake.output)} chunks\n")
