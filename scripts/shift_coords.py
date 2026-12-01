"""Cut a window out of chr20 resources and shift coordinates so the window starts at 1.

Used only to build the tiny CI dataset in ``.test/``. The window becomes a standalone contig
(same name, shorter length), so every downstream tool sees a small but internally consistent
genome: reference, truth VCF/BED, stratification BEDs, ClinVar and gene models.

Usage:
    python shift_coords.py vcf  IN OUT --start S --end E [--length L]
    python shift_coords.py bed  IN OUT --start S --end E
    python shift_coords.py gtf  IN OUT --start S --end E
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path


def _open(path: str, mode: str = "rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def shift_vcf(src: str, dst: str, start: int, end: int, length: int) -> None:
    """Keep records with start <= POS <= end and subtract start-1 from POS."""
    off = start - 1
    with _open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith("##contig="):
                line = re.sub(r"length=\d+", f"length={length}", line)
                fout.write(line)
            elif line.startswith("#"):
                fout.write(line)
            else:
                cols = line.split("\t")
                pos = int(cols[1])
                if start <= pos and pos + len(cols[3]) - 1 <= end:
                    cols[1] = str(pos - off)
                    fout.write("\t".join(cols))


def shift_bed(src: str, dst: str, start: int, end: int) -> None:
    """Clip BED intervals to the window (1-based inclusive start..end) and shift them."""
    off = start - 1
    with _open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if not line.strip() or line.startswith(("#", "track")):
                continue
            cols = line.rstrip("\n").split("\t")
            s, e = max(int(cols[1]), off), min(int(cols[2]), end)
            if s < e:
                fout.write("\t".join([cols[0], str(s - off), str(e - off), *cols[3:]]) + "\n")


def shift_gtf(src: str, dst: str, start: int, end: int) -> None:
    """Keep whole genes lying fully inside the window and shift their features."""
    off = start - 1
    keep: set[str] = set()
    with _open(src) as fin:
        for line in fin:
            cols = line.split("\t")
            if (
                len(cols) > 8
                and cols[2] == "gene"
                and int(cols[3]) >= start
                and int(cols[4]) <= end
            ):
                m = re.search(r'gene_id "([^"]+)"', cols[8])
                if m:
                    keep.add(m.group(1))
    with _open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            m = re.search(r'gene_id "([^"]+)"', cols[8]) if len(cols) > 8 else None
            if m and m.group(1) in keep:
                cols[3] = str(int(cols[3]) - off)
                cols[4] = str(int(cols[4]) - off)
                fout.write("\t".join(cols))


def main() -> None:
    """Dispatch on file kind."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("kind", choices=["vcf", "bed", "gtf"])
    p.add_argument("src")
    p.add_argument("dst")
    p.add_argument("--start", type=int, required=True, help="1-based window start")
    p.add_argument("--end", type=int, required=True, help="1-based inclusive window end")
    a = p.parse_args()
    Path(a.dst).parent.mkdir(parents=True, exist_ok=True)
    if a.kind == "vcf":
        shift_vcf(a.src, a.dst, a.start, a.end, a.end - a.start + 1)
    elif a.kind == "bed":
        shift_bed(a.src, a.dst, a.start, a.end)
    else:
        shift_gtf(a.src, a.dst, a.start, a.end)


if __name__ == "__main__":
    main()
