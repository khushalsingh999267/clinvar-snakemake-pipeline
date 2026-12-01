"""Small BED interval index for point-in-region lookups."""

from __future__ import annotations

from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

from cvpipe.vcf import open_text


class IntervalIndex:
    """Merged, sorted half-open intervals per chromosome supporting O(log n) point queries.

    BED coordinates are 0-based half-open; queries use 1-based VCF positions.
    """

    def __init__(self, intervals: dict[str, list[tuple[int, int]]]) -> None:
        self._starts: dict[str, list[int]] = {}
        self._ends: dict[str, list[int]] = {}
        for chrom, ivs in intervals.items():
            merged = _merge(sorted(ivs))
            self._starts[chrom] = [s for s, _ in merged]
            self._ends[chrom] = [e for _, e in merged]

    @classmethod
    def from_bed(cls, path: str | Path) -> IntervalIndex:
        """Build an index from a (optionally gzipped) BED file."""
        ivs: dict[str, list[tuple[int, int]]] = defaultdict(list)
        with open_text(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                chrom, start, end = line.split("\t")[:3]
                ivs[chrom].append((int(start), int(end)))
        return cls(dict(ivs))

    def contains(self, chrom: str, pos: int) -> bool:
        """Return True if 1-based ``pos`` falls inside any interval on ``chrom``."""
        starts = self._starts.get(chrom)
        if not starts:
            return False
        i = bisect_right(starts, pos - 1) - 1
        return i >= 0 and pos - 1 < self._ends[chrom][i]

    def total_bp(self) -> int:
        """Return the number of bases covered by the (merged) intervals."""
        return sum(e - s for c in self._starts for s, e in self._pairs(c))

    def overlap_bp(self, other: IntervalIndex) -> int:
        """Return the number of bases shared with another index (two-pointer sweep)."""
        total = 0
        for chrom in self._starts.keys() & other._starts.keys():
            a, b = self._pairs(chrom), other._pairs(chrom)
            i = j = 0
            while i < len(a) and j < len(b):
                lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
                total += max(0, hi - lo)
                if a[i][1] < b[j][1]:
                    i += 1
                else:
                    j += 1
        return total

    def _pairs(self, chrom: str) -> list[tuple[int, int]]:
        return list(zip(self._starts[chrom], self._ends[chrom], strict=True))


def _merge(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in ivs:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged
