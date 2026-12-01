"""Minimal, dependency-free VCF parsing.

The pipeline only needs to read small, already-normalised VCFs (one chromosome, tens of
thousands of records), so a streaming text parser is simpler to ship and test than pysam or
cyvcf2. It is not a general VCF validator: it assumes a well-formed VCF 4.x file.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO

import pandas as pd

# SnpEff ANN sub-fields, in order (SnpEff "ANN" specification, VCF annotation format v1.0).
ANN_FIELDS: tuple[str, ...] = (
    "allele",
    "effect",
    "impact",
    "gene",
    "gene_id",
    "feature_type",
    "feature_id",
    "biotype",
    "rank",
    "hgvs_c",
    "hgvs_p",
    "cdna_pos",
    "cds_pos",
    "protein_pos",
    "distance",
    "messages",
)

IMPACT_ORDER: dict[str, int] = {"HIGH": 3, "MODERATE": 2, "LOW": 1, "MODIFIER": 0}


@dataclass(frozen=True)
class VcfRecord:
    """A single VCF data line with INFO and per-sample FORMAT values parsed."""

    chrom: str
    pos: int
    id: str
    ref: str
    alts: tuple[str, ...]
    qual: float | None
    filters: tuple[str, ...]
    info: dict[str, str | bool]
    samples: dict[str, dict[str, str]] = field(default_factory=dict)

    @property
    def alt(self) -> str:
        """Return the first ALT allele (the pipeline splits multi-allelic sites)."""
        return self.alts[0] if self.alts else "."

    @property
    def is_pass(self) -> bool:
        """Return True when FILTER is PASS or missing."""
        return self.filters in (("PASS",), (".",), ())


def open_text(path: str | Path) -> IO[str]:
    """Open a plain or gzip/bgzip-compressed text file for reading."""
    path = Path(path)
    with path.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return path.open("rt")


def parse_info(field_text: str) -> dict[str, str | bool]:
    """Parse a VCF INFO column into a dict; flags map to ``True``.

    >>> parse_info("DP=10;DB;AF=0.5")
    {'DP': '10', 'DB': True, 'AF': '0.5'}
    """
    if field_text in (".", ""):
        return {}
    out: dict[str, str | bool] = {}
    for item in field_text.split(";"):
        if not item:
            continue
        key, sep, value = item.partition("=")
        out[key] = value if sep else True
    return out


def parse_samples(fmt: str, values: list[str], names: list[str]) -> dict[str, dict[str, str]]:
    """Zip a FORMAT column with per-sample values."""
    keys = fmt.split(":")
    result: dict[str, dict[str, str]] = {}
    for name, raw in zip(names, values, strict=False):
        parts = raw.split(":")
        result[name] = {k: (parts[i] if i < len(parts) else ".") for i, k in enumerate(keys)}
    return result


def parse_line(line: str, sample_names: list[str]) -> VcfRecord:
    """Parse one tab-separated VCF data line."""
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 8:
        raise ValueError(f"VCF line has {len(cols)} columns, expected at least 8: {line[:80]!r}")
    qual = None if cols[5] == "." else float(cols[5])
    samples = parse_samples(cols[8], cols[9:], sample_names) if len(cols) > 9 else {}
    return VcfRecord(
        chrom=cols[0],
        pos=int(cols[1]),
        id=cols[2],
        ref=cols[3],
        alts=tuple(cols[4].split(",")),
        qual=qual,
        filters=tuple(cols[6].split(";")),
        info=parse_info(cols[7]),
        samples=samples,
    )


def read_header(path: str | Path) -> tuple[list[str], list[str]]:
    """Return (meta lines, sample names) from a VCF header."""
    meta: list[str] = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                meta.append(line.rstrip("\n"))
            elif line.startswith("#CHROM"):
                return meta, line.rstrip("\n").split("\t")[9:]
            else:
                break
    raise ValueError(f"No #CHROM header line found in {path}")


def iter_vcf(path: str | Path) -> Iterator[VcfRecord]:
    """Stream records from a VCF/VCF.GZ file."""
    sample_names: list[str] = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                sample_names = line.rstrip("\n").split("\t")[9:]
                continue
            if line.strip():
                yield parse_line(line, sample_names)


def variant_type(ref: str, alt: str) -> str:
    """Classify a biallelic variant as SNV, INS, DEL, MNV or COMPLEX.

    >>> [variant_type("A", "G"), variant_type("A", "AT"), variant_type("AT", "A")]
    ['SNV', 'INS', 'DEL']
    """
    if alt in (".", "*") or alt.startswith("<"):
        return "SYMBOLIC"
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    if len(ref) < len(alt) and alt.startswith(ref):
        return "INS"
    if len(ref) > len(alt) and ref.startswith(alt):
        return "DEL"
    return "COMPLEX"


def indel_length(ref: str, alt: str) -> int:
    """Return signed length change (positive = insertion, negative = deletion)."""
    return len(alt) - len(ref)


def parse_ann(value: str | bool | None) -> list[dict[str, str]]:
    """Split a SnpEff ``ANN`` INFO value into a list of annotation dicts."""
    if not value or value is True:
        return []
    annotations = []
    for entry in str(value).split(","):
        parts = entry.split("|")
        annotations.append(
            {k: (parts[i] if i < len(parts) else "") for i, k in enumerate(ANN_FIELDS)}
        )
    return annotations


def worst_annotation(annotations: list[dict[str, str]]) -> dict[str, str]:
    """Pick the most severe annotation; SnpEff already sorts by severity, so prefer the first.

    Ties keep SnpEff's ordering. Protein-coding transcripts are preferred on equal impact.
    """
    if not annotations:
        return {k: "" for k in ANN_FIELDS}

    def key(idx_ann: tuple[int, dict[str, str]]) -> tuple[int, int, int]:
        idx, ann = idx_ann
        coding = 1 if ann.get("biotype") == "protein_coding" else 0
        return (-IMPACT_ORDER.get(ann.get("impact", ""), -1), -coding, idx)

    return min(enumerate(annotations), key=key)[1]


def genotype_class(gt: str) -> str:
    """Map a GT string to HOM_REF, HET, HOM_ALT or NO_CALL."""
    alleles = gt.replace("|", "/").split("/")
    if any(a == "." for a in alleles) or not alleles:
        return "NO_CALL"
    if all(a == "0" for a in alleles):
        return "HOM_REF"
    if len(set(alleles)) == 1:
        return "HOM_ALT"
    return "HET"


def _to_float(value: str | bool | None) -> float | None:
    if value is None or value is True or value in (".", ""):
        return None
    try:
        return float(str(value).split(",")[0])
    except ValueError:
        return None


def annotated_vcf_to_frame(
    path: str | Path,
    sample: str | None = None,
    af_field: str = "gnomAD_AF",
) -> pd.DataFrame:
    """Flatten an annotated (SnpEff + ClinVar [+ gnomAD]) VCF into one row per variant.

    Args:
        path: Normalised, biallelic VCF.
        sample: Sample column to read genotypes from; defaults to the first sample.
        af_field: INFO key holding the population allele frequency, if present.

    Returns:
        A DataFrame with core variant columns, the most severe SnpEff consequence and the
        ClinVar fields used by the prioritisation rules.

    """
    rows = []
    for rec in iter_vcf(path):
        smp = rec.samples.get(sample) if sample else next(iter(rec.samples.values()), {})
        smp = smp or {}
        ann = worst_annotation(parse_ann(rec.info.get("ANN")))
        rows.append(
            {
                "chrom": rec.chrom,
                "pos": rec.pos,
                "ref": rec.ref,
                "alt": rec.alt,
                "vtype": variant_type(rec.ref, rec.alt),
                "qual": rec.qual,
                "filter": ";".join(rec.filters),
                "gt": smp.get("GT", "."),
                "zygosity": genotype_class(smp.get("GT", ".")),
                "dp": _to_float(smp.get("DP")) or _to_float(rec.info.get("DP")),
                "gq": _to_float(smp.get("GQ")),
                "gene": ann["gene"],
                "effect": ann["effect"],
                "impact": ann["impact"] or "MODIFIER",
                "transcript": ann["feature_id"],
                "hgvs_c": ann["hgvs_c"],
                "hgvs_p": ann["hgvs_p"],
                "clnsig": str(rec.info.get("CLNSIG", "")),
                "clnrevstat": str(rec.info.get("CLNREVSTAT", "")),
                "clndn": str(rec.info.get("CLNDN", "")),
                "clnid": "" if rec.id == "." else rec.id,
                "pop_af": _to_float(rec.info.get(af_field)),
            }
        )
    columns = [
        "chrom", "pos", "ref", "alt", "vtype", "qual", "filter", "gt", "zygosity", "dp", "gq",
        "gene", "effect", "impact", "transcript", "hgvs_c", "hgvs_p", "clnsig", "clnrevstat",
        "clndn", "clnid", "pop_af",
    ]  # fmt: skip
    return pd.DataFrame(rows, columns=columns)
