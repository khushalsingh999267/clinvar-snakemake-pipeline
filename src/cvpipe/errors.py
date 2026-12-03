"""False-positive / false-negative analysis of hap.py annotated output VCFs.

hap.py writes a two-sample VCF (``TRUTH`` and ``QUERY``) where ``FORMAT/BD`` is the decision
(TP/FP/FN/N/UNK), ``FORMAT/BK`` the match class (gm = genotype match, am = allele match,
lm = local match, miss = no match), ``FORMAT/BVT`` the variant type and ``FORMAT/BLT`` the
genotype class. This module flattens the errors into a table and annotates each one with
the genome stratifications it falls in, so the report can explain *where* errors occur.

hap.py copies the query's FILTER into the FILTER column. With ``pass_only`` (the default, to
match the PASS rows reported as headline metrics), filtered query records are ignored and a
truth variant whose only match is a filtered call is counted as ``FN_filtered``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from cvpipe.intervals import IntervalIndex
from cvpipe.vcf import indel_length, iter_vcf, variant_type

ERROR_CLASSES = ("FP", "FN")


def _is_pass(filters: tuple[str, ...]) -> bool:
    """Return True for an unfiltered record (``PASS`` or ``.``)."""
    return all(f in ("PASS", ".", "") for f in filters)


def _error_kind(decision: str, bk: str) -> str:
    """Name the error: a genotype/allele mismatch is distinct from a wholly missed or extra call."""
    if decision == "FP" and bk in ("am", "gm"):
        return "FP_genotype_or_allele_mismatch"
    if decision == "FN" and bk in ("am", "gm"):
        return "FN_genotype_or_allele_mismatch"
    if decision == "FP":
        return "FP_no_truth_variant"
    return "FN_not_called"


def benchmark_status(
    happy_vcf: str | Path, sites: set[tuple[str, int]]
) -> dict[tuple[str, int], str]:
    """Look up how hap.py scored the query call at each ``(chrom, pos)`` site.

    Returns ``TP``, ``FP``, ``outside confident regions`` (hap.py ``UNK``) or, when the call
    was filtered, the decision suffixed with ``(filtered)``. Sites hap.py did not report
    (for example calls left out after normalisation) are absent from the result.
    """
    labels = {"TP": "TP", "FP": "FP", "UNK": "outside confident regions"}
    out: dict[tuple[str, int], str] = {}
    for rec in iter_vcf(happy_vcf):
        key = (rec.chrom, rec.pos)
        if key not in sites or key in out:
            continue
        decision = rec.samples.get("QUERY", {}).get("BD", ".")
        if decision not in labels:
            continue
        label = labels[decision]
        out[key] = label if _is_pass(rec.filters) else f"{label} (filtered)"
    return out


def size_bin(length: int) -> str:
    """Bin an indel length change into report-friendly categories."""
    a = abs(length)
    if a == 0:
        return "0 (SNV/MNV)"
    if a <= 5:
        return "1-5 bp"
    if a <= 15:
        return "6-15 bp"
    if a <= 50:
        return "16-50 bp"
    return ">50 bp"


def collect_errors(
    happy_vcf: str | Path,
    strata: dict[str, IntervalIndex] | None = None,
    pass_only: bool = True,
) -> pd.DataFrame:
    """Return one row per FP or FN record in a hap.py output VCF.

    Args:
        happy_vcf: ``<prefix>.vcf.gz`` written by hap.py.
        strata: Optional mapping of stratification name to interval index; each becomes a
            boolean column.
        pass_only: Treat filtered query calls as absent (see module docstring).

    """
    strata = strata or {}
    rows = []
    for rec in iter_vcf(happy_vcf):
        filtered = pass_only and not _is_pass(rec.filters)
        for side in ("TRUTH", "QUERY"):
            s = rec.samples.get(side, {})
            decision = s.get("BD", ".")
            if filtered and side == "QUERY":
                continue
            kind = None
            if filtered and side == "TRUTH" and decision in ("TP", "FN"):
                decision, kind = "FN", "FN_filtered"
            if decision not in ERROR_CLASSES:
                continue
            gt = s.get("GT", ".")
            idx = max((int(a) for a in gt.replace("|", "/").split("/") if a.isdigit()), default=0)
            alt = rec.alts[idx - 1] if idx >= 1 and idx <= len(rec.alts) else rec.alt
            row = {
                "chrom": rec.chrom,
                "pos": rec.pos,
                "ref": rec.ref,
                "alt": alt,
                "side": side,
                "decision": decision,
                "match": s.get("BK", "."),
                "type": s.get("BVT", variant_type(rec.ref, alt)),
                "vtype": variant_type(rec.ref, alt),
                "genotype": s.get("BLT", "."),
                "indel_len": indel_length(rec.ref, alt),
                "qq": s.get("QQ", "."),
            }
            row["kind"] = kind or _error_kind(decision, row["match"])
            row["size_bin"] = size_bin(row["indel_len"])
            for name, index in strata.items():
                row[name] = index.contains(rec.chrom, rec.pos)
            rows.append(row)
    return pd.DataFrame(rows)


def summarise_errors(
    errors: pd.DataFrame,
    strata_names: list[str],
    baselines: dict[str, float] | None = None,
) -> dict[str, pd.DataFrame]:
    """Build the summary tables used in the report.

    Args:
        errors: Output of :func:`collect_errors`.
        strata_names: Stratification columns to summarise.
        baselines: Fraction of the confident region covered by each stratum. When given,
            ``enrichment`` = share of errors in the stratum / share of the region in it.

    """
    baselines = baselines or {}
    if errors.empty:
        empty = pd.DataFrame()
        return {"by_kind": empty, "by_size": empty, "by_stratum": empty}
    by_kind = (
        errors.groupby(["type", "kind"])
        .size()
        .rename("n")
        .reset_index()
        .sort_values(["type", "n"], ascending=[True, False])
    )
    by_size = errors.groupby(["decision", "type", "size_bin"]).size().rename("n").reset_index()
    strat_rows = []
    for decision in ERROR_CLASSES:
        sub = errors[errors["decision"] == decision]
        for name in strata_names:
            if name not in sub:
                continue
            n_in = int(sub[name].sum())
            frac = n_in / len(sub) if len(sub) else float("nan")
            base = baselines.get(name, float("nan"))
            strat_rows.append(
                {
                    "decision": decision,
                    "stratum": name,
                    "n_in_stratum": n_in,
                    "n_total": len(sub),
                    "fraction": frac,
                    "baseline_fraction": base,
                    "enrichment": frac / base if base and base == base else float("nan"),
                }
            )
    return {"by_kind": by_kind, "by_size": by_size, "by_stratum": pd.DataFrame(strat_rows)}
