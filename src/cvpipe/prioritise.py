"""Transparent, rule-based, ACMG-*inspired* variant prioritisation.

This is a teaching/portfolio triage filter, **not** a clinical classifier. It borrows the
names of a few ACMG/AMP 2015 evidence codes (Richards et al., Genet Med 2015) as *proxies*,
using only the evidence this pipeline actually has: SnpEff consequence, ClinVar assertion and
review status, and (optionally) a gnomAD allele frequency. Most ACMG criteria (segregation,
de novo status, functional data, phenotype match, in-silico predictors, PVS1 decision tree
caveats such as NMD escape or last-exon truncation) are not evaluated. See
``docs/METHODS.md`` for the full rule table and limitations.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

LOF_EFFECTS: frozenset[str] = frozenset(
    {
        "stop_gained",
        "frameshift_variant",
        "splice_acceptor_variant",
        "splice_donor_variant",
        "start_lost",
        "stop_lost",
        "exon_loss_variant",
        "transcript_ablation",
    }
)

# ClinVar review statuses with at least one "gold star".
CLINVAR_STARRED: frozenset[str] = frozenset(
    {
        "criteria_provided,_single_submitter",
        "criteria_provided,_multiple_submitters,_no_conflicts",
        "reviewed_by_expert_panel",
        "practice_guideline",
    }
)

TIER_LABELS: dict[int, str] = {
    1: "Tier 1: ClinVar pathogenic / likely pathogenic (>=1 star)",
    2: "Tier 2: predicted loss-of-function, rare or AF unknown",
    3: "Tier 3: rare missense / in-frame / other ClinVar P/LP",
    4: "Tier 4: not prioritised",
}


@dataclass(frozen=True)
class Thresholds:
    """Configurable thresholds; defaults are conservative, documented choices."""

    min_qual: float = 30.0
    min_dp: float = 8.0
    min_gq: float = 20.0
    rare_af: float = 0.001  # PM2-style "rare" (dominant-disorder style cut-offs are lower)
    bs1_af: float = 0.01  # BS1-style "more common than expected"
    ba1_af: float = 0.05  # BA1 stand-alone benign

    @classmethod
    def from_dict(cls, d: dict[str, float] | None) -> Thresholds:
        """Build thresholds from a config mapping, ignoring unknown keys."""
        d = d or {}
        known = {k: float(v) for k, v in d.items() if k in cls.__dataclass_fields__}
        return cls(**known)


def _effects(effect: str) -> set[str]:
    return {e for e in str(effect).split("&") if e}


def clinvar_terms(clnsig: str) -> set[str]:
    """Normalise a ClinVar CLNSIG value into a set of lower-case terms.

    ClinVar encodes multiple terms with ``/`` (e.g. ``Pathogenic/Likely_pathogenic``),
    ``|`` and ``,`` separators; secondary annotations follow ``|``.
    """
    s = str(clnsig).lower().replace("|", "/").replace(",", "/")
    return {t.strip("_ ") for t in s.split("/") if t.strip("_ ")}


def is_clinvar_plp(clnsig: str) -> bool:
    """Return True for Pathogenic or Likely_pathogenic, but not conflicting interpretations."""
    terms = clinvar_terms(clnsig)
    if any(t.startswith("conflicting") for t in terms):
        return False
    return bool(terms & {"pathogenic", "likely_pathogenic"})


def is_clinvar_blb(clnsig: str) -> bool:
    """Return True for Benign or Likely_benign."""
    return bool(clinvar_terms(clnsig) & {"benign", "likely_benign"})


def evaluate_row(row: pd.Series, t: Thresholds) -> tuple[list[str], list[str], bool]:
    """Return (evidence codes, QC failures, AF-known flag) for one variant."""
    codes: list[str] = []
    qc: list[str] = []

    if row.get("filter") not in ("PASS", "."):
        qc.append(f"FILTER={row.get('filter')}")
    qual, dp, gq = row.get("qual"), row.get("dp"), row.get("gq")
    if pd.notna(qual) and qual < t.min_qual:
        qc.append(f"QUAL<{t.min_qual:g}")
    if pd.notna(dp) and dp < t.min_dp:
        qc.append(f"DP<{t.min_dp:g}")
    if pd.notna(gq) and gq < t.min_gq:
        qc.append(f"GQ<{t.min_gq:g}")

    effects = _effects(row.get("effect", ""))
    if effects & LOF_EFFECTS:
        codes.append("PVS1_proxy")
    elif row.get("impact") == "MODERATE":
        codes.append("MODERATE_impact")

    clnsig = row.get("clnsig", "")
    starred = str(row.get("clnrevstat", "")) in CLINVAR_STARRED
    if is_clinvar_plp(clnsig):
        codes.append("ClinVar_PLP" + ("_starred" if starred else "_unstarred"))
    elif is_clinvar_blb(clnsig):
        codes.append("ClinVar_BLB")

    af = row.get("pop_af")
    af_known = pd.notna(af)
    if af_known:
        if af > t.ba1_af:
            codes.append("BA1")
        elif af > t.bs1_af:
            codes.append("BS1")
        elif af < t.rare_af:
            codes.append("PM2_proxy")
    return codes, qc, bool(af_known)


def assign_tier(codes: list[str], qc: list[str], af_known: bool) -> int:
    """Map evidence codes to a triage tier (1 = review first, 4 = not prioritised)."""
    if qc or "BA1" in codes:
        return 4
    benign = "ClinVar_BLB" in codes or "BS1" in codes
    rare_or_unknown = "PM2_proxy" in codes or not af_known
    if "ClinVar_PLP_starred" in codes:
        return 1
    if benign:
        return 4
    if "PVS1_proxy" in codes and rare_or_unknown:
        return 2
    if ("MODERATE_impact" in codes and rare_or_unknown) or "ClinVar_PLP_unstarred" in codes:
        return 3
    return 4


def prioritise(variants: pd.DataFrame, thresholds: Thresholds | None = None) -> pd.DataFrame:
    """Annotate each variant with evidence codes, QC failures and a tier.

    Args:
        variants: Output of :func:`cvpipe.vcf.annotated_vcf_to_frame`.
        thresholds: Rule thresholds; defaults to :class:`Thresholds`.

    Returns:
        A copy of ``variants`` with ``evidence``, ``qc_fail``, ``tier`` and ``tier_label``
        columns, sorted by tier then position.

    """
    t = thresholds or Thresholds()
    out = variants.copy()
    if out.empty:
        for col in ("evidence", "qc_fail", "tier", "tier_label"):
            out[col] = pd.Series(dtype="object")
        return out
    results = [evaluate_row(row, t) for _, row in out.iterrows()]
    out["evidence"] = [";".join(c) for c, _, _ in results]
    out["qc_fail"] = [";".join(q) for _, q, _ in results]
    out["tier"] = [assign_tier(c, q, a) for c, q, a in results]
    out["tier_label"] = out["tier"].map(TIER_LABELS)
    return out.sort_values(["tier", "chrom", "pos"]).reset_index(drop=True)
