import pandas as pd
import pytest

from cvpipe.prioritise import (
    Thresholds,
    assign_tier,
    clinvar_terms,
    evaluate_row,
    is_clinvar_blb,
    is_clinvar_plp,
    prioritise,
)

STAR1 = "criteria_provided,_single_submitter"


def variant(**overrides):
    base = {
        "chrom": "chr20", "pos": 1, "ref": "C", "alt": "T", "vtype": "SNV", "qual": 99.0,
        "filter": "PASS", "gt": "0/1", "zygosity": "HET", "dp": 30.0, "gq": 99.0, "gene": "G",
        "effect": "synonymous_variant", "impact": "LOW", "transcript": "T", "hgvs_c": "",
        "hgvs_p": "", "clnsig": "", "clnrevstat": "", "clndn": "", "clnid": "", "pop_af": None,
    }  # fmt: skip
    base.update(overrides)
    return base


@pytest.mark.parametrize(
    ("clnsig", "plp", "blb"),
    [
        ("Pathogenic", True, False),
        ("Pathogenic/Likely_pathogenic", True, False),
        ("Likely_pathogenic|risk_factor", True, False),
        ("Conflicting_classifications_of_pathogenicity", False, False),
        ("Benign/Likely_benign", False, True),
        ("Uncertain_significance", False, False),
        ("", False, False),
    ],
)
def test_clinvar_parsing(clnsig, plp, blb):
    assert is_clinvar_plp(clnsig) is plp
    assert is_clinvar_blb(clnsig) is blb


def test_clinvar_terms_split():
    assert clinvar_terms("Pathogenic/Likely_pathogenic") == {"pathogenic", "likely_pathogenic"}


def test_thresholds_from_dict_ignores_unknown():
    t = Thresholds.from_dict({"min_dp": 10, "nonsense": 1})
    assert t.min_dp == 10.0
    assert t.min_qual == 30.0


def test_starred_clinvar_plp_is_tier1():
    codes, qc, af = evaluate_row(pd.Series(variant(clnsig="Pathogenic", clnrevstat=STAR1)),
                                 Thresholds())  # fmt: skip
    assert "ClinVar_PLP_starred" in codes
    assert assign_tier(codes, qc, af) == 1


def test_unstarred_clinvar_plp_is_tier3():
    row = variant(clnsig="Likely_pathogenic", clnrevstat="no_assertion_criteria_provided")
    assert assign_tier(*evaluate_row(pd.Series(row), Thresholds())) == 3


def test_rare_lof_is_tier2_and_common_lof_is_not():
    rare = variant(effect="stop_gained", impact="HIGH", pop_af=0.00001)
    common = variant(effect="frameshift_variant", impact="HIGH", pop_af=0.02)
    unknown = variant(effect="splice_donor_variant&intron_variant", impact="HIGH")
    assert assign_tier(*evaluate_row(pd.Series(rare), Thresholds())) == 2
    assert assign_tier(*evaluate_row(pd.Series(common), Thresholds())) == 4  # BS1
    assert assign_tier(*evaluate_row(pd.Series(unknown), Thresholds())) == 2


def test_missense_rare_is_tier3():
    row = variant(effect="missense_variant", impact="MODERATE", pop_af=0.0)
    assert assign_tier(*evaluate_row(pd.Series(row), Thresholds())) == 3


def test_ba1_overrides_clinvar_pathogenic():
    row = variant(clnsig="Pathogenic", clnrevstat=STAR1, pop_af=0.3)
    codes, qc, af = evaluate_row(pd.Series(row), Thresholds())
    assert "BA1" in codes
    assert assign_tier(codes, qc, af) == 4


def test_qc_failures_block_prioritisation():
    row = variant(effect="stop_gained", impact="HIGH", filter="LowQual", dp=3.0, gq=5.0, qual=10.0)
    codes, qc, af = evaluate_row(pd.Series(row), Thresholds())
    assert {"FILTER=LowQual", "QUAL<30", "DP<8", "GQ<20"} == set(qc)
    assert assign_tier(codes, qc, af) == 4


def test_clinvar_benign_missense_not_prioritised():
    row = variant(effect="missense_variant", impact="MODERATE", clnsig="Benign")
    assert assign_tier(*evaluate_row(pd.Series(row), Thresholds())) == 4


def test_prioritise_sorts_and_labels():
    df = pd.DataFrame(
        [
            variant(pos=5),
            variant(pos=3, effect="stop_gained", impact="HIGH"),
            variant(pos=9, clnsig="Pathogenic", clnrevstat=STAR1),
        ]
    )
    out = prioritise(df)
    assert list(out["tier"]) == [1, 2, 4]
    assert list(out["pos"]) == [9, 3, 5]
    assert out["tier_label"].str.startswith("Tier").all()
    assert out.loc[0, "evidence"] == "ClinVar_PLP_starred"


def test_prioritise_empty_frame():
    out = prioritise(pd.DataFrame(columns=list(variant())))
    assert out.empty
    assert "tier" in out.columns
