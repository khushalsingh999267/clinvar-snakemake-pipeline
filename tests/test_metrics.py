import math

import pandas as pd
import pytest

from cvpipe.metrics import (
    Counts,
    f1_score,
    headline_table,
    load_happy_extended,
    load_happy_summary,
)

SUMMARY = """Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL.TiTv_ratio
INDEL,ALL,100,90,10,120,5,20,2,1,0.9,0.947368,0.16,0.923077,
INDEL,PASS,100,88,12,115,3,20,1,1,0.88,0.967033,0.17,0.921466,
SNP,ALL,1000,990,10,1200,20,180,5,0,0.99,0.980392,0.15,0.985173,2.1
SNP,PASS,1000,985,15,1190,10,180,4,0,0.985,0.990000,0.15,0.987494,2.1
"""

EXTENDED = """Type,Subtype,Subset,Filter,Genotype,QQ.Field,QQ,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.FP
SNP,*,*,PASS,*,QUAL,*,0.985,0.99,0.1,0.9875,1000,985,15,10
SNP,*,segdups,PASS,*,QUAL,*,0.8,0.7,0.1,0.746,50,40,10,17
SNP,ti,segdups,PASS,*,QUAL,*,0.8,0.7,0.1,0.746,30,24,6,10
SNP,*,segdups,ALL,*,QUAL,*,0.81,0.6,0.1,0.69,50,40,10,27
"""


def test_counts_metrics():
    c = Counts(tp_truth=90, fn=10, tp_query=95, fp=5)
    assert c.recall == pytest.approx(0.9)
    assert c.precision == pytest.approx(0.95)
    assert c.f1 == pytest.approx(2 * 0.9 * 0.95 / 1.85)


def test_counts_empty_is_nan():
    c = Counts(0, 0, 0, 0)
    assert math.isnan(c.recall)
    assert math.isnan(c.precision)
    assert math.isnan(c.f1)


def test_f1_edge_cases():
    assert f1_score(0.0, 0.0) == 0.0
    assert math.isnan(f1_score(float("nan"), 0.5))
    assert f1_score(1.0, 1.0) == 1.0


def test_load_happy_summary(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text(SUMMARY)
    df = load_happy_summary(p, caller="bcftools")
    assert list(df.columns[:3]) == ["caller", "type", "filter"]
    assert len(df) == 4
    head = headline_table(df)
    assert list(head["type"]) == ["INDEL", "SNP"]
    assert head.loc[head["type"] == "SNP", "fp"].item() == 10


def test_load_happy_summary_rejects_other_csv(tmp_path):
    p = tmp_path / "x.csv"
    pd.DataFrame({"a": [1]}).to_csv(p, index=False)
    with pytest.raises(ValueError):
        load_happy_summary(p)


def test_load_happy_extended_keeps_whole_subset_rows(tmp_path):
    p = tmp_path / "e.csv"
    p.write_text(EXTENDED)
    df = load_happy_extended(p, caller="gatk")
    assert list(df["subset"]) == ["*", "segdups"]
    assert df.loc[df["subset"] == "segdups", "fp"].item() == 17
