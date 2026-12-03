import pytest

from cvpipe.errors import benchmark_status, collect_errors, size_bin, summarise_errors
from cvpipe.intervals import IntervalIndex


def test_interval_index_contains_and_merge(tmp_path):
    bed = tmp_path / "a.bed"
    bed.write_text("chr20\t10\t20\nchr20\t15\t30\nchr20\t100\t101\n")
    idx = IntervalIndex.from_bed(bed)
    assert idx.total_bp() == 21  # [10,30) merged + [100,101)
    assert not idx.contains("chr20", 10)  # BED start is 0-based: base 10 (1-based) is outside
    assert idx.contains("chr20", 11)
    assert idx.contains("chr20", 30)
    assert not idx.contains("chr20", 31)
    assert idx.contains("chr20", 101)
    assert not idx.contains("chr1", 11)


def test_overlap_bp():
    a = IntervalIndex({"c": [(0, 10), (20, 30)]})
    b = IntervalIndex({"c": [(5, 25)], "d": [(0, 5)]})
    assert a.overlap_bp(b) == 10
    assert b.overlap_bp(a) == 10


@pytest.mark.parametrize(("n", "label"), [(0, "0 (SNV/MNV)"), (-3, "1-5 bp"), (10, "6-15 bp"),
                                          (-40, "16-50 bp"), (120, ">50 bp")])  # fmt: skip
def test_size_bin(n, label):
    assert size_bin(n) == label


def test_collect_errors(happy_vcf):
    strata = {"rep": IntervalIndex({"chr20": [(25, 45)]})}
    errs = collect_errors(happy_vcf, strata)
    assert len(errs) == 4  # TP row skipped; pos 40 contributes one FN and one FP
    kinds = set(zip(errs["pos"], errs["kind"], strict=True))
    assert (20, "FN_not_called") in kinds
    assert (30, "FP_no_truth_variant") in kinds
    assert (40, "FN_genotype_or_allele_mismatch") in kinds
    assert (40, "FP_genotype_or_allele_mismatch") in kinds
    fp30 = errs[(errs["pos"] == 30)].iloc[0]
    assert fp30["indel_len"] == 4 and fp30["rep"]
    assert not errs[errs["pos"] == 20].iloc[0]["rep"]


def test_summarise_errors_enrichment(happy_vcf):
    strata = {"rep": IntervalIndex({"chr20": [(25, 45)]})}
    errs = collect_errors(happy_vcf, strata)
    tables = summarise_errors(errs, ["rep"], baselines={"rep": 0.25})
    s = tables["by_stratum"].set_index("decision")
    assert s.loc["FP", "fraction"] == 1.0
    assert s.loc["FP", "enrichment"] == pytest.approx(4.0)
    assert s.loc["FN", "n_in_stratum"] == 1
    assert not tables["by_kind"].empty


def test_summarise_errors_empty():
    import pandas as pd

    tables = summarise_errors(pd.DataFrame(), ["x"])
    assert all(t.empty for t in tables.values())


FILTERED_HAPPY = """##fileformat=VCFv4.1
##contig=<ID=chr20,length=1000>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	TRUTH	QUERY
chr20	10	.	A	G	.	LowQual	.	GT:BD:BK:BVT:BLT	0/1:TP:gm:SNP:het	0/1:TP:gm:SNP:het
chr20	30	.	G	C	.	LowQual	.	GT:BD:BK:BVT:BLT	.:.:.:NOCALL:nocall	0/1:FP:.:SNP:het
chr20	50	.	G	C	.	PASS	.	GT:BD:BK:BVT:BLT	.:.:.:NOCALL:nocall	0/1:FP:.:SNP:het
"""


def test_collect_errors_pass_only(tmp_path):
    p = tmp_path / "f.vcf"
    p.write_text(FILTERED_HAPPY)
    errs = collect_errors(p)
    got = sorted(zip(errs["pos"], errs["decision"], errs["kind"], strict=True))
    assert got == [(10, "FN", "FN_filtered"), (50, "FP", "FP_no_truth_variant")]
    all_calls = collect_errors(p, pass_only=False)
    assert sorted(all_calls["pos"]) == [30, 50]  # filtered TP is a TP; filtered FP counts


def test_benchmark_status(tmp_path):
    p = tmp_path / "f.vcf"
    p.write_text(FILTERED_HAPPY)
    got = benchmark_status(p, {("chr20", 10), ("chr20", 50), ("chr20", 99)})
    assert got == {("chr20", 10): "TP (filtered)", ("chr20", 50): "FP"}
