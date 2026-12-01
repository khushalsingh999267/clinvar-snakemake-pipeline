import pytest

from cvpipe.vcf import (
    annotated_vcf_to_frame,
    genotype_class,
    iter_vcf,
    parse_ann,
    parse_info,
    parse_line,
    read_header,
    variant_type,
    worst_annotation,
)


def test_parse_info_flags_and_values():
    assert parse_info("DP=10;DB;AF=0.5") == {"DP": "10", "DB": True, "AF": "0.5"}
    assert parse_info(".") == {}


@pytest.mark.parametrize(
    ("ref", "alt", "expected"),
    [
        ("A", "G", "SNV"),
        ("A", "AT", "INS"),
        ("AT", "A", "DEL"),
        ("AT", "GC", "MNV"),
        ("ATG", "GC", "COMPLEX"),
        ("A", "<DEL>", "SYMBOLIC"),
        ("A", "*", "SYMBOLIC"),
    ],
)
def test_variant_type(ref, alt, expected):
    assert variant_type(ref, alt) == expected


@pytest.mark.parametrize(
    ("gt", "expected"),
    [
        ("0/1", "HET"),
        ("1|0", "HET"),
        ("1/1", "HOM_ALT"),
        ("0/0", "HOM_REF"),
        ("./.", "NO_CALL"),
        ("1/2", "HET"),
    ],
)
def test_genotype_class(gt, expected):
    assert genotype_class(gt) == expected


def test_parse_line_with_samples():
    rec = parse_line("chr1\t5\trs1\tA\tG,T\t.\tq10;LowQual\tDP=3\tGT:DP\t0/1:3", ["S1"])
    assert rec.alts == ("G", "T")
    assert rec.qual is None
    assert rec.filters == ("q10", "LowQual")
    assert not rec.is_pass
    assert rec.samples["S1"] == {"GT": "0/1", "DP": "3"}


def test_parse_line_rejects_short_lines():
    with pytest.raises(ValueError):
        parse_line("chr1\t5\t.\tA", [])


def test_parse_ann_and_worst_prefers_high_impact():
    anns = parse_ann(
        "T|upstream_gene_variant|MODIFIER|B|g|transcript|t2|protein_coding||||||||,"
        "T|missense_variant|MODERATE|A|g|transcript|t1|protein_coding|1/2|c.1A>T|p.M1L|||||"
    )
    assert len(anns) == 2
    worst = worst_annotation(anns)
    assert worst["gene"] == "A"
    assert worst["hgvs_p"] == "p.M1L"


def test_worst_annotation_empty():
    assert worst_annotation([])["gene"] == ""


def test_read_header_and_iter(annotated_vcf):
    meta, samples = read_header(annotated_vcf)
    assert samples == ["HG002"]
    assert any(m.startswith("##contig") for m in meta)
    assert [r.pos for r in iter_vcf(annotated_vcf)] == [100, 200, 300]


def test_annotated_vcf_to_frame(annotated_vcf):
    df = annotated_vcf_to_frame(annotated_vcf, sample="HG002", af_field="gnomAD_AF_grpmax")
    assert list(df["vtype"]) == ["SNV", "INS", "DEL"]
    first = df.iloc[0]
    assert first["gene"] == "GENEA"
    assert first["impact"] == "HIGH"
    assert first["clnsig"] == "Pathogenic"
    assert first["clnid"] == "12345"
    assert first["gq"] == 60
    assert df.iloc[1]["filter"] == "LowQual"
    assert df.iloc[2]["pop_af"] == pytest.approx(0.2)
    assert df.iloc[1]["impact"] == "MODIFIER"  # no ANN -> MODIFIER default
