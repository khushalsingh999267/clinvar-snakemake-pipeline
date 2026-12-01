import json

import pandas as pd
import pytest

from cvpipe.cli import main
from cvpipe.qc import (
    parse_bcftools_stats,
    parse_fastp_json,
    parse_mosdepth_dist,
    parse_mosdepth_summary,
    parse_samtools_insert_sizes,
    parse_samtools_stats,
)
from cvpipe.report import pinned_versions
from cvpipe.runlog import load_benchmarks, summarise_by_rule


def test_parse_fastp(tmp_path):
    p = tmp_path / "f.json"
    p.write_text(json.dumps({
        "summary": {
            "before_filtering": {"total_reads": 100, "total_bases": 25000, "q30_rate": 0.9},
            "after_filtering": {"total_reads": 98, "total_bases": 24000, "q30_rate": 0.92,
                                "gc_content": 0.41, "read1_mean_length": 245},
        },
        "duplication": {"rate": 0.01},
    }))  # fmt: skip
    m = parse_fastp_json(p)
    assert m["pass_rate"] == pytest.approx(0.98)
    assert m["duplication_rate"] == 0.01


def test_parse_samtools_stats(tmp_path):
    p = tmp_path / "s.txt"
    p.write_text(
        "# comment\nSN\traw total sequences:\t1000\nSN\treads mapped:\t990\n"
        "SN\terror rate:\t1.2e-03\t# mismatches / bases mapped (cigar)\n"
        "IS\t300\t5\t3\t2\t0\nIS\t301\t7\t4\t3\t0\n"
    )
    s = parse_samtools_stats(p)
    assert s["reads mapped"] == 990
    assert s["error rate"] == pytest.approx(0.0012)
    isz = parse_samtools_insert_sizes(p)
    assert list(isz["pairs"]) == [5, 7]


def test_parse_mosdepth(tmp_path):
    s = tmp_path / "x.mosdepth.summary.txt"
    s.write_text("chrom\tlength\tbases\tmean\tmin\tmax\nchr20\t100\t1200\t12.0\t0\t50\n"
                 "total\t100\t1200\t12.0\t0\t50\n")  # fmt: skip
    assert parse_mosdepth_summary(s, "chr20")["mean_depth"] == 12.0
    with pytest.raises(ValueError):
        parse_mosdepth_summary(s, "chr1")
    d = tmp_path / "x.dist.txt"
    d.write_text("chr20\t1\t0.99\ntotal\t10\t0.7\ntotal\t1\t0.99\n")
    dist = parse_mosdepth_dist(d)
    assert list(dist["depth"]) == [1, 10]


def test_parse_bcftools_stats(tmp_path):
    p = tmp_path / "b.txt"
    p.write_text("SN\t0\tnumber of SNPs:\t50\nSN\t0\tnumber of indels:\t7\n"
                 "TSTV\t0\t35\t15\t2.33\t35\t15\t2.33\n")  # fmt: skip
    s = parse_bcftools_stats(p)
    assert s["SNPs"] == 50 and s["indels"] == 7 and s["ts_tv"] == pytest.approx(2.33)


def test_runlog(tmp_path):
    for rule, job, secs, rss in [("align", "HG002", 100.0, 900.0), ("call", "000", 5.0, 50.0),
                                 ("call", "001", 7.0, 60.0)]:  # fmt: skip
        d = tmp_path / rule
        d.mkdir(exist_ok=True)
        (d / f"{job}.tsv").write_text(
            "s\th:m:s\tmax_rss\tmax_vms\tmax_uss\tmax_pss\tio_in\tio_out\tmean_load\tcpu_time\n"
            f"{secs}\t0:00:00\t{rss}\t0\t0\t0\t0\t0\t0\t{secs}\n"
        )
    s = summarise_by_rule(load_benchmarks(tmp_path))
    assert list(s["rule"]) == ["align", "call"]
    assert s.loc[s["rule"] == "call", "wall_s_sum"].item() == 12.0
    assert s.loc[s["rule"] == "call", "peak_rss_mb"].item() == 60.0


def test_pinned_versions(tmp_path):
    (tmp_path / "a.yaml").write_text("channels:\n  - conda-forge\ndependencies:\n"
                                     "  - samtools=1.25\n  - hap.py==0.3.15\n")  # fmt: skip
    v = pinned_versions(tmp_path)
    assert list(v["package"]) == ["samtools", "hap.py"]


def test_cli_table_and_prioritise(annotated_vcf, tmp_path):
    table = tmp_path / "v.tsv"
    out = tmp_path / "p.tsv"
    main(["table", "--vcf", str(annotated_vcf), "--sample", "HG002",
          "--af-field", "gnomAD_AF_grpmax", "--out", str(table)])  # fmt: skip
    main(["prioritise", "--variants", str(table), "--thresholds", '{"min_dp": 5}',
          "--out", str(out)])  # fmt: skip
    df = pd.read_csv(out, sep="\t")
    assert df.iloc[0]["tier"] == 1
    assert df.iloc[0]["gene"] == "GENEA"
    assert len(df) == 3
