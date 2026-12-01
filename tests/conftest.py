import gzip
from pathlib import Path

import pytest

ANN_STOP = (
    "T|stop_gained|HIGH|GENEA|ENSG1|transcript|ENST1|protein_coding|2/5|c.100C>T|p.Gln34*|"
    "100/900|100/600|34/199||,T|upstream_gene_variant|MODIFIER|GENEB|ENSG2|transcript|ENST2|"
    "protein_coding||c.-500C>T|||||500|"
)

ANNOTATED_VCF = f"""##fileformat=VCFv4.2
##contig=<ID=chr20,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr20\t100\t12345\tC\tT\t60\tPASS\tDP=20;ANN={ANN_STOP};CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=Some_disease\tGT:DP:GQ\t0/1:20:60
chr20\t200\t.\tA\tAT\t15\tLowQual\tDP=4\tGT:DP:GQ\t1/1:4:10
chr20\t300\t.\tGTT\tG\t80\tPASS\tDP=25;gnomAD_AF_grpmax=0.2\tGT:DP:GQ\t0/1:25:99
"""


@pytest.fixture
def annotated_vcf(tmp_path: Path) -> Path:
    p = tmp_path / "annotated.vcf.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(ANNOTATED_VCF)
    return p


HAPPY_VCF = """##fileformat=VCFv4.1
##contig=<ID=chr20,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY
chr20\t10\t.\tA\tG\t.\t.\t.\tGT:BD:BK:BVT:BLT\t0/1:TP:gm:SNP:het\t0/1:TP:gm:SNP:het
chr20\t20\t.\tC\tT\t.\t.\t.\tGT:BD:BK:BVT:BLT\t0/1:FN:.:SNP:het\t.:.:.:NOCALL:nocall
chr20\t30\t.\tG\tGAAAA\t.\t.\t.\tGT:BD:BK:BVT:BLT\t.:.:.:NOCALL:nocall\t0/1:FP:.:INDEL:het
chr20\t40\t.\tTA\tT\t.\t.\t.\tGT:BD:BK:BVT:BLT\t1/1:FN:am:INDEL:homalt\t0/1:FP:am:INDEL:het
"""


@pytest.fixture
def happy_vcf(tmp_path: Path) -> Path:
    p = tmp_path / "happy.vcf"
    p.write_text(HAPPY_VCF)
    return p
