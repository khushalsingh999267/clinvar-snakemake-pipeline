import json
import os
from pathlib import Path

OUT = config["outdir"].rstrip("/")
RES = config["resources"].rstrip("/")
SAMPLE = config["sample"]
CONTIG = config["contig"]
CALLERS = list(config["callers"])
PRIMARY = config["primary_caller"]
NCHUNKS = int(config["scatter"])
CHUNKS = [f"{i:03d}" for i in range(NCHUNKS)]
SRC = str(Path(workflow.basedir).parent / "src")
SCRIPTS = str(Path(workflow.basedir) / "scripts")
ENVS = str(Path(workflow.basedir) / "envs")
LOGS = f"{OUT}/logs"
BENCH = f"{OUT}/benchmarks"
PY = f"PYTHONPATH={SRC} python -m cvpipe.cli"
# `use` (a list) picks the active sets. Snakemake deep-merges --configfile over the default
# config, so a dict of sets alone cannot remove entries; lists are replaced, not merged.
_STRAT = config.get("stratifications", {}) or {}
STRATA = list(_STRAT.get("use") or _STRAT.get("sets", {}) or {})
_missing = set(STRATA) - set(_STRAT.get("sets", {}) or {})
if _missing:
    raise ValueError(f"stratifications.use names undefined sets: {sorted(_missing)}")
GNOMAD = bool(config.get("gnomad", {}).get("enabled", False))

if PRIMARY not in CALLERS:
    raise ValueError(f"primary_caller {PRIMARY!r} must be one of callers {CALLERS}")
if not set(CALLERS) <= {"bcftools", "gatk"}:
    raise ValueError(f"unsupported callers: {CALLERS}")


def _download_table():
    """Map each downloaded resource name to (source, md5)."""
    t = {
        "reference.fa.gz": config["reference"],
        "truth.vcf.gz": config["truth"]["vcf"],
        "truth.bed": config["truth"]["bed"],
        "clinvar.vcf.gz": config["clinvar"],
        "genes.gtf.gz": config["annotation"]["gtf"],
    }
    strat = config.get("stratifications", {})
    for name, spec in (strat.get("sets") or {}).items():
        base = strat.get("base", "")
        src = spec["path"] if "://" in spec["path"] or not base else f"{base}/{spec['path']}"
        t[f"strat_{name}.bed.gz"] = {"source": src, "md5": spec.get("md5")}
    return t


DOWNLOADS = _download_table()

wildcard_constraints:
    caller="|".join(CALLERS),
    chunk=r"\d{3}",
    dl="|".join(n.replace(".", r"\.") for n in DOWNLOADS),
    stratum="|".join(STRATA) if STRATA else "NONE",


def thresholds_json():
    """Prioritisation thresholds from the config as a JSON string for the CLI."""
    return json.dumps(config.get("prioritisation", {}))


def filter_expr(caller):
    """bcftools filter arguments implementing each caller's soft filter."""
    f = config["filters"]
    if caller == "bcftools":
        return f"-s LowQual -e '{f['bcftools']}'"
    return (
        f"-s GATKHard -e '(TYPE=\"snp\" && ({f['gatk_snp']})) || "
        f"(TYPE!=\"snp\" && ({f['gatk_indel']}))'"
    )
