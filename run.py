"""Rebuild the MAOB glioma analysis in an empty directory."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    exe = shutil.which(args.rscript)
    if not exe:
        parser.error("Rscript not found")
    exe = Path(exe).resolve()
    out = args.out.resolve()
    src = args.inputs.resolve()
    if not src.is_dir() or out.exists() or out.is_relative_to(src) or out.is_relative_to(ROOT):
        parser.error("Use an existing input directory and a new output directory outside it.")
    raw = out / "inputs"
    rec = raw / "recalc"
    check = out / "verification"
    pub = out / "code/publication"
    for d in [
        "logs",
        "tmp",
        "figures",
        "source_data/csv",
        "tables",
        "inputs/recalc",
        "verification/results",
        "verification/smartseq",
    ]:
        (out / d).mkdir(exist_ok=True, parents=True)
    for d in ["code", "verification"]:
        shutil.copytree(
            ROOT / d, out / d, dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__", "*.pyc")
        )
    env = dict(
        os.environ,
        TMPDIR=str(out / "tmp"),
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="2",
        MKL_NUM_THREADS="1",
        RSCRIPT=str(exe),
    )

    def run(name, *cmd):
        print(name, flush=True)
        path = out / "logs" / (name + ".log")
        with path.open("wb") as stream:
            proc = subprocess.run(cmd, cwd=out, stdout=stream, stderr=subprocess.STDOUT, env=env)
        if proc.returncode:
            print(path.read_text(errors="replace")[-1800:], file=sys.stderr)
            raise SystemExit(f"{name} failed: {path}")

    def py(name, script, *opts):
        run(name, sys.executable, "-B", script, *opts)

    def r(name):
        run(name, exe, check / "run_analyses.R", raw, out / "code", name + ".R")

    copy(ROOT / "metadata/validation_datasets.csv", raw / "ref/validation_datasets.csv")
    shutil.copytree(src / "data/TCGA", raw / "data/TCGA")
    for name in ["data/cbioportal", "data/CPTAC", "Visium", "Zaman"]:
        shutil.copytree(src / name, raw / name)
    copy(src / "Figure/figure_data.rds", raw / "Figure/figure_data.rds")
    for name in [
        "copykat_sens",
        "direction_patient",
        "ratio_linear",
        "neftel_depth",
        "figdata_cna",
        "figdata_idh_scrna",
        "figdata_scrna_states",
    ]:
        copy(src / "recalc" / (name + ".rds"), rec / (name + ".rds"))
    for name in ("idh_scrna_qc.csv", "idh_scrna_controls.csv", "idh_scrna_stats.csv"):
        copy(src / "recalc" / name, rec / name)
    copy(src / "recalc/cna_check_cells.csv.gz", rec / "cna_check_cells.csv.gz")
    copy(src / "cells/GSE182109_states.csv", check / "cells/validation/GSE182109_states.csv")
    for name in ["smartseq_high_no_GFAP.csv", "smartseq_all_cells.csv"]:
        copy(src / "smartseq" / name, check / "smartseq" / name)
    r("bulk_idh_maob")
    r("meth_subtype_sex")
    r("paper_figures")
    for d in ["source_data/csv", "tables"]:
        for f in (raw / "figures" / d).glob("*.csv"):
            copy(f, out / d / f.name)
    py("labels", pub / "prepare.py", "--labels")
    py("models", check / "verify_maob.py", out)
    py("ph", check / "verify_ph.py", out, check / "results/ph_47.csv")
    py("sensitivity_tables", pub / "prepare.py")
    py("grade", pub / "grade.py")
    py("grade_checks", check / "grade_validation.py", "--bootstrap")
    for name in ["extra", "cell", "molecular", "outcomes", "validation", "alpc", "spatial"]:
        py(name, pub / (name + ".py"))
    run("denominators", exe, check / "verify_denominators.R", out, check / "denominator_checks.csv")
    (out / "intermediate").mkdir()
    for d in ["source_data", "tables", "figures"]:
        (out / d).rename(out / "intermediate" / d)
    py("assemble", pub / "assemble.py")
    py("spatial_checks", check / "check_visium_ratios.py")
    py("estimate_checks", check / "verify_focus.py")
    scripts = ROOT / "scripts"
    final = out / "final"
    py("figures", scripts / "figures.py", "--source", out / "figures", "--out", final / "figures")
    tables = final / "tables.xlsx"
    py("tables", scripts / "tables.py", "--source", out, "--out", tables)
    py("statistics", scripts / "check_results.py", "--tables", tables)
    py("rank_checks", scripts / "check_wilcoxon.py", rec / "bulk_idh_patients_TCGA.csv", tables)
    print(final)


if __name__ == "__main__":
    main()
