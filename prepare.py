"""Prepare local inputs for run.py from the study accessions."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
STEPS = ("sets", "genes", "portal", "smartseq", "cells", "visium", "atlas", "tcga")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument(
        "--scp", type=Path, help="Folder containing Meta_GBM.txt.gz and Cluster_GBM.txt.gz"
    )
    parser.add_argument("--atlas", type=Path, help="CELLxGENE H5AD")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--only", choices=STEPS, nargs="+", default=STEPS)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    work = args.work.resolve()
    if work.is_relative_to(ROOT):
        parser.error("Choose a work directory outside the repository.")
    steps = set(args.only)
    raws = work / "inputs"
    cache = work / "cache"
    data = raws / "data"
    check = work / "verification"
    ann = data / "SCP1985/cell_annotations.csv.gz"
    atlas = args.atlas.resolve() if args.atlas else None
    if "atlas" in steps and (not atlas or not atlas.is_file()):
        parser.error("Supply --atlas with the downloaded H5AD.")
    if "cells" in steps and not ann.is_file():
        if not args.scp or not all(
            (args.scp / n).is_file() for n in ["Meta_GBM.txt.gz", "Cluster_GBM.txt.gz"]
        ):
            parser.error("Supply --scp with both annotation files.")
    if (
        steps & {"cells", "visium"}
        and "sets" not in steps
        and not (raws / "ref/neftel_modules.csv").is_file()
    ):
        parser.error("Prepare gene sets with --only sets first.")
    if "smartseq" in steps and (
        ("sets" not in steps and not (data / "msigdb_sets.rds").is_file())
        or ("genes" not in steps and not (data / "gene_positions_ensembl.tsv").is_file())
    ):
        parser.error("Prepare the gene sets and coordinates with --only sets genes first.")
    rscript = shutil.which(args.rscript)
    if not rscript and steps & {"sets", "smartseq", "cells", "tcga"}:
        parser.error("Rscript not found")
    if rscript:
        rscript = Path(rscript).resolve()
    for directory in [cache, data, raws / "recalc", work / "logs", work / "tmp"]:
        directory.mkdir(parents=True, exist_ok=True)
    shutil.copytree(
        ROOT / "verification",
        check,
        dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="2",
        MKL_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        TMPDIR=str(work / "tmp"),
    )

    def run(label, *args):
        log = work / "logs" / (label + ".log")
        print(label, flush=True)
        with log.open("wb") as file:
            proc = subprocess.run(args, stdout=file, stderr=subprocess.STDOUT, env=env, cwd=work)
        if proc.returncode:
            print(log.read_text(errors="replace")[-1600:], file=sys.stderr)
            raise SystemExit(f"{label} exited with status {proc.returncode}: {log}")

    def py(label, script, *args):
        run(label, sys.executable, "-B", script, *args)

    if "sets" in steps:
        with tempfile.TemporaryDirectory(dir=work / "tmp") as temp:
            run("sets", rscript, check / "prepare_state_sets.R", work, cache / "sets", temp)
            shutil.copytree(temp, raws, dirs_exist_ok=True)
    if "genes" in steps:
        py("genes", check / "ensembl/rebuild_ensembl.py", cache / "ensembl", data)
    if "portal" in steps:
        py("portal", check / "fetch_portal.py", data)
    if "smartseq" in steps:
        py(
            "smartseq",
            check / "verify_smartseq.py",
            "--compute-only",
            "--cache",
            data / "IDH_scRNA",
            "--out",
            raws / "smartseq",
        )
        for name in ("idh_scrna_maob", "cna_check_maob", "scrna_maob_states"):
            run(name, rscript, check / "run_analyses.R", raws, ROOT / "code", name + ".R")
    if "cells" in steps:
        if not ann.is_file():
            a = args.scp.resolve()
            py(
                "scp1985",
                check / "import_scp1985.py",
                a / "Meta_GBM.txt.gz",
                a / "Cluster_GBM.txt.gz",
                "--out",
                ann,
            )
        cells = check / "cells"
        geo = cache / "geo"
        z = work / "cells"
        py("geo_manifest", cells / "geo_manifest.py", geo / "GSE182109_family.soft.gz")
        py("counts", cells / "geo_counts.py", "--package", work, "--cache", geo, "--work", z)
        run("cell_models", rscript, cells / "geo_summaries.R", work, z, raws)
        py("cell_checks", cells / "verify_cells.py", z)
        (raws / "cells").mkdir(exist_ok=True)
        shutil.copyfile(z / "validation/GSE182109_states.csv", raws / "cells/GSE182109_states.csv")
    if "visium" in steps:
        with tempfile.TemporaryDirectory(dir=work / "tmp") as temp:
            dest = Path(temp) / "spatial"
            py(
                "visium",
                ROOT / "code/spatial/rebuild_spatial.py",
                "--cache",
                cache / "visium",
                "--modules",
                raws / "ref/neftel_modules.csv",
                "--verify-patient-key",
                "--out",
                dest,
            )
            shutil.copytree(dest / "inputs/Visium", raws / "Visium", dirs_exist_ok=True)
    if "atlas" in steps:
        py("atlas", check / "zaman_extract.py", atlas, raws / "Zaman")
    if "tcga" in steps:
        bulk = check / "bulk"
        gdc = cache / "gdc"
        py("gdc_manifest", bulk / "gdc_manifest.py", cache / "gdc_metadata")
        py("fetch_tcga", bulk / "fetch_tcga.py", "--out", gdc, "--threads", str(args.threads))
        run("tcga", rscript, bulk / "build_tcga.R", work, gdc)
    print(raws)


if __name__ == "__main__":
    main()
