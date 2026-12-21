#!/usr/bin/env python3
"""Rebuild supplementary figures S4 and S5 from the GEO Visium archives."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[2]
TARS = {
    "GSE237183": "90783671a677376523b09ab6e9b0b4ccbfe8f44cbc5b27c2d49841c7573834e1",
    "GSE341225": "b91058d9824710e6e04a472feb6b2d90d312081b572c6bdb588084846dac7a6e",
}
MANIFEST_SHA = "e21ae36959948f8cce63a2780387a4f89a1b7c1fed5b88ae12778d7fc9e589dd"
GENES_SHA = "57acc72d099e6b9d7758f4e511c3cde77855dd0c75e0e3613dda78700c055273"
MODULE_SHA = "02d5ed084b04333920560ae9914559b0f6ede70aea9e376d828f26aad16a65fe"
GENES = "ensembl_protein_coding_genes.tsv"
BIOMART = ["hsapiens_gene_ensembl__gene__main.txt.gz", "hsapiens_gene_ensembl__ox_hgnc__dm.txt.gz"]


def verify(path, expected):
    sha = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            sha.update(chunk)
    if sha.hexdigest() != expected:
        raise ValueError(f"{path.name}: checksum mismatch. Verify the input version.")
    print(sha.hexdigest(), path.name, flush=True)


def obtain(cache, name, url, offline, sha=None):
    f = cache / name
    if not f.is_file():
        if offline:
            raise FileNotFoundError(f"Offline input missing: {f}")
        print("Downloading", url, flush=True)
        with NamedTemporaryFile(dir=cache, delete=False) as handle:
            tmp = Path(handle.name)
            try:
                with urlopen(url, timeout=300) as src:
                    shutil.copyfileobj(src, handle, length=1 << 20)
            except BaseException:
                handle.close()
                tmp.unlink(missing_ok=True)
                raise
        try:
            if sha:
                verify(tmp, sha)
            tmp.replace(f)
        finally:
            tmp.unlink(missing_ok=True)
    if sha:
        verify(f, sha)
    return f


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True, help="New directory for a spatial-only build.")
    p.add_argument(
        "--cache", type=Path, help="Flat GEO and Ensembl download directory. Defaults to OUT/downloads."
    )
    p.add_argument(
        "--modules",
        type=Path,
        default=ROOT / "inputs/ref/neftel_modules.csv",
        help="Cell-state memberships, required in the code-only release.",
    )
    p.add_argument(
        "--metadata-cache", type=Path, help="Directory with the two GEO series matrices, if separate."
    )
    p.add_argument(
        "--genes", type=Path, help="Use this prepared Ensembl 116 TSV instead of the package default."
    )
    p.add_argument("--offline", action="store_true", help="Require all input files locally.")
    p.add_argument(
        "--verify-patient-key",
        action="store_true",
        help="Also check the patient key against publisher Table S1.",
    )
    p.add_argument(
        "--pdf", type=Path, help="Local Hoefflin et al. supplement PDF. Implies --verify-patient-key."
    )
    a = p.parse_args()
    dst = a.out.resolve()
    if dst.exists() or dst.is_relative_to(ROOT / "code"):
        p.error("Choose a new output directory outside code/.")
    cache = a.cache.resolve() if a.cache else dst / "downloads"
    if not a.modules.is_file():
        p.error("Provide --modules PATH to neftel_modules.csv. See code/spatial/README.md.")
    with a.modules.open(encoding="utf-8-sig", newline="") as f:
        records = list(csv.reader(f))
    canonical = "".join(",".join(r) + "\n" for r in records).encode()
    if hashlib.sha256(canonical).hexdigest() != MODULE_SHA:
        p.error(
            "Unexpected module memberships or row order. Use Neftel et al. Table S2 in source order."
        )
    if a.genes and not a.genes.is_file():
        p.error(f"Missing gene table: {a.genes}")
    if a.pdf and not a.pdf.is_file():
        p.error(f"Missing PDF: {a.pdf}")
    if a.offline and a.verify_patient_key and not a.pdf:
        p.error("Use --pdf PATH for an offline comparison with the published patient table.")
    if a.offline and not cache.is_dir():
        p.error("Provide --cache with both downloaded GEO archives for an offline run.")
    dst.mkdir(parents=True)
    cache.mkdir(parents=True, exist_ok=True)
    vis = dst / "inputs/Visium"
    meta = dst / "verification"
    for folder in [
        vis,
        meta,
        dst / "inputs/ref",
        dst / "source_data/csv",
        dst / "figures",
        dst / "logs",
    ]:
        folder.mkdir(parents=True)
    for name in ("publication", "spatial"):
        source = ROOT / "code" / name
        target = dst / "code" / name
        target.mkdir(parents=True)
        for script in source.glob("*.py"):
            shutil.copyfile(script, target / script.name)
    scripts = dst / "code/spatial"
    pub = dst / "code/publication"
    modules = dst / "inputs/ref/neftel_modules.csv"
    modules.write_bytes(canonical)
    os.environ.update(
        PYTHONDONTWRITEBYTECODE="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        MPLBACKEND="Agg",
    )

    def run(script, *args):
        print("Running", script.name, flush=True)
        log = dst / "logs" / (script.stem + ".txt")
        with log.open("w", encoding="utf-8") as f:
            result = subprocess.run(
                [sys.executable, "-B", str(script), *map(str, args)],
                cwd=dst,
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        if result.returncode:
            print(log.read_text(encoding="utf-8", errors="replace")[-1800:], file=sys.stderr)
            raise RuntimeError(f"{script.name} exited with status {result.returncode}")

    archives = []
    for gse, sha in TARS.items():
        base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/"
        name = gse + "_RAW.tar"
        archives.append(obtain(cache, name, base + "suppl/" + name, a.offline, sha))
        matrix = gse + "_series_matrix.txt.gz"
        locations = ([a.metadata_cache] if a.metadata_cache else []) + [
            cache,
            ROOT / "inputs/Visium",
            ROOT / "verification/spatial",
        ]
        local = next((d / matrix for d in locations if (d / matrix).is_file()), None)
        if local is None:
            local = obtain(cache, matrix, base + "matrix/" + matrix, a.offline)
        shutil.copyfile(local, meta / matrix)
    manifest = vis / "spatial_maob_sections.csv"
    run(scripts / "build_patient_manifest.py", "--out", meta)
    (meta / "spatial_maob_sections_patient.csv").rename(manifest)
    verify(manifest, MANIFEST_SHA)
    if a.verify_patient_key or a.pdf:
        opts = ["--pdf", a.pdf.resolve()] if a.pdf else []
        run(scripts / "verify_patient_key.py", "--manifest", manifest, *opts)
    run(
        scripts / "verify_section_overlap.py",
        "--gbm",
        archives[0],
        "--mut",
        archives[1],
        "--out",
        meta / "spatial_section_overlap.csv",
    )
    genes = vis / GENES
    source = a.genes or next(
        (x for x in (ROOT / "inputs/Visium" / GENES, cache / GENES) if x.is_file()), None
    )
    if source:
        shutil.copyfile(source, genes)
    else:
        if a.offline and not all((cache / x).is_file() for x in BIOMART):
            raise FileNotFoundError(
                "Offline run needs --genes PATH or the two archived BioMart files in --cache."
            )
        run(scripts / "prepare_ensembl116.py", "--cache", cache, "--out", vis)
    verify(genes, GENES_SHA)
    run(
        scripts / "spatial_maob.py",
        "--tar",
        archives[0],
        "--tar",
        archives[1],
        "--sections",
        manifest,
        "--genes",
        genes,
        "--modules",
        modules,
        "--out",
        vis,
    )
    run(
        scripts / "verify_spatial.py",
        vis / "tests.csv",
        "--patients",
        vis / "patients.csv",
        "--out",
        meta / "spatial_summary.csv",
    )
    sys.path.insert(0, str(pub))
    from visium_maps import prepare

    prepare(cache, vis / "spots.csv.gz", vis)
    run(scripts / "check_display.py", vis, vis / "spots.csv.gz", cache)
    run(pub / "spatial.py")
    import fitz
    from PIL import Image

    for n, panels in [("S12", "ABC"), ("S13", "ABCD")]:
        f = dst / "figures" / ("Figure" + n + ".pdf")
        with fitz.open(f) as doc:
            if len(doc) != 1:
                raise ValueError(f"Expected a single page in {f}")
            px = doc[0].get_pixmap(dpi=600, alpha=False)
            im = Image.frombytes("RGB", (px.width, px.height), px.samples)
            im.save(f.with_suffix(".png"), dpi=(600, 600), compress_level=5)
            del px, im
        for panel in panels:
            if not (dst / "source_data/csv" / f"Figure{n}{panel}.csv").is_file():
                raise ValueError(f"Missing source table for {n}{panel}")
    run(pub / "maps.py", "--standalone", dst)
    for folder in ("figures", "source_data/csv"):
        archive = dst / "intermediate" / folder
        archive.mkdir(parents=True, exist_ok=True)
        for old in ("S12", "S13"):
            for f in (dst / folder).glob("Figure" + old + "*"):
                f.rename(archive / f.name)
    print("Completed Figures S4 and S5 and six source CSV files in", dst)


if __name__ == "__main__":
    main()
