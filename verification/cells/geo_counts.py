"""Recreate retained gene counts and whole-library statistics from GEO matrices.

Usage:
  python geo_counts.py --package . --cache public --work work [--workers 2]
Cache files in public/b/ (10x) and public/ (Smart-seq2) use their GEO names.
A C++17 compiler and zlib headers permit bounded memory extraction of 10x matrices.
"""

from pathlib import Path
import gzip, hashlib, csv, argparse, urllib.request, subprocess, shutil, time, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TR = {
    "PPAP2B": "PLPP3",
    "KIAA0101": "PCLAF",
    "MLF1IP": "CENPU",
    "C8orf4": "TCIM",
    "ERO1L": "ERO1A",
    "HN1": "JPT1",
    "GPR56": "ADGRG1",
    "HMP19": "NSG2",
    "LPPR1": "PLPPR1",
}
STATE = ["AC", "MES1", "MES2", "OPC", "NPC1", "NPC2"]
PATH = {
    "NRF2": "NQO1 HMOX1 GCLM GCLC TXNRD1 SLC7A11 SRXN1 G6PD".split(),
    "Hypoxia": "HIF1A VEGFA CA9 SLC2A1 LDHA PGK1 ADM NDRG1 BNIP3 PDK1".split(),
    "Polyamine": "ODC1 SAT1 SMOX AOC3 ABAT ALDH1A1 ALDH2 AMD1 SRM".split(),
}


def module_sets(root):
    n = pd.read_csv(root / "inputs/ref/neftel_modules.csv")
    n["gene"] = n.gene.replace(TR)
    return {s: n.loc[n.module.eq(s), "gene"].drop_duplicates().tolist() for s in STATE} | PATH


def genes(root):
    return sorted(
        set(
            ["MAOB", "MAOA", "PTPRZ1", "GFAP", "PTPRC", "MKI67", "XIST", "RPS4Y1", "DDX3Y"]
            + sum(module_sets(root).values(), [])
        )
    )


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def summarise_b(paths, work, root, exe):
    barcode, features, matrix = paths
    sample = barcode.name.split("_")[0]
    with gzip.open(features, "rt") as f:
        pairs = [line.split("\t")[:2] for line in f]
    # Gene symbols in different Cell Ranger releases refer to the same Ensembl IDs.
    aliases = {"ENSG00000065600": "TMEM206", "ENSG00000127252": "HRASLS", "ENSG00000100167": "SEPT3"}
    features = [aliases.get(e, g) if g != "SOD2" or e == "ENSG00000112096" else e for e, g in pairs]
    with gzip.open(barcode, "rt") as f:
        names = [sample + "_" + s.strip() for s in f]
    assert len(set(names)) == len(names)
    use = [g for g in genes(root) if g in features]
    assert all(features.count(g) == 1 for g in use)
    index = work / (sample + ".rows")
    index.write_text("".join(str(features.index(g) + 1) + "\n" for g in use))
    binary = work / (sample + ".bin")
    subprocess.run([str(exe), str(matrix), str(index), str(binary)], check=True)
    d = np.fromfile(binary, dtype=np.float64).reshape(len(names), 3 + len(use))
    np.savez_compressed(
        work / (sample + ".npz"), names=names, genes=use, qc=d[:, :3], counts=d[:, 3:].astype(np.int32)
    )
    binary.unlink()
    index.unlink()
    print(sample, "barcodes", len(names), "genes", len(use), flush=True)


def load_a(cache, root, work, include_ercc=False):
    meta = {}
    with gzip.open(cache / "GSE84465_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if not line.startswith("!Sample_characteristics_ch1\t"):
                continue
            vals = next(csv.reader([line], delimiter="\t"))[1:]
            meta[vals[0].split(":")[0]] = [v.split(":", 1)[1].strip() for v in vals]
    frame = pd.DataFrame(meta)
    frame.index = (frame["plate id"] + "_" + frame.well).str.upper()
    assert not frame.index.has_duplicates
    exclude = {"no_feature", "ambiguous", "too_low_aQual", "not_aligned", "alignment_not_unique"}
    wanted = set(genes(root))
    data = {}
    used = set()
    with gzip.open(cache / "GSE84465_GBM_All_data.csv.gz", "rt") as f:
        ids = [p.strip('"') for p in next(f).split()]
        keys = pd.Index([s.replace(".", "_").upper() for s in ids])
        keep = keys.isin(frame.index)
        b = frame.loc[keys[keep]].copy()
        lib = np.zeros(len(b), dtype="int64")
        det = lib.copy()
        for line in f:
            gene, tokens = line.split(maxsplit=1)
            gene = gene.strip('"')
            if gene in exclude or (gene.startswith("ERCC-") and not include_ercc):
                continue
            count = np.fromstring(tokens, dtype=np.int64, sep=" ")
            assert len(count) == len(ids) and np.all(count >= 0)
            count = count[keep]
            if (count > 0).sum() < 3:
                continue
            assert gene not in used
            used.add(gene)
            lib += count
            det += count > 0
            if gene in wanted:
                data[gene] = count
    lab = b["cell type"].str.lower()
    values = np.select(
        [
            lab.str.contains("astocyte|astrocyte"),
            lab.str.contains("immune"),
            lab.str.startswith("neuron"),
            lab.str.contains("precursor|^opc$"),
            lab.str.startswith("oligodendrocyte"),
            lab.str.contains("vascular"),
            lab.str.contains("neoplastic"),
        ],
        ["Astrocyte", "Immune", "Neuron", "OPC", "Oligodendrocyte", "Vascular", "Neoplastic"],
        "other",
    )
    a = pd.DataFrame(
        dict(
            cell=np.array(ids)[keep],
            celltype=values,
            tissue=np.where(b["tissue"] == "Periphery", "Periphery", "Core"),
            patient=b["patient id"].values,
            selection=b.selection.values,
            nFeature=det,
            nCount=lib,
        )
    )
    a = pd.concat([a, pd.DataFrame(data)], axis=1)
    a = a[(a.nFeature > 500) & (a.nFeature < 10000)].copy()
    print(
        "GSE84465",
        len(ids),
        "columns",
        len(b),
        "matched",
        len(used),
        "features",
        len(a),
        "cells after QC",
        a.celltype.unique(),
        flush=True,
    )
    assert (len(ids), len(b), len(used), len(a)) == (
        3589,
        3589,
        20809 if include_ercc else 20722,
        3539 if include_ercc else 3534,
    )

    return a


def score_block(meta, counts, modules):
    """Normalise once from linear integer counts, with full-library denominators."""
    out = meta.copy()
    denom = out["nCount"].to_numpy(dtype=np.float64)
    assert np.all(denom > 0)
    for g in ("MAOB", "MAOA"):
        out["c" + g] = counts[g].values
    for g in ("MAOB", "MAOA", "PTPRZ1", "GFAP", "PTPRC"):
        out[g] = np.log1p(counts[g].values / denom * 1e6)
    for m, selected in modules.items():
        assert selected and not {"MAOB", "MAOA"}.intersection(selected)
        out[m] = np.log1p(counts[selected].to_numpy() / denom[:, None] * 1e6).mean(axis=1)
    return out


def assemble(package, annotations, work, report):
    report.mkdir(exist_ok=True, parents=True)
    mods = module_sets(package)
    datasets = []
    a = pd.read_csv(work / "A_counts.csv.gz")
    mods_a = {m: [g for g in gl if g in a] for m, gl in mods.items()}
    basic = ["cell", "celltype", "tissue", "patient", "selection", "nFeature", "nCount"]
    ao = score_block(a[basic], a, mods_a)
    ao.to_csv(work / "A_scored.csv", index=False)
    files = sorted(work.glob("GSM*.npz"))
    assert len(files) == 44
    common = set.intersection(*[set(np.load(p)["genes"]) for p in files])
    mods_b = {m: [g for g in gl if g in common] for m, gl in mods.items()}
    print("Module counts A, B:", {m: [len(mods_a[m]), len(mods_b[m])] for m in mods}, flush=True)
    for label, groups in [("GSE84465", mods_a), ("GSE182109", mods_b)]:
        for m, gl in mods.items():
            for g in gl:
                datasets.append((label, m, g, g in groups[m]))
    pd.DataFrame(datasets, columns=["dataset", "module", "gene", "included"]).to_csv(
        report / "module_coverage.csv", index=False
    )
    b = pd.read_csv(annotations, float_precision="round_trip")
    assert len(b) == 201986 and b.cell.is_unique
    b["gsm"] = b.cell.str.split("_").str[0]
    match = []
    written = 0
    for p in files:
        with np.load(p) as sample:
            names = pd.Index(sample["names"])
            assert names.is_unique
            meta = b[b.gsm == p.stem].copy()
            idx = names.get_indexer(meta.cell)
            meta = meta.loc[idx >= 0].copy()
            j = idx[idx >= 0]
            qc = sample["qc"][j]
            meta["nFeature"] = qc[:, 0].astype(int)
            meta["nCount"] = qc[:, 1].astype(int)
            counts = pd.DataFrame(sample["counts"][j], columns=sample["genes"])
            assert counts.columns.is_unique and len(j) > 0
            assert (counts.sum(axis=1).values <= qc[:, 1]).all()
            d = score_block(meta.drop(columns="gsm"), counts, mods_b)
        d.to_csv(work / "B_scored.csv", index=False, mode="a" if written else "w", header=not written)
        written += len(d)
        match.append(
            dict(
                gsm=p.stem,
                patient=d.patient.iloc[0],
                public_barcodes=len(names),
                annotated=len(idx),
                matched=len(j),
                unmatched_annotations=len(idx) - len(j),
                geo_umi_total=int(qc[:, 1].sum()),
                geo_median_UMIs=np.median(qc[:, 1]),
                geo_median_detected_genes=np.median(qc[:, 0]),
                MAOB_positive=(d.MAOB > 0).sum(),
                MAOA_positive=(d.MAOA > 0).sum(),
            )
        )
    assert written == 201893
    pd.DataFrame(match).to_csv(report / "geo_10x_selection.csv", index=False)
    print("Processed", written, "GSE182109 barcodes and", len(ao), "GSE84465 cells.", flush=True)


def fetch(record, cache, offline):
    dst = cache / record.file
    dst.parent.mkdir(exist_ok=True, parents=True)
    if not dst.exists():
        if offline:
            raise FileNotFoundError(dst)
        tmp = dst.with_suffix(dst.suffix + ".part")
        for attempt in range(4):
            try:
                with urllib.request.urlopen(record.url, timeout=180) as inp, tmp.open("wb") as out:
                    shutil.copyfileobj(inp, out)
                if tmp.stat().st_size != record.bytes or sha(tmp) != record.sha256:
                    raise ValueError("Unexpected checksum " + record.file)
                tmp.replace(dst)
                break
            except (OSError, ValueError):
                if attempt == 3:
                    raise
                time.sleep(2 ** (attempt + 1))
    if dst.stat().st_size != record.bytes or sha(dst) != record.sha256:
        raise ValueError("Unexpected checksum " + record.file)
    return dst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, default=Path("."))
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--annotations", type=Path, default=None)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(exist_ok=True, parents=True)
    exe = work / ("read10x.exe" if os.name == "nt" else "read10x")
    subprocess.run(
        [os.getenv("CXX", "c++"), "-O3", "-std=c++17", str(HERE / "read10x.cpp"), "-lz", "-o", str(exe)],
        check=True,
    )
    m = pd.read_csv(HERE / "geo_cells_inputs.csv")
    assert len(m) == 134
    for r in m.loc[m.file.str.startswith("GSE84465")].itertuples(index=False):
        fetch(r, args.cache, args.offline)
    a = load_a(args.cache, args.package, work)
    a.to_csv(work / "A_counts.csv.gz", index=False)

    def one(group):
        paths = [fetch(r, args.cache, args.offline) for r in group.itertuples(index=False)]
        return summarise_b(paths, work, args.package, exe)

    matrix = m[m.file.str.startswith("b/")]
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(one, [g for _, g in matrix.groupby(matrix.file.str.split("_").str[0])]))
    assemble(
        args.package,
        args.annotations or args.package / "inputs/data/SCP1985/cell_annotations.csv.gz",
        work,
        work / "validation",
    )


if __name__ == "__main__":
    main()
