"""Extract GDC RNA counts and methylation probes after checksum verification."""

from pathlib import Path
import urllib.request, hashlib, time, io, argparse, gzip
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = Path(__file__).resolve().parent
CODE = "https://raw.githubusercontent.com/BioinformaticsFMRP/TCGAbiolinks/f43e902d183671b165ff1eec94271c7e9b9719c9/"
XENA = "https://gdc.xenahubs.net/download/"
CHECKS = {
    "TCGA-GBM.gene-level_ascat3.tsv.gz": "bcb4c285ad2cb7fc9862918648737f123ae31433583a36c13005986fbe886468",
    "TCGA-GBM.gene-level_ascat2.tsv.gz": "cf37cc6e6d66feae3eef227fe142435a1db92464f2424ace0e85d8b97436de64",
    "TCGA-LGG.gene-level_ascat3.tsv.gz": "dda45d5e69f193f5b46f2f857d2ce7d9302e8a5455585fa7824538b3ed2e9eb2",
    "TCGA-LGG.gene-level_ascat2.tsv.gz": "b8baa2ba470491f5e5317b74d8f20e30109d1e6767c7840957aade67d93f2455",
    "Tumor.purity.rda": "10ac8c857b39e939f24c21dd15821156590330da86fccff965d53cded17f91ce",
    "sysdata.rda": "5bd30638a8c93f49b1ac0df1bffad26b17c6ff88fbf5e4f5dd59dc3af64c1efb",
}
GENES = {"ENSG00000069535": "MAOB_cn", "ENSG00000189221": "MAOA_cn", "ENSG00000169083": "AR_cn"}


def download(url, digest, algorithm):
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=200) as response:
                data = response.read()
            if hashlib.new(algorithm, data).hexdigest() != digest:
                raise ValueError("download digest mismatch")
            return data
        except Exception:
            if i == 4:
                raise
            time.sleep(4 * 2**i)


def cn_matrix(file):
    genes = {}
    with gzip.open(file, "rb") as f:
        cols = f.readline().strip().decode().split("\t")[1:]
        for line in f:
            if not line.startswith(tuple((name + ".").encode() for name in GENES)):
                continue
            gene, *vals = line.rstrip(b"\n").decode().split("\t")
            genes[GENES[gene.split(".")[0]]] = vals
    assert len(genes) == 3
    wf = file.name.split("_")[-1].split(".")[0].upper()
    return (
        pd.DataFrame(genes, index=cols)
        .apply(pd.to_numeric, errors="coerce")
        .assign(wf=wf)
        .rename_axis("sample")
        .reset_index()
    )


def ancillary(work, files, offline):
    frames = []
    for name, digest in CHECKS.items():
        f = work / name
        if not f.exists():
            if offline:
                raise FileNotFoundError(f)
            url = (
                CODE + "data/" + name
                if name == "Tumor.purity.rda"
                else CODE + "R/" + name
                if name == "sysdata.rda"
                else XENA + name
            )
            f.write_bytes(download(url, digest, "sha256"))
        if hashlib.sha256(f.read_bytes()).hexdigest() != digest:
            raise ValueError("source release changed: " + name)
        if name.endswith(".gz"):
            frames.append(cn_matrix(f))
    cn = pd.concat(frames)
    ids = files[files.assay == "rna"].aliquot.str[:12].unique()
    cn["short"] = cn["sample"].str[:12]
    cn = cn[cn["sample"].str[13:15].eq("01") & cn.short.isin(ids)].copy()
    cn = cn.sort_values(["short", "wf", "sample"], ascending=[True, False, True]).drop_duplicates(
        "short"
    )
    assert len(cn) == 783 and cn.wf.value_counts().to_dict() == {"ASCAT3": 762, "ASCAT2": 21}
    cn.to_csv(work / "ascat.csv", index=False)
    print("Primary ASCAT patients:", len(cn), flush=True)


def probe_hash(probes):
    return hashlib.sha256("\n".join(probes).encode()).hexdigest()


def gene_hash(ids, symbols):
    return hashlib.sha256(("\n".join(ids) + "\n" + "\n".join(symbols)).encode()).hexdigest() + ".tsv"


def extract(row, work, assay, probes, offline):
    out = work / assay / (row["id"] + ".npz")
    if out.is_file():
        with np.load(out) as r:
            if str(r["sha"]) != row["md5sum"]:
                raise ValueError("wrong extract checksum tag")
            if assay == "meth" and str(r["probes_hash"]) != probe_hash(probes):
                raise ValueError("probe list changed")
        return
    if offline:
        raise FileNotFoundError(out)
    blob = download("https://api.gdc.cancer.gov/data/" + row["id"], row["md5sum"], "md5")
    if len(blob) != row["file_size"]:
        raise ValueError("file size mismatch")
    if assay == "meth":
        z = pd.read_csv(
            io.BytesIO(blob),
            sep="\t",
            header=None,
            names=["probe", "beta"],
            dtype={"probe": "str", "beta": "float64"},
            index_col=0,
            float_precision="round_trip",
        )
        if not z.index.is_unique:
            raise ValueError("multiple probe rows")
        payload = {"values": z.loc[probes, "beta"].to_numpy(), "probes_hash": probe_hash(probes)}
    else:
        z = pd.read_csv(
            io.BytesIO(blob),
            sep="\t",
            skiprows=1,
            usecols=["gene_id", "gene_name", "unstranded"],
            index_col=0,
            keep_default_na=False,
        )
        z = z.loc[~z.index.str.startswith("N_")]
        target = work / assay / gene_hash(z.index, z.gene_name)
        if not target.exists():
            tg = target.with_suffix("." + row["id"] + ".part")
            z[["gene_name"]].to_csv(tg, sep="\t")
            tg.replace(target)
        payload = {"values": z.unstranded.to_numpy(dtype="int32"), "genes": target.name}
    tmp = out.with_suffix(".part")
    with tmp.open("wb") as f:
        np.savez_compressed(f, sha=row["md5sum"], **payload)
    tmp.replace(out)


def assemble(work, assay, tasks, probes):
    labels = [row["aliquot"] for row in tasks]
    (work / (assay + "_aliquots.txt")).write_text("\n".join(labels) + "\n")
    maps = {}
    with (work / (assay + ".bin")).open("wb") as f:
        for row in tasks:
            with np.load(work / assay / (row["id"] + ".npz")) as r:
                if str(r["sha"]) != row["md5sum"]:
                    raise ValueError("wrong extract checksum tag")
                if assay == "meth":
                    assert len(r["values"]) == len(probes) and str(r["probes_hash"]) == probe_hash(
                        probes
                    )
                    r["values"].astype("<f8").tofile(f)
                else:
                    k = str(r["genes"])
                    if k not in maps:
                        ids = pd.read_csv(work / assay / k, sep="\t", keep_default_na=False)
                        assert gene_hash(ids.gene_id, ids.gene_name) == k
                        if not maps:
                            ids.to_csv(work / "gene_map.tsv", index=False, sep="\t")
                            first = ids.gene_id
                        g = ids.gene_id
                        assert not g.duplicated().any()
                        maps[k] = pd.Index(g).get_indexer(first)
                    idx = maps[k]
                    x = r["values"][idx].copy()
                    x[idx < 0] = 0
                    x.astype("<i4").tofile(f)
    print("Assembled", assay, len(labels), "aliquots", flush=True)


def run(assay, tasks, work, probes, threads, offline):
    (work / assay).mkdir(exist_ok=True, parents=True)
    errors = []
    with ThreadPoolExecutor(threads) as pool:
        jobs = {pool.submit(extract, row, work, assay, probes, offline): row["id"] for row in tasks}
        for i, f in enumerate(as_completed(jobs), 1):
            try:
                f.result()
            except Exception as ex:
                print("error", jobs[f], ex, flush=True)
                errors.append(jobs[f])
            if i % 50 == 0 or i == len(tasks):
                print(assay, i, "/", len(tasks), "errors", len(errors), flush=True)
    if errors:
        raise ValueError(f"Could not fetch {len(errors)} files. Retry to resume.")
    assemble(work, assay, tasks, probes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--only", choices=["meth", "rna", "annotations", "all"], default="all")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    files = pd.read_csv(HERE / "tcga_files.csv")
    files = files[files.analysis_order > 0].sort_values(["assay", "analysis_order"])
    assert files.id.is_unique and files.aliquot.is_unique
    assert files.assay.value_counts().to_dict() == {"rna": 886, "meth": 656}
    probes = (HERE / "tcga_probes.txt").read_text().splitlines()
    assert len(set(probes)) == len(probes) == 5028
    if args.only in ("annotations", "all"):
        ancillary(args.out, files, args.offline)
    for assay in ("meth", "rna"):
        if args.only in (assay, "all"):
            subset = files[files.assay == assay]
            assert list(subset.analysis_order) == list(range(1, len(subset) + 1))
            run(
                assay,
                subset.to_dict(orient="records"),
                args.out,
                probes,
                max(1, args.threads),
                args.offline,
            )


if __name__ == "__main__":
    main()
