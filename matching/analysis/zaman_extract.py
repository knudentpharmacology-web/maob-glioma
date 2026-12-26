"""Aggregate the CELLxGENE atlas by donor and capture method."""

from pathlib import Path
import sys, hashlib
import h5py, numpy as np, pandas as pd
from scipy.sparse import csr_matrix

URL = "https://datasets.cellxgene.cziscience.com/b840a9b5-0dbf-4760-969f-8bb73c19b87b.h5ad"
SHA256 = "77916738458db86c48feb1d9e8f3fa5425046d7803b0501a2d491279d29a18d9"
ASTRO = "GFAP AQP4 SLC1A3 SLC1A2 ALDOC CLU APOE SPARCL1 GJA1 ATP1A2".split()
GENES = ASTRO + ["MAOB", "MAOA", "LDHA", "ACTB"]
COLUMNS = "donor_id cell_het_paper_id IDH_status tumour_abbreviated Primary_or_Recurrent development_stage grade sex suspension_type Author_Cell_Type cell_type malignant_state assay".split()


def readcol(d, x):
    q = d[x]
    if isinstance(q, h5py.Group):
        return pd.Categorical.from_codes(q["codes"][:], q["categories"].asstr()[:])
    return q[:]


def design(d, out):
    meta = pd.DataFrame({k: readcol(d, "obs/" + k) for k in COLUMNS})
    assert len(meta) == 638930 and meta.donor_id.nunique() == 60
    assert set(meta.assay) == {"10x 3' v3"}
    malignant = meta.Author_Cell_Type.eq("Malignant")
    assert malignant.equals(meta.cell_type.eq("neoplastic cell"))
    assert malignant.sum() == 352437
    meta["age"] = pd.to_numeric(
        meta.development_stage.astype(str).str.split("-").str[0], errors="coerce"
    )
    fields = "donor_id IDH_status tumour_abbreviated Primary_or_Recurrent age grade sex suspension_type assay".split()
    groups = meta.groupby("cell_het_paper_id", observed=True)
    assert all((groups[k].nunique(dropna=False) == 1).all() for k in fields)
    samples = groups[fields].first()
    samples["n_observations"] = groups.size()
    samples["n_malignant"] = malignant.groupby(meta.cell_het_paper_id, observed=True).sum()
    samples = samples.reset_index().rename(
        columns={
            "cell_het_paper_id": "sample",
            "donor_id": "donor",
            "IDH_status": "idh",
            "tumour_abbreviated": "diagnosis",
            "Primary_or_Recurrent": "specimen",
            "suspension_type": "modality",
        }
    )
    assert len(samples) == 66
    assert (samples.idh.eq("wild_type") == samples.diagnosis.eq("GBM")).all()
    assert set(samples.specimen) == {"Primary", "Recurrent"}
    samples["idh"] = samples.idh.map({"wild_type": "IDHwt", "mutant": "IDHmut"})
    samples["priority"] = samples.specimen.eq("Recurrent").astype(int)
    samples = samples.sort_values(
        ["donor", "priority", "age", "n_malignant", "sample"], ascending=[True, True, True, False, True]
    )
    samples["selection"] = np.select(
        [samples.age.isna(), samples.age.lt(18), samples.n_malignant.lt(50)],
        ["age unknown", "age below 18", "fewer than 50 malignant"],
        default="included",
    )
    mask = samples.selection.eq("included")
    samples.loc[samples[mask].loc[lambda x: x.donor.duplicated()].index, "selection"] = (
        "additional specimen"
    )
    samples = samples.drop(columns=["priority"])
    samples.to_csv(out / "zaman_specimen_audit.csv", index=False)
    inc = samples[samples.selection.eq("included")].copy()
    assert inc.donor.is_unique and len(inc) == 56
    cells = meta.loc[
        malignant & meta.cell_het_paper_id.isin(inc["sample"]),
        ["cell_het_paper_id", "suspension_type", "malignant_state"],
    ].copy()
    assert len(cells) == inc.n_malignant.sum()
    return inc, cells


def extract(d, cells):
    # Annual schema changes can alter the feature universe; use only the pinned raw.X.
    x = d["raw/X"]
    assert x.attrs["encoding-type"] == "csr_matrix" and tuple(x.attrs["shape"]) == (638930, 23359)
    names = readcol(d, "raw/var/feature_name")
    assert all(sum(names == gene) == 1 for gene in GENES)
    idx = np.asarray([np.flatnonzero(names == gene)[0] for gene in GENES])
    ptr = x["indptr"][:]
    assert len(ptr) == 638931 and ptr[-1] == len(x["data"]) == len(x["indices"])
    depth = np.empty(638930, dtype=np.int64)
    features = np.empty_like(depth)
    target = np.zeros((638930, len(idx)), dtype=np.int32)
    for a in range(0, 638930, 3200):
        b = min(a + 3200, 638930)
        lo, hi = ptr[a], ptr[b]
        vals = x["data"][lo:hi]
        cols = x["indices"][lo:hi]
        assert np.all(vals >= 0) and np.all(vals == np.floor(vals))
        mat = csr_matrix((vals, cols, ptr[a : b + 1] - lo), shape=(b - a, len(names)))
        mat.sum_duplicates()
        mat.eliminate_zeros()
        depth[a:b] = np.asarray(mat.sum(axis=1, dtype=np.int64)).ravel()
        features[a:b] = np.diff(mat.indptr)
        target[a:b] = mat[:, idx].toarray()
    cells["genes"] = features[cells.index]
    cells["UMIs"] = depth[cells.index]
    assert (cells.UMIs > 0).all()
    for i, gene in enumerate(GENES):
        cells[gene] = target[cells.index, i]
    lognorm = np.log1p(1e4 * cells[ASTRO].to_numpy() / cells.UMIs.to_numpy()[:, None])
    cells["ac10"] = np.mean(lognorm, axis=1)
    cells["ac9"] = np.mean(lognorm[:, 1:], axis=1)
    return cells


def summarise(selected, cells, out):
    parts = []
    thresholds = []
    for modality, df in cells.groupby("suspension_type", observed=True):
        q10, q9 = df.ac10.quantile(2 / 3), df.ac9.quantile(2 / 3)
        lo, hi = df.genes.quantile([0.25, 0.75])
        cuts = {
            "all": df,
            "high_ac10": df[df.ac10.ge(q10)],
            "high_ac9": df[df.ac9.ge(q9)],
            "depth_iqr": df[df.genes.between(lo, hi)],
            "ALPC": df[df.malignant_state.eq("ALPC")],
        }
        thresholds.append(dict(modality=modality, n=len(df), q10=q10, q9=q9, genes_q25=lo, genes_q75=hi))
        for strat, dd in cuts.items():
            for sample in selected.loc[selected.modality == modality, "sample"]:
                group = dd.loc[dd.cell_het_paper_id.eq(sample)]
                vals = dict(
                    sample=sample,
                    stratum=strat,
                    n=len(group),
                    eligible=len(group) >= (50 if strat == "all" else 20),
                    n_UMI=int(group.UMIs.sum()),
                    median_UMI=group.UMIs.median(),
                    median_genes=group.genes.median(),
                    median_score10=group.ac10.median(),
                    median_score9=group.ac9.median(),
                )
                for gene in ("MAOB", "GFAP", "LDHA", "ACTB", "MAOA"):
                    k = int((group[gene] > 0).sum())
                    vals[gene + "_positive"] = k
                    vals[gene + "_UMI"] = int(group[gene].sum())
                    vals[gene + "_pct"] = 100 * k / len(group) if len(group) else np.nan
                    vals[gene + "_CPM"] = (
                        1e6 * vals[gene + "_UMI"] / vals["n_UMI"] if vals["n_UMI"] else np.nan
                    )
                parts.append(vals)
    merged = selected.drop(columns=["selection"]).merge(pd.DataFrame(parts), on="sample", validate="1:m")
    assert not merged.duplicated(["donor", "stratum"]).any()
    merged.to_csv(out / "zaman_donor_counts.csv", index=False)
    pd.DataFrame(thresholds).to_csv(out / "zaman_thresholds.csv", index=False)
    print(
        merged.loc[merged.eligible]
        .groupby(["modality", "stratum", "idh"], observed=True)
        .agg(
            n=("n", "size"), cells=("n", "sum"), maob=("MAOB_pct", "median"), gfap=("GFAP_pct", "median")
        )
        .to_string()
    )


def main():
    path = Path(sys.argv[1])
    out = Path(sys.argv[2])
    out.mkdir(exist_ok=True, parents=True)
    with path.open("rb") as fh:
        sha = hashlib.file_digest(fh, "sha256").hexdigest()
    print("H5AD SHA-256", sha, flush=True)
    if sha != SHA256:
        raise ValueError("Input differs from pinned H5AD.")
    with h5py.File(path) as d:
        selected, cells = design(d, out)
        cells = extract(d, cells)
    summarise(selected, cells, out)


if __name__ == "__main__":
    main()
