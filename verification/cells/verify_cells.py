"""Independent checks for the GEO cell analysis after geo_summaries.R.

This check reconstructs rank correlations via matrix inversion, audits patient-
and pooled-level ratios and compares exact barcode matches to a stricter subset
excluding the two samples with missing annotated barcodes. The sensitivity
analysis is descriptive. It does not change the primary set or the figures.
"""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from geo_counts import STATE

w = Path(sys.argv[1])
out = w / "validation"
A = pd.read_csv(w / "A_scored.csv", float_precision="round_trip")
B = pd.read_csv(w / "B_scored.csv", float_precision="round_trip")
A["g"] = A.celltype.replace({"Neoplastic": "Tumour", "Immune": "Myeloid/lymphoid"})
B["g"] = B.celltype.map(
    {
        "Myeloid": "Myeloid/lymphoid",
        "BCells": "Myeloid/lymphoid",
        "TCells": "Myeloid/lymphoid",
        "Pericytes": "Pericyte",
        "Endo": "Endothelial",
        "Oligo": "Oligodendrocyte",
    }
)
B.loc[(B.celltype == "Glioma") & (B.ck == "aneuploid"), "g"] = "Tumour"
B["gsm"] = B.cell.str.split("_").str[0]
assert not A.cell.duplicated().any() and not B.cell.duplicated().any()


def state_correlations(m):
    arr = []
    for p, x in m.groupby("patient"):
        if len(x) < 100:
            continue
        v = x[["MAOB", *STATE, "nFeature"]].to_numpy()
        z = rankdata(v, axis=0)
        c = np.corrcoef(z.T)

        def partial(m):
            k = np.linalg.inv(m)
            return (-k[0, :] / np.sqrt(k[0, 0] * k.diagonal()))[1:7]

        arr.extend(
            [
                (p, s, len(x), rho, u, v)
                for s, rho, u, v in zip(STATE, c[0, 1:7], partial(c[:-1, :-1]), partial(c))
            ]
        )
    return pd.DataFrame(arr, columns=["Patient", "module", "n", "unadj", "adj", "depth"])


def ratios(d, per_patient):
    keys = ["g", "patient"] if per_patient else ["g"]
    r = []
    for key, g in d.groupby(keys):
        if per_patient and len(g) < 20:
            continue
        b = 1e6 * g.cMAOB.sum() / g.nCount.sum()
        a = 1e6 * g.cMAOA.sum() / g.nCount.sum()
        ratio = (
            np.log2((b + int(per_patient)) / (a + int(per_patient))) if (a or per_patient) else np.inf
        )
        r.append([*key, len(g), b, a, ratio])
    return pd.DataFrame(r, columns=[*keys, "n", "cpmB", "cpmA", "log2r"]).rename(columns={"g": "grp"})


def compare(new, reference, keys, cols, tag):
    a = new.set_index(keys)[cols].sort_index()
    b = reference.set_index(keys)[cols].sort_index()
    assert a.index.equals(b.index)
    x = a.to_numpy()
    y = b.to_numpy()
    assert np.allclose(x, y, atol=1e-11, rtol=1e-13)
    finite = np.isfinite(x) & np.isfinite(y)
    return [tag, len(a), int(x.size), np.max(np.abs(x[finite] - y[finite]))]


checks = []
for study, data in [("GSE84465", A[~((A.g == "Tumour") & (A.tissue == "Periphery"))]), ("GSE182109", B)]:
    cur = state_correlations(data[data.g == "Tumour"])
    ref = pd.read_csv(out / f"{study}_states.csv")
    checks.append(
        compare(
            cur, ref, ["Patient", "module"], ["n", "unadj", "adj", "depth"], study + "_rank_coefficients"
        )
    )
    d = data[data.type == "GBM"] if study == "GSE182109" else data
    for patient in (False, True):
        lab = "patient" if patient else "pooled"
        cur = ratios(d, patient)
        ref = pd.read_csv(out / (lab + "_ratios.csv"))
        checks.append(
            compare(
                cur,
                ref[ref.ds == study],
                ["grp", "patient"] if patient else ["grp"],
                ["n", "cpmB", "cpmA", "log2r"],
                study + "_" + lab + "_ratios",
            )
        )
ch = pd.DataFrame(checks, columns=["analysis", "rows", "numeric_fields", "maximum_absolute_difference"])
ch.to_csv(out / "numeric_checks.csv", index=False)
print(ch.to_string(index=False))

sel = pd.read_csv(out / "geo_10x_selection.csv")
exclude = sel.loc[sel.unmatched_annotations > 0, "gsm"].tolist()
assert set(exclude) == {"GSM5518600", "GSM5518609"}
summary = []
for label, d in [
    ("all matched", B),
    ("exclude two samples with incomplete matching", B[~B.gsm.isin(exclude)]),
]:
    ng = d[d.type == "GBM"]
    mg = ng[ng.g == "Tumour"]
    my = ng[ng.celltype == "Myeloid"]
    cmp = pd.DataFrame()
    for group, df in [("tumour", mg), ("myeloid", my)]:
        ck = df.groupby("patient").MAOB.agg(n="size", pct=lambda y: 100 * (y > 0).mean())
        cmp = cmp.join(ck[ck.n >= 30][["pct"]].rename(columns={"pct": group}), how="outer")
    cmp = cmp.dropna()
    ac = state_correlations(d[d.g == "Tumour"])
    row = {
        "subset": label,
        "specimens": d.gsm.nunique(),
        "ndGBM_cells": len(ng),
        "malignant_n": len(mg),
        "malignant_MAOB_positive": (mg.MAOB > 0).sum(),
        "malignant_pct": 100 * (mg.MAOB > 0).mean(),
        "myeloid_n": len(my),
        "myeloid_MAOB_positive": (my.MAOB > 0).sum(),
        "myeloid_pct": 100 * (my.MAOB > 0).mean(),
        "paired_patients": len(cmp),
        "paired_malignant_above_myeloid": (cmp.tumour > cmp.myeloid).sum(),
    }
    for m in ["AC", "MES1"]:
        t = ac[ac.module == m]
        row[m + "_patients"] = len(t)
        for s in ["adj", "depth"]:
            row[m + "_" + s + "_positive"] = (t[s] > 0).sum()
            row[m + "_" + s + "_median"] = t[s].median()
    summary.append(row)
snap = pd.DataFrame(summary)
snap.to_csv(out / "incomplete_match_sensitivity.csv", index=False)
print(snap.T.to_string())
