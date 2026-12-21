"""Refit Cox, methylation and chromosome-score analyses from study inputs."""

import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import scipy.stats as st
from scipy.stats import rankdata, t

p = Path(sys.argv[1]).expanduser().resolve()
out = Path(__file__).resolve().parent / "results"
out.mkdir(exist_ok=True)


def save(data, name):
    data.to_csv(out / (name + ".csv"), index=False, encoding="utf-8-sig")


# Conditional Cox models, Efron tie correction, Wald confidence intervals
dfs = {
    k: pd.read_csv(p / "inputs" / "recalc" / ("bulk_idh_patients_" + k + ".csv"))
    for k in ["TCGA", "GLASS"]
}
panels = p / "intermediate" if (p / "intermediate").is_dir() else p
s4 = pd.read_csv(panels / "tables" / "TableS4.csv").fillna({"adjusted_for": ""})


def model(r):
    d = dfs[r.cohort].copy()
    ep = r.endpoint.lower()
    t = ep + "_time"
    e = ep + "_event"
    key = r.model.split(",")[0]
    if key == "All patients":
        d = d[d.idh3.notna()]
    elif key == "IDHmut (all)":
        d = d[d.idh == "mut"]
    elif key == "IDHwt grade 4":
        d = d[(d.idh3 == "IDHwt") & (d.grade == "G4")]
    else:
        d = d[d.idh3 == key]
    cv = [a for a in r.adjusted_for.split(", ") if a != "" and "strata" not in a]
    strat = "strata:" in r.adjusted_for
    d = d[d[t] > 0].dropna(subset=[t, e, r.gene] + cv).reset_index(drop=True)
    x = np.column_stack(
        [st.zscore(d[r.gene], ddof=1)]
        + [
            st.zscore(d[c], ddof=1)
            if c == "age"
            else pd.get_dummies(d[c], drop_first=True, dtype=float).to_numpy()
            for c in cv
        ]
    )
    assert len(d) == r.n and d[e].sum() == r.events, (r, len(d), d[e].sum())
    # Efron partial likelihood. Build membership/weights at each death.
    ds = []
    for _, g in d.groupby("idh3") if strat else [(None, d)]:
        for ti, idx in g[g[e] == 1].groupby(t):
            a = np.zeros(len(d))
            a[g.index[g[t] >= ti]] = 1.0
            for j in range(len(idx)):
                b = a.copy()
                b[idx.index] -= j / len(idx)
                ds.append(b)
    Q = np.array(ds)
    b = np.zeros(x.shape[1])
    for k in range(50):
        W = Q * np.exp(x @ b)[None, :]
        W = W / W.sum(axis=1, keepdims=True)
        xm = W @ x
        U = x[d[e] == 1].sum(axis=0) - xm.sum(axis=0)
        I = x.T @ (x * W.sum(axis=0)[:, None]) - xm.T @ xm
        step = np.linalg.solve(I, U)
        b += step
        if np.max(np.abs(step)) < 1e-10:
            break
    se = np.sqrt(np.linalg.inv(I)[0, 0])
    ci = np.exp(b[0] + st.norm.ppf([0.025, 0.975]) * se)
    return np.array([np.exp(b[0]), *ci, 2 * st.norm.sf(abs(b[0] / se))])


fits = []
for _, r in s4.iterrows():
    a = model(r)
    b = r[["hr_per_sd", "ci_low", "ci_high", "p"]].to_numpy(dtype=float)
    diff = np.max(abs(a / b - 1))
    if diff > 1e-5:
        print("mismatch", r.model, r.cohort, a, b, diff)
    fits.append([*a, diff])
s4[["calc_hr", "calc_low", "calc_high", "calc_p", "max_relerr"]] = fits
print("Fit numbers", len(fits), "worst", s4.max_relerr.max())
print(
    s4[s4.model.str.contains("stratified")][
        ["cohort", "endpoint", "gene", "n", "calc_hr", "calc_low", "calc_high", "calc_p"]
    ].to_string(index=False)
)

assert s4.max_relerr.max() < 1e-6
save(s4, "cox_47")


# The PH column above is taken from S4. It was not re-estimated.
def methylation(folder):
    script = Path(__file__).with_name("export_methylation.R")
    with TemporaryDirectory() as tmp:
        subprocess.run(
            [os.environ.get("RSCRIPT", "Rscript"), "--vanilla", str(script), str(folder), tmp],
            check=True,
        )

        def ids(key):
            return (Path(tmp) / f"{key}.txt").read_text(encoding="utf-8").splitlines()

        probes, samples = ids("probes"), ids("samples")
        groups = {key: ids(key) for key in ("mb_prom", "mb_prom_ok", "ma_prom_ok", "bg")}
        values = np.fromfile(Path(tmp) / "beta.bin", dtype="<f8")
        values = values.reshape((len(probes), len(samples)), order="F")
        values[np.isnan(values)] = np.nan
        return pd.DataFrame(values.T, index=samples, columns=probes), groups


df, pr = methylation(p / "inputs/data/TCGA")
df.index = df.index.str[:12]
valid = pr["mb_prom_ok"]
print("masked", df[pr["mb_prom"]].isna().sum(), "valid", df[valid].notna().sum(axis=1).value_counts())
q = df[valid].copy()
q["beta"] = df[valid].mean(axis=1)
q["global"] = df[pr["bg"]].mean(axis=1)
q["maoa"] = df[pr["ma_prom_ok"]].mean(axis=1)
q = q.groupby(level=0).mean()
d = pd.read_csv(p / "inputs/recalc/bulk_idh_patients_TCGA.csv").set_index("patient").join(q, how="inner")


def partial(g, x="beta", glob=0):
    X = np.column_stack(
        [
            np.ones(len(g)),
            rankdata(g.purity),
            pd.get_dummies(g.grade, drop_first=True),
            *([rankdata(g["global"])] if glob else []),
        ]
    )
    y = rankdata(np.column_stack((g[x], g.MAOB)), axis=0)
    r = np.corrcoef((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]).T)[1, 0]
    df = len(g) - X.shape[1] - 1
    return r, t.sf(abs(r * np.sqrt(df / (1 - r**2))), df) * 2


for x in valid:
    d["loo" + x] = d[[a for a in valid if a != x]].mean(axis=1)
assert len(d) == 594 and np.allclose(d.beta, d.meth_MAOB, rtol=0, atol=1e-10)
original = pd.read_csv(p / "inputs/recalc/meth_subtype_sex.csv").set_index(["subtype", "sex"])
rows = []
for (idh, sex), g in d.dropna(subset=["idh3", "purity", "grade", "sex_use"]).groupby(
    ["idh3", "sex_use"]
):
    rho, pv = partial(g)
    assert (
        np.isclose(rho, original.loc[(idh, sex), "rho_adj"]) and len(g) == original.loc[(idh, sex), "n"]
    )
    for key, x, adj in [("all", "beta", 0), ("background_adjusted", "beta", 1)] + [
        ("omit_" + a, "loo" + a, 0) for a in valid
    ]:
        rho, pv = partial(g, x, adj)
        rows.append([idh, sex, len(g), key, rho, pv])
save(
    pd.DataFrame(
        rows,
        columns=["idh", "sex", "n", "analysis", "partial_spearman_rho", "p_unadjusted_for_multiplicity"],
    ),
    "methylation_sensitivity",
)
# Stratified nonparametric bootstrap of differences in marginal Spearman correlations
d = pd.read_csv(p / "inputs/recalc/bulk_idh_patients_TCGA.csv").dropna(
    subset=["idh", "sex_use", "meth_MAOB", "MAOB"]
)
rng = np.random.default_rng(20261216)


def sampled(m):
    m = np.asarray(m)
    vals = []
    for j in range(20):
        idx = rng.integers(0, len(m), size=(500, len(m)))
        a, b = rankdata(m[idx], axis=1).transpose((2, 0, 1))
        a -= a.mean(axis=1, keepdims=True)
        b -= b.mean(axis=1, keepdims=True)
        vals.extend((a * b).sum(axis=1) / np.sqrt((a * a).sum(axis=1) * (b * b).sum(axis=1)))
    return np.array(vals)


rows = []
for sex, g in d.groupby("sex_use"):
    m = {key: x[["meth_MAOB", "MAOB"]] for key, x in g.groupby("idh")}
    r1 = m["mut"].corr("spearman").iloc[1, 0]
    r0 = m["wt"].corr("spearman").iloc[1, 0]
    low, high = np.percentile(sampled(m["mut"]) - sampled(m["wt"]), [2.5, 97.5])
    rows.append([sex, len(m["mut"]), len(m["wt"]), r1, r0, r1 - r0, low, high])
save(
    pd.DataFrame(
        rows, columns=["sex", "n_mut", "n_wt", "rho_mut", "rho_wt", "mut_minus_wt", "low95", "high95"]
    ),
    "correlation_difference",
)
# Score-based CNA sensitivity. Preserve S7C's original set of 16 tumours.
a = pd.read_csv(p / "inputs/recalc/cna_check_cells.csv.gz")
b = pd.read_csv(panels / "source_data/csv/FigureS7C.csv")
selected = b[b.tumour_carries_7_10].tumour.tolist()
assert len(selected) == 16
counts = []
tests = []
pairs = []
for ds, g in a.groupby("dataset"):
    ref = g[g.celltype.isin(["Macrophage", "T cell"])]
    m = g[g.celltype == "Malignant"].copy()
    m["average_low"] = (m.chr1p + m.chr19q) / 2 < ((ref.chr1p + ref.chr19q) / 2).quantile(0.01)
    assert np.all(m.average_low == m.loss1p19q)
    if ds == "GBM_IDHwt":
        m["combined"] = (m.chr7 - m.chr10) > (ref.chr7 - ref.chr10).quantile(0.99)
        assert np.all(m.combined == m.gain7_loss10)
        m["separate"] = (m.chr7 > ref.chr7.quantile(0.99)) & (m.chr10 < ref.chr10.quantile(0.01))
        m["signs"] = (m.chr7 > 0) & (m.chr10 < 0)
    else:
        m["combined"] = m.average_low
        m["separate"] = (m.chr1p < ref.chr1p.quantile(0.01)) & (m.chr19q < ref.chr19q.quantile(0.01))
        m["signs"] = (m.chr1p < 0) & (m.chr19q < 0)
    for name, y in [("all", m), ("MAOB+", m[m.maob_pos]), ("MAOB-", m[~m.maob_pos])]:
        counts.append(
            [ds, name, len(y), y.combined.sum(), y.separate.sum(), (y.combined & ~y.signs).sum()]
        )
    if ds == "IDH_A":
        continue
    for rule in ("combined", "separate"):
        if ds == "GBM_IDHwt":
            v = m.groupby(["patient", "maob_pos"])[rule].mean().unstack().loc[selected]
            diff = v[True] - v[False]
            pv = st.binomtest(int((diff > 0).sum()), int((diff != 0).sum())).pvalue
            tests.append([rule, len(diff), sum(diff > 0), sum(diff == 0), sum(diff < 0), pv])
        prop = m[m[rule]].groupby("patient").maob_pos.agg(["size", "mean"])
        pairs.append((rule, ds, prop.loc[prop["size"] >= 50, "mean"] * 100))
save(
    pd.DataFrame(
        counts,
        columns=[
            "dataset",
            "MAOB",
            "n",
            "combined_pass",
            "separate_pass",
            "combined_pass_without_both_signs",
        ],
    ),
    "cna_scores",
)
save(pd.DataFrame(tests, columns=["rule", "n", "greater", "tied", "lower", "p_sign_two_sided"]), "S7C")
rows = []
for rule in ("combined", "separate"):
    x, y = [next(g for k, d, g in pairs if k == rule and d == label) for label in ["GBM_IDHwt", "IDH_O"]]
    pv = st.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic").pvalue
    rows.append([rule, len(x), x.median(), len(y), y.median(), pv])
save(
    pd.DataFrame(
        rows, columns=["rule", "n_wt", "wt_median_pct", "n_oligo", "oligo_median_pct", "p_raw_two_sided"]
    ),
    "S7D_pair",
)
print("Verification results are in", out)
