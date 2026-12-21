"""Test expression by time interactions using the pooled Kaplan–Meier transform and Efron ties."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2


def model_inputs(d, row):
    stem = row.endpoint.lower()
    time, status = stem + "_time", stem + "_event"
    group = row.model.split(",")[0]
    if group == "All patients":
        selected = d.idh3.notna()
    elif group == "IDHwt grade 4":
        selected = (d.idh3 == "IDHwt") & (d.grade == "G4")
    elif group == "IDHmut (all)":
        selected = d.idh == "mut"
    else:
        selected = d.idh3 == group
    covariates = [s for s in row.adjusted_for.split(", ") if s and not s.startswith("strata:")]
    d = (
        d.loc[selected & (d[time] > 0)]
        .dropna(subset=[time, status, row.gene] + covariates)
        .reset_index(drop=True)
    )
    x = [(d[row.gene] - d[row.gene].mean()) / d[row.gene].std()]
    for name in covariates:
        if name == "age":
            x.append((d.age - d.age.mean()) / d.age.std())
        else:
            x.append(pd.get_dummies(d[name], drop_first=True, dtype=float))
    stratum = d.idh3.to_numpy() if "strata:" in row.adjusted_for else np.zeros(len(d))
    if len(d) != row.n or d[status].sum() != row.events or not d.patient.is_unique:
        raise ValueError(f"Unexpected risk population for {row.model}")
    return np.column_stack(x), d[time].to_numpy(), d[status].to_numpy(dtype=bool), stratum


def gene_test(x, time, event, stratum):
    # One row for each death. For k ties, subtract j/k of the tied risk
    # weights on the j-th row, j=0,...,k-1, within the event stratum.
    survival = 1.0
    rows, observed, transform = [], [], []
    for t in np.unique(time[event]):
        at_risk = time >= t
        deaths = (time == t) & event
        for tag in np.unique(stratum[deaths]):
            tied = deaths & (stratum == tag)
            risk = at_risk & (stratum == tag)
            for j, i in enumerate(np.flatnonzero(tied)):
                rows.append(risk - (j / tied.sum()) * tied)
                observed.append(x[i])
                transform.append(1 - survival)
        survival *= 1 - deaths.sum() / at_risk.sum()
    q, y = np.asarray(rows), np.asarray(observed)
    g = np.asarray(transform) - np.mean(transform)
    beta = np.zeros(x.shape[1])
    for _ in range(50):
        logw = x @ beta
        w = q * np.exp(logw - logw.max())
        w /= w.sum(axis=1, keepdims=True)
        mu = w @ x
        score = (y - mu).sum(axis=0)
        info = x.T @ (w.sum(axis=0)[:, None] * x) - mu.T @ mu
        step = np.linalg.solve(info, score)
        if np.max(abs(step)) < 1e-11:
            break
        beta += step
    else:
        raise RuntimeError("Cox model did not converge")
    # Per-event covariance of the gene with every fitted covariate.
    gene_cov = w @ (x[:, 0, None] * x) - mu[:, 0, None] * mu
    cross = g @ gene_cov
    efficient_info = (g * g) @ gene_cov[:, 0] - cross @ np.linalg.solve(info, cross)
    if not np.isfinite(efficient_info) or efficient_info <= 0:
        raise RuntimeError("Singular time interaction")
    score_time = g @ (y[:, 0] - mu[:, 0])
    stat = score_time**2 / efficient_info
    return np.exp(beta[0]), stat, chi2.sf(stat, df=1)


def main(root, output):
    datasets = {
        k: pd.read_csv(root / "inputs/recalc" / f"bulk_idh_patients_{k}.csv") for k in ("TCGA", "GLASS")
    }
    # The original 47 fits exclude appended cross-cohort comparisons.
    panels = root / "intermediate" if (root / "intermediate").is_dir() else root
    s4 = pd.read_csv(panels / "tables/TableS4.csv").fillna({"adjusted_for": ""})
    out = s4[["cohort", "gene", "endpoint", "model", "adjusted_for", "n", "events", "ph_test_p"]].copy()
    vals = [gene_test(*model_inputs(datasets[row.cohort], row)) for row in s4.itertuples()]
    out[["refit_hr", "ph_chi2_df1", "refit_ph_p"]] = vals
    out["abs_difference"] = abs(out.refit_ph_p - out.ph_test_p)
    output.parent.mkdir(exist_ok=True, parents=True)
    out.to_csv(output, index=False, encoding="utf-8-sig")
    print(f"PH rows checked: {len(out)}. Maximum absolute P difference: {out.abs_difference.max():.6g}")
    if len(out) != 47 or not np.allclose(out.refit_hr, s4.hr_per_sd, rtol=1e-6, atol=0):
        raise ValueError("Unmatched Table S4 model fits")
    if not np.all(out.abs_difference < 1e-6):
        raise ValueError("PH test difference exceeds tolerance")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
