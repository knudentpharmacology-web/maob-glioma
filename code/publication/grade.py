"""TCGA grade analysis for Figure 5E and the descriptive estimates in Table S2.

The molecular-class comparison in S5A uses the R export with a known IDH/1p19q
class. Figure 5E requires only expression, grade and IDH. Run after the R exports.
"""

from pathlib import Path
import csv
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
SOURCE = "grade.py (Figure 5E)"
SEED = 20261218
N_BOOT = 10000


def rho(x, y):
    """Spearman rho for each pair of rows, with average ranks for ties."""
    a, b = rankdata(x, axis=-1), rankdata(y, axis=-1)
    a -= a.mean(axis=-1, keepdims=True)
    b -= b.mean(axis=-1, keepdims=True)
    numerator = (a * b).sum(axis=-1)
    denom = np.sqrt((a * a).sum(axis=-1) * (b * b).sum(axis=-1))
    return np.divide(numerator, denom, out=np.full_like(denom, np.nan), where=denom > 0)


def estimate(d, rng):
    x = d.grade.str[1].to_numpy(dtype=float)
    y = d.MAOB.to_numpy(dtype=float)
    values = []
    for start in range(0, N_BOOT, 200):
        index = rng.integers(len(d), size=(min(200, N_BOOT - start), len(d)))
        values.append(rho(x[index], y[index]))
    values = np.concatenate(values)
    valid = values[np.isfinite(values)]
    lower, upper = np.quantile(valid, [0.025, 0.975])
    return float(rho(x, y)), lower, upper, len(valid)


def grade_data(root):
    data = pd.read_csv(root / "inputs/recalc/bulk_idh_patients_TCGA.csv", float_precision="round_trip")
    if data.patient.isna().any() or not data.patient.is_unique:
        raise ValueError("Expected a unique TCGA patient per row")
    data = data.dropna(subset=["MAOB", "grade", "idh"]).copy()
    if set(data.grade) != {"G2", "G3", "G4"} or set(data.idh) != {"wt", "mut"}:
        raise ValueError("Unexpected grade or IDH labels")
    if not (data.project == np.where(data.grade.eq("G4"), "GBM", "LGG")).all():
        raise ValueError("Check historical grade assignment and TCGA project")
    # Retain a reproducible sampling order even if the patient file is reordered.
    data = data.sort_values(["project", "patient"], ascending=[False, True])
    return data[["patient", "project", "grade", "idh", "MAOB", "idh3"]].rename(
        columns={"idh3": "idh_1p19q"}
    )


def trend_rows(d):
    rng = np.random.default_rng(SEED)
    for label, frame in [("Grades 2–4", d), ("Grades 2–3", d[d.project.eq("LGG")])]:
        for code, group in [(None, "All"), ("mut", "IDH-mutant"), ("wt", "IDH-wildtype")]:
            sub = frame if code is None else frame[frame.idh.eq(code)]
            value, lo, hi, n_valid = estimate(sub, rng)
            yield dict(
                source=SOURCE,
                cohort="TCGA",
                analysis="Grade and bulk MAOB expression",
                estimate_type="Spearman rho",
                variable="MAOB",
                subset=label,
                group_a=group,
                n_a=len(sub),
                estimate=value,
                ci_low=lo,
                ci_high=hi,
                note=f"Exploratory. Pointwise 95% percentile CI, {n_valid}/{N_BOOT} valid patient bootstraps."
                + (" TCGA-LGG only." if label.endswith("3") else " Grade 4 coincides with TCGA-GBM."),
            )


def export(root=ROOT):
    d = grade_data(root)
    path = root / "tables/TableS2.csv"
    with path.open(encoding="utf-8-sig", newline="") as f:
        rd = csv.DictReader(f)
        header = rd.fieldnames
        rows = [row for row in rd if row["source"] != SOURCE]
    idx = next((i for i, r in enumerate(rows) if r["source"] == "paper_figures.R (Figure S5A)"), None)
    if idx is None:
        raise ValueError("Expected the Table S2 export with the S5A comparisons")
    add = list(trend_rows(d))
    rows[idx:idx] = add
    d.to_csv(root / "source_data/csv/Figure5E.csv", index=False, float_format="%.15g")
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for row in add:
        print(
            "{subset:12s} {group_a:13s} n = {n_a:3d}  rho = {estimate:+.6f}  95% CI [{ci_low:+.6f}, {ci_high:+.6f}]".format(
                **row
            )
        )


if __name__ == "__main__":
    export()
