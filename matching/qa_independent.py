"""Independent pandas check of the two main CEM point estimates in PLAN.md."""
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path.cwd()
GROUPS = ["IDHwt", "IDHmut"]


def estimate(modality, profiles):
    cutoff = profiles.ac10.quantile(2 / 3)
    top = profiles.loc[profiles.ac10.ge(cutoff)]
    counts = top.groupby("donor", observed=True).ac10.transform("size")
    x = top.loc[counts.ge(20)].copy()
    if set(x.idh) != set(GROUPS) or x.groupby("donor", observed=True).idh.nunique().max() != 1:
        raise ValueError(f"{modality}: inconsistent donor groups")

    # Grid moments use equal profile weights. Outcome contributions use equal donor weights.
    for key, values in (("a", x.ac10), ("u", np.log1p(x.UMIs.astype(float)))):
        x[key] = np.floor((values - values.mean()) / (0.2 * values.std(ddof=0))).astype(int)
    donors = x.groupby("idh", observed=True).donor.transform("nunique")
    x["mass"] = 1.0 / (counts.loc[x.index] * donors)
    x["positive_mass"] = x.mass * x.MAOB.gt(0)

    bins = x.groupby(["a", "u", "idh"], observed=True)[["mass", "positive_mass"]].sum()
    mass = bins.mass.unstack("idh", fill_value=0)[GROUPS]
    np.testing.assert_allclose(mass.sum(), 1.0, atol=1e-12, rtol=0)
    shared = mass.min(axis=1)
    shared = shared[shared.gt(0)]
    if shared.empty:
        raise ValueError(f"{modality}: no common support")
    rate = (bins.positive_mass / bins.mass).unstack("idh").loc[shared.index, GROUPS]
    wt, mut = 100 * rate.mul(shared / shared.sum(), axis=0).sum()

    x["retained"] = pd.MultiIndex.from_frame(x[["a", "u"]]).isin(shared.index)
    print(f"{modality}: cutoff={cutoff:.12g}, shared bins={len(shared)}/{len(mass)}, "
          f"common mass={shared.sum():.10f}")
    for label, g in x.groupby("idh", observed=True):
        kept = g.loc[g.retained]
        print(f"  {label}: retained donors={kept.donor.nunique()}/{g.donor.nunique()}, "
              f"profiles={len(kept)}/{len(g)}")
    return dict(modality=modality, wt_pct=wt, mut_pct=mut, diff_pp=wt - mut)


if __name__ == "__main__":
    cols = ["donor", "idh", "modality", "ac10", "UMIs", "MAOB"]
    cells = pd.read_parquet(ROOT / "data/cells.parquet", columns=cols).reset_index(drop=True)
    if cells.isna().any().any() or set(cells.modality) != {"cell", "nucleus"}:
        raise ValueError("Missing data or unexpected modalities")
    results = [estimate(m, g) for m, g in cells.groupby("modality", observed=True)]
    actual = pd.DataFrame(results).set_index("modality")
    print(actual.to_string(float_format=lambda v: f"{v:.10f}"))
    expected = pd.read_csv(ROOT / "results/main.csv").set_index("modality", verify_integrity=True)
    expected = expected.loc[actual.index, actual.columns]
    print(f"Max absolute difference (pp): {(actual - expected).abs().max().max():.3g}")
    np.testing.assert_allclose(actual, expected, atol=1e-8, rtol=0, equal_nan=False)
    print("PASS: matched rates and contrasts agree to 1e-8 pp.")
