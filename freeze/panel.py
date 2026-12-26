"""Reproduce the exploratory matched marker panel in Table S2e.

Run python panel.py. Requires numpy, pandas and pyarrow. The default input is
the matching archive under Reproduction. No network access is required.
The matched panel uses each of the ten score members in turn as an outcome,
omitting that gene when selecting and matching profiles. Estimates are thus
conditional on gene-specific upper tertiles. All intervals are pointwise.
The 13 exploratory genes use the first 4,000 of the original 10,000 resampling
draws by default. MAOB always uses all 10,000 to agree with the primary analysis.
Use --draws 10000 to obtain 10,000-replicate intervals for every marker.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd

SCORE = ("GFAP", "AQP4", "SLC1A3", "SLC1A2", "ALDOC", "CLU", "APOE", "SPARCL1", "GJA1", "ATP1A2")
GENES = ("MAOB",) + SCORE + ("MAOA", "LDHA", "ACTB")
GROUPS = ("IDHwt", "IDHmut")
B = 10_000
SEED = 20261224


def population(frame, include_all=False):
    cut = frame.ac10.quantile(2 / 3)
    selected = frame if include_all else frame[frame.ac10 >= cut]
    n = selected.groupby("donor", observed=True).donor.transform("size")
    d = selected.loc[n >= (50 if include_all else 20)].copy().reset_index(drop=True)
    d["log_umi"] = np.log1p(d.UMIs)
    d["recurrent"] = (d.specimen == "Recurrent").astype(int)
    return d


def strata(d, recurrence=False):
    v = d[["ac10", "log_umi"]].to_numpy(float)
    grid = np.floor((v - v.mean(0)) / v.std(0) / 0.2).astype(int)
    if recurrence:
        grid = np.column_stack([grid, d.recurrent])
    return np.unique(grid, axis=0, return_inverse=True)[1].ravel()


def block(d, bins, group, genes):
    mask = d.idh.eq(group).to_numpy()
    z = d.loc[mask]
    h = bins[mask]
    names, i = np.unique(z.donor.to_numpy(str), return_inverse=True)
    k = int(bins.max()) + 1
    n = np.bincount(i)
    # Each donor starts with unit mass. Each profile receives 1/n_i.
    def aggregate(weights=None):
        m = np.bincount(i * k + h, weights=weights, minlength=len(n)*k)
        return m.reshape(len(n), k) / n[:, None]
    p = aggregate()
    q = np.stack([aggregate(z[g].to_numpy() > 0) for g in genes], axis=-1)
    cov = z[["ac10", "log_umi", "recurrent", "age"]].to_numpy(float)
    return p, q, h, 1.0 / (len(names) * n[i]), cov


def check_balance(groups, ref, mod):
    pooled = [g[0].mean(0) for g in groups]
    target = np.minimum(*pooled)
    target /= target.sum()
    vals = []
    for (p, _, h, w, x), mass in zip(groups, pooled):
        f = np.divide(target, mass, out=np.zeros_like(mass), where=mass > 0)
        matched = w * f[h]
        np.testing.assert_allclose(np.bincount(h, weights=matched, minlength=len(target)), target,
                                   rtol=1e-9, atol=1e-12)
        vals.append((w @ x, matched @ x, w @ ((x - w @ x)**2)))
    sd = np.sqrt((vals[0][2] + vals[1][2]) / 2)
    smd = (vals[0][1] - vals[1][1]) / sd
    labels = ["ac10", "log_umi", "recurrent", "age"]
    a = ref[(ref.modality==mod) & (ref.analysis=="upper")].set_index("variable").loc[labels]
    np.testing.assert_allclose(smd, a.smd_after, atol=1e-9)
    print(mod, "matched SMD", dict(zip(labels, smd.round(6).tolist())))


def run(frame, mod, index, plan, archive, outcome=None, draws=4000):
    if outcome is not None:
        # Recalculate the pooled upper tertile and CEM grid after excluding
        # the tested marker from the score. Keep the original total UMI count.
        genes = (outcome,)
        frame = frame.copy()
        retained = [g for g in SCORE if g != outcome]
        norm = np.log1p(1e4 * frame[retained].to_numpy() / frame.UMIs.to_numpy()[:, None])
        frame["ac10"] = norm.mean(axis=1)  # working score, nine genes
        if outcome == "GFAP":
            np.testing.assert_allclose(frame.ac10, frame.ac9, atol=1e-11)
    else:
        genes = ("MAOB", "MAOA", "LDHA", "ACTB") if plan == "upper" else ("MAOB",)
    d = population(frame, plan == "all_malignant")
    bins = strata(d, plan == "same_recurrence")
    groups = [block(d, bins, g, genes) for g in GROUPS]
    if plan == "upper" and outcome is None:
        check_balance(groups, archive["balance"], mod)
    # A bin absent from one group cannot gain support in any resample.
    keep = np.minimum(*(x[0].mean(0) for x in groups)) > 0
    nwt, nmut = [x[0].shape[0] for x in groups]
    rng = np.random.default_rng(SEED + 100 * index)
    data = []
    for p, q, _, _, _ in groups:
        n = len(p)
        # Row zero is the observed, unresampled group.
        weights = np.vstack([np.ones(n), rng.multinomial(n, np.full(n, 1/n), size=B)]) / n
        data.append((p[:, keep].copy(), q[:, keep].copy().reshape(n, -1), weights))
    rates = np.empty((B + 1, 2, len(genes)))
    overlap = np.empty(B + 1)
    for start in range(0, B + 1, 128):
        sl = slice(start, start + 128)
        masses = [w[sl] @ p for p, q, w in data]
        common = np.minimum(*masses)
        total = common.sum(1)
        overlap[sl] = total
        for g, ((_, q, w), mass) in enumerate(zip(data, masses)):
            correction = np.divide(common, mass, out=np.zeros_like(mass), where=mass > 0)
            hits = (w[sl] @ q).reshape(*mass.shape, len(genes))
            weighted = np.einsum("rb,rbg->rg", correction, hits)
            with np.errstate(divide="ignore", invalid="ignore"):
                rates[sl, g] = 100 * weighted / total[:, None]
    diff = rates[:, 0] - rates[:, 1]
    # The primary MAOB row always uses all B draws. Return an explicit
    # replicate count per gene so readers can identify different resolutions.
    limits = [B if g == 'MAOB' else draws for g in genes]
    low, high = np.array([np.nanpercentile(diff[1:n+1, j], [2.5, 97.5])
                          for j, n in enumerate(limits)]).T
    valid = [int(np.isfinite(diff[1:n+1, j]).sum()) for j, n in enumerate(limits)]
    if outcome is None:
        # Verify MAOB against the archived primary analysis and sensitivity runs.
        ref = archive["comparisons"]
        old = ref[(ref.modality==mod) & (ref.analysis==plan)].iloc[0]
        np.testing.assert_allclose([*rates[0, :, 0], diff[0, 0], low[0], high[0]],
                                   [old.wt_pct, old.mut_pct, old.diff_pp, old.ci_low, old.ci_high],
                                   atol=1e-9, rtol=1e-11)
        if plan == "upper" and outcome is None:
            boot = archive["bootstrap"]
            boot = boot[boot.modality==mod].sort_values("replicate")
            np.testing.assert_allclose(np.column_stack([rates[1:, :, 0], diff[1:, 0], overlap[1:]]),
                                       boot[["wt_pct", "mut_pct", "diff_pp", "common_mass"]],
                                       atol=1e-9, rtol=1e-11)
        print(f"{mod}, {plan}: MAOB {diff[0,0]:.4f} pp ({low[0]:.4f} to {high[0]:.4f}); archive verified")
    else:
        print(f"{mod}, {outcome}: {diff[0,0]:.4f} pp ({low[0]:.4f} to {high[0]:.4f})")
    return pd.DataFrame(dict(modality=mod, gene=genes,
                             score_member=["Yes" if g in SCORE else "No" for g in genes],
                             wt_donors=nwt, mut_donors=nmut,
                             wt_pct=rates[0, 0], mut_pct=rates[0, 1], diff_pp=diff[0],
                             ci_low=low, ci_high=high, valid_boot=valid))


def main():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=here.parent, help="Reproduction directory")
    ap.add_argument("--out", type=Path, default=here, help="Output directory")
    ap.add_argument("--draws", type=int, choices=[4000, 10000], default=4000,
                    help="Exploratory donor bootstrap replicates per assay and gene")
    args = ap.parse_args()
    archive = args.root / "matching"
    src = archive / "data/cells.parquet"
    info = json.loads((archive / "results/input_check.json").read_text())
    if hashlib.sha256(src.read_bytes()).hexdigest() != info["parquet_sha256"]:
        raise ValueError("Archived profile table hash does not match the extraction record.")
    df = pd.read_parquet(src)
    refs = {name: pd.read_csv(archive / f"results/{name}.csv")
            for name in ("comparisons", "balance", "bootstrap")}
    results = []
    for i, mod in enumerate(("cell", "nucleus")):
        frame = df[df.modality == mod].copy()
        results.append(run(frame, mod, i, "upper", refs, draws=args.draws))
        for marker in SCORE:
            results.append(run(frame, mod, i, "upper", refs, marker, draws=args.draws))
        for check in ("same_recurrence", "all_malignant"):
            run(frame, mod, i, check, refs)
    panel = pd.concat(results, ignore_index=True)
    panel["gene"] = pd.Categorical(panel["gene"], categories=GENES, ordered=True)
    panel = panel.sort_values(["modality", "gene"])
    args.out.mkdir(exist_ok=True, parents=True)
    panel.to_csv(args.out / "panel.csv", index=False, float_format="%.12g")
    print("Table S2e panel: all MAOB estimates and both 10,000-replicate traces verified.")


if __name__ == "__main__":
    main()
