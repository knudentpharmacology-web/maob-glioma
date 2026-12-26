"""Post hoc comparisons of IDH-mutant diagnoses and the MAOB minus GFAP contrast.

Usage: python additional_comparisons.py --analysis ../analysis --out ../article/additional_comparisons.csv

Reads   source_data/csv/Figure4B.csv          tumour-level detection by tertile, Smart-seq2
        inputs/Zaman/zaman_donor_counts.csv   donor-level counts by stratum, atlas
        source_data/csv/FigureS3D.csv         published pooled comparisons, used as a check
Writes  additional_comparisons.csv            same columns as FigureS3D.csv (Table S2b)

1. Upper tertile of the ten-gene score: glioblastomas against IDH-mutant astrocytomas and against
   oligodendrogliomas, with the eligibility rule of the main analysis (at least 20 profiles in the tertile).
2. Upper tertile of the nine-gene score in the atlas: each donor's MAOB minus GFAP detection in
   percentage points, compared between IDH groups.

Estimates are Hodges-Lehmann shifts (wildtype minus comparator). P values are two-sided asymptotic
rank-sum tests with continuity and tie corrections, and the 95% CIs come from inverting that test.
Holm adjustment runs within three families: the two Smart-seq2 diagnosis contrasts, the three atlas
diagnosis contrasts (two in whole cells, one in nuclei) and the two atlas gene contrasts.
Every atlas comparison in FigureS3D.csv is recomputed first and must agree exactly, and the pooled
Smart-seq2 comparison in Table S2 must agree to 0.001 percentage points.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

MIN_GROUP = 5  # a diagnosis enters a contrast when at least five of its tumours or donors are eligible
COLUMNS = ["modality", "family", "analysis", "gene", "comparator", "n_wt", "n_mut", "cells_wt", "cells_mut",
           "median_wt_pct", "median_mut_pct", "hl_pp", "ci_low_pp", "ci_high_pp", "u_wt", "p_two_sided", "p_holm",
           "median_interval_lower", "median_interval_upper"]


def rank_sum_p(x, y):
    """Two-sided asymptotic rank-sum P with continuity and tie corrections."""
    return stats.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue


def shift(x, y, level=0.95):
    """Hodges-Lehmann shift x minus y, its interval by inversion of the rank-sum test, U for x and P."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    pairs = np.subtract.outer(x, y)
    d = np.sort(pairs.ravel())
    steps = np.unique(d)
    kept = np.flatnonzero([rank_sum_p(x - t, y) >= 1 - level for t in (steps[:-1] + steps[1:]) / 2])
    size = d.size
    return dict(n_wt=len(x), n_mut=len(y), median_wt_pct=np.median(x), median_mut_pct=np.median(y),
                hl_pp=np.median(d), ci_low_pp=steps[kept[0]], ci_high_pp=steps[kept[-1] + 1],
                u_wt=float((pairs > 0).sum() + 0.5 * (pairs == 0).sum()), p_two_sided=rank_sum_p(x, y),
                median_interval_lower=d[(size - 1) // 2], median_interval_upper=d[size // 2])


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.maximum.accumulate((len(p) - np.arange(len(p))) * p[order]).clip(max=1)
    out = np.empty(len(p))
    out[order] = adj
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis', required=True, type=Path)
    parser.add_argument('--inputs', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    root = args.analysis.resolve()
    inputs = (args.inputs or root / "inputs").resolve()
    dest = args.out.resolve()
    if dest.exists() or dest.is_relative_to(Path(__file__).resolve().parent):
        parser.error('Choose a new output file outside the repository.')
    smart = pd.read_csv(root / "source_data" / "csv" / "Figure4B.csv")
    smart = smart[smart.astrocytic_tertile == "High"]
    atlas = pd.read_csv(inputs / "Zaman" / "zaman_donor_counts.csv")
    atlas = atlas[atlas.n >= 20].copy()
    for gene in ("MAOB", "GFAP"):
        atlas[gene] = 100 * atlas[f"{gene}_positive"] / atlas.n
    published = pd.read_csv(root / "source_data" / "csv" / "FigureS3D.csv")

    # 1. The published pooled rows must come out of this code unchanged.
    strata = {"all": atlas.stratum == "all", "high_ac10": atlas.stratum == "high_ac10",
              "high_ac9": atlas.stratum == "high_ac9", "depth_iqr": atlas.stratum == "depth_iqr",
              "ALPC": atlas.stratum == "ALPC",
              "Recurrent": (atlas.stratum == "all") & (atlas.specimen == "Recurrent")}
    checked = 0
    for _, row in published.iterrows():
        if row.modality == "Smart-seq2" or row.analysis not in strata:
            continue
        part = atlas[strata[row.analysis] & (atlas.modality == row.modality)]
        got = shift(part.loc[part.idh == "IDHwt", row.gene], part.loc[part.idh == "IDHmut", row.gene])
        keys = ["n_wt", "n_mut", "median_wt_pct", "median_mut_pct", "hl_pp", "ci_low_pp", "ci_high_pp", "u_wt",
                "median_interval_lower", "median_interval_upper"]
        np.testing.assert_allclose([got[k] for k in keys], row[keys].to_numpy(float), rtol=1e-9, atol=1e-9,
                                   err_msg=f"{row.modality} {row.analysis} {row.gene}")
        if np.isfinite(row.p_two_sided):
            np.testing.assert_allclose(got["p_two_sided"], row.p_two_sided, rtol=1e-6)
        cells = [int(part.loc[part.idh == g, "n"].sum()) for g in ("IDHwt", "IDHmut")]
        assert cells == [int(row.cells_wt), int(row.cells_mut)], (row.modality, row.analysis, cells)
        checked += 1
    if checked != 13 or checked != int((published.modality != "Smart-seq2").sum()):
        raise ValueError("Unexpected atlas reference set")
    print(f"atlas rows reproduced: {checked} of {int((published.modality != 'Smart-seq2').sum())}")
    pooled = shift(smart.loc[smart.group == "IDHwt", "pct_MAOB_positive"],
                   smart.loc[smart.group != "IDHwt", "pct_MAOB_positive"])
    table = pd.read_csv(root / "tables" / "TableS2.csv")
    known = table[table.analysis == "top astrocytic-score tertile only"].iloc[0]
    # R uses a numerical search. Compare the shift and its interval to 0.001 percentage points.
    np.testing.assert_allclose([pooled["n_wt"], pooled["n_mut"], pooled["hl_pp"], pooled["ci_low_pp"], pooled["ci_high_pp"]],
                               [known.n_a, known.n_b, known.estimate, known.ci_low, known.ci_high], atol=1e-3)
    np.testing.assert_allclose(pooled["p_two_sided"], known.p, rtol=1e-6)
    print("Smart-seq2 upper-tertile shift reproduced: %.2f [%.2f, %.2f], P = %.2g"
          % (pooled["hl_pp"], pooled["ci_low_pp"], pooled["ci_high_pp"], pooled["p_two_sided"]))

    rows = []

    def add(block, modality, analysis, gene, comparator, x, y, cells=(np.nan, np.nan)):
        rows.append(dict(block=block, modality=modality, analysis=analysis, gene=gene, comparator=comparator,
                         cells_wt=cells[0], cells_mut=cells[1], **shift(x, y)))

    # 2. Upper tertile of the ten-gene score, by diagnosis.
    wt = smart.loc[smart.group == "IDHwt", "pct_MAOB_positive"]
    for label, group in [("IDH-mutant astrocytoma", "IDHmut-non-codel"), ("Oligodendroglioma", "IDHmut-codel")]:
        if min(len(wt), (smart.group == group).sum()) < MIN_GROUP:
            raise ValueError("Insufficient eligible tumours for the expected Smart-seq2 comparison")
        add("Smart-seq2 diagnosis", "Smart-seq2", "high_ac10_by_diagnosis", "MAOB", label,
            wt, smart.loc[smart.group == group, "pct_MAOB_positive"])
    upper = atlas[strata["high_ac10"]]
    for modality in ("cell", "nucleus"):
        part = upper[upper.modality == modality]
        gbm = part[part.diagnosis == "GBM"]
        for label, code in [("IDH-mutant astrocytoma", "ASTR"), ("Oligodendroglioma", "ODG")]:
            other = part[part.diagnosis == code]
            if len(other) < MIN_GROUP:
                print(f"not run: {modality}, {label}: {len(other)} eligible donor(s)")
                continue
            add("atlas diagnosis", modality, "high_ac10_by_diagnosis", "MAOB", label, gbm.MAOB, other.MAOB,
                (gbm.n.sum(), other.n.sum()))

    # 3. MAOB minus GFAP within the nine-gene upper tertile of the atlas.
    nine = atlas[strata["high_ac9"]].assign(delta=lambda d: d.MAOB - d.GFAP)
    for modality in ("cell", "nucleus"):
        part = nine[nine.modality == modality]
        a, b = part[part.idh == "IDHwt"], part[part.idh == "IDHmut"]
        add("atlas gene", modality, "high_ac9", "MAOB minus GFAP", "Pooled IDH-mutant",
            a.delta, b.delta, (a.n.sum(), b.n.sum()))

    # Holm correction within each block. As in Table S2b, an atlas family spans whole cells and nuclei.
    out = pd.DataFrame(rows)
    size = out.groupby("block").block.transform("size")
    kind = out.block.map({"Smart-seq2 diagnosis": "diagnosis", "atlas diagnosis": "diagnosis", "atlas gene": "gene"})
    out["family"] = size.map({2: "Two", 3: "Three"}) + " " + kind + " contrasts, post hoc"
    out["p_holm"] = out.groupby("block").p_two_sided.transform(holm)
    out = out[COLUMNS]
    if len(out) != 7:
        raise ValueError("Expected seven post hoc comparisons.")
    dest.parent.mkdir(exist_ok=True, parents=True)
    out.to_csv(dest, index=False, mode="x")
    show = out.assign(shift=out.hl_pp.round(2), low=out.ci_low_pp.round(2), high=out.ci_high_pp.round(2))
    print(show[["modality", "analysis", "gene", "comparator", "n_wt", "n_mut", "median_wt_pct", "median_mut_pct",
                "shift", "low", "high", "p_two_sided", "p_holm"]].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
