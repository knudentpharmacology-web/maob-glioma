"""Matched donor analysis of astrocyte-like progenitor cells."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style

sys.path.insert(0, str(style.ROOT / "verification"))
from verify_smartseq import summary

GROUPS = ["IDHwt", "IDHmut"]
SEED = 20261217
REPLICATES = 20000


def rates(frame):
    return 100 * frame.MAOB_positive / frame.n


def contrast(frame, name):
    data = frame.assign(
        cells=frame.n, pct_detected=rates(frame), tumour=frame.index, group=frame.idh, gene="MAOB"
    )
    return summary(data, "MAOB", name)


def primary_holm(z):
    """Use exactly the four atlas comparisons in Fig. S9, including both nuclear tests."""
    p = {}
    for modality in ("cell", "nucleus"):
        for subset in ("all", "high_ac10"):
            df = z[z.modality.eq(modality) & z.stratum.eq(subset) & z.eligible]
            p[modality, subset] = contrast(df.set_index("donor"), subset)["p_two_sided"]
    ordered = sorted(p, key=p.get)
    corrected = np.minimum(
        1, np.maximum.accumulate([p[k] * (len(p) - i) for i, k in enumerate(ordered)])
    )
    return dict(zip(ordered, corrected))


def bootstrap(paired):
    """Preserve the paired cell subsets while resampling donors within each IDH group."""
    rng = np.random.default_rng(SEED)
    samples = []
    for status in GROUPS:
        data = paired.loc[paired.idh.eq(status), ["upper_pct", "ALPC_pct"]].to_numpy()
        samples.append(data[rng.integers(0, len(data), size=(REPLICATES, len(data)))])
    shifts = np.median(samples[0][:, :, None, :] - samples[1][:, None, :, :], axis=(1, 2))
    return np.quantile(shifts[:, 0] - shifts[:, 1], [0.025, 0.975])


def prepare():
    z = pd.read_csv(style.ROOT / "inputs/Zaman/zaman_donor_counts.csv", float_precision="round_trip")
    adjusted = primary_holm(z)
    cells = z.loc[z.modality.eq("cell")]
    a, h, b = [
        cells[cells.stratum.eq(s)].set_index("donor").sort_index() for s in ["all", "high_ac10", "ALPC"]
    ]
    assert len(a) == 37 and a.index.is_unique and a.eligible.all() and a.n.ge(50).all()
    for v in (h, b):
        assert v.index.equals(a.index) and v.idh.equals(a.idh) and v["sample"].equals(a["sample"])
        assert v.n.ge(20).equals(v.eligible) and v.n.between(0, a.n).all()
        assert v.MAOB_positive.between(0, v.n).all()
    # Exclude every annotated ALPC, including those from donors with fewer than 20 ALPCs.
    o = a[["n", "MAOB_positive", "idh"]].copy()
    o["n"] = a.n - b.n
    o["MAOB_positive"] = a.MAOB_positive - b.MAOB_positive
    assert o.n.min() >= 20 and o.MAOB_positive.between(0, o.n).all()
    common = h.eligible & b.eligible
    assert dict(a[common].idh.value_counts()) == {"IDHwt": 18, "IDHmut": 9}
    # A contains all donors and eligibility fields so that the two middle rows of C
    # can also be reconstructed when the sets of eligible donors differ.
    donors = a[["sample", "idh"]].copy()
    for label, frame in [("all", a), ("non_ALPC", o), ("upper", h), ("ALPC", b)]:
        donors[label + "_cells"] = frame.n
        donors[label + "_MAOB_positive"] = frame.MAOB_positive
        donors[label + "_pct"] = rates(frame)
    donors["ALPC_share_pct"] = 100 * b.n / a.n
    donors["upper_eligible"] = h.eligible
    donors["ALPC_eligible"] = b.eligible
    donors["eligible_both"] = common
    paired = donors.loc[
        common,
        [
            "sample",
            "idh",
            "upper_cells",
            "upper_MAOB_positive",
            "upper_pct",
            "ALPC_cells",
            "ALPC_MAOB_positive",
            "ALPC_pct",
            "eligible_both",
        ],
    ].copy()
    rows = []
    for name, frame, mask, scope, primary in [
        ("All malignant cells", a, a.eligible, "All donors", "all"),
        ("Excluding ALPC", o, a.eligible, "All donors", None),
        ("Upper tertile", h, h.eligible, "Eligible per definition", "high_ac10"),
        ("ALPC", b, b.eligible, "Eligible per definition", None),
        ("Upper tertile", h, common, "Eligible for both", None),
        ("ALPC", b, common, "Eligible for both", None),
    ]:
        result = contrast(frame.loc[mask], name)
        cols = [
            "analysis",
            "n_wt",
            "n_mut",
            "cells_wt",
            "cells_mut",
            "median_wt_pct",
            "median_mut_pct",
            "hl_pp",
            "ci_low_pp",
            "ci_high_pp",
            "u_wt",
            "p_two_sided",
        ]
        row = {"scope": scope, **{key: result[key] for key in cols}}
        row["family"] = "Four MAOB contrasts in S9" if primary else "Exploratory, nominal"
        row["p_holm"] = adjusted["cell", primary] if primary else np.nan
        rows.append(row)
    table = pd.DataFrame(rows).rename(columns={"p_two_sided": "p_nominal"})
    lo, hi = bootstrap(paired)
    # The contrast between the last two rows is reported once, on the last row.
    table.loc[5, "upper_minus_alpc_HL_pp"] = table.hl_pp[4] - table.hl_pp[5]
    table.loc[5, "difference_ci_low_pp"] = lo
    table.loc[5, "difference_ci_high_pp"] = hi
    table.loc[5, "bootstrap_replicates"] = REPLICATES
    table.loc[5, "bootstrap_seed"] = SEED
    style.DATA.mkdir(parents=True, exist_ok=True)
    for panel, frame in [("A", donors.reset_index()), ("B", paired.reset_index()), ("C", table)]:
        frame.to_csv(style.DATA / f"FigureS11{panel}.csv", index=False)
    return a, h, b, o, common, table


if __name__ == "__main__":
    prepare()
