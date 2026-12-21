"""Visium spot classifications and patient-level expression."""

import sys, csv
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import ROOT, DATA, canvas, axes, panel, save, WT, MUT, CODEL
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, wilcoxon
from matplotlib.colors import ListedColormap

V = ROOT / "inputs" / "Visium"
H = "malignant"
L = "non-malignant"
G = "GBM"
A = "IDH-A"
O = "IDH-O"
labels = {H: "High", L: "Low", "mixed": "Intermediate", "": "Unclassified"}
colours = [WT, "#858F97", "#DFE5E8", "#82B5D7", CODEL]
measures = ["MAOB_cp100k", "MAOB_per_1k_astro"]


def output(d, tag):
    d.to_csv(DATA / ("Figure" + tag + ".csv"), index=False, float_format="%.12g", lineterminator="\n")


def holm(values):
    p = np.array(values, float)
    order = np.argsort(p)
    ans = np.empty_like(p)
    ans[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return ans


def counts(d, by):
    return d.groupby(by, as_index=False, sort=False).agg(
        spots=("MAOB_n", "size"),
        MAOB_UMI=("MAOB_n", "sum"),
        total_UMI=("total", "sum"),
        marker_UMI=("astro_n", "sum"),
    )


def patient_tests(s):
    # Pool counts, never per-spot percentages. All paired sections share one patient key.
    p = counts(s.assign(stratum=s.cls_event.map(labels)), ["group", "grade", "patient", "stratum"])
    p = p[
        (p.group == A)
        | ((p.group == G) & p.stratum.isin(["High", "Low"]))
        | ((p.group == O) & (p.stratum == "High"))
    ].copy()
    assert (p.marker_UMI > 0).all()
    p[measures[0]] = 1.0e5 * p.MAOB_UMI / p.total_UMI
    p[measures[1]] = 1.0e3 * p.MAOB_UMI / p.marker_UMI
    p["cat"] = np.select(
        [
            (p.group == G) & (p.stratum == "High"),
            p.group == G,
            (p.group == A) & (p.grade < 4),
            p.group == A,
            p.group == O,
        ],
        [0, 1, 2, 3, 4],
        default=-1,
    )
    ds = [p[p.cat == j].sort_values("patient").copy() for j in range(5)]
    assert list(map(len, ds)) == [5, 5, 7, 3, 5] and ds[0].patient.tolist() == ds[1].patient.tolist()
    pooled = counts(s, ["group", "grade", "patient"])
    pooled[measures[0]] = 1.0e5 * pooled.MAOB_UMI / pooled.total_UMI
    pooled[measures[1]] = 1.0e3 * pooled.MAOB_UMI / pooled.marker_UMI
    pooled["stratum"] = "All"
    pooled["cat"] = np.select(
        [
            pooled.group == G,
            (pooled.group == A) & (pooled.grade < 4),
            pooled.group == A,
            pooled.group == O,
        ],
        [0, 2, 3, 4],
        default=-1,
    )
    assert pooled.patient.nunique() == len(pooled) == 20
    ans = []
    for j, k in enumerate(measures):
        vv = [d[k].to_numpy() for d in ds]
        v = vv[0]
        exact = [wilcoxon(v, vv[1], method="exact", alternative="two-sided").pvalue] + [
            mannwhitneyu(v, w, method="exact", alternative="two-sided").pvalue for w in vv[2:]
        ]
        adjusted = holm(exact[1:])
        pieces = []
        for q, d in enumerate(ds):
            out = d[
                [
                    "group",
                    "grade",
                    "patient",
                    "stratum",
                    "spots",
                    "MAOB_UMI",
                    "total_UMI",
                    "marker_UMI",
                    k,
                ]
            ].copy()
            out["median"] = d[k].median()
            out["test_vs_GBM_high"] = [
                "Reference",
                "Signed rank, paired",
                "Rank sum",
                "Rank sum",
                "Rank sum",
            ][q]
            out["P_exact"] = exact[q - 1] if q else np.nan
            out["P_Holm"] = adjusted[q - 2] if q >= 2 else np.nan
            pieces.append(out)
        selected = pd.concat(pieces).assign(analysis="As plotted")
        # Symmetric sensitivity analysis, without event-based restrictions.
        allsets = [pooled.loc[pooled.cat == c, selected.columns[:9]].copy() for c in [0, 2, 3, 4]]
        raw = [
            mannwhitneyu(allsets[0][k], c[k], method="exact", alternative="two-sided").pvalue
            for c in allsets[1:]
        ]
        for q, d in enumerate(allsets):
            d["median"] = d[k].median()
            d["test_vs_GBM_high"] = "GBM reference" if q == 0 else "Rank sum"
            d["P_exact"] = raw[q - 1] if q else np.nan
            d["P_Holm"] = holm(raw)[q - 1] if q else np.nan
            d["analysis"] = "All spots"
        extras = pd.concat(allsets)
        result = pd.concat([selected, extras]).rename(
            columns={"test_vs_GBM_high": "test_vs_GBM_reference"}
        )
        output(result[["analysis"] + list(result.columns[:-1])], "S12" + "BC"[j])
        print(k, "all spots", [d[k].median() for d in allsets], "sensitivity Holm", holm(raw))
        print(k, "medians", [round(np.median(a), 5) for a in vv], "exact", exact, "Holm", adjusted)
        ans.append((vv, [exact[0], *adjusted]))
    return ans


def pat_panel(fig, x, letter, name, metric, vals):
    panel(fig, letter, name, x, 144.0)
    ax = axes(fig, x + 14.5, 157.5, 70, 31.5)
    ax.set_yscale("log")
    dat, ps = vals
    cols = [WT, WT, MUT, MUT, CODEL]
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dfe5e8", lw=0.48)
    ax.set_ylabel(metric, fontsize=6.7, labelpad=2.5)
    ax.set_ylim(0.11, 34)
    ax.set_yticks([0.2, 0.5, 1, 2, 5, 10, 20], ["0.2", "0.5", "1", "2", "5", "10", "20"])
    ax.minorticks_off()
    ax.set_xlim(-0.45, 4.48)
    ax.set_xticks(
        range(5),
        [
            "GBM\nhigh\n(n = 5)",
            "GBM\nlow\n(n = 5)",
            "Astro.\ngrade 2–3\n(n = 7)",
            "Astro.\ngrade 4\n(n = 3)",
            "Oligo.\nhigh\n(n = 5)",
        ],
    )
    ax.tick_params(axis="x", length=0, pad=3, labelsize=6.4)
    # Deterministic small offsets, identical order of the patients within each paired set.
    xx = [np.linspace(-0.16, 0.16, len(a)) + i for i, a in enumerate(dat)]
    for i in range(5):
        ax.plot([xx[0][i], xx[1][i]], [dat[0][i], dat[1][i]], lw=0.67, color="#839399", zorder=1)
    for i, v in enumerate(dat):
        ax.scatter(
            xx[i],
            v,
            s=14,
            marker="o",
            facecolor="white" if i == 1 else cols[i] if i in (0, 4) else "#b3d6f0",
            edgecolor=cols[i],
            lw=0.85,
            zorder=3,
        )
        ax.plot(
            [i - 0.27, i + 0.27],
            [np.median(v)] * 2,
            color="black",
            lw=1.25,
            zorder=4,
            solid_capstyle="butt",
        )
    ax.axvline(1.5, lw=0.6, color="#bcc7cb")
    fmt = lambda p: "1.00" if p >= 0.9995 else f"{p:.3f}"

    def toplab(x, y, s, fs=6.2, weight="normal"):
        ax.text(
            x,
            y,
            s,
            ha="center",
            va="center",
            transform=ax.get_xaxis_transform(),
            fontsize=fs,
            fontweight=weight,
        )

    toplab(0.5, 1.25, r"Paired $P$")
    toplab(0.5, 1.105, fmt(ps[0]), 6.7)
    toplab(3, 1.25, r"Holm-adjusted $P$ vs GBM high")
    for j in range(2, 5):
        toplab(j, 1.105, fmt(ps[j - 1]), 6.7)
    for lo, hi in [(-0.32, 1.32), (1.68, 4.32)]:
        ax.plot(
            [lo, hi],
            [1.185] * 2,
            transform=ax.get_xaxis_transform(),
            clip_on=False,
            color="#76898f",
            lw=0.45,
        )


def draw_heat(fig, s):
    panel(fig, "B", "Expression profiles ordered by genomic position", 2, 90)
    ax = axes(fig, 26.6, 98, 137.7, 41)
    g = pd.read_csv(V / "heatmap_genes.csv")
    samples = pd.read_csv(V / "heatmap_rows.csv")
    h = np.load(V / "heatmap.npz")["profiles"]
    d = samples.merge(s, on=["gsm", "barcode"], how="left", validate="1:1", sort=False)
    assert len(d) == 1240 and h.shape == (1240, 6000)
    d["row"] = np.arange(len(d))
    d["evt"] = np.select([d.group == G, d.group == O], [d.s710, -d.s1p19q], default=0.0)
    d["grp"] = d.group.map({G: 0, A: 1, O: 2})
    d = d.sort_values(
        ["grp", "grade", "patient", "gsm", "evt", "row"], ascending=[True, True, True, True, False, True]
    )
    h = h[d.row.to_numpy()]
    d["stratum"] = d.cls_event.map(labels)
    d["display_row"] = np.arange(1, len(d) + 1)
    d["archive_row"] = d.row + 1
    output(
        d[
            [
                "display_row",
                "archive_row",
                "gsm",
                "barcode",
                "patient",
                "group",
                "grade",
                "stratum",
                "s710",
                "s1p19q",
            ]
        ],
        "S13B",
    )
    code = np.array(
        [
            0 if l == H and group == G else 4 if l == H else 1 if l == "mixed" else 2 if l == L else 3
            for l, group in zip(d.cls_event, d.group)
        ]
    )
    aa = axes(fig, 23.3, 98, 2.2, 41)
    aa.imshow(
        code[:, None],
        cmap=ListedColormap(colours),
        vmin=0,
        vmax=4,
        interpolation="nearest",
        aspect="auto",
        extent=[0, 1, len(d), 0],
    )
    aa.set_axis_off()
    im = ax.imshow(
        h,
        cmap="RdBu_r",
        vmin=-0.4,
        vmax=0.4,
        aspect="auto",
        interpolation="antialiased",
        extent=[0, h.shape[1], len(d), 0],
    )
    ax.set_ylim(len(d), 0)
    ax.set_yticks([])
    centers = []
    names = []
    for c, v in g.groupby("chr", sort=False):
        left = v.index.min()
        right = v.index.max() + 1
        if left:
            ax.axvline(left, lw=0.31, color="#263747")
        centers.append((left + right) / 2 + (-32 if c == 20 else 48 if c == 22 else 0))
        names.append(str(c))
    ax.set_xticks(centers, names)
    ax.tick_params(axis="x", length=0, pad=1.9, labelsize=6.1)
    ax.xaxis.tick_top()
    m = 0
    for grp, name in [(G, "GBM"), (A, "Astrocytoma"), (O, "Oligo.")]:
        size = (d.group == grp).sum()
        aa.text(-0.68, m + size / 2, name, ha="right", va="center", fontsize=6.6)
        m += size
        if m < len(d):
            ax.axhline(m, color="black", lw=0.65)
            aa.axhline(m, color="black", lw=0.65)
    for j in range(40, len(d), 40):
        if j not in (520, 1040):
            ax.axhline(j, color="black", lw=0.12, alpha=0.4)
    for arm in ["1p", "7", "10", "19q"]:
        ii = g.index[g.arm.eq(arm) if not arm.isdigit() else g.chr == int(arm)]
        a, b = ii.min(), ii.max() + 1
        ax.plot([a, b], [1.036 * len(d)] * 2, c="black", clip_on=False, lw=0.88)
        ax.text((a + b) / 2, 1.072 * len(d), arm, fontsize=6.2, va="top", ha="center")
    cax = axes(fig, 167.2, 103, 2.2, 30)
    bar = fig.colorbar(im, cax=cax, ticks=[-0.4, 0, 0.4])
    bar.ax.tick_params(length=1.7, labelsize=6, pad=1.3)
    cax.text(1.95, 1.09, "Δ log₂", ha="center", va="baseline", transform=cax.transAxes, fontsize=6.4)
    ax.set_ylim(len(d), 0)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)


def draw_cutoffs(fig, s):
    panel(fig, "C", "Thresholds for event scores", 2, 155)
    allhist = []
    for i, (g, k, other, tag, col, title) in enumerate(
        [
            (G, "s710", s.group != G, "GBM", WT, "Chromosome 7 − chromosome 10"),
            (O, "s1p19q", s.group != O, "Oligodendroglioma", CODEL, "Mean of 1p and 19q"),
        ]
    ):
        yy = 163 + i * 22.6
        ax = axes(fig, 4, yy, 78, 12)
        x = s.loc[s.group == g, k]
        ref = s.loc[other, k]
        h, l = np.quantile(ref, [0.99, 0.90] if g == G else [0.01, 0.10])
        mr = x > h if g == G else x < h
        assert mr.sum() == ((s.group == g) & (s.cls_event == H)).sum()
        steps = np.linspace(s[k].min() - 0.01, s[k].max() + 0.01, 82)
        a = np.histogram(x, bins=steps, density=True)[0]
        b = np.histogram(ref, bins=steps, density=True)[0]
        ax.stairs(b, steps, fill=True, color="#cbd2d6", lw=0.4)
        ax.stairs(a, steps, fill=True, color=col, alpha=0.82, lw=0.4)
        ax.axvline(h, color="black", lw=0.85, ls=(0, (3.5, 2)))
        ax.axvline(l, color="black", lw=0.85, ls=(0, (1, 2)))
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xlim(steps[0], steps[-1])
        ax.tick_params(axis="x", labelsize=6.1, length=1.9, pad=1.4)
        aa = title + "     " + tag + " high, " + format(mr.mean(), ".0%")
        ax.text(0.0, 1.10, aa, transform=ax.transAxes, fontsize=6.45, ha="left")
        ax.locator_params(axis="x", nbins=6)
        allhist.append(
            pd.DataFrame(
                dict(
                    group=g,
                    score=k,
                    left=steps[:-1],
                    right=steps[1:],
                    group_density=a,
                    reference_density=b,
                    high_boundary=h,
                    low_boundary=l,
                    n_high=int(mr.sum()),
                    n_spots=len(x),
                )
            )
        )
    output(pd.concat(allhist), "S13C")
    print(
        "High event scores",
        [(d.group.iloc[0], int(d.n_high.iloc[0]), int(d.n_spots.iloc[0])) for d in allhist],
    )


def draw_rho(fig):
    panel(fig, "D", r"$MAOB$ and cell state in GBM sections", 88.9, 155)
    d = pd.read_csv(V / "within_section_rho.csv")
    names = ["purity", "AC", "MES1", "MES2", "OPC", "NPC1", "NPC2"]
    d = d[(d.group == G) & d.feature.isin(names)].copy()
    assert d.gsm.nunique() == 11 and len(d) == 77
    ax = axes(fig, 112, 163, 61, 34.7)
    ax.axvline(0, c="#536569", lw=0.72, zorder=1)
    ax.set_yticks(range(7), ["Chr 7 − chr 10", "AC", "MES1", "MES2", "OPC", "NPC1", "NPC2"])
    ax.set_ylim(6.5, -0.5)
    ax.set_xlim(-0.365, 0.445)
    ax.set_xticks([-0.3, -0.15, 0, 0.15, 0.3], ["−0.30", "−0.15", "0", "0.15", "0.30"])
    ax.set_xlabel(r"Partial Spearman $ρ$ with $MAOB$", fontsize=6.6, labelpad=1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.tick_params(axis="x", pad=1.2)
    for i, n in enumerate(names):
        sub = d[d.feature == n].sort_values("gsm")
        a = sub.rho.to_numpy()
        assert a.max() < 0.445 and a.min() > -0.365, (n, a)
        for j, x in enumerate(a):
            ax.scatter(
                x,
                i + ((j * 7) % 11 - 5) * 0.054,
                s=8.5,
                facecolor=WT,
                alpha=0.86,
                lw=0.2,
                edgecolor="white",
                zorder=3,
            )
        med = np.median(a)
        ax.plot([med] * 2, [i - 0.33, i + 0.33], lw=1.4, color="black", zorder=4)
        ax.text(0.443, i, format(med, ".2f").replace("-", "−"), fontsize=6.4, ha="right", va="center")
        if i < 6:
            ax.axhline(i + 0.5, color="#dee5e7", lw=0.4, zorder=0)
    ax.text(0.443, -0.85, "Median", fontsize=6.3, ha="right")
    d["feature"] = d.feature.replace({"purity": "chr7_minus_chr10"})
    d["median_rho"] = d.groupby("feature")["rho"].transform("median")
    output(d, "S13D")
    print("GBM event-high, by section", d.groupby("feature").rho.median())


def table1(x):
    fn = ROOT / "tables/TableS1.csv"
    if not fn.exists():
        return
    with fn.open(encoding="utf-8-sig", newline="") as fp:
        rows = [r for r in csv.DictReader(fp) if r["Data set"] not in ("GSE237183", "GSE341225")]
    data = [
        [
            "GSE237183",
            "GEO, GSM7596587–GSM7596599",
            "Greenwald et al., Cell 2024",
            "10x Visium",
            f"13 sections from five IDH-wildtype glioblastomas ({x[x.group == G].spots.sum():,} eligible spots). Six IDH-mutant sections also deposited in GSE341225 were counted there only.",
            "S12, S13",
        ],
        [
            "GSE341225",
            "GEO, GSM9902421–GSM9902438",
            "Hoefflin et al., Cancer Cell 2026, Table S1",
            "10x Visium",
            f"18 sections from 15 patients ({x[x.group != G].spots.sum():,} eligible spots). Ten patients had IDH-mutant astrocytoma (seven grade 2–3 and three grade 4), five had oligodendroglioma. Tumour grade and patient identifiers follow the published sample key.",
            "S12, S13",
        ],
    ]
    with fn.open("w", encoding="utf-8", newline="") as fp:
        wr = csv.writer(fp, lineterminator="\n")
        wr.writerow(list(rows[0]))
        wr.writerows([list(d.values()) for d in rows] + data)


def make():
    from visium_maps import examples, atlas, EXAMPLES

    s = pd.read_csv(V / "spots.csv.gz", keep_default_na=False, low_memory=False)
    m = pd.read_csv(V / "spatial_maob_sections.csv", keep_default_na=False)
    assert (
        not s.duplicated(["gsm", "barcode"]).any()
        and s.gsm.nunique() == 31
        and s.patient.nunique() == 20
    )
    assert s.total.min() >= 500 and s.gsm.isin(m.gsm).all()
    section = m.merge(counts(s, ["gsm"]), on=["gsm"], validate="1:1")
    for k, c in labels.items():
        section[c + "_spots"] = (
            section.gsm.map(s.loc[s.cls_event == k].groupby("gsm").size()).fillna(0).astype(int)
        )
    assert (section[[v + "_spots" for v in labels.values()]].sum(axis=1) == section.spots).all()
    section["MAOB_per_100k"] = 1e5 * section.MAOB_UMI / section.total_UMI
    section["MAOB_per_1k_markers"] = 1e3 * section.MAOB_UMI / section.marker_UMI
    section["example"] = np.where(section.gsm.isin(EXAMPLES), "yes", "no")
    output(section.set_index("gsm").loc[EXAMPLES].reset_index(), "S12A")
    output(section, "S13A")
    table1(section)
    print("Eligible spots", len(s), "Patients", s.patient.nunique())
    tests = patient_tests(s)
    f = canvas(202)
    examples(f, [0, 0, 180, 137], V)
    pat_panel(f, 2, "B", "Counts relative to all transcripts", r"$MAOB$ per 100,000 UMIs", tests[0])
    pat_panel(
        f, 92, "C", "Counts relative to astrocytic markers", r"$MAOB$ per 1,000 marker UMIs", tests[1]
    )
    save(f, "S12")
    f = canvas(209)
    atlas(f, [0, 0, 180, 83], V)
    draw_heat(f, s)
    draw_cutoffs(f, s)
    draw_rho(f)
    save(f, "S13")


if __name__ == "__main__":
    make()
