"""Donor-level atlas and Smart-seq2 comparisons, Figure S3."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import (
    DATA,
    GRAY,
    INK,
    LIGHT,
    MAOA,
    MAOB,
    MUT,
    ROOT,
    WT,
    axes,
    canvas,
    np,
    panel,
    pd,
    read,
    save,
)
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

sys.path.insert(0, str(ROOT / "verification"))
from verify_smartseq import summary


def adjust(d, idx):
    keys = d.loc[idx, "p_two_sided"].sort_values().index
    d.loc[keys, "p_holm"] = np.minimum(
        1, np.maximum.accumulate(d.loc[keys, "p_two_sided"] * np.arange(len(keys), 0, -1))
    )


def prepare():
    s = pd.read_csv(ROOT / "verification/smartseq/smartseq_high_no_GFAP.csv")
    s = s[s.included].copy()
    s["pct_detected"] = 100 * s.positive_cells / s.cells
    s.to_csv(DATA / "FigureS9A.csv", index=False)
    a = pd.read_csv(ROOT / "inputs/Zaman/zaman_donor_counts.csv", float_precision="round_trip")
    a = a[a.eligible].copy()
    assert not a.duplicated(["donor", "stratum"]).any()
    key = [
        "donor",
        "sample",
        "idh",
        "diagnosis",
        "specimen",
        "modality",
        "stratum",
        "n",
        "median_UMI",
        "median_genes",
        "MAOB_positive",
        "MAOB_pct",
        "GFAP_positive",
        "GFAP_pct",
    ]
    a["MAOB_pct"] = 100 * a.MAOB_positive / a.n
    a["GFAP_pct"] = 100 * a.GFAP_positive / a.n
    for lab, mod in [("B", "cell"), ("C", "nucleus")]:
        a.loc[a.modality.eq(mod), key].to_csv(DATA / f"FigureS9{lab}.csv", index=False)
    out = []
    for gene in ("MAOB", "GFAP"):
        r = summary(s, gene, "high_ac9")
        out.append(dict(modality="Smart-seq2", family="Two genes", **r))
    for mod in ("cell", "nucleus"):
        for subset in ("all", "high_ac10", "high_ac9", "depth_iqr", "ALPC", "Primary", "Recurrent"):
            keep = a[a.modality.eq(mod)]
            if subset in ("Primary", "Recurrent"):
                keep = keep[keep.stratum.eq("all") & keep.specimen.eq(subset)]
            else:
                keep = keep[keep.stratum.eq(subset)]
            cnt = keep.groupby("idh").size()
            for gene in ["MAOB", "GFAP"] if subset == "high_ac9" else ["MAOB"]:
                rates = keep.assign(
                    tumour=keep.donor,
                    group=keep.idh,
                    cells=keep.n,
                    gene=gene,
                    pct_detected=keep[gene + "_pct"],
                )
                if len(cnt) < 2 or cnt.min() < 5:
                    continue
                r = summary(rates, gene, subset)
                family = "Four MAOB contrasts" if subset in ("all", "high_ac10") else "Descriptive"
                if family == "Descriptive":
                    r["p_two_sided"] = np.nan
                out.append(dict(modality=mod, family=family, **r))
    d = pd.DataFrame(out)
    for name, expected in [("Four MAOB contrasts", 4), ("Two genes", 2)]:
        idx = d.family.eq(name)
        assert idx.sum() == expected
        adjust(d, idx)
    d.to_csv(DATA / "FigureS9D.csv", index=False)
    print(
        d[
            [
                "modality",
                "analysis",
                "gene",
                "n_wt",
                "n_mut",
                "median_wt_pct",
                "median_mut_pct",
                "hl_pp",
                "ci_low_pp",
                "ci_high_pp",
                "p_holm",
            ]
        ].to_string(index=False)
    )


def makefig():
    s = read("S9A")
    b = read("S9B")
    c = read("S9C")
    stats = read("S9D")
    H = 179
    fig = canvas(H)

    def label(x, y, s, size=6.55, ha="left", bold=False):
        fig.text(
            x / 180,
            1 - y / H,
            s,
            va="center",
            ha=ha,
            fontsize=size,
            fontweight="bold" if bold else "normal",
        )

    def rule(y):
        fig.add_artist(
            Line2D([0.012, 0.988], [1 - y / H] * 2, lw=0.52, transform=fig.transFigure, color="#ADC1C8")
        )

    def dots(ax, x, data, kind):
        data = np.sort(data)
        j = np.random.default_rng(1425 + int(20 * x)).uniform(-0.156, 0.156, len(data))
        ax.scatter(
            x + j,
            data,
            marker="o" if kind == 0 else "s",
            s=12.6,
            c=WT if kind == 0 else MUT,
            edgecolors="white",
            linewidths=0.28,
            zorder=4,
        )
        q1, m, q3 = np.quantile(data, [0.25, 0.50, 0.75])
        ax.vlines(x + 0.245, q1, q3, lw=0.85, color=INK, zorder=4)
        for y, w in [(q1, 0.05), (q3, 0.05), (m, 0.092)]:
            ax.hlines(y, x + 0.245 - w, x + 0.245 + w, lw=1 if y == m else 0.65, color=INK, zorder=5)

    def plot(ax, groups, names, ylab, limit=None):
        ymax = max(max(l) for l in groups)
        if not limit:
            top = MaxNLocator(nbins=4, steps=[1, 2, 2.5, 4, 5, 10]).tick_values(0, ymax * 1.03)
            limit = top[-1]
        ticks = (
            np.linspace(0, limit, 5)
            if limit in (100, 20, 40, 60, 80, 8, 12, 16)
            else MaxNLocator(nbins=4).tick_values(0, limit)
        )
        ticks = ticks[ticks <= limit]
        ax.set(
            ylim=(-0.017 * limit, 1.06 * limit),
            xlim=(-0.59, 3.58),
            yticks=ticks,
            xticks=range(4),
            xticklabels=[
                ("wt" if i % 2 == 0 else "mut") + "\n" + f"({len(data)})"
                for i, data in enumerate(groups)
            ],
            ylabel=ylab,
        )
        ax.grid(axis="y", color="#E2E8EA", lw=0.48)
        ax.axvline(1.5, lw=0.55, c=LIGHT)
        for i, data in enumerate(groups):
            dots(ax, i, data, i % 2)
        for i, name in enumerate(names):
            ax.text(
                0.5 + 2 * i,
                1.052,
                name,
                ha="center",
                va="bottom",
                transform=ax.get_xaxis_transform(),
                fontsize=6.8,
            )

    panel(fig, "A", "Smart-seq2 control analysis", 2, 5.3)
    label(8, 11, r"Upper tertile excluding $GFAP$", 6.45)
    groups = [
        s.loc[(s.gene == g) & (s.group.eq("IDHwt") == wt), "pct_detected"].values
        for g in ("MAOB", "GFAP")
        for wt in [True, False]
    ]
    plot(axes(fig, 13, 21, 70, 37), groups, [r"$MAOB$", r"$GFAP$"], "Positive cells (%)", 100)
    for i, (l, df, t, ylab, x, y) in enumerate(
        [
            ("B", b, "Independent cohort, cells", r"$MAOB$-positive cells (%)", 107, 21),
            ("C", c, "Independent cohort, nuclei", r"$MAOB$-positive nuclei (%)", 13, 91),
        ]
    ):
        panel(fig, l, t, x - 11, y - 15.7)
        label(x - 5, y - 10, "10x 3′ v3   /   Zaman et al.", 6.45)
        groups = [
            df.loc[df.stratum.eq(k) & df.idh.eq(g), "MAOB_pct"].values
            for k in ("all", "high_ac10")
            for g in ("IDHwt", "IDHmut")
        ]
        plot(axes(fig, x, y, 69, 37), groups, ["All", "Upper tertile"], ylab)
    panel(fig, "D", "Detection differences by IDH status", 96, 75.3)
    label(102, 81, "Wildtype minus mutant, percentage points", 6.4)

    def sig(x):
        if x < 0.001:
            exp = int(np.floor(np.log10(x)))
            return rf"{x / 10**exp:.1f} × 10$^{{{exp}}}$"
        return f"{x:.4f}" if x < 0.1 else f"{x:.3f}"

    table = stats[stats.family != "Descriptive"].reset_index(drop=True)
    assert len(table) == 6
    where = ["Smart-seq2, 9 genes", "Smart-seq2, 9 genes", "Cells", "Cells", "Nuclei", "Nuclei"]
    vals = ["$MAOB$", "$GFAP$", "All", "Upper tertile", "All", "Upper tertile"]
    x0 = 122
    width = 53
    ax = axes(fig, x0, 89, width, 40)
    lim_lo = np.floor((table.ci_low_pp.min() - 1) / 5) * 5
    lim_hi = np.ceil((table.ci_high_pp.max() + 1) / 5) * 5
    ax.set(ylim=(5.5, -0.5), xlim=(lim_lo, lim_hi), yticks=[], xlabel="Hodges–Lehmann shift")
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.spines["left"].set_visible(False)
    ax.axvline(0, c=GRAY, ls=(0, (2, 2)), lw=0.72)
    for i, r in table.iterrows():
        if i in [2, 4]:
            ax.axhline(i - 0.5, c=LIGHT, lw=0.5)
        yy = 89 + (i + 0.5) * 40 / 6
        label(
            96,
            yy,
            vals[i]
            if i < 2
            else ("All cells" if i == 2 else "All nuclei" if i == 4 else "Upper tertile"),
            6.4,
            bold=(i == 2 or i == 4),
        )
        colour = ["#515C6C", MAOB, MAOA][i // 2]
        ax.hlines(i, r.ci_low_pp, r.ci_high_pp, lw=1.04, color=colour, zorder=2)
        ax.plot(
            r.hl_pp,
            i,
            marker=["o", "s", "D"][i // 2],
            ms=4.4,
            mec="white",
            mew=0.4,
            mfc=colour,
            zorder=3,
        )
    rule(141)
    for x, t, ha in [
        (2, "Data", "left"),
        (48, "Comparison", "left"),
        (96, "wt (%)", "right"),
        (115, "mut (%)", "right"),
        (144, "Shift (95% CI)", "center"),
        (178, "Holm $P$", "right"),
    ]:
        label(x, 145, t, 6.5, ha, True)
    for i, r in table.iterrows():
        y = 150 + i * 4.88
        label(2, y, where[i], 6.4)
        label(48, y, vals[i] if i < 2 else r"$MAOB$, " + vals[i].lower(), 6.4)
        for x, k in [(96, "median_wt_pct"), (115, "median_mut_pct")]:
            label(x, y, f"{r[k]:.2f}", 6.4, "right")
        label(
            144,
            y,
            f"{r.hl_pp:.2f} ({r.ci_low_pp:.2f}, {r.ci_high_pp:.2f})".replace("-", "−"),
            6.4,
            "center",
        )
        label(178, y, sig(r.p_holm), 6.35, "right")
    save(fig, "S9")


if __name__ == "__main__":
    prepare()
    makefig()
