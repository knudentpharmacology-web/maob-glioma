"""Cell types and transcriptional states, Figures 1 and 2."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import (
    BLUE,
    CODEL,
    GRAY,
    INK,
    LIGHT,
    MALIGNANT,
    MAOB,
    MUT,
    MYELOID,
    PALE,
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
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator, StrMethodFormatter
from matplotlib.transforms import blended_transform_factory

# Fixed, compatible encoding for the same populations across panels.
OTHER_GLIOMA = "#E99981"
QUIET = "#B9C5CC"
NOT_CALLED = "#604C66"
TYPES = {
    "ndGBM": (MALIGNANT, "o"),
    "rGBM": ("#772F48", "^"),
    "Astrocytoma": (MUT, "s"),
    "Oligodendroglioma": (CODEL, "D"),
}
FILL = LinearSegmentedColormap.from_list("expression", ["#B4DECF", MAOB, "#003F39"])
DETECTION = LinearSegmentedColormap.from_list("percent", ["#EEF8F4", "#A0DECA", "#47BC9C", "#10957F"])


def note(fig, x, y, label, **kwargs):
    """Place text on a common baseline in physical units."""
    kw = dict(fontsize=6.5, va="baseline", ha="left", color=GRAY)
    fig.text(x / 180, y * -1 / (fig.get_figheight() * 25.4) + 1, label, **(kw | kwargs))


def key(color, marker="o", size=4.8):
    return Line2D(
        [], [], ls="none", marker=marker, markersize=size, markerfacecolor=color, markeredgewidth=0
    )


def umap(a, first=True):
    """Keep the original UMAP distances with the same window across 1A/B and S1A."""
    if first:
        a.set_xlim(-16, 16)
        a.set_ylim(-15.5, 16.5)
    else:
        a.set_xlim(-12.2, 18.2)
        a.set_ylim(-15.7, 19)
    a.set_aspect("equal")
    a.axis("off")
    x = 0.085 if first else 0.778
    for end in [(x + 0.13, 0.085), (x, 0.215)]:
        a.annotate(
            "",
            end,
            xytext=(x, 0.085),
            xycoords="axes fraction",
            arrowprops=dict(
                color=GRAY, arrowstyle="-|>", mutation_scale=5, lw=0.6, shrinkA=0, shrinkB=0
            ),
        )
    a.text(
        x + 0.065, 0.063, "UMAP 1", ha="center", va="top", fontsize=6, color=GRAY, transform=a.transAxes
    )
    a.text(
        x - 0.023,
        0.15,
        "UMAP 2",
        ha="right",
        va="center",
        rotation=90,
        fontsize=6,
        color=GRAY,
        transform=a.transAxes,
    )


def cloud(ax, d, c, s=0.36, **kw):
    assert d.UMAP_1.between(*ax.get_xlim()).all()
    assert d.UMAP_2.between(*ax.get_ylim()).all()
    # Only the point layer is rasterised. Labels, legends and axes stay vector.
    return ax.scatter(d.UMAP_1, d.UMAP_2, s=s, c=c, linewidths=0, rasterized=True, **kw)


def label_cluster(a, text, anchor, xy, align="center"):
    a.annotate(
        text,
        anchor,
        xytext=xy,
        ha=align,
        va="center",
        color=INK,
        fontsize=6.3,
        arrowprops=dict(arrowstyle="-", shrinkA=1, shrinkB=1, lw=0.5, color=GRAY),
        annotation_clip=False,
    )


def percent_matrix(ax):
    """Print percentages directly so zero, low detection and no result are distinct."""
    d = read("1C")
    celltypes = [
        "Malignant",
        "Astrocyte",
        "Neuron",
        "OPC",
        "Oligodendrocyte",
        "Vascular",
        "Pericyte",
        "Myeloid / immune",
        "T cell",
        "B cell",
    ]
    cohorts = ["GSE84465 core", "GSE84465 periphery", "GSE182109 ndGBM", "GSE131928 GBM"]
    mat = d.pivot(index="cell_type", columns="data_set", values="pct_detected").loc[celltypes, cohorts]
    ax.set(xlim=(-0.5, 3.5), ylim=(9.5, -0.5))
    ax.set_axis_off()
    for col, label in enumerate(["Core", "Periphery", "ndGBM", "GBM"]):
        ax.text(col, -0.84, label, fontsize=6.1, ha="center", color=INK)
    for col, title in [(0.5, "GSE84465"), (2, "GSE182109"), (3, "GSE131928")]:
        ax.text(
            col - 0.12 if col == 2 else col,
            -1.56,
            title,
            ha="center",
            fontsize=6,
            weight="normal",
            color=INK,
            clip_on=False,
        )
        k = 0.95 if col == 0.5 else 0.445
        ax.plot([col - k, col + k], [-1.38] * 2, color=QUIET, lw=0.55, clip_on=False)
    for i, (label, row) in enumerate(mat.iterrows()):
        ax.text(-0.60, i, label, ha="right", va="center", fontsize=6.3, color=INK)
        for j, v in enumerate(row):
            if pd.isna(v):
                color, ink, txt = "#F5F6F7", "#000000", "–"
            else:
                color = DETECTION(v / 40)
                ink = "#000000"
                txt = "0" if v == 0 else (f"{v:.2f}" if v < 1 else f"{v:.1f}")
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=color, edgecolor="white", lw=1))
            ax.text(j, i, txt, fontsize=6.5, ha="center", va="center", color=ink)
    ax.text(1.5, 10.27, "–  Not annotated or <10 cells", ha="center", fontsize=6.1, color=GRAY)


def figure1():
    fig = canvas(139)
    panel(fig, "A", "Cell identities", 2, 5.4)
    panel(fig, "B", r"$\mathbfit{MAOB}$ expression", 57, 5.4)
    panel(fig, "C", r"$\mathbfit{MAOB}$ detection (%)", 113, 5.4)
    fa, fb = read("1A"), read("1B")
    note(fig, 8, 9.7, f"GSE182109, {fa.patient.nunique()} ndGBMs")
    note(fig, 63, 9.7, f"{(fb.MAOB_lognorm > 0).sum():,} of {len(fb):,} cells positive")
    a = axes(fig, 1, 10.6, 54.5, 54.5)
    colors = {
        "Malignant": MALIGNANT,
        "Glioma, not aneuploid": OTHER_GLIOMA,
        "Myeloid": MYELOID,
        "TCells": "#435698",
        "BCells": "#8DA8E0",
        "Oligo": "#958660",
        "Endo": "#83572B",
        "Pericytes": "#D39B44",
        "Other": QUIET,
    }
    umap(a)
    cloud(a, fa, fa.group.map(colors), s=0.28)
    label_cluster(a, "Pericytes", (-4.9, 11.8), (-15.6, 11.9), "left")
    label_cluster(a, "Endothelial", (-1, 13.8), (1.1, 14.8), "left")
    label_cluster(a, "T cells", (3.1, 8.2), (9.2, 9.4), "left")
    label_cluster(a, "B cells", (5.3, 4.4), (9.2, 5.6), "left")
    label_cluster(a, "Oligodendrocytes", (-3.0, -12), (0.2, -12.8), "left")
    label_cluster(a, "Myeloid", (6.6, -5.0), (10.3, -9.0))
    label_cluster(a, "Glioma", (-8.1, -1.5), (-9.4, -6.8))
    a.legend(
        [key(MALIGNANT), key(OTHER_GLIOMA)],
        ["Aneuploid glioma (malignant)", "Diploid or uncalled glioma"],
        loc="upper center",
        bbox_to_anchor=(0.51, 0.004),
        borderaxespad=0,
        frameon=False,
        handlelength=0.85,
        handletextpad=0.45,
        labelspacing=0.4,
    )
    b = axes(fig, 56, 10.6, 54.5, 54.5)
    umap(b)
    pos = fb.loc[fb.MAOB_lognorm > 0].sort_values("MAOB_lognorm")
    cloud(b, fb[fb.MAOB_lognorm == 0], "#D5DDE0", s=0.29)
    sc = cloud(b, pos, pos.MAOB_lognorm, s=0.48, cmap=FILL)
    bar = fig.colorbar(sc, cax=axes(fig, 60, 66.1, 23, 2), orientation="horizontal", ticks=[3, 5, 7])
    bar.ax.tick_params(length=1.5, pad=1.2, labelsize=6)
    bar.outline.set_visible(False)
    note(fig, 71.5, 75.0, "Log-normalised value", ha="center", fontsize=6.1)
    b.legend(
        [key("#CDD7DD")],
        ["Undetected"],
        frameon=False,
        loc="center",
        bbox_to_anchor=(0.767, -0.07),
        handlelength=1,
        handletextpad=0.35,
    )
    percent_matrix(axes(fig, 131.8, 17.4, 46.2, 52.6))
    panel(fig, "D", "Paired detection", 2, 82.2)
    panel(fig, "E", "Detection by sequencing depth", 67, 82.2)
    d = read("1D")
    m = read("1E")
    tests = pd.read_csv(ROOT / "tables" / "TableS2.csv")
    pval = lambda id: float(tests.loc[tests.source == f"paper_figures.R (Figure {id})", "p"].iloc[0])
    note(fig, 8, 86.7, f"{len(d)} ndGBMs, two-sided sign test")
    note(fig, 73, 86.7, "Newly diagnosed GBM, bins with ≥100 cells")
    ax = axes(fig, 16, 91, 44, 38)
    ex = axes(fig, 81, 91, 96.2, 38)
    for q in (ax, ex):
        q.set_yscale("log")
        q.set_yticks([0.1, 0.3, 1, 3, 10, 30, 100], ["0.1", "0.3", "1", "3", "10", "30", "100"])
        q.yaxis.set_minor_locator(NullLocator())
        q.set_ylabel("$MAOB$ detected (% of cells)")
        q.set_axisbelow(True)
        q.grid(axis="y", color=PALE, lw=0.47)
    ax.set_xlim(-0.36, 1.36)
    ax.set_xticks([0, 1], ["Myeloid", "Malignant"])
    ax.set_ylim(0.15, 310)
    for row in d.itertuples():
        ax.plot([0, 1], [row.pct_myeloid, row.pct_malignant], color="#ABB9BE", lw=0.8)
    for x, (k, c) in enumerate([("pct_myeloid", MYELOID), ("pct_malignant", MALIGNANT)]):
        ax.scatter([x] * len(d), d[k], s=17, color=c, edgecolors="white", linewidths=0.4, zorder=3)
    ax.plot([0, 0, 1, 1], [127, 155, 155, 127], lw=0.65, c=INK)
    ax.text(0.5, 178, rf"$P$ = {pval('1D'):.4f}", ha="center", va="bottom", fontsize=6.5)
    ex.set(xlim=(500, 6900), ylim=(0.1, 100), xlabel="Genes detected per cell")
    ex.set_xticks(range(1000, 7000, 1000))
    ex.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ex.axvspan(2000, 3000, facecolor="#E8F1F2", lw=0, zorder=-1)
    for group, clr, mark in [("Malignant", MALIGNANT, "o"), ("Myeloid", MYELOID, "s")]:
        bins = m[m.cell_group == group]
        ex.plot(
            bins.median_genes,
            bins.pct_detected,
            color=clr,
            marker=mark,
            label=group,
            ms=3.6,
            mec="white",
            mew=0.35,
            lw=1.05,
        )
        # The 2,000–<3,000 summary weights the two 500-gene bins by cell count.
        band = bins[bins.median_genes.between(2000, 3000, inclusive="left")]
        rate = np.average(band.pct_detected, weights=band.cells)
        # Match the summary rates to the line keys without colouring the numerals.
        ry = 0.28 if group == "Malignant" else 0.155
        ex.plot(
            [2060, 2180, 2300],
            [ry] * 3,
            color=clr,
            marker=mark,
            markevery=[1],
            ms=3.5,
            mec="white",
            mew=0.35,
            lw=0.95,
            ls="-",
            zorder=4,
        )
        ex.text(
            2620,
            ry,
            f"{rate:.1f}%" if rate >= 1 else f"{rate:.2f}%",
            ha="center",
            va="center",
            fontsize=6.2,
            color="black",
            weight="bold",
        )
    ex.legend(
        loc="upper left",
        frameon=False,
        borderaxespad=0.1,
        ncol=2,
        handletextpad=0.4,
        columnspacing=1,
        handlelength=1.4,
    )
    ex.text(
        0.98,
        0.048,
        rf"Logistic model, $P$ = {pval('1E') * 1e5:.1f} × 10$^{{−5}}$",
        transform=ex.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.4,
    )
    save(fig, "1")


def distribute(vals, spacing, step=0.11):
    """Symmetric point offsets when values overlap. Data coordinates do not change."""
    order = np.argsort(vals)
    offset = np.zeros(len(vals))
    lanes = [0] + [i * sign for i in range(1, len(vals) + 1) for sign in (-1, 1)]
    occupied = []
    for i in order:
        occupied = [(v, k) for v, k in occupied if v + spacing > vals[i]]
        k = next(l for l in lanes if all(l != j for v, j in occupied))
        occupied.append((vals[i], k))
        offset[i] = step * k
    return offset


def distribution(ax, data, at, horizontal=False, whiskers=True, color=MAOB):
    """Quartiles, optional 1.5 IQR whiskers, and all observations."""
    z = np.asarray(data)
    q, m, r = np.quantile(z, [0.25, 0.5, 0.75])
    v = distribute(
        z,
        0.012 if not horizontal else 0.065,
        step=(0.093 if whiskers else 0.17) if not horizontal else 0.105,
    )
    half = 0.245 if whiskers else 0.20
    position = lambda val, offset: (val, at + offset) if horizontal else (at + offset, val)

    def line(x1, y1, x2, y2, w):
        p = position(x1, y1)
        q_ = position(x2, y2)
        ax.plot([p[0], q_[0]], [p[1], q_[1]], color=INK, lw=w, zorder=6 if w > 1 else 4)

    if whiskers:
        low = z[z >= q - 1.5 * (r - q)].min()
        high = z[z <= r + 1.5 * (r - q)].max()
        line(low, 0, high, 0, 0.55)
        for end in (low, high):
            line(end, -0.105, end, 0.105, 0.55)
        size = (r - q, 2 * half) if horizontal else (2 * half, r - q)
        ax.add_patch(
            Rectangle(position(q, -half), *size, facecolor="white", edgecolor=INK, lw=0.62, zorder=4)
        )
    else:
        line(q, 0, r, 0, 0.8)
        for end in (q, r):
            line(end, -0.115, end, 0.115, 0.65)
    ax.scatter(
        *position(z, v),
        s=6.1 if whiskers else 10,
        facecolors=color if whiskers else "white",
        edgecolors="white" if whiskers else color,
        linewidths=0.18 if whiskers else 0.75,
        alpha=0.72 if whiskers else 1,
        zorder=5,
    )
    line(m, -half, m, half, 1.12)


def figure2():
    fig = canvas(160)
    panel(fig, "A", r"$\mathbfit{MAOB}$ and malignant cell states", 2, 5.4)
    panel(fig, "B", r"$\mathbfit{MAOB}$ in malignant cells", 114, 5.4)
    note(fig, 8, 10.1, "Numbers above groups indicate patients with positive correlations")
    d = read("2A")
    modules = ["AC", "MES1", "MES2", "OPC", "NPC1", "NPC2"]
    for i, (dataset, x) in enumerate([("GSE182109", 15), ("GSE84465", 65)]):
        a = axes(fig, x, 19.2, 46.5, 38.6)
        data = d[d.data_set == dataset]
        a.set(xlim=(-0.6, 5.6), ylim=(-0.30, 0.37))
        a.axhline(0, color="#889CA5", lw=0.58, ls=(0, (3, 2)))
        a.set_xticks(range(6), modules, fontsize=6.2)
        a.set_yticks(np.arange(-0.2, 0.3, 0.1))
        a.tick_params(axis="x", length=2)
        if i == 0:
            a.set_ylabel("Partial Spearman ρ with $MAOB$")
        else:
            a.spines["left"].set_visible(False)
            a.tick_params(axis="y", left=False, labelleft=False)
        note(
            fig,
            x + 23.25,
            16.3,
            f"{dataset} ({data.patient.nunique()} patients)",
            color=INK,
            fontsize=6.9,
            weight="bold",
            ha="center",
        )
        for j, module in enumerate(modules):
            vals = data.loc[data.module == module + "-like", "partial_rho"].values
            distribution(a, vals, j, whiskers=i == 0)
            a.text(
                j,
                0.353,
                f"{sum(vals > 0)}/{len(vals)}",
                ha="center",
                va="center",
                fontsize=6.2,
                color=GRAY,
            )
    note(fig, 63, 66.2, "Neftel cell-state module", fontsize=7, ha="center", color=INK)
    u = read("2B")
    note(fig, 120, 10.1, f"GSE131928, {u.tumour.nunique()} tumours")
    b = axes(fig, 115, 10, 62.7, 51.7)
    umap(b, False)
    pos = u.MAOB_detected
    cloud(b, u[~pos], QUIET, 1.05)
    cloud(b, u[pos], MAOB, 1.42)
    b.legend(
        [key(MAOB), key(QUIET)],
        [f"$MAOB^{{+}}$ ({pos.sum():,})", f"$MAOB^{{-}}$ ({(~pos).sum():,})"],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.01),
        ncol=2,
        handlelength=0.8,
        columnspacing=1.05,
        handletextpad=0.35,
        borderaxespad=0.0,
    )
    panel(fig, "C", "Marker expression within tumours", 2, 75.4)
    panel(fig, "D", "Gene set enrichment within tumours", 86, 75.4)
    note(fig, 8, 80.0, "GSE131928, 18 tumours, matched by gene count")
    note(fig, 92, 80.0, "GSE131928, 18 tumours, ranked by paired t statistic")
    c = axes(fig, 18.6, 86.5, 49.2, 64)
    c.set(xlim=(-2.1, 3.55), ylim=(16.4, -0.65))
    c.set_xticks(np.arange(-2, 4))
    c.axvline(0, color="#889CA5", lw=0.6, ls=(0, (3, 2)))
    c.set_xlabel("Δ log₂(TPM/10 + 1), $MAOB^{+}$ − $MAOB^{-}$")
    c.spines.left.set_visible(False)
    c.set_yticks([])
    ctext = blended_transform_factory(c.transAxes, c.transData)
    diff = read("2C")
    y = 0
    for group, markers in [
        ("AC", ["GFAP", "AQP4", "CLU"]),
        ("MES", ["CHI3L1", "CD44"]),
        ("OPC", ["OLIG2", "PDGFRA"]),
        ("NPC", ["SOX4", "DLL3"]),
        ("Cycling", ["MKI67", "TOP2A"]),
    ]:
        c.text(
            -0.303,
            y,
            group,
            ha="left",
            va="center",
            fontsize=6.8,
            color=INK,
            weight="bold",
            transform=ctext,
        )
        if y == 0:
            c.text(
                1.16, y, "Higher", ha="center", va="center", fontsize=6.4, weight="bold", transform=ctext
            )
        else:
            c.plot([-0.303, 1.27], [y - 0.56] * 2, transform=ctext, color=LIGHT, lw=0.45, clip_on=False)
        for gene in markers:
            y += 1
            vals = diff.loc[diff.gene == gene, "difference_mean_log_expression"].values
            c.text(
                -0.045,
                y,
                gene,
                va="center",
                ha="right",
                fontsize=6.5,
                fontstyle="italic",
                transform=ctext,
            )
            distribution(c, vals, y, horizontal=True)
            c.text(
                1.16,
                y,
                f"{sum(vals > 0)}/{len(vals)}",
                ha="center",
                va="center",
                fontsize=6.4,
                transform=ctext,
            )
        y += 1.17
    d = axes(fig, 110.5, 86.5, 40.9, 64)
    d.set(xlim=(-3.56, 3.56), ylim=(18.55, -0.73))
    d.set_xticks(np.arange(-3, 4))
    d.set_xlabel("Normalised enrichment score")
    d.spines.left.set_visible(False)
    d.set_yticks([])
    d.axvline(0, color=INK, lw=0.55, zorder=3)
    dtext = blended_transform_factory(d.transAxes, d.transData)
    gsea = read("2D")
    y = 0
    for block, rows in gsea.groupby("block", sort=False):
        d.text(
            -0.526,
            y,
            block,
            ha="left",
            va="center",
            fontsize=6.8,
            color=INK,
            weight="bold",
            transform=dtext,
        )
        if y == 0:
            for x, t in [(1.119, "FDR"), (1.442, "Same sign")]:
                d.text(x, y, t, ha="center", va="center", fontsize=6.4, weight="bold", transform=dtext)
        else:
            d.plot([-0.526, 1.63], [y - 0.58] * 2, transform=dtext, color=LIGHT, lw=0.45, clip_on=False)
        for row in rows.itertuples():
            y += 1
            color = QUIET if row.FDR >= 0.05 else (WT if row.NES > 0 else BLUE)
            d.barh(y, row.NES, height=0.66, color=color)
            d.text(-0.040, y, row.label, va="center", ha="right", fontsize=6.25, transform=dtext)
            d.text(
                1.119,
                y,
                "<0.001" if row.FDR < 0.001 else f"{row.FDR:.2g}",
                ha="center",
                va="center",
                fontsize=6.25,
                transform=dtext,
            )
            d.text(
                1.442,
                y,
                f"{row.tumours_same_sign}/{row.tumours}",
                ha="center",
                va="center",
                fontsize=6.25,
                transform=dtext,
            )
        y += 1.38
    save(fig, "2")


if __name__ == "__main__":
    figure1()
    figure2()
