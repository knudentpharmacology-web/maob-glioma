"""Cell detection and sensitivity analyses, Figures S1 and S2."""

from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import (
    WT,
    MUT,
    CODEL,
    INK,
    GRAY,
    MYELOID,
    LIGHT,
    PALE,
    MAOA,
    MAOB,
    canvas,
    axes,
    panel,
    plt,
    mpl,
    np,
    pd,
)
from matplotlib.lines import Line2D

PATIENTS = {
    "ndGBM": (WT, "Newly diagnosed GBM"),
    "rGBM": ("#772F48", "Recurrent GBM"),
    "Astrocytoma": (MUT, "Astrocytoma"),
    "Oligodendroglioma": (CODEL, "Oligodendroglioma"),
}
GROUPS = [("IDHwt", WT, "GBM", 20), ("IDHmut-non-codel", MUT, "A", 10), ("IDHmut-codel", CODEL, "O", 6)]
GENES = ("MAOB", "MAOA", "GFAP", "LDHA", "ACTB")


def text(fig, x, y, content, size=6.7, ha="left", bold=False, **kw):
    return fig.text(
        x / 180,
        1 - y / (fig.get_figheight() * 25.4),
        content,
        ha=ha,
        va="center",
        fontsize=size,
        fontweight="bold" if bold else "normal",
        color="black",
        **kw,
    )


def rule(fig, y, start=2, end=178, lw=0.6):
    pos = 1 - y / (fig.get_figheight() * 25.4)
    fig.add_artist(
        Line2D(
            [start / 180, end / 180], [pos, pos], color=LIGHT, lw=lw, transform=fig.transFigure, zorder=1
        )
    )


def key(fig, x, y, color, label, marker="s"):
    fig.add_artist(
        Line2D(
            [x / 180],
            [1 - y / (fig.get_figheight() * 25.4)],
            color=color,
            transform=fig.transFigure,
            marker=marker,
            ms=4.8,
            markeredgewidth=0,
            ls="none",
        )
    )
    text(fig, x + 2.4, y, label, 6.55)


def write_pdf(fig, folder, tag):
    for item in fig.findobj(match=mpl.text.Text):
        item.set_color("black")
        item.set_alpha(1.0)
    fig.savefig(
        folder / f"Figure{tag}.pdf",
        dpi=600,
        metadata={
            "Title": f"Glioma and MAOB | Figure {tag}",
            "Creator": "MAOB study | Publication figures",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(fig)


def patient_rates(fig, data):
    panel(fig, "A", r"$\mathbfit{MAOB}$ detection by patient in GSE182109", 2, 5.4)
    for px, (colour, name) in zip((70, 104, 131, 154), PATIENTS.values()):
        key(fig, px, 4.5, colour, name)
    for x, title, ha in [
        (2, "Patient", "left"),
        (35, "Malignant cells", "right"),
        (107.5, r"Malignant cells with detectable $\mathbfit{MAOB}$ (%)", "center"),
    ]:
        text(fig, x, 11.6, title, 6.65, ha, True)
    rule(fig, 14.1)
    data = data.sort_values("pct_MAOB_positive", ascending=False, kind="stable")
    top, step = 15.3, 4.15
    ax = axes(fig, 40, top, 136.5, step * len(data))
    ax.set(xlim=(0, 100), xticks=[0, 20, 40, 60, 80, 100], ylim=(len(data) - 0.5, -0.5), yticks=[])
    ax.grid(axis="x", lw=0.5, color=PALE)
    ax.set_axisbelow(True)
    for i, row in enumerate(data.itertuples(index=False)):
        y = top + step * (i + 0.5)
        text(fig, 2, y, row.patient, 6.7)
        text(fig, 35, y, f"{row.malignant_cells:,}", 6.6, "right")
        ax.barh(i, row.pct_MAOB_positive, height=0.64, color=PATIENTS[row.type][0], lw=0)
        ax.text(
            row.pct_MAOB_positive + 1.1,
            i,
            f"{row.pct_MAOB_positive:.1f}",
            ha="left",
            va="center",
            fontsize=6.45,
        )


def chromosome_panel(fig, data, j, top, rng):
    x = (2, 92)[j]
    title = ("IDH-wildtype glioblastoma (GSE131928)", "Oligodendroglioma (GSE70630)")[j]
    panel(fig, "BC"[j], title, x, top)
    score = ("chr7_minus_chr10", "mean_1p_19q")[j]
    event = ("gain7_loss10", "loss_1p19q")[j]
    groups = ["Reference (immune)", "Oligodendrocyte", "Malignant MAOB-", "Malignant MAOB+"]
    names = [
        "Immune\nreference",
        "Oligodendrocytes",
        r"$MAOB^{-}$" + "\nmalignant",
        r"$MAOB^{+}$" + "\nmalignant",
    ]
    cutoff = data.loc[data.group.eq(groups[0]), score].quantile((0.99, 0.01)[j])
    satisfied = data[score].lt(cutoff) if j else data[score].gt(cutoff)
    if not satisfied.eq(data[event]).all():
        raise ValueError("Chromosome score calls and reference quantile disagree")
    msg = ("Above the 99th percentile of immune cells", "Below the 1st percentile of immune cells")[j]
    text(fig, x + 49.2, top + 5.4, msg, 6.7, "center", True)
    rule(fig, top + 7.65, x + 12, x + 86)
    ax = axes(fig, x + 12, top + 18.6, 74, 47.2)
    ax.axhline(cutoff, color=INK, ls=(0, (3.5, 2.5)), lw=0.75, zorder=0)
    for i, (g, colour) in enumerate(zip(groups, [MYELOID, MAOA, GRAY, MAOB])):
        rows = data.loc[data.group.eq(g)]
        vals = rows[score].to_numpy()
        hits = int(rows[event].sum())
        total = len(vals)
        cx = x + 12 + 74 * (i + 0.5) / 4
        text(fig, cx, top + 10.6, f"{hits:,}/{total:,}", 6.55, "center")
        text(fig, cx, top + 14.4, f"{100 * hits / total:.1f}%", 6.9, "center", True)
        ax.scatter(
            i + rng.uniform(-0.33, 0.33, total),
            vals,
            s=1.45,
            c=colour,
            linewidths=0,
            alpha=0.16 if total > 1000 else 0.35,
            zorder=2,
            rasterized=True,
        )
        ax.boxplot(
            vals,
            positions=[i],
            widths=0.40,
            manage_ticks=False,
            patch_artist=True,
            whis=1.5,
            showcaps=True,
            showfliers=False,
            boxprops=dict(facecolor=mpl.colors.to_rgba(colour, 0.11), edgecolor=colour, lw=0.74),
            medianprops=dict(color=INK, lw=1.05),
            capprops=dict(color=colour, lw=0.65),
            whiskerprops=dict(color=colour, lw=0.65),
        )
    if j:
        ax.set(
            ylim=(-1, 0.25),
            yticks=[-1, -0.75, -0.5, -0.25, 0, 0.25],
            ylabel="Mean RNA score for 1p and 19q",
        )
    else:
        ax.set(ylim=(-1.65, 2.6), yticks=[-1, 0, 1, 2], ylabel="RNA score for chr7 − chr10")
    ax.set_xlim(-0.5, 3.5)
    ax.set_xticks(range(4), names, fontsize=6.3)
    ax.tick_params(axis="x", length=0, pad=4)


def dodge(values, counts):
    """Avoid collisions between circles. The y data are never displaced."""
    sizes = np.sqrt(counts)
    pos = np.zeros(len(values))
    done = []
    for j in np.argsort(-counts, kind="stable"):
        if done:
            candidates = np.linspace(-0.38, 0.38, 257)
            r = (sizes[j] + sizes[done]) / 2
            distance = (
                np.sqrt(
                    ((candidates[:, None] - pos[done]) / 0.129) ** 2
                    + ((values[j] - values[done]) / 2.75) ** 2
                )
                / r
            )
            clearance = distance.min(axis=1)
            avail = candidates[clearance >= 1.0]
            pos[j] = avail[np.argmin(abs(avail))] if avail.size else candidates[clearance.argmax()]
        done.append(j)
    return pos


def nominal(p):
    if p >= 0.001:
        return f"$P$ = {p:.3f}"
    base, exp = f"{p:.1e}".split("e")
    return rf"$P$ = {base} × 10$^{{{int(exp)}}}$"


def controls(fig, data, tests):
    panel(fig, "A", "Transcript detection in malignant cells by tumour", 2, 5.4)
    key(fig, 81, 4.6, WT, "GBM (20)", "o")
    key(fig, 102, 4.6, MUT, "A, astrocytoma (10)", "o")
    key(fig, 138, 4.6, CODEL, "O, oligodendroglioma (6)", "o")
    pvals = tests[tests["subset"].eq("control genes")].copy()
    pvals.index = pvals["variable"].str.split().str[0]
    for j, gene in enumerate(GENES):
        rows = data[data.gene.eq(gene)]
        x = 14.1 + j * 33.03
        width = 30.0
        text(fig, x + width / 2, 12, gene, 7.35, "center", True, fontstyle="italic")
        text(fig, x + width / 2, 16.6, nominal(pvals.loc[gene, "p"]), 6.55, "center")
        ax = axes(fig, x, 20, width, 53.6)
        ax.set(xlim=(-0.5, 2.5), ylim=(-6.0, 106), yticks=[0, 25, 50, 75, 100])
        ax.set_xticks(range(3), [g[2] for g in GROUPS])
        ax.tick_params(axis="x", pad=3.4, length=0)
        if j:
            ax.tick_params(axis="y", left=False, labelleft=False)
            ax.spines["left"].set_visible(False)
        else:
            ax.set_ylabel("Malignant cells with detectable RNA (%)")
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.60, color=PALE)
        for i, (group, colour, _, expected) in enumerate(GROUPS):
            rates = rows.loc[rows.group.eq(group), "pct_detected"].to_numpy()
            if len(rates) != expected:
                raise ValueError(f"Unexpected number of {group} tumours for {gene}")
            q1, median, q3 = np.percentile(rates, [25, 50, 75])
            values, counts = np.unique(rates, return_counts=True)
            ax.scatter(
                i + dodge(values, counts),
                values,
                s=10.5 * counts,
                c=colour,
                ec="white",
                lw=0.23,
                zorder=2,
            )
            ax.vlines(i, q1, q3, color=INK, lw=0.80, zorder=3)
            ax.hlines([q1, q3], i - 0.095, i + 0.095, color=INK, lw=0.73, zorder=3)
            ax.hlines(median, i - 0.24, i + 0.24, color="white", lw=1.8, zorder=4)
            ax.hlines(median, i - 0.24, i + 0.24, color=INK, lw=1.0, zorder=5)
    text(
        fig,
        14.1,
        82.3,
        "Circle area indicates the number of tumours with the same detection rate.",
        6.45,
    )
    text(
        fig,
        176.3,
        82.3,
        "Nominal $P$ values compare GBM with both IDH-mutant groups combined.",
        6.45,
        "right",
    )


def estimates(raw, table, selected):
    """Append the pooled, chromosome-filtered comparison from the original Table S2."""
    row = table.loc[
        (table["source"] == "cna_check_maob.R")
        & table["variable"].str.contains(
            "tumour type's defining copy-number event", regex=False, na=False
        )
    ]
    if len(row) != 1 or len(raw) != 8:
        raise ValueError("No unique pooled chromosome-score comparison or missing detection rows")
    row = row.iloc[0]
    wt = selected.group.eq("IDHwt")
    cols = selected.pct_MAOB_positive_defining_event
    if [int(wt.sum()), int((~wt).sum())] != [row.n_a, row.n_b] or not np.allclose(
        [cols[wt].median(), cols[~wt].median()], [row.value_a, row.value_b]
    ):
        raise ValueError("Tumours selected by chromosome score disagree with Table S2")
    med = np.median(cols[wt].to_numpy()[:, None] - cols[~wt].to_numpy())
    if abs(med - row.estimate) > 0.001:
        raise ValueError("Unexpected Hodges–Lehmann estimate for the selected cells")
    ext = {
        "analysis": "Chromosome score criteria",
        "analysis_full": "Apply chromosome score cut-offs in glioblastoma and oligodendroglioma, retain all marker-defined malignant cells in astrocytoma",
        "n_wt": int(row.n_a),
        "n_mut": int(row.n_b),
        "difference": row.estimate,
        "ci_low": row.ci_low,
        "ci_high": row.ci_high,
        "P": row.p,
    }
    result = pd.concat([raw, pd.DataFrame([ext])], ignore_index=True)
    return result.iloc[[0, 3, 4, 5, 6, 7, 8, 1, 2]].reset_index(drop=True)


def forest(fig, data):
    panel(fig, "B", r"Difference in $\mathbfit{MAOB}$ detection between IDH groups", 2, 92)
    text(fig, 2, 99.7, "Analysis", 6.6, bold=True)
    text(fig, 55.1, 99.7, "Tumours", 6.6, "center", True)
    text(fig, 55.1, 103.45, "wt / mut", 6.35, "center")
    text(fig, 100.3, 99.7, "IDH-wildtype minus IDH-mutant", 6.6, "center", True)
    text(fig, 100.3, 103.45, "Percentage points", 6.35, "center")
    text(fig, 156.5, 99.7, "Shift (95% CI)", 6.6, "center", True)
    rule(fig, 106)
    labels = [
        "Primary analysis (TPM > 0)",
        "Detection at TPM > 10",
        "Adjusted for sequencing depth",
        "Matched for sequencing depth",
        "Upper tertile of astrocytic score",
        "Ambiguous cells excluded",
        "Chromosome score criteria",
        "GBM vs astrocytoma only",
        "GBM vs oligodendroglioma only",
    ]
    ys = np.arange(len(labels)) * 6.25 + 110.0
    ys[1:] += 1.8
    ys[7:] += 1.8
    for i in (1, 7):
        rule(fig, (ys[i - 1] + ys[i]) / 2)
    ax = axes(fig, 67.5, 106.55, 65.6, ys[-1] + 3.9 - 106.55)
    ax.set(
        xlim=(-1.8, 35), ylim=(ys[-1] + 3.9, 106.55), xticks=[0, 5, 10, 15, 20, 25, 30, 35], yticks=[]
    )
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", lw=0.58, color=PALE, zorder=0)
    ax.axvline(0, color=GRAY, lw=0.68, ls=(0, (2.5, 2)), zorder=1)
    for i, rec in enumerate(data.itertuples(index=False)):
        y = ys[i]
        text(fig, 2, y, labels[i], 6.65, bold=i == 0)
        text(fig, 55.1, y, f"{rec.n_wt} / {rec.n_mut}", 6.65, "center", i == 0)
        clr = MAOB if i == 0 else INK
        ax.hlines(y, rec.ci_low, rec.ci_high, color=clr, lw=1.08 if i == 0 else 0.88, zorder=2)
        ax.scatter(rec.difference, y, s=25 if i == 0 else 16, marker="s", color=clr, lw=0, zorder=3)
        text(
            fig,
            156.5,
            y,
            f"{rec.difference:.1f} ({rec.ci_low:.1f}–{rec.ci_high:.1f})",
            6.65,
            "center",
            i == 0,
        )


def build(source: Path, dest: Path):
    """Render five publication panels and their underlying tabular data."""
    source, dest = Path(source), Path(dest)
    src = source / "source_data" / "csv"
    charts = dest / "figures"
    out = dest / "source_data" / "csv"
    if src.resolve() == out.resolve():
        raise ValueError("Analysis-stage and final CSV directories must differ")
    out.mkdir(exist_ok=True, parents=True)
    charts.mkdir(exist_ok=True, parents=True)
    data = {}
    for old, new in [("S2A", "S1A"), ("S7A", "S1B"), ("S7B", "S1C"), ("S3C", "S2A")]:
        fname = src / f"Figure{old}.csv"
        shutil.copyfile(fname, out / f"Figure{new}.csv")
        data[new] = pd.read_csv(fname)
    tests = pd.read_csv(source / "tables" / "TableS2.csv", float_precision="round_trip")
    data["S2B"] = estimates(
        pd.read_csv(src / "FigureS5B.csv", float_precision="round_trip"),
        tests,
        pd.read_csv(src / "FigureS7D.csv"),
    )
    data["S2B"].to_csv(out / "FigureS2B.csv", index=False, float_format="%.15g")
    fig = canvas(170)
    patient_rates(fig, data["S1A"])
    rng = np.random.default_rng(147)
    for j, tag in enumerate(("S1B", "S1C")):
        chromosome_panel(fig, data[tag], j, 92, rng)
    write_pdf(fig, charts, "S1")
    fig = canvas(175)
    controls(fig, data["S2A"], tests)
    forest(fig, data["S2B"])
    write_pdf(fig, charts, "S2")


if __name__ == "__main__":
    import argparse

    runner = argparse.ArgumentParser(description=__doc__)
    runner.add_argument("source", type=Path)
    runner.add_argument("dest", type=Path)
    args = runner.parse_args()
    build(args.source, args.dest)
