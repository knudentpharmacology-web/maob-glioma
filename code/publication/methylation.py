"""IDH status and promoter methylation, Figures 4 and S6."""

from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from style import WT, MUT, CODEL, INK, LIGHT, GRAY, MAOB
from style import mpl, plt, canvas, axes, panel
from matplotlib.lines import Line2D

GROUP = ["IDHwt", "IDHmut-non-codel", "IDHmut-codel"]
LABEL = ["IDH-wt", "IDH-mut non-codel", "IDH-mut codel"]
COL = [WT, MUT, CODEL]
YV = r"$\it{MAOB}$ expression (VST)"
YP = r"$\it{MAOB}^{+}$ malignant cells (%)"


def valp(v, with_p=False):
    if v < 0.001:
        m, e = f"{v:.1e}".split("e")
        txt = rf"{m} × 10$^{{{int(e)}}}$"
    else:
        txt = f"{v:.2g}"
    return (r"$P$ = " if with_p else "") + txt


def ci(v, low, high, dec=2):
    return f"{v:.{dec}f} ({low:.{dec}f}, {high:.{dec}f})".replace("-", "−")


def note(f, x, y, s, size=6.5, ha="left", bold=False, color=INK, **kwargs):
    w, h = f.get_size_inches() * 25.4
    return f.text(
        x / w,
        1 - y / h,
        str(s),
        fontsize=size,
        ha=ha,
        va="center",
        color=color,
        fontweight="bold" if bold else "normal",
        **kwargs,
    )


def rule(f, x, x2, y, lw=0.5):
    w, h = f.get_size_inches() * 25.4
    f.add_artist(
        Line2D([x / w, x2 / w], [1 - y / h] * 2, transform=f.transFigure, lw=lw, color=LIGHT, zorder=0)
    )


def key(f, x, y, text, color, marker="o", filled=True, size=6.4):
    w, h = f.get_size_inches() * 25.4
    f.add_artist(
        Line2D(
            [x / w],
            [1 - y / h],
            transform=f.transFigure,
            marker=marker,
            ms=3.6,
            mec=color,
            mew=0.7,
            mfc=color if filled else "white",
            ls="none",
        )
    )
    note(f, x + 2.0, y, text, size)


def clean(a, ylabel=None, ylim=None, yticks=None):
    if ylim is not None:
        a.set_ylim(*ylim)
    if yticks is not None:
        a.set_yticks(yticks)
    if ylabel:
        a.set_ylabel(ylabel, labelpad=3.2)
    a.tick_params(axis="x", length=0, pad=2.5)


def dot_offsets(v, spread):
    """Deterministic near-neighbour jitter, altering only horizontal positions."""
    pos = np.empty(len(v))
    pos[np.argsort(v, kind="stable")] = (
        (((np.arange(len(v)) + 1) * 0.61803398875) % 1 - 0.5) * spread * 2
    )
    return pos - pos.mean()


def distribution(a, x, v, col, box, width=0.53):
    v = np.asarray(v, float)
    assert len(v) > 0 and np.all(np.isfinite(v))
    if box:
        a.boxplot(
            v,
            positions=[x],
            widths=[width],
            manage_ticks=False,
            showfliers=False,
            patch_artist=True,
            whis=1.5,
            boxprops=dict(facecolor=mpl.colors.to_rgba(col, 0.17), edgecolor=col, lw=0.8),
            whiskerprops=dict(color=col, lw=0.65),
            capprops=dict(color=col, lw=0.65),
            medianprops=dict(color=INK, lw=1.05, zorder=5),
        )
        a.scatter(
            x + dot_offsets(v, width * 0.46),
            v,
            s=2.2 if len(v) > 100 else 3.1,
            color=col,
            alpha=0.44 if len(v) > 100 else 0.60,
            edgecolors="none",
            zorder=3,
        )
    else:
        spread = width * (0.44 if len(v) > 4 else 0.22)
        a.scatter(
            x - 0.132 + dot_offsets(v, spread),
            v,
            s=9 if len(v) > 30 else 12,
            facecolor=col,
            alpha=0.83,
            edgecolor="white",
            linewidth=0.3,
            zorder=3,
        )
        q1, mid, q3 = np.quantile(v, [0.25, 0.5, 0.75])
        x += 0.245
        a.vlines(x, q1, q3, color=INK, lw=0.75, zorder=4)
        a.hlines([q1, q3], x - width * 0.115, x + width * 0.115, color=INK, lw=0.75, zorder=4)
        a.hlines(mid, x - width * 0.212, x + width * 0.212, color=INK, lw=1.3, zorder=4)


def bracket(a, l, r, y, p, combined=False):
    """Height and vertical clearances in physical units, shared by all panels."""
    span = np.ptp(a.get_ylim())
    dy = span / (a.get_position().height * a.figure.get_size_inches()[1] * 25.4)
    right = r if not combined else r - 0.5
    if combined:
        a.plot(
            [r - 1, r - 1, r, r],
            y + np.array([-1.8, -1, -1, -1.8]) * dy,
            lw=0.55,
            color=INK,
            clip_on=False,
        )
    a.plot(
        [l, l, right, right], y + np.array([-1.0, 0, 0, -1.0]) * dy, lw=0.55, color=INK, clip_on=False
    )
    a.text(
        (l + right) / 2,
        y + 0.52 * dy,
        valp(p, True),
        va="bottom",
        ha="center",
        fontsize=6.4,
        clip_on=False,
    )


def primary(f, data, xywh, field, group, ylabel, ylim, yticks, box=False, two=False):
    a = axes(f, *xywh)
    clean(a, ylabel, ylim, yticks)
    order = GROUP[:2] if two else GROUP
    a.set_xlim(-0.55, len(order) - 0.45)
    labs = ["IDH-wt", "IDH1 R132H"] if two else ["IDH-wt", "IDH-mut\nnon-codel", "IDH-mut\ncodel"]
    labels = []
    for i, g in enumerate(order):
        v = data.loc[data[group] == g, field]
        distribution(a, i, v, COL[i], box, 0.56)
        labels.append(labs[i] + f"\n(n = {len(v)})")
    a.set_xticks(range(len(order)), labels)
    return a


def forest(f, x, top, width, bot, limits, ticks):
    a = axes(f, x, top, width, bot - top)
    a.set_xlim(*limits)
    a.set_ylim(bot, top)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.axvline(0, color=GRAY, ls=(0, (2, 2)), lw=0.65, zorder=1)
    a.set_xticks(ticks)
    return a


def interval(a, y, v, low=None, high=None, color=INK, shape="s", filled=True, ms=3.5):
    if low is not None:
        a.hlines(y, low, high, color=color, lw=0.9, zorder=2)
    a.plot(
        v,
        y,
        marker=shape,
        mec=color,
        mew=0.75,
        mfc=color if filled else "white",
        ms=ms,
        zorder=3,
        ls="none",
    )


def save_to(f, dest, ident):
    for artist in f.findobj(match=mpl.text.Text):
        artist.set_color("#000000")
        artist.set_alpha(1.0)
    f.savefig(
        dest / "figures" / f"Figure{ident}.pdf",
        dpi=600,
        metadata={
            "Title": f"Glioma and MAOB | Figure {ident}",
            "Creator": "MAOB study | Publication figures",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(f)


def figure4(source, dest, estimates):
    # Keep the original distributions, medians and tests for panels A–D.
    source_tests = pd.read_csv(source / "tables" / "TableS2.csv")

    def read(name):
        return pd.read_csv(source / "source_data" / "csv" / f"Figure{name}.csv")

    def stat(**filters):
        t = source_tests
        for k, v in filters.items():
            t = t[t[k] == v]
        if len(t) != 1:
            raise ValueError(f"Ambiguous test {filters}")
        return t.iloc[0]

    def stm(ident, pattern):
        t = source_tests
        d = t[
            t.source.str.contains("Figure " + ident, regex=False, na=False)
            & t.variable.str.contains(pattern, regex=False, na=False)
        ]
        if len(d) != 1:
            raise ValueError(f"Ambiguous comparison {ident}, {pattern}")
        return d.iloc[0].p_holm

    f = canvas(199)
    panel(f, "A", "Detection per tumour", 2, 5.5)
    panel(f, "B", "Detection by astrocytic score", 76, 5.5)
    a = primary(
        f,
        read("4A"),
        (14, 10.5, 56, 43.5),
        "pct_MAOB_positive",
        "group",
        YP,
        (-5, 111),
        [0, 25, 50, 75, 100],
    )
    for i, disease in enumerate(["astrocytoma", "oligodendroglioma"]):
        p = stat(analysis="wt vs " + disease + " only").p_holm
        bracket(a, 0, i + 1, [85, 100][i], p)
    b = axes(f, 89, 10.5, 88, 43.5)
    b.set(
        xlim=(-0.2, 2.2),
        ylim=(-5, 111),
        yticks=[0, 25, 50, 75, 100],
        ylabel=YP,
        xlabel="Astrocytic score tertile",
    )
    levels = ["Low", "Middle", "High"]
    b.set_xticks([0, 1, 2], levels)
    df = read("4B")
    for k, g in enumerate(GROUP):
        sub = df[df.group == g].pivot(
            index="tumour", columns="astrocytic_tertile", values="pct_MAOB_positive"
        )[levels]
        x = np.arange(3) + (k - 1) * 0.061
        for _, row in sub.iterrows():
            ok = row.notna()
            b.plot(
                x[ok],
                row[ok],
                lw=0.50,
                alpha=0.36,
                color=COL[k],
                marker="o" if ok.sum() == 1 else None,
                ms=1.7,
            )
        b.plot(
            x, sub.median(), lw=1.45, ms=4.6, marker="o", color=COL[k], mec="white", mew=0.55, zorder=4
        )
        key(f, 92, 20 + 4.1 * k, LABEL[k], COL[k])
    t = stat(analysis="top astrocytic-score tertile only")
    note(f, 91.5, 12.8, "High tertile, IDH-wt vs IDH-mut", 6.6, bold=True)
    note(f, 91.5, 16.2, f"{int(t.n_a)} vs {int(t.n_b)} tumours, " + valp(t.p, True))

    panel(f, "C", "Gene methylation in CPTAC", 2, 70)
    panel(f, "D", "Promoter methylation in TCGA", 76, 70)
    for ident, x, w, ng, group, field, ylabel in [
        ("4C", 14, 56, 2, "idh", "MAOB_methylation_beta", r"$\it{MAOB}$ methylation (β)"),
        (
            "4D",
            89,
            88,
            3,
            "idh_1p19q",
            "MAOB_promoter_methylation_beta",
            r"$\it{MAOB}$ promoter methylation (β)",
        ),
    ]:
        df = read(ident)
        a = axes(f, x, 79, w, 46)
        clean(a, ylabel, (0, 1.225), np.arange(5) / 4)
        a.set_xlim(-0.55, 2 * ng - 0.05)
        a.axvline(ng - 0.3, color=LIGHT, lw=0.55)
        xpos, labels = [], []
        for j, sex in enumerate(["Male", "Female"]):
            base = j * (ng + 0.4)
            a.text(
                base + (ng - 1) * 0.5,
                1.067,
                sex,
                transform=a.get_xaxis_transform(),
                ha="center",
                fontsize=7,
                weight="bold",
                va="center",
            )
            for k, g in enumerate(GROUP[:ng]):
                v = df.loc[(df.sex == sex) & (df[group] == g), field]
                distribution(a, base + k, v, COL[k], ng == 3, 0.62)
                xpos.append(base + k)
                name = (
                    ["IDH-wt", "IDH1 R132H"][k]
                    if ng == 2
                    else ["IDH-wt", "IDH-mut\nnon-codel", "IDH-mut\ncodel"][k]
                )
                labels.append(name + f"\n(n = {len(v)})")
            if ng == 2 and j == 0:
                bracket(a, 0, 1, 1.036, stat(cohort="CPTAC", variable="MAOB_meth", subset="male").p)
            if ng == 3:
                for i in [1, 2]:
                    p = stm("4D", sex + ", IDH-wt vs " + GROUP[i])
                    bracket(a, base, base + i, [0.987, 1.134][i - 1], p)
        a.set_xticks(xpos, labels, fontsize=6.3)

    panel(f, "E", "Promoter methylation and expression in TCGA", 2, 142)
    key(f, 118, 141, "Purity and grade", INK, "s", True, 6.6)
    key(f, 150, 141, "Purity only", INK, "s", False, 6.6)
    a = forest(f, 51, 150.5, 55, 188, (-1, 0.5), [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5])
    a.set_xlabel("Partial Spearman ρ")
    for x, txt, align in [
        (2, "Molecular subtype", "left"),
        (29, "Sex", "left"),
        (44, "n", "center"),
        (78.5, "Methylation vs expression", "center"),
        (111, "Adjusted ρ (95% CI)", "left"),
        (163, "Holm-adjusted $P$", "center"),
    ]:
        note(f, x, 147.9, txt, 6.6, align, True)
    rule(f, 2, 178, 150.3)
    for i, (g, sex) in enumerate(ORDER):
        row = estimates.loc[(g, sex)]
        y = 153.7 + 6.22 * i
        if i in (2, 4):
            rule(f, 2, 178, y - 3.11)
        note(f, 2, y, LABEL[i // 2], 6.6)
        note(f, 29, y, sex.title(), 6.6)
        note(f, 44, y, int(row.n), 6.6, ha="center")
        interval(a, y - 1.0, row.partial_rho_purity_grade, row.ci_low, row.ci_high, ms=3.6)
        interval(a, y + 1.0, row.partial_rho_purity, filled=False, ms=3.35)
        note(f, 111, y, ci(row.partial_rho_purity_grade, row.ci_low, row.ci_high), 6.6)
        note(f, 163, y, valp(row.p_holm), 6.6, ha="center")
    save_to(f, dest, "4")


ORDER = [(g, s) for g in GROUP for s in ("male", "female")]


def figure_s6(dest, points, sensitivity):
    f = canvas(153)
    panel(f, "A", "Promoter methylation and expression in TCGA", 2, 5.5)
    for x, label, col in zip([101, 116, 150], LABEL, COL):
        key(f, x, 4.6, label, col, size=6.7)
    for j, sex in enumerate(["Male", "Female"]):
        left = 14.5 + j * 84.5
        a = axes(f, left, 16, 77.5, 56.8)
        a.set(
            xlim=(0, 1),
            ylim=(4, 17),
            yticks=[4, 6, 8, 10, 12, 14, 16],
            xticks=[0, 0.2, 0.4, 0.6, 0.8, 1],
            xticklabels=["0", "0.2", "0.4", "0.6", "0.8", "1.0"],
        )
        if j == 0:
            a.set_ylabel(YV)
        else:
            a.tick_params(labelleft=False)
        for k, g in enumerate(GROUP):
            subset = points[(points.sex == sex) & (points.idh_1p19q == g)]
            a.scatter(
                subset.MAOB_promoter_methylation_beta,
                subset.MAOB,
                s=10,
                color=COL[k],
                alpha=0.8,
                edgecolors="white",
                linewidths=0.23,
            )
        n = int((points.sex == sex).sum())
        note(f, left + 38.75, 12, f"{sex} (n = {n})", 7.2, ha="center", bold=True)
    note(f, 95.5, 81.7, r"$\it{MAOB}$ promoter methylation (β)", 7, ha="center")

    panel(f, "B", "Adjustment for background methylation", 2, 91)
    key(f, 104, 90, "Purity and grade", INK, "s", True, 6.6)
    key(f, 134, 90, "Plus background methylation", MAOB, "o", True, 6.6)
    for x, txt, align in [
        (2, "Molecular subtype", "left"),
        (29, "Sex", "left"),
        (44, "n", "center"),
        (84, "Methylation vs expression", "center"),
        (132, "Purity and grade", "center"),
        (163, "Plus background", "center"),
    ]:
        note(f, x, 97.6, txt, 6.7, align, True)
    rule(f, 2, 178, 100.15)
    a = forest(f, 51, 100.5, 66, 142, (-1, 0.5), [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5])
    a.set_xlabel("Partial Spearman ρ")
    for i, (g, sex) in enumerate(ORDER):
        row = sensitivity.loc[(g, sex, "all")]
        plus = sensitivity.loc[(g, sex, "background_adjusted")]
        y = 103.9 + i * 6.92
        if i in (2, 4):
            rule(f, 2, 178, y - 3.46)
        note(f, 2, y, LABEL[i // 2], 6.8)
        note(f, 29, y, sex.title(), 6.8)
        note(f, 44, y, int(row.n), 6.8, ha="center")
        ab = (row.partial_spearman_rho, plus.partial_spearman_rho)
        a.plot(ab, [y - 1, y + 1], color=GRAY, lw=0.65, zorder=1)
        interval(a, y - 1, ab[0], ms=3.8)
        interval(a, y + 1, ab[1], shape="o", color=MAOB, ms=4.3)
        for x, v in zip([132, 163], ab):
            note(f, x, y, f"{v:.3f}".replace("-", "−"), 6.9, ha="center")
    save_to(f, dest, "S6")


def build(source: Path, dest: Path):
    """Transfer the original data without rounding and draw the revised panels."""
    source, dest = Path(source), Path(dest)
    src = source / "source_data" / "csv"
    csv = dest / "source_data" / "csv"
    if src.resolve() == csv.resolve():
        raise ValueError("Keep the analytical exports and publication files separate.")
    csv.mkdir(parents=True, exist_ok=True)
    (dest / "figures").mkdir(parents=True, exist_ok=True)
    series = {"4A": "4A", "4B": "4B", "4C": "4C", "4D": "4D", "4E": "S5E", "S6A": "S5D", "S6B": "S8B"}
    for name, original in series.items():
        shutil.copyfile(src / f"Figure{original}.csv", csv / f"Figure{name}.csv")
    estimates = pd.read_csv(csv / "Figure4E.csv").set_index(["subtype", "sex"]).sort_index()
    scatter = pd.read_csv(csv / "FigureS6A.csv")
    sensitivity = pd.read_csv(csv / "FigureS6B.csv").set_index(["idh", "sex", "analysis"]).sort_index()
    if (
        len(scatter) != 587
        or scatter.patient.nunique() != 587
        or estimates.n.sum() != 582
        or len(estimates) != 6
        or len(sensitivity) != 12
    ):
        raise ValueError("Unexpected denominator in methylation panels.")
    for g, sex in ORDER:
        test = estimates.loc[(g, sex)]
        base = sensitivity.loc[(g, sex, "all")]
        adj = sensitivity.loc[(g, sex, "background_adjusted")]
        if (
            base.n != test.n
            or adj.n != test.n
            or not np.isclose(
                base.partial_spearman_rho, test.partial_rho_purity_grade, atol=1.0e-10, rtol=0
            )
        ):
            raise ValueError(f"Inconsistent 4E and S6B estimates for {g}, {sex}.")
    figure4(source, dest, estimates)
    figure_s6(dest, scatter, sensitivity)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    build(args.source, args.dest)
