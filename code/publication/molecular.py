"""RNA and protein by IDH status, Figure 3."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import CODEL, GRAY, INK, LIGHT, MUT, ROOT, WT, axes, canvas, mpl, np, panel, pd, read, save
from matplotlib.lines import Line2D

GROUP = ["IDHwt", "IDHmut-non-codel", "IDHmut-codel"]
LABEL = ["IDH-wt", "IDH-mut non-codel", "IDH-mut codel"]
COL = [WT, MUT, CODEL]
YV = r"$\it{MAOB}$ expression (VST)"
YP = r"$\it{MAOB}^{+}$ malignant cells (%)"
PANEL_TESTS = pd.read_csv(ROOT / "tables" / "TableS2.csv")


def stat(**fields):
    """Look up a single precomputed test. Fail if the key is ambiguous."""
    t = PANEL_TESTS
    for k, v in fields.items():
        t = t[t[k] == v]
    assert len(t) == 1, fields
    return t.iloc[0]


def stm(panel_id, pattern):
    return stat_from_filter(panel_id, pattern).p_holm


def stat_from_filter(panel_id, pattern):
    t = PANEL_TESTS
    d = t[
        t.source.str.contains("Figure " + panel_id, regex=False, na=False)
        & t.variable.str.contains(pattern, regex=False, na=False)
    ]
    assert len(d) == 1, (panel_id, pattern)
    return d.iloc[0]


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


def subtype_key(f, x, y):
    for k, dx in enumerate([0, 13, 37]):
        key(f, x + dx, y, LABEL[k], COL[k])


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


def figure3():
    f = canvas(199)
    for x, letter, headline in [
        (2, "A", "TCGA gliomas"),
        (64, "B", "GLASS excluding TCGA"),
        (126, "C", "CPTAC glioblastoma"),
    ]:
        panel(f, letter, headline, x, 5.5)
    a = primary(
        f, read("3A"), (13, 10, 46.5, 38), "MAOB", "idh_1p19q", YV, (4, 22.4), [4, 8, 12, 16], True
    )
    b = primary(
        f,
        read("3B"),
        (75, 10, 46.5, 38),
        "MAOB",
        "idh_1p19q",
        r"$\it{MAOB}$, log$_2$(TPM + 1)",
        (-0.5, 13.6),
        [0, 3, 6, 9],
    )
    for plot, cohort, levels in [(a, "TCGA", (17.0, 19.35, 21.2)), (b, "GLASS", (9.6, 11.45, 12.9))]:
        for (i, j), y in zip([(0, 1), (1, 2), (0, 2)], levels):
            t = stat(
                cohort=cohort,
                variable="MAOB",
                subset="IDH / 1p19q groups",
                group_a=GROUP[i],
                group_b=GROUP[j],
            )
            bracket(plot, i, j, y, t.p_holm)
    c = primary(
        f,
        read("3C"),
        (137, 10, 40, 38),
        "MAOB_protein",
        "idh",
        r"MAO-B protein, log$_2$ ratio",
        (-2.2, 3.5),
        [-2, -1, 0, 1, 2, 3],
        two=True,
    )
    bracket(c, 0, 1, 2.96, stat(cohort="CPTAC", variable="MAOB_protein", subset="all tumours").p)

    panel(f, "D", "Tumour purity in TCGA", 2, 64)
    panel(f, "E", r"Fixed $\mathbfit{MAOB}$ copy number in TCGA", 90, 64)
    d = axes(f, 13, 70.5, 69, 41.5)
    df = read("3D")
    d.set(xlim=(0, 1.03), ylim=(4, 17), yticks=[4, 8, 12, 16], xticks=np.arange(0, 1.1, 0.2))
    d.set_xlabel("Tumour purity (CPE)")
    d.set_ylabel(YV)
    for k, g in enumerate(GROUP):
        sub = df[df.idh_1p19q == g]
        d.scatter(sub.purity, sub.MAOB, s=4, alpha=0.55, edgecolors="none", color=COL[k])
        xx = np.array([sub.purity.min(), sub.purity.max()])
        yy = np.polyval(np.polyfit(sub.purity, sub.MAOB, 1), xx)
        d.plot(xx, yy, lw=1.25, color=COL[k], zorder=3)
        rho = sub.purity.rank().corr(sub.MAOB.rank())
        key(f, 16, 95.5 + 4 * k, LABEL[k], COL[k])
        note(f, 42, 95.5 + 4 * k, f"ρ = {rho:.2f}".replace("-", "−"))
    e = axes(f, 101, 70.5, 76, 41.5)
    clean(e, YV, (4, 20), [4, 8, 12, 16])
    e.set_xlim(-0.52, 5.92)
    e.axvline(2.7, color=LIGHT, lw=0.55)
    df = read("3E")
    xpos, ntext = [], []
    for j, sex in enumerate(["Male", "Female"]):
        base = j * 3.4
        for k, g in enumerate(GROUP):
            v = df.loc[(df.sex == sex.lower()) & (df.idh_1p19q == g), "MAOB"]
            distribution(e, base + k, v, COL[k], True, 0.63)
            xpos.append(base + k)
            ntext.append(f"n = {len(v)}")
        bracket(e, base, base + 2, 18.18, stm("3E", sex), combined=True)
        e.text(
            base + 1,
            -0.16,
            ["Male, 1 copy", "Female, 2 copies"][j],
            transform=e.get_xaxis_transform(),
            ha="center",
            va="center",
            fontsize=7,
            weight="bold",
        )
    e.set_xticks(xpos, ntext, fontsize=6.3)
    panel(f, "F", r"$\mathbfit{MAOB}$ difference by cohort and model", 2, 129)
    key(f, 109, 128.1, "Hodges–Lehmann shift", INK, "D", False)
    key(f, 144, 128.1, "Linear model", INK, "s")
    data = read("3F")
    a = forest(f, 72, 137.7, 38, 190.2, (-0.2, 5), range(6))
    for x, s, ha in [
        (2, "Cohort and unit", "left"),
        (32, "Model or subset", "left"),
        (91, "IDH-wt − IDH-mut", "center"),
        (114, "Difference (95% CI)", "left"),
        (149, "n, wt/mut", "center"),
        (169, "P", "center"),
    ]:
        note(f, x, 134.9, s, 6.6, ha, True)
    rule(f, 2, 178, 137.2)
    # The units of the CPTAC rows differ and are printed for each measurement.
    for i, r in data.iterrows():
        y = 140.2 + i * 4.4 + 2 * (i >= 7) + 2 * (i >= 9)
        if i in [7, 9]:
            rule(f, 2, 178, y - 3.2)
        if i in [0, 7, 9]:
            note(f, 2, y, r.cohort_units.split(",")[0], 6.6, bold=True)
        if i in [1, 8]:
            note(f, 2, y, "VST units" if i == 1 else r"log$_2$(TPM + 1)", color=GRAY)
        lab = r.model.replace("2-3", "2–3")
        if i == 9:
            lab = r"mRNA, log$_2$(FPKM-UQ + 1)"
        if i == 10:
            lab = r"Protein, log$_2$ ratio"
        note(f, 32, y, lab)
        hl = r.estimator.startswith("Hodges")
        interval(a, y, r.estimate, r.ci_low, r.ci_high, shape="D" if hl else "s", filled=not hl)
        note(f, 114, y, ci(r.estimate, r.ci_low, r.ci_high))
        note(f, 149, y, r.n_wt_mut, ha="center")
        note(f, 169, y, valp(r.p), ha="center")
    save(f, "3")


if __name__ == "__main__":
    figure3()
