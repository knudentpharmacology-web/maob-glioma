"""Survival and grade, Figure 5."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import GRAY, INK, LIGHT, MAOA, MAOB, MUT, WT, axes, canvas, mpl, np, panel, read, save
from scipy.stats import chi2
from matplotlib.lines import Line2D


def label(fig, x, y, s, size=6.6, ha="center", color=INK, bold=False, **kw):
    fig.text(
        x / 180,
        1 - y / (fig.get_figheight() * 25.4),
        s,
        fontsize=size,
        ha=ha,
        va="center",
        color=color,
        fontweight="bold" if bold else "normal",
        **kw,
    )


def rule(fig, y, start=2, end=178):
    y = 1 - y / (fig.get_figheight() * 25.4)
    fig.add_artist(
        Line2D([start / 180, end / 180], [y, y], transform=fig.transFigure, linewidth=0.55, color=LIGHT)
    )


def pval(p):
    if p < 0.001:
        mantissa, power = f"{p:.1e}".split("e")
        return f"{mantissa} × 10$^{{{int(power)}}}$"
    if p < 0.05:
        return f"{p:.4f}"
    return f"{p:.3f}"


def forest(fig):
    d = read("5A")
    title = r"Overall survival per standard deviation of $\mathbfit{MAOB}$ expression"
    blocks = ["TCGA", "GLASS"]
    names = [
        "Unadjusted",
        "Adjusted for IDH/1p/19q",
        "IDH/1p/19q, age, grade and sex",
        "IDH/1p/19q strata + age, grade and sex",
        "IDH-wt only, age, grade and sex",
    ] * 2
    step, gap, xmin, xmax = 4.0, 5.7, 0.47, 2.23
    panel(fig, "A", title)
    d["display"] = names
    for x, s in [
        (2, "Population and adjustment"),
        (64, "Events / n"),
        (95.5, "HR per SD"),
        (131.5, "HR (95% CI)"),
        (155.5, "Cox $P$"),
        (171.5, "PH $P$"),
    ]:
        label(fig, x, 10.8, s, ha="left" if x == 2 else "center", bold=True)
    rule(fig, 13.3)
    bottom = 16.2 + (len(blocks) - 1) * gap + len(d) * step + 0.60 * step
    ax = axes(fig, 74, 13.5, 43, bottom - 13.5)
    ax.set(xscale="log", xlim=(xmin, xmax), ylim=(bottom, 13.5), yticks=[])
    ax.set_xticks([0.5, 0.75, 1, 1.5, 2], ["0.5", "0.75", "1", "1.5", "2"])
    ax.minorticks_off()
    ax.spines["left"].set_visible(False)
    y = 16.2
    for j, ((_, rows), heading) in enumerate(zip(d.groupby("block", sort=False), blocks)):
        if j:
            rule(fig, y - gap / 2)
        color = MAOA if "MAOA" in heading else MAOB
        heading = heading.replace("MAOB", r"$\mathbfit{MAOB}$").replace("MAOA", r"$\mathbfit{MAOA}$")
        label(fig, 2, y, heading, size=7, ha="left", bold=True, color=color)
        ax.vlines(
            1,
            y + 0.53 * step,
            y + (len(rows) + 0.45) * step,
            color=GRAY,
            lw=0.65,
            linestyles=(0, (2, 2)),
        )
        for r in rows.itertuples():
            y += step
            label(fig, 4, y, r.display, ha="left")
            label(fig, 64, y, f"{r.events} / {r.n}")
            ax.plot([r.ci_low, r.ci_high], [y, y], color=INK, lw=0.9, solid_capstyle="butt")
            ax.scatter(
                r.HR_per_SD, y, s=r.events * 0.17, marker="s", color=color, linewidths=0, zorder=3
            )
            label(fig, 131.5, y, f"{r.HR_per_SD:.2f} ({r.ci_low:.2f}–{r.ci_high:.2f})")
            label(fig, 155.5, y, pval(r.p))
            label(fig, 171.5, y, pval(r.ph_test_p), bold=r.ph_test_p < 0.05)
        y += gap
    label(
        fig,
        2,
        bottom + 3.2,
        "PH test for the gene term (bold if $P$ < 0.05).",
        size=6.2,
        ha="left",
        color=GRAY,
    )
    label(
        fig,
        178,
        bottom + 3.2,
        "Square area is proportional to the number of events.",
        size=6.2,
        ha="right",
        color=GRAY,
    )
    return bottom + 3.2


def logrank(d):
    """Two-sided log-rank test with hypergeometric variance at tied events."""
    observed_minus_expected, variance = 0.0, 0.0
    high = d.MAOB_group.eq("High").to_numpy()
    duration, event = d.os_months.to_numpy(), d.os_event.to_numpy().astype(bool)
    for t in np.unique(duration[event]):
        at_risk, died = duration >= t, (duration == t) & event
        n, k = at_risk.sum(), died.sum()
        fraction = (at_risk & high).sum() / n
        observed_minus_expected += (died & high).sum() - k * fraction
        if n > 1:
            variance += k * fraction * (1 - fraction) * (n - k) / (n - 1)
    return chi2.sf(observed_minus_expected**2 / variance, 1)


def km(fig, d, x, y, w, h, end):
    """Plot full observed follow-up. Align risk counts with the axis in data space."""
    assert d.patient.is_unique and d.os_months.min() > 0
    assert (d.MAOB.gt(d.MAOB.median()) == d.MAOB_group.eq("High")).all()
    assert end >= d.os_months.max()
    ticks = np.arange(0, end + 1, 24)
    ax = axes(fig, x, y, w, h)
    ax.set(
        xlim=(0, end),
        ylim=(-0.015, 1.025),
        ylabel="Overall survival",
        xlabel="Time (months)",
        xticks=ticks,
        yticks=np.arange(5) * 0.25,
    )
    ax.set_yticklabels(["0", "0.25", "0.50", "0.75", "1"])
    for j, (group, color) in enumerate([("High", MAOB), ("Low", INK)]):
        g = d.loc[d.MAOB_group == group]
        counts = g.groupby("os_months").os_event.agg(["sum", "size"])
        times = counts.index.to_numpy()
        risk = len(g) - (counts["size"].cumsum() - counts["size"])
        prob = (1 - counts["sum"] / risk).cumprod().to_numpy()
        cens = (counts["size"] > counts["sum"]).to_numpy()
        ax.step(
            np.r_[0, times],
            np.r_[1, prob],
            where="post",
            label=group,
            color=color,
            lw=1.10,
            ls="solid" if group == "High" else (0, (3.8, 1.55)),
        )
        ax.plot(times[cens], prob[cens], ls="none", marker="+", mew=0.48, ms=2.8, color=color)
        row = y + h + 11.65 + 3.65 * j
        label(fig, x - 4.0, row, group, ha="right", size=6.35, color=color, bold=True)
        for t in ticks:
            count = int((g.os_months >= t).sum())
            label(fig, x + w * t / end, row, str(count), size=6.35, color=color)
    label(fig, x - 12.2, y + h + 7.65, "At risk", size=6.4, bold=True, ha="left")
    ax.legend(
        loc="upper right",
        title=r"$\it{MAOB}$",
        title_fontsize=6.6,
        handlelength=1.95,
        borderpad=0.35,
        handletextpad=0.55,
        labelspacing=0.29,
    )
    label(fig, x, y - 3.6, f"Log-rank $P$ = {pval(logrank(d))}", size=6.5, ha="left")


def box(ax, x, vals, color, rng, dense=False):
    """IQR box, median and whiskers to the last observations within 1.5 IQR."""
    pts = np.asarray(vals)
    spread = 0.33 if dense else 0.215
    ax.scatter(
        x + rng.uniform(-spread, spread, len(pts)),
        pts,
        color=color,
        alpha=(0.14 if len(pts) > 1000 else 0.32) if dense else 0.55,
        s=1.45 if dense else 3.65,
        linewidths=0,
        zorder=2,
    )
    ax.boxplot(
        pts,
        positions=[x],
        widths=0.4 if dense else 0.54,
        manage_ticks=False,
        patch_artist=True,
        showfliers=False,
        showcaps=True,
        whis=1.5,
        boxprops=dict(facecolor=mpl.colors.to_rgba(color, 0.10), edgecolor=color, linewidth=0.76),
        medianprops=dict(color=INK, linewidth=1.05),
        capprops=dict(color=color, linewidth=0.65),
        whiskerprops=dict(color=color, linewidth=0.65),
    )


def grade_profiles(fig, top):
    """Panel 5E. The same patients appear pooled and in their IDH stratum."""
    data = read("5E").sort_values("patient").reset_index(drop=True)
    grade = data.grade.map({"G2": 2, "G3": 3, "G4": 4})
    assert len(data) == 777 and data.patient.is_unique
    assert data.idh.isin(["wt", "mut"]).all() and grade.notna().all()
    assert np.isfinite(data.MAOB).all()
    panel(
        fig,
        "E",
        r"$\mathbfit{MAOB}$ expression by grade before and after stratification by IDH status in TCGA",
        2,
        top,
    )
    # Jitter affects the horizontal position only. Match a patient's offset
    # across the pooled and stratified plots without changing any global state.
    jitter = np.random.default_rng(20261218).uniform(-0.28, 0.28, len(data))
    parts = [
        ("All", data, "#58636B"),
        ("IDH-wildtype", data[data.idh == "wt"], WT),
        ("IDH-mutant", data[data.idh == "mut"], MUT),
    ]
    grades = [2, 3, 4]
    for i, (title, sub, color) in enumerate(parts):
        left, width = 12 + i * 56.9, 51.2
        ax = axes(fig, left, top + 8.1, width, 30.1)
        ax.set_ylim(4, 17)
        ax.set_yticks([4, 8, 12, 16])
        if i == 0:
            ax.set_ylabel(r"$\it{MAOB}$ expression (VST)", labelpad=3.2)
        ax.tick_params(axis="x", length=0, pad=2.5)
        ax.set_xlim(1.5, 4.5)
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, color="#DCE1E4", linewidth=0.38)
        if i:
            ax.tick_params(axis="y", labelleft=False, length=0)
            ax.spines["left"].set_visible(False)
        rho = grade.loc[sub.index].rank().corr(sub.MAOB.rank())
        label(fig, left, top + 4.6, title, size=7.1, ha="left", bold=True)
        label(fig, left + width, top + 4.6, f"ρ = {rho:+.2f}".replace("-", "−"), size=7.1, ha="right")
        groups = [sub[sub.grade == "G" + str(g)] for g in grades]
        for g, sel in zip(grades, groups):
            ax.scatter(
                g + jitter[sel.index],
                sel.MAOB,
                s=4.7,
                edgecolors="none",
                color=color,
                alpha=0.37 if len(sel) > 40 else 0.64,
                zorder=2,
            )
        ax.boxplot(
            [sel.MAOB for sel in groups],
            positions=grades,
            widths=0.43,
            patch_artist=True,
            whis=1.5,
            showfliers=False,
            boxprops=dict(facecolor=mpl.colors.to_rgba("white", 0.72), edgecolor=color, lw=0.84),
            whiskerprops=dict(color=color, lw=0.74),
            capprops=dict(color=color, lw=0.74),
            medianprops=dict(color="black", lw=1.0),
            zorder=3,
        )
        ax.set_xticks(grades, [f"Grade {g}\n(n = {len(sel)})" for g, sel in zip(grades, groups)])


def figure5():
    fig = canvas(201)
    end = forest(fig)
    top = end + 9.0
    sets = [read("5" + k) for k in "BCD"]
    stop = int(np.ceil(max(d.os_months.max() for d in sets) / 24) * 24)
    for i, (title, sub) in enumerate(zip(["all patients", "IDH-wildtype", "IDH-mutant"], sets)):
        x = 2 + 59.45 * i
        panel(fig, "BCD"[i], f"TCGA, {title} ($n$ = {len(sub)})", x, top)
        km(fig, sub, x + 12.2, top + 8.85, 42.95, 37.5, stop)
    all_patients = sets[0]
    wt = all_patients.idh_1p19q.eq("IDHwt").groupby(all_patients.MAOB_group).agg(["sum", "size"])
    txt = "IDH-wildtype tumours in panel B     " + "      ".join(
        f"{k}  {v['sum']}/{v['size']}" for k, v in wt.iterrows()
    )
    label(fig, 2, top + 67.45, txt, size=6.4, ha="left")
    label(fig, 178, top + 67.45, "Groups are defined by the median in each panel.", size=6.4, ha="right")
    grade_profiles(fig, top + 75.8)
    save(fig, "5")


if __name__ == "__main__":
    figure5()
