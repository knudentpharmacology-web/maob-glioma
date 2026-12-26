"""Draw Figs. 2 and 3 from tumour summaries and matching results.

Run next to paired.py with article.py's data/ directory. Each dot in a
distribution represents one tumour. Dot offsets affect only the x coordinate.
The export includes a vector PDF and identical 600 dpi RGB PNG and TIFF files.
"""
from io import BytesIO
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd
from PIL import Image

from paired import paired

BASE = Path(__file__).resolve().parent
FONT = "Liberation Sans"
WT, MUT = "#BE412C", "#1865A5"
GROUPS = [("IDHwt", "IDH-wildtype", WT, "o"), ("IDHmut", "IDH-mutant", MUT, "s")]
ASSAYS = ["Smart-seq2", "Atlas whole cells", "Atlas nuclei"]
# Reserve red and blue for the IDH groups in this figure.
# Each gene has its own interval colour, marker, bar fill and open-symbol flag.
GENES = [("MAOB", "#242424", "D", "#A5A5A5", False),
         ("GFAP", "#666666", "o", "#E0E0E0", True)]
GRID = "#D8DFE3"
WIDTH = 174  # millimetres

mpl.rcParams.update({
    "font.family": FONT, "font.size": 8.5,
    "axes.linewidth": .6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.labelpad": 3, "xtick.major.size": 2, "ytick.major.size": 2,
    "xtick.major.width": .6, "ytick.major.width": .6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.cal": FONT, "mathtext.rm": FONT,
    "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold",
})


def data(name):
    return pd.read_csv(BASE / "data" / (name + ".csv"))


def setup(height):
    global H, fig
    H = height
    fig = plt.figure(figsize=(WIDTH / 25.4, height / 25.4), facecolor="white")


def axes(x, y, w, h):
    return fig.add_axes((x / WIDTH, 1 - (y + h) / H, w / WIDTH, h / H))


def text(x, y, s, align="center", size=8.4, bold=False, italic=False):
    fig.text(x / WIDTH, 1 - y / H, s, fontsize=size, va="center", ha=align,
             weight="bold" if bold else "normal", style="italic" if italic else "normal")


def section(letter, y, title, x=0):
    text(x + .45, y, letter, "left", 12, True)
    text(x + 6.8, y, title, "left", 9.3, True)


def key(x, y, name, c, m, italic=False, hollow=False):
    fig.add_artist(Line2D([x / WIDTH], [1 - y / H], marker=m, ms=4.9,
                          mfc="white" if hollow else c, mec=c if hollow else "white",
                          mew=1.1 if hollow else .32, ls="none", color=c,
                          transform=fig.transFigure))
    text(x + 2.5, y, name, "left", 8.4, False, italic)


def save(i, title):
    meta = {"Title": title, "CreationDate": None, "ModDate": None}
    fig.savefig(BASE / f"Fig{i}.pdf", metadata=meta, facecolor="white")
    with BytesIO() as stream:
        fig.savefig(stream, format="png", dpi=600, facecolor="white")
        stream.seek(0)
        with Image.open(stream) as im:
            rgb = im.convert("RGB")
            rgb.save(BASE / f"Fig{i}.png", dpi=(600, 600))
            rgb.save(BASE / f"Fig{i}.tif", dpi=(600, 600), compression="tiff_lzw")
    plt.close(fig)


def grid(a, lim, ticks, label="", show=True):
    a.set_ylim(lim)
    a.set_yticks(ticks)
    a.grid(axis="y", lw=.45, c=GRID)
    a.set_axisbelow(True)
    a.tick_params(axis="x", length=0, pad=4)
    if label:
        a.set_ylabel(label, fontsize=8.5)
    if not show:
        a.spines["left"].set_visible(False)
        a.tick_params(axis="y", length=0, labelleft=False)


def label(a, x, y, s, align="center", size=8.4, bold=True):
    # A thin white backing keeps labels legible where they meet a grid line.
    a.text(x, y, s, ha=align, va="center", fontsize=size,
           weight="bold" if bold else "normal", clip_on=False, zorder=9,
           bbox=dict(facecolor="white", edgecolor="none", pad=.25))


def pct(t):
    return f"{t:.2f}" if t < 1 else f"{t:.1f}"


def medbar(a, x, y, half):
    a.plot([x-half, x+half], [y, y], c="k", lw=1.6, solid_capstyle="butt", zorder=7)


def cloud(a, x, v, color, marker, size=15):
    # Choose the nearest free horizontal slot at the observed detection rate.
    x0, y0 = a.transData.transform((0, 0))
    x1, y1 = a.transData.transform((1, 1))
    diameter = (size ** .5 + .52) * fig.dpi / 72
    dx, dy = diameter / (x1-x0), diameter / (y1-y0)
    seen, loc = [], np.zeros(len(v))
    slots = [0] + [i * k for i in range(1, len(v)+1) for k in [-1, 1]]
    for j in np.argsort(v, kind="stable"):
        at = next(n for n in slots if all((n-r)**2 + ((v[j]-z)/dy)**2 >= 1 for r,z in seen))
        seen.append((at, v[j]))
        loc[j] = at * dx
    a.scatter(x + loc, v, color=color, marker=marker, edgecolors="white", lw=.4,
              s=size, clip_on=False, zorder=5)
    return max(loc)


def smart_tertiles(s, upper):
    section("a", 2.9, "Smart-seq2")
    key(41, 2.9, "IDH-wildtype (wt)", WT, "o")
    key(70, 2.9, "IDH-mutant (mut)", MUT, "s")
    a = axes(15, 8.5, 80, 49)
    left, right = -.52, 2.52
    a.set_xlim(left, right)
    grid(a, (-4, 104), range(0, 101, 20), "$MAOB$ detection (%)")
    a.tick_params(axis="x", pad=2.6)
    for t in (.52, 1.52):
        a.axvline(t, color=GRID, lw=.6, zorder=0)
    places, sizes = [], []
    for t, (level, name) in enumerate([("Low","Lower"),("Middle","Middle"),("High","Upper")]):
        text(15 + 80 * (t+.02-left) / (right-left), 64.6, name)
        for k, (g, _, c, m) in enumerate(GROUPS):
            v = np.sort(s.loc[(s.idh == g) & (s.astrocytic_tertile == level), "pct_MAOB_positive"])
            x = t + (-.37, .10)[k]
            # The compact panel uses slightly smaller dots to separate the near-zero ties.
            spread = cloud(a, x, v, c, m, size=6.15 if k else 9.5)
            bar = max(t + (-.20, .42)[k], x + spread + .09)
            q1, mid, q3 = np.quantile(v, [.25, .5, .75])
            a.plot([bar, bar], [q1, q3], color="black", lw=.8, solid_capstyle="butt", zorder=5)
            for q,w in [(q1,.03),(q3,.03),(mid,.054)]:
                a.plot([bar-w, bar+w], [q,q], color="black", lw=1.5 if w>.05 else .8,
                       solid_capstyle="butt", zorder=5)
            places.append(x)
            sizes.append(len(v))
            if level == "High":
                assert np.isclose(mid, upper.iloc[0, 3+k]) and len(v) == upper.iloc[0, 1+k]
    a.set_xticks(places, [str(n) for n in sizes], fontsize=8)
    text(13.6, 60.3, "n =", "right", 8)
    text(55, 69.2, "Tertile of astrocytic score")


def paired_atlas(p, upper):
    section("b", 2.9, "Atlas whole cells", 103)
    assert len(p) == 35 and (p.change_pp > 0).all() and (p.change_per_million > 0).sum() == 34
    a = axes(121.5, 8.5, 49, 49)
    lim = (.008, 125)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set(xlim=lim, ylim=lim, xlabel="Lower and middle tertiles (%)",
          ylabel="$MAOB$ detection, upper tertile (%)")
    for axis in (a.xaxis, a.yaxis):
        axis.set_ticks([.01, .1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
        axis.set_minor_locator(NullLocator())
    a.set_axisbelow(True)
    a.grid(color=GRID, lw=.45)
    a.plot(lim, lim, color="#8C8C8C", lw=.8, ls=(0,(4,2.5)), zorder=1)
    for k, (g, _, c, m) in enumerate(GROUPS):
        q = p.loc[p.idh == g, ["other_detection_pct","upper_detection_pct"]].to_numpy()
        assert q.min() > 0 and len(q) == upper.iloc[1, 1+k]
        assert np.isclose(np.median(q[:,1]), upper.iloc[1, 3+k])
        a.scatter(q[:,0], q[:,1], marker=m, s=15, color=c, edgecolors="white", lw=.4, zorder=3)
    a.text(.035, .965, f"Upper tertile higher\nin all {len(p)} tumours",
           transform=a.transAxes, ha="left", va="top", fontsize=8.2, linespacing=1.18, weight="bold")


def high_scores(samples, upper):
    section("c", 79, "Upper tertile of the astrocytic score")
    text(173, 79, "One point per tumour    |    Black lines show medians", "right", 8.0)
    for j, (name, df) in enumerate(zip(ASSAYS, samples)):
        x = 15 + j*54
        text(x+24.5, 88, name, size=8.8, bold=True)
        a = axes(x, 93, 49, 47)
        grid(a, (-5,103), range(0,101,20), "$MAOB$ detection (%)" if not j else "", not j)
        a.set_xlim(-.45, 1.75)
        labels = []
        for k, (g, _, c, m) in enumerate(GROUPS):
            v = df.loc[df.idh == g, "MAOB_pct"].to_numpy()
            mid = np.median(v)
            assert len(v) == upper.iloc[j, 1+k] and np.isclose(upper.iloc[j, 3+k], mid)
            labels.append(["Wildtype","Mutant"][k] + f"\n(n = {len(v)})")
            u = k-.10
            off = cloud(a, u, v, c, m)
            at = u + max(.255, off+.145)
            medbar(a, at, mid, .087)
            label(a, at+.12, mid, pct(mid), "left", 8.15)
        a.set_xticks([0,1], labels, fontsize=8.25)


def matched_panel():
    section("a", 3, "Matching for score and UMI count")
    key(25, 10, "IDH-wildtype", WT, "o")
    key(52, 10, "IDH-mutant", MUT, "s")
    am = data("main").query("analysis == 'upper'").set_index("modality", verify_integrity=True)
    ref = data("Fig3a_matched").set_index("modality", verify_integrity=True)
    np.testing.assert_allclose(am.loc[ref.index, ref.columns].to_numpy(), ref.to_numpy())
    for j, typ in enumerate(["cell","nucleus"]):
        x = 14 + j*46
        r = am.loc[typ]
        assert np.isclose(r.wt_pct-r.mut_pct, r.diff_pp)
        n = f"  ({r.wt_donors_retained} / {r.mut_donors_retained})"
        text(x+20, 17, ["Whole cells","Nuclei"][j]+n, size=8.55, bold=True)
        a = axes(x, 21.5, 40.5, 38)
        a.set_xlim(-.7, 1.7)
        grid(a, (-3,63), [0,20,40,60], "$MAOB$ detection (%)" if not j else "", not j)
        a.set_xticks([0,1], ["Unmatched","Matched"], fontsize=8.0)
        a.fill_between([0,1], [r.raw_mut_mean_pct,r.mut_pct], [r.raw_wt_mean_pct,r.wt_pct],
                       color="#EAF0F3", zorder=.5)
        a.annotate("", xy=(1,r.wt_pct-1.7), xytext=(1,r.mut_pct+1.7),
                   arrowprops=dict(arrowstyle="<->", lw=.8, color="#172A38",
                                   shrinkA=0, shrinkB=0, mutation_scale=7))
        for g,c,m in [("wt",WT,"o"),("mut",MUT,"s")]:
            vals = [r[f"raw_{g}_mean_pct"], r[f"{g}_pct"]]
            a.plot([0,1], vals, marker=m, ms=5.7, color=c, mec="white", mew=.5, lw=1.75, zorder=3)
            for side, pt in enumerate(vals):
                label(a, side+[-.14,.14][side], pt, f"{pt:.2f}", ["right","left"][side], 8, side==1)
        text(x+20, 70.2, f"wt − mut   +{r.diff_pp:.2f} pp", size=8.65, bold=True)
        text(x+20, 75.1, f"95% CI  {r.ci_low:.2f}–{r.ci_high:.2f}", size=8.15)


def gene_panel():
    section("b", 3, "Marker comparison", 104.5)
    for x, (name, c, m, _, hollow) in zip([124,146], GENES):
        key(x, 10, name, c, m, True, hollow)
    nn = data("Fig3a_nine_genes")
    a = axes(117.6, 17, 55, 48)
    a.set_xlim(-.54, 2.54)
    grid(a, (-22,55), [-20,0,20,40], "HL shift, wt − mut (pp)")
    a.grid(axis="y", lw=.45, c="#DEDEDE")
    a.axhline(0, c="#343434", lw=.92, ls=(0,(3,2)))
    labels = []
    for j, name in enumerate(ASSAYS):
        rows = nn[nn.Subset == name].set_index("Gene", verify_integrity=True)
        assert rows.n_wt.nunique() == rows.n_mut.nunique() == 1
        counts = rows.iloc[0]
        labels.append(["Smart-seq2","Whole cells","Nuclei"][j] + f"\n{counts.n_wt} / {counts.n_mut}")
        for k, (gene,c,m,fill,hollow) in enumerate(GENES):
            r = rows.loc[gene]
            h = r.HL_shift_pp
            x = j + [-.155,.155][k]
            a.bar(x, h, .245, fc=fill, lw=0, zorder=2)
            a.errorbar(x, h, fmt=m, c=c, yerr=[[h-r.CI_low_pp],[r.CI_high_pp-h]],
                       ms=4.8, mfc="white" if hollow else c, mec=c if hollow else "white",
                       mew=1.1 if hollow else .6, capsize=2.6, elinewidth=1.13, zorder=4)
    a.set_xticks([0,1,2], labels, fontsize=8.05)


def alpc_panels(cells):
    section("c", 85, "Two cell definitions in the same donors")
    section("d", 85, "After ALPC exclusion", 111)
    pairs = (cells[cells.eligible].pivot(index=["donor","idh"], columns="stratum", values="MAOB_pct")
             [["high_ac10","ALPC"]].dropna().reset_index())
    assert len(pairs) == 27
    reference = data("Fig3b_ALPC")
    for j, (g,name,c,m) in enumerate(GROUPS):
        x = 14 + j * 47.3
        z = pairs[pairs.idh == g]
        text(x+21, 93, name + f"  (n = {len(z)})", size=8.55, bold=True)
        a = axes(x, 98, 42.5, 42.5)
        a.set_xlim(-.46, 1.46)
        grid(a, (-2.8,46), [0,10,20,30,40], "$MAOB$ detection (%)" if not j else "", not j)
        a.set_xticks([0,1], ["Upper tertile","ALPCs"], fontsize=8.3)
        rates = z[["high_ac10","ALPC"]].to_numpy()
        for v in rates:
            a.plot([0,1], v, c=c, lw=.78, alpha=.46, zorder=2)
        for side in [0,1]:
            v = rates[:,side]
            mid = np.median(v)
            assert len(v) == reference.iloc[1+side, 2+j] and np.isclose(mid, reference.iloc[1+side, 4+j])
            a.scatter(np.full(len(v),side), v, marker=m, edgecolors="white", lw=.35,
                      color=c, s=16, zorder=3)
            medbar(a, side+[-.10,.10][side], mid, .058)
            label(a, side+[-.18,.18][side], mid, pct(mid), ["right","left"][side], 8.0)
    # Subtract every ALPC from each donor's malignant counts regardless of eligibility for panel c.
    tot = cells.set_index(["donor","idh","stratum"])[["MAOB_positive","n"]]
    nz = (tot.xs("all", level=2) - tot.xs("ALPC", level=2)).reset_index()
    assert len(nz) == 37 and (nz.n >= 20).all()
    a = axes(125, 98, 47.7, 42.5)
    text(148, 93, "All other malignant cells", size=8.55, bold=True)
    a.set_xlim(-.51,1.85)
    grid(a, (-1.65,25), [0,5,10,15,20,25], "$MAOB$ detection (%)")
    labels = []
    for j, (g, _, c, m) in enumerate(GROUPS):
        z = nz[nz.idh == g]
        v = (100*z.MAOB_positive/z.n).to_numpy()
        mid = np.median(v)
        assert len(v) == reference.iloc[3, 2+j] and np.isclose(mid, reference.iloc[3, 4+j])
        off = cloud(a, j-.1, v, c, m)
        at = j - .1 + max(.255, off+.145)
        medbar(a, at, mid, .087)
        label(a, at+.12, mid, f"{mid:.2f}", "left", 8.0)
        labels.append(["wt", "mut"][j] + f" (n = {len(v)})")
    a.set_xticks([-.02, 1.05], labels, fontsize=8.25)


def main():
    s = data("Fig2a_tertiles")
    s["idh"] = s.group.str.split("-").str[0]
    upper = data("Fig2c_high")
    atlas = data("atlas")
    high = atlas.query("eligible and stratum == 'high_ac10'")
    assert np.allclose(high.MAOB_pct, 100*high.MAOB_positive/high.n)
    sm = s[s.astrocytic_tertile == "High"].copy()
    sm["MAOB_pct"] = sm.pct_MAOB_positive
    setup(153)
    smart_tertiles(s, upper)
    paired_atlas(paired(), upper)
    high_scores([sm, high[high.modality=="cell"], high[high.modality=="nucleus"]], upper)
    save(2, "MAOB detection within tumours and across IDH groups")
    setup(150)
    matched_panel()
    gene_panel()
    alpc_panels(atlas[atlas.modality=="cell"])
    save(3, "MAOB detection after matching and alternative cell selection")


if __name__ == "__main__":
    main()
