"""Recreate Fig. 1 from the six original panel-level CSVs supplied in data/.

Run using python fig1.py (Matplotlib, NumPy, pandas and Liberation Sans).
The input filenames retain their original numbering for provenance.
"""
from pathlib import Path
from math import comb
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import NullLocator

DIR = Path(__file__).resolve().parent
W, H = 174, 155  # millimetres at final print size
# Red marks malignant cells or MAOB-positive enrichment and blue marks myeloid cells or MAOB-negative
# enrichment. Detection rates and tumour-level points use neutral greys.
RED, BLUE, DOT = "#B83926", "#1465AC", "#4D4D4D"
INK, GRID, QUIET = "#000000", "#D9D9D9", "#BDBDBD"
PAIR, BAND, ZERO, MISSING = "#A6A6A6", "#EBEBEB", "#8C8C8C", "#FFFFFF"
SHADES = ["#F4F4F4", "#DCDCDC", "#C0C0C0", "#9E9E9E"]  # detection from 0% to 40% or more
FONT = "Liberation Sans"
mpl.rcParams.update({
    "font.family": FONT, "font.size": 8, "axes.labelsize": 8,
    "axes.labelpad": 3.2, "axes.edgecolor": INK, "axes.linewidth": .6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.unicode_minus": True,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelcolor": "black",
    "ytick.labelcolor": "black", "xtick.major.size": 2.2, "ytick.major.size": 2.2,
    "xtick.major.pad": 2.1, "ytick.major.pad": 2.1, "xtick.major.width": .55,
    "ytick.major.width": .55, "text.color": "black", "axes.labelcolor": "black",
    "legend.frameon": False, "legend.fontsize": 8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "figure.facecolor": "white",
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT+":italic",
    "mathtext.bf": FONT+":bold", "mathtext.sf": FONT, "mathtext.cal": FONT,
    "mathtext.tt": FONT, "mathtext.bfit": FONT+":bold:italic",
})


def data(panel):
    return pd.read_csv(DIR / "data" / f"Figure{panel}.csv")


def axes(fig, x, y, width, height):
    return fig.add_axes((x/W, 1-(y+height)/H, width/W, height/H))


def note(fig, x, y, text, size=8, bold=False, align="center", **kwargs):
    return fig.text(x/W, 1-y/H, text, fontsize=size, ha=align, va="center",
                    weight="bold" if bold else "normal", **kwargs)


def letter(fig, label, x, y):
    note(fig, x, y, label, 10.5, True, "left")


def group(fig, center, y, text):
    note(fig, center, y, text, bold=True)


def matrix(fig):
    letter(fig, "a", 0.6, 2.8)
    order = ["Malignant", "Astrocyte", "Neuron", "OPC", "Oligodendrocyte",
             "Vascular", "Pericyte", "Myeloid / immune", "T cell", "B cell"]
    sets = ["GSE84465 core", "GSE84465 periphery", "GSE182109 ndGBM", "GSE131928 GBM"]
    frame = data("1C").pivot(index="cell_type", columns="data_set", values="pct_detected").loc[order, sets]
    cmap = LinearSegmentedColormap.from_list("detection", SHADES)
    ax = axes(fig, 25.7, 12.5, 45.1, 38.6)
    ax.set(xlim=(-.5,3.5), ylim=(9.5,-.5))
    ax.set_axis_off()
    for j, label in enumerate(["Core", "Periphery", "ndGBM", "GBM"]):
        ax.text(j-.055 if j==1 else j,-1.00,label,ha="center",va="center")
    for j,label in [(.5,"GSE\n84465"),(2,"GSE\n182109"),(3,"GSE\n131928")]:
        ax.text(j, -2.25, label, ha="center", va="center", linespacing=.95, weight="bold")
        x = .965 if j == .5 else .46
        ax.plot([j-x, j+x],[-1.45]*2, color=QUIET, lw=.6, clip_on=False)
    note(fig, 24.3, 10.55, r"$MAOB^{+}$ (%)", align="right")
    for i, (name, row) in enumerate(frame.iterrows()):
        ax.text(-.62, i, name, ha="right", va="center")
        for j, v in enumerate(row):
            if pd.isna(v):
                shade, label = MISSING, "–"
            else:
                shade = cmap(v/40)
                label = "0" if v == 0 else f"{v:.2f}" if v < 1 else f"{v:.1f}"
            ax.add_patch(Rectangle((j-.5, i-.5), 1, 1, facecolor=shade, edgecolor="white", lw=.75))
            ax.text(j, i, label, ha="center", va="center")


def paired_and_depth(fig):
    paired = data("1D")
    depth = data("1E")
    letter(fig, "b", 73.3, 2.8)
    letter(fig, "c", 119.8, 2.8)
    group(fig, 96.9, 2.9, f"GSE182109 ({len(paired)} patients)")
    group(fig, 147.8, 2.9, "GSE182109 (11 patients)")
    a = axes(fig, 86.5, 7.2, 28.4, 35.9)
    b = axes(fig, 126.4, 7.2, 46.6, 35.9)
    ticks = [.1,.3,1,3,10,30,100]
    for ax in [a,b]:
        ax.set_yscale("log")
        ax.set_yticks(ticks, [str(z) for z in ticks])
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_ylim(.1, 360)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=.42)
    a.set_ylabel(r"$MAOB$ detected (% of cells)")
    a.set_xlim(-.38,1.38)
    a.set_xticks([0,1], ["Myeloid","Malignant"])
    # Offset nearly coincident endpoints horizontally, keeping each pair connected.
    x1 = offset(np.log10(paired.pct_myeloid.to_numpy()),.148,.095)
    x2 = 1 + offset(np.log10(paired.pct_malignant.to_numpy()),.148,.095)
    for left, right, row in zip(x1, x2, paired.itertuples()):
        a.plot([left,right], [row.pct_myeloid,row.pct_malignant], color=PAIR, lw=.75)
    for x, v, c, m in [(x1,"pct_myeloid", BLUE, "s"), (x2,"pct_malignant", RED,"o")]:
        a.scatter(x,paired[v],marker=m, s=16, color=c, edgecolors="white", lw=.45, zorder=4)
    # Two-sided paired sign test. Exclude ties.
    diff = paired.pct_malignant - paired.pct_myeloid
    n, k = int((diff != 0).sum()), min(int((diff < 0).sum()),int((diff > 0).sum()))
    p = min(1., 2*sum(comb(n, i) for i in range(k+1))/2**n)
    a.plot([0,0,1,1],[123,147,147,123], color=INK,lw=.65)
    a.text(.5,168,rf"$P$ = {p:.4f}", ha="center", va="bottom")
    b.set(xlim=(450,6900), xlabel="Genes detected per cell (×10³)")
    b.set_xticks(np.arange(1000,7000,1000), list("123456"))
    b.axvspan(2000,3000,color=BAND,lw=0,zorder=-2)
    for label, c, m in [("Malignant",RED,"o"),("Myeloid",BLUE,"s")]:
        g = depth.loc[depth.cell_group == label].sort_values("median_genes")
        assert g.cells.min() >= 100
        b.plot(g.median_genes, g.pct_detected, label=label, color=c, lw=1.1, marker=m,
               ms=3.5, mec="white", mew=.35)
        band = g[g.median_genes.between(2000,3000,inclusive="left")]
        rate=np.average(band.pct_detected,weights=band.cells)
        x, y = (3030 if label == "Malignant" else 5000), .174
        b.plot([x,x+220,x+440], [y]*3, color=c, marker=m, ms=3.5, mec="white", mew=.35,
               markevery=[1],lw=1.1)
        b.text(x+560,y,f"{rate:.1f}%" if rate >= 1 else f"{rate:.2f}%", va="center",ha="left")
    b.text(4950,.475,"2,000–2,999 genes",ha="center",va="center")
    b.legend(loc="upper center", borderaxespad=0, borderpad=.07, ncol=2, columnspacing=.85,
             handlelength=1.1,handletextpad=.35)


def offset(v, gap, step):
    # Jitter perpendicular to the measurement axis only. No random numbers.
    slots = [0] + [i*s for i in range(1,len(v)+1) for s in (-1,1)]
    occupied = []
    shift = np.zeros(len(v))
    for i in np.argsort(v,kind="stable"):
        occupied = [(z,n) for z,n in occupied if z+gap>v[i]]
        at = next(n for n in slots if all(n!=b for _,b in occupied))
        occupied.append((v[i],at))
        shift[i]=at*step
    return shift


def distribution(ax, v, pos, horizontal=False, box=True):
    v=np.array(v, dtype=float)
    q1,mid,q3=np.quantile(v,[.25,.5,.75])
    if horizontal:
        jiggle = offset(v,.078,.115)
    else:
        jiggle = offset(v,.016,.075 if box else .112)
    place = lambda z,j: (z,pos+j) if horizontal else (pos+j,z)
    def stroke(l,j1,r,j2,w,top=4):
        p1,p2=place(l,j1),place(r,j2)
        ax.plot([p1[0],p2[0]],[p1[1],p2[1]],lw=w,color=INK,zorder=top)
    hw = .245 if box else .18
    if box:
        left=v[v>=q1-1.5*(q3-q1)].min()
        right=v[v<=q3+1.5*(q3-q1)].max()
        stroke(left,0,right,0,.55)
        for val in [left,right]:
            stroke(val,-.1,val,.1,.55)
        size=(q3-q1,2*hw) if horizontal else (2*hw,q3-q1)
        ax.add_patch(Rectangle(place(q1,-hw),*size,facecolor="white",edgecolor=INK,lw=.6,zorder=4))
    else:
        stroke(q1,0,q3,0,.7)
        for val in [q1,q3]:
            stroke(val,-.105,val,.105,.7)
    ax.scatter(*place(v,jiggle),s=5.3 if box else 10,facecolors=DOT if box else "white",
               edgecolors="white" if box else DOT,lw=.18 if box else .72,
               alpha=.72 if box else 1,zorder=5)
    stroke(mid,-hw,mid,hw,1.05,6)


def modules(fig):
    letter(fig,"d",.6,55.9)
    frame=data("2A")
    names=["AC","MES1","MES2","OPC","NPC1","NPC2"]
    for i,(cohort,x) in enumerate([("GSE182109",14.2),("GSE84465",96.3)]):
        sub=frame[frame.data_set==cohort]
        group(fig, x+38.25, 56.7, f"{cohort} ({sub.patient.nunique()} patients)")
        ax=axes(fig,x,60.4,76.5,32.2)
        ax.set(xlim=(-.56,5.56),ylim=(-.243,.376))
        ax.axhline(0, color=ZERO,lw=.6,ls=(0,(3,2)))
        ax.set_xticks(range(6),names)
        ax.set_yticks(np.arange(-.2,.31,.1))
        if i==0:
            ax.set_ylabel(r"Partial Spearman ρ with $MAOB$", y=.455)  # clear of the panel letter
        else:
            ax.spines.left.set_visible(False)
            ax.tick_params(axis="y",left=False,labelleft=False)
        for j,m in enumerate(names):
            v=sub[sub.module==m+"-like"].partial_rho.to_numpy()
            distribution(ax,v,j,box=(i==0))
            ax.text(j,.353, f"{sum(v>0)}/{len(v)}",ha="center",va="center")


def markers(fig):
    letter(fig,"e",.6,101.15)
    d=data("2C")
    group(fig,39.4,101.4, f"GSE131928 ({d.tumour.nunique()} tumours)")
    group(fig,75.4,101.4,"Higher")
    ax=axes(fig,15.0,105.1,51.8,39.5)
    genes=["GFAP","AQP4","CLU","CHI3L1","CD44","OLIG2","PDGFRA","SOX4","DLL3","MKI67","TOP2A"]
    ax.set(xlim=(-2.1,3.48),ylim=(10.54,-.54))
    ax.set_xticks(range(-2,4))
    ax.set_yticks(range(len(genes)),genes,fontstyle="italic")
    ax.tick_params(axis="y", length=0,pad=3)
    ax.spines.left.set_visible(False)
    ax.axvline(0,color=ZERO,lw=.6,ls=(0,(3,2)))
    ax.set_xlabel(r"Δ log₂(TPM/10 + 1), $MAOB^{+}$ − $MAOB^{-}$")
    for k in [2.5,4.5,6.5,8.5]:
        ax.plot([-.27,1.265],[k]*2,transform=ax.get_yaxis_transform(),lw=.45,color=GRID,clip_on=False)
    for j,gene in enumerate(genes):
        v=d[d.gene==gene].difference_mean_log_expression.to_numpy()
        assert len(v)==18
        distribution(ax,v,j,horizontal=True)
        ax.text((75.4-15)/51.8,j,f"{sum(v>0)}/{len(v)}", transform=ax.get_yaxis_transform(),
                va="center",ha="center")


def enrichment(fig):
    letter(fig,"f",86.4,101.15)
    states=data("2D").query('block=="Neftel states"')
    group(fig,114,101.4, f"GSE131928 ({int(states.tumours.iloc[0])} tumours)")
    group(fig,148.8,101.4,"FDR")
    group(fig,165.1,101.4,"Same sign")
    ax=axes(fig,104,105.1,36.6,39.5)
    ax.set(xlim=(-3.5,3.5),ylim=(7.58,-.58))
    ax.set_xticks(range(-3,4))
    ax.set_yticks(range(len(states)),states.label)
    ax.tick_params(axis="y",length=0,pad=3)
    ax.set_xlabel("Normalised enrichment score")
    ax.spines.left.set_visible(False)
    ax.axvline(0,color=INK,lw=.55,zorder=3)
    for j,row in enumerate(states.itertuples()):
        color=QUIET if row.FDR>=.05 else (RED if row.NES>0 else BLUE)
        ax.barh(j,row.NES,height=.635,color=color)
        fdr="<0.001" if row.FDR<.001 else f"{row.FDR:.2f}"
        for tx,txt in [(148.8,fdr),(165.1,f"{row.tumours_same_sign}/{row.tumours}")]:
            ax.text((tx-104)/36.6,j,txt,transform=ax.get_yaxis_transform(),va="center",ha="center")


def main():
    fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=125)
    for draw in (matrix,paired_and_depth,modules,markers,enrichment):
        draw(fig)
    fig.savefig(DIR/"Fig1.pdf",metadata={"Title":"Cellular distribution of MAOB transcripts and malignant cell programmes",
                                        "CreationDate":None,"ModDate":None})
    fig.savefig(DIR/"Fig1.png",dpi=600,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
