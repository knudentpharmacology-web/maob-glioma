"""Common 180 mm figure layout. Coordinates are in mm from the top left."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "source_data" / "csv"
WT = MALIGNANT = "#B44436"
MUT = BLUE = "#246CA7"
CODEL = "#DC8A21"
MYELOID = "#648999"
MAOB = "#087D65"
MAOA = "#7860A2"
INK = "#182833"
GRAY = "#627582"
LIGHT = "#D4DDE1"
PALE = "#EDF2F4"
_fonts = set(f.name for f in font_manager.fontManager.ttflist)
font = next(name for name in ("Liberation Sans", "Arial", "DejaVu Sans") if name in _fonts)
mpl.rcParams.update(
    {
        "font.family": font,
        "font.size": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "text.color": "#000000",
        "axes.labelcolor": "#000000",
        "axes.edgecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.60,
        "axes.titlesize": 7.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 7,
        "axes.labelpad": 3.2,
        "axes.grid": False,
        "axes.unicode_minus": True,
        "legend.fontsize": 6.4,
        "legend.frameon": False,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.labelcolor": "black",
        "ytick.labelcolor": "black",
        "xtick.labelsize": 6.4,
        "ytick.labelsize": 6.4,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.pad": 2.7,
        "ytick.major.pad": 2.7,
        "lines.linewidth": 0.95,
        "lines.markersize": 3.4,
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": font + ":italic",
        "mathtext.bf": font + ":bold",
        "mathtext.sf": font,
        "mathtext.cal": font,
        "mathtext.tt": font,
        "mathtext.bfit": font + ":bold:italic",
        "savefig.dpi": 600,
        "figure.dpi": 110,
        "hatch.linewidth": 0.4,
    }
)


def read(panel):
    return pd.read_csv(DATA / f"Figure{panel}.csv")


def canvas(height):
    return plt.figure(figsize=(180 / 25.4, height / 25.4))


def axes(fig, x, y, w, h):
    height = fig.get_figheight() * 25.4
    return fig.add_axes([x / 180, 1 - (y + h) / height, w / 180, h / height])


def panel(fig, letter, title, x=2, y=5.5):
    H = fig.get_figheight() * 25.4
    fig.text(
        x / 180, 1 - y / H, letter, ha="left", va="baseline", fontsize=10, fontweight="bold", color=INK
    )
    fig.text(
        (x + 6) / 180,
        1 - y / H,
        title,
        ha="left",
        va="baseline",
        fontsize=8,
        fontweight="bold",
        color=INK,
    )


def save(fig, name):
    target = ROOT / "figures"
    target.mkdir(parents=True, exist_ok=True)
    # Keep all type black, even if the label was originally colour-coded by group.
    # Restrict the change to Text objects, leaving markers, axes and lines alone.
    for item in fig.findobj(match=mpl.text.Text):
        item.set_color("#000000")
        item.set_alpha(1.0)
    fig.savefig(
        target / f"Figure{name}.pdf",
        dpi=600,
        metadata={
            "Title": f"Glioma and MAOB | Figure {name}",
            "Creator": "MAOB study | Publication figures",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(fig)
