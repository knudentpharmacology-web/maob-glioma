"""Visium expression maps and chromosome scores, Figure S5."""

from pathlib import Path
import argparse
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import WT, CODEL, canvas, panel, axes
from visium_maps import atlas, EVENT, EXAMPLES
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


def _key(fig, x, y, text, colour=None, dash=None):
    h = fig.get_figheight() * 25.4
    if colour:
        fig.add_artist(
            Rectangle(
                (x / 180, 1 - (y + 1) / h),
                2 / 180,
                2 / h,
                facecolor=colour,
                edgecolor="none",
                transform=fig.transFigure,
            )
        )
        x += 3.0
    else:
        fig.add_artist(
            Line2D(
                [x / 180, (x + 6) / 180],
                [1 - y / h] * 2,
                color="black",
                lw=0.85,
                ls=dash,
                transform=fig.transFigure,
            )
        )
        x += 7.2
    fig.text(x / 180, 1 - y / h, text, ha="left", va="center", fontsize=6.45)


def _heatmap(fig, cache, d):
    panel(fig, "B", "Expression profiles ordered by genomic position", 2, 90)
    _key(fig, 84.5, 89, "High (+7/−10)", EVENT["GBM"])
    _key(fig, 103.3, 89, "High (1p/19q loss)", EVENT["IDH-O"])
    _key(fig, 126.5, 89, "Intermediate", EVENT["intermediate"])
    _key(fig, 144.9, 89, "Low", EVENT["event-low"])
    _key(fig, 155.5, 89, "Unclassified", EVENT["unclassified"])
    gene = pd.read_csv(cache / "heatmap_genes.csv")
    spots = pd.read_csv(cache / "heatmap_rows.csv")
    with np.load(cache / "heatmap.npz") as f:
        profiles = f["profiles"]
    order = d.archive_row.to_numpy().astype(int) - 1
    if not (
        profiles.shape == (1240, 6000)
        and len(gene) == 6000
        and np.array_equal(np.sort(order), np.arange(1240))
        and np.array_equal(d.display_row, np.arange(1, 1241))
        and np.array_equal(
            d[["gsm", "barcode"]].to_numpy(), spots.iloc[order][["gsm", "barcode"]].to_numpy()
        )
        and d.groupby("gsm").size().eq(40).all()
    ):
        raise ValueError("Inconsistent Visium matrix and panel B row keys")
    code = np.select(
        [
            d.stratum.eq("High") & d.group.eq("GBM"),
            d.stratum.eq("High") & d.group.eq("IDH-O"),
            d.stratum.eq("Intermediate"),
            d.stratum.eq("Low"),
            d.stratum.eq("Unclassified"),
        ],
        [0, 1, 2, 3, 4],
        default=-1,
    )
    if (code < 0).any():
        raise ValueError("Unrecognised regional category")
    height = 51.5
    ax = axes(fig, 26.6, 98, 137.7, height)
    side = axes(fig, 23.3, 98, 2.2, height)
    classes = [EVENT[t] for t in ("GBM", "IDH-O", "intermediate", "event-low", "unclassified")]
    side.imshow(
        code[:, None],
        cmap=ListedColormap(classes),
        vmin=0,
        vmax=4,
        interpolation="nearest",
        aspect="auto",
        extent=[0, 1, len(d), 0],
    )
    side.set_axis_off()
    im = ax.imshow(
        profiles[order],
        cmap="RdBu_r",
        vmin=-0.4,
        vmax=0.4,
        aspect="auto",
        interpolation="antialiased",
        extent=[0, len(gene), len(d), 0],
    )
    ax.set_yticks([])
    ticks, names = [], []
    for chrom, members in gene.groupby("chr", sort=False):
        first = members.index.min()
        last = members.index.max() + 1
        if first:
            ax.axvline(first, lw=0.31, color="#263747")
        ticks.append((first + last) / 2 + {20: -32, 22: 48}.get(chrom, 0))
        names.append(str(chrom))
    ax.set_xticks(ticks, names)
    ax.tick_params(axis="x", length=0, pad=1.9, labelsize=6.2)
    ax.xaxis.tick_top()
    start = 0
    for group, name in [
        ("GBM", "Glioblastoma"),
        ("IDH-A", "Astrocytoma"),
        ("IDH-O", "Oligodendroglioma"),
    ]:
        n = d.group.eq(group).sum()
        if not d.group.iloc[start : start + n].eq(group).all():
            raise ValueError("Unexpected ordering of the three tissue groups")
        side.text(
            -0.68,
            start + n / 2,
            name,
            ha="right",
            va="center",
            fontsize=6.45 if group == "IDH-O" else 6.75,
        )
        start += n
        if start < len(d):
            for a in [ax, side]:
                a.axhline(start, color="black", lw=0.65)
    for j in range(40, len(d), 40):
        if d.group.iloc[j - 1] == d.group.iloc[j]:
            ax.axhline(j, color="black", lw=0.12, alpha=0.4)
    for label in ("1p", "7", "10", "19q"):
        idx = gene.index[gene.chr.eq(int(label)) if label.isdigit() else gene.arm.eq(label)]
        left, right = idx.min(), idx.max() + 1
        ax.plot([left, right], [1.031 * len(d)] * 2, color="black", clip_on=False, lw=0.88)
        ax.text((left + right) / 2, 1.059 * len(d), label, fontsize=6.4, va="top", ha="center")
    cax = axes(fig, 167.2, 106.0, 2.2, 36)
    bar = fig.colorbar(im, cax=cax, ticks=[-0.4, -0.2, 0, 0.2, 0.4])
    bar.ax.tick_params(length=1.7, labelsize=6.2, pad=1.3)
    cax.text(1.95, 1.09, "Δ log₂", ha="center", va="baseline", transform=cax.transAxes, fontsize=6.4)
    ax.set_ylim(len(d), 0)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)


def _distributions(fig, hist, sections):
    panel(fig, "C", "RNA-based chromosome scores", 2, 163)
    dash = (0, (3.5, 2))
    dots = (0, (1, 2))
    grey = "#cbd2d6"
    _key(fig, 88.0, 162, "Other diagnoses", grey)
    _key(fig, 113.5, 162, "Strong evidence", dash=dash)
    _key(fig, 146.5, 162, "Weak evidence", dash=dots)
    groups = [
        ("GBM", "Glioblastoma", "Chromosome 7 − chromosome 10", WT),
        ("IDH-O", "Oligodendroglioma", "Mean of 1p and 19q", CODEL),
    ]
    for i, (group, title, label, col) in enumerate(groups):
        d = hist.loc[hist.group == group]
        sec = sections.loc[sections.group == group]
        row = d.iloc[0]
        if not (
            len(d) == 81
            and row.n_spots == sec.spots.sum()
            and row.n_high == sec.High_spots.sum()
            and np.allclose(d.left.to_numpy()[1:], d.right.to_numpy()[:-1])
        ):
            raise ValueError("Panel C does not match section totals or histogram bins")
        edges = np.r_[d.left.to_numpy(), d.right.iloc[-1]]
        ax = axes(fig, 11.0 + 91.0 * i, 172, 74, 22.7)
        ax.stairs(d.reference_density, edges, fill=True, color=grey, lw=0.4)
        ax.stairs(d.group_density, edges, fill=True, color=col, alpha=0.85, lw=0.4)
        ax.axvline(row.high_boundary, color="black", lw=0.85, ls=dash)
        ax.axvline(row.low_boundary, color="black", lw=0.85, ls=dots)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_ylim(0, 1.09 * max(d.group_density.max(), d.reference_density.max()))
        ax.locator_params(axis="x", nbins=6)
        ax.set_yticks([0, 1, 2, 3] if i == 0 else [0, 2, 4, 6])
        ax.tick_params(labelsize=6.35, length=2, pad=1.7)
        ax.set_ylabel("Density", fontsize=6.6, labelpad=2.1)
        ax.set_xlabel(label, fontsize=6.7, labelpad=1.45)
        ax.text(0.0, 1.095, title, transform=ax.transAxes, fontsize=7.1, weight="bold", ha="left")
        caption = f"Strong evidence in {100 * row.n_high / row.n_spots:.1f}% of spots"
        ax.text(1, 1.095, caption, transform=ax.transAxes, fontsize=6.5, ha="right")


def build(source: Path, dest: Path):
    source, dest = Path(source), Path(dest)
    old = source / "source_data/csv"
    new = dest / "source_data/csv"
    cache = dest / "inputs/Visium"
    new.mkdir(parents=True, exist_ok=True)
    (dest / "figures").mkdir(parents=True, exist_ok=True)
    files = [old / f"FigureS13{x}.csv" for x in "ABC"]
    sections, rows, hist = [pd.read_csv(f) for f in files]
    index = pd.read_csv(cache / "map_sections.csv")
    if not (
        len(sections) == 31
        and sections.patient.nunique() == 20
        and sections.spots.sum() == 68743
        and set(sections.loc[sections.example == "yes", "gsm"]) == set(EXAMPLES)
        and sections.set_index("gsm")
        .spots.sort_index()
        .equals(index.set_index("gsm").spots.sort_index())
    ):
        raise ValueError("Expected matched maps from 31 sections and 20 patients")
    fig = canvas(206)
    try:
        atlas(fig, [0, 0, 180, 83], cache)
        for text in fig.texts:
            if "Fig. S12A" in text.get_text():
                text.set_text(text.get_text().replace("Fig. S12A", "Fig. S4A"))
        _heatmap(fig, cache, rows)
        _distributions(fig, hist, sections)
        for text in fig.findobj(match=mpl.text.Text):
            text.set_color("black")
            text.set_alpha(1)
        fig.savefig(
            dest / "figures/FigureS5.pdf",
            dpi=600,
            metadata={
                "Title": "Glioma and MAOB | Figure S5",
                "Creator": "MAOB study | Publication figures",
                "CreationDate": None,
                "ModDate": None,
            },
        )
    finally:
        plt.close(fig)
    for letter, src in zip("ABC", files):
        shutil.copyfile(src, new / f"FigureS5{letter}.csv")


def _render(path):
    import fitz
    from PIL import Image

    with fitz.open(path) as doc:
        pix = doc[0].get_pixmap(dpi=600, alpha=False)
        image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
        image.save(path.with_suffix(".png"), dpi=(600, 600), compress_level=5)


def standalone(directory):
    directory = Path(directory)
    build(directory, directory)
    folder = directory / "figures"
    for letter in "ABC":
        tables = directory / "source_data/csv"
        shutil.copyfile(tables / f"FigureS12{letter}.csv", tables / f"FigureS4{letter}.csv")
    from assemble import publish_pdf

    publish_pdf(folder, folder, "S12", "S4")
    if (folder / "FigureS12.png").is_file():
        shutil.copyfile(folder / "FigureS12.png", folder / "FigureS4.png")
    else:
        _render(folder / "FigureS4.pdf")
    _render(folder / "FigureS5.pdf")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--standalone",
        type=Path,
        required=True,
        help="Fresh spatial workflow directory with Visium inputs and legacy S12–S13 panel tables",
    )
    standalone(parser.parse_args().standalone)
