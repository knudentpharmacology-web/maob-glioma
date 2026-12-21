"""Spot maps for Figures S12A and S13A.

Use prepare(raw_dir, spot_csv_gz, dest_dir) to build the display cache once.
All plotting after that is offline. Coordinates are millimetres from the top left
of the containing Matplotlib figure. Spatial pooling is confined to the maps.
"""

import gzip
import io
import json
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
import matplotlib.image as mpimage
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

EXAMPLES = ["GSM7596592", "GSM7596591", "GSM9902421", "GSM9902436"]
EVENT = {
    "GBM": "#B44436",
    "IDH-O": "#DC8A21",
    "intermediate": "#858F97",
    "event-low": "#DFE5E8",
    "unclassified": "#82B5D7",
}
GREENS = LinearSegmentedColormap.from_list(
    "MAOB", [(0, "#DFEAE5"), (0.15, "#AFDDC7"), (0.35, "#68BB94"), (0.62, "#21895F"), (1, "#00492E")]
)
PURPLES = LinearSegmentedColormap.from_list(
    "markers", [(0, "#E5E7EE"), (0.18, "#CECBE5"), (0.43, "#A39CCC"), (0.72, "#7150A5"), (1, "#41196E")]
)
REGION = {
    "infiltrating": "Inf",
    "T1 contrast-enhancing": "CE",
    "necrotic": "Nec",
    "bulk": "Bulk",
    "unannotated": "n.a.",
}
CLS = {
    "malignant": "event-high",
    "mixed": "intermediate",
    "non-malignant": "event-low",
    "": "unclassified",
}
FILENAME = "map_spots.csv.gz"
INDEX = "map_sections.csv"


def _read_member(archive, names, token):
    found = [n for n in names if token in n]
    if len(found) != 1:
        raise ValueError(f"Expected a single {token} file, found {found}")
    return gzip.decompress(archive.extractfile(found[0]).read())


def _position_table(raw):
    first = raw.partition(b"\n")[0]
    skip = int(not first.split(b",")[1].strip().isdigit())
    df = pd.read_csv(io.BytesIO(raw), skiprows=skip, header=None, usecols=range(6))
    df.columns = ["barcode", "in_tissue", "row", "col", "y_px", "x_px"]
    if not df.barcode.is_unique or df.duplicated(["row", "col"]).any():
        raise ValueError("Duplicate Visium position")
    return df.set_index("barcode")


def _geometry(pos):
    # Original Visium: nominal centre-to-centre pitch of 100 micrometres.
    # Use the array geometry rather than the image-space spot diameter, which
    # depends on the Space Ranger fit. Image orientation is retained unchanged.
    nominal = np.column_stack((pos.col * 50, pos.row * (50 * np.sqrt(3))))
    px = pos[["x_px", "y_px"]].to_numpy()
    X = np.column_stack([nominal, np.ones(len(nominal))])
    A = np.linalg.lstsq(X, px, rcond=None)[0]
    stretches = np.linalg.svd(A[:2], compute_uv=False)
    px_per_um = np.mean(stretches)
    resid = np.linalg.norm(X @ A - px, axis=1) / px_per_um
    if stretches.max() / stretches.min() > 1.03 or np.quantile(resid, 0.99) > 25:
        raise ValueError("Check the Visium image-to-array registration")
    return 1.0 / px_per_um


def _pool(pos, counts):
    # A radius of 200 um on a triangular lattice includes the index spot
    # and up to 18 additional analysed spots. Compute counts, then ratios.
    centre = np.column_stack((pos.col * 50, pos.row * (50 * np.sqrt(3))))
    pairs = cKDTree(centre).query_ball_tree(cKDTree(centre), 200.0 + 1e-6)
    n = np.array(list(map(len, pairs)), dtype=np.int64)
    if n.min() < 1 or n.max() > 19:
        raise ValueError("Unexpected number of Visium neighbours")
    mat = csr_matrix(
        (np.ones(n.sum(), dtype=np.int64), np.concatenate(pairs), np.r_[0, n.cumsum()]),
        shape=(len(pos), len(pos)),
    )
    c = counts[["MAOB_n", "astro_n", "total"]].to_numpy()
    if not np.all(c == np.floor(c)) or np.any(c[:, -1] < 500):
        raise ValueError("Expected integer counts and a minimum of 500 UMIs")
    return n, mat @ c.astype(np.int64)


def prepare(raw_dir, spot_csv_gz, dest_dir):
    """Read GEO positions and H&E, retaining only the four example images.

    The destination must also contain spatial_maob_sections.csv (the patient
    manifest, with separate sample and section_grade columns).
    The compact map table contains per-spot pooled counts and local pooling
    sizes alongside the unsmoothed event calls. Original GEO image bytes
    are copied after gzip decompression without any change to pixel values.
    """
    target = Path(dest_dir)
    target.mkdir(exist_ok=True, parents=True)
    manifest = pd.read_csv(target / "spatial_maob_sections.csv", keep_default_na=False)
    if not manifest.gsm.is_unique or len(manifest) != 31 or manifest.patient.nunique() != 20:
        raise ValueError("Expected 31 sections linked to 20 patients")
    fields = [
        "gsm",
        "barcode",
        "group",
        "grade",
        "region",
        "cls_event",
        "pxl_row",
        "pxl_col",
        "MAOB_n",
        "astro_n",
        "total",
    ]
    spots = pd.read_csv(spot_csv_gz, usecols=fields, keep_default_na=False)
    if spots.duplicated(["gsm", "barcode"]).any() or spots.gsm.nunique() != 31:
        raise ValueError("Expected unique spots from 31 sections")
    spots = spots.merge(
        manifest[["gsm", "group", "grade", "region", "patient", "sample", "section_grade"]],
        how="left",
        on=["gsm", "group", "grade", "region"],
        validate="many_to_one",
    )
    if spots.patient.isna().any():
        raise ValueError("Check section metadata")
    pieces, sections = [], []
    for series, group in [("GSE237183", ["GBM"]), ("GSE341225", ["IDH-A", "IDH-O"])]:
        with tarfile.open(Path(raw_dir) / (series + "_RAW.tar")) as ar:
            selected = spots.loc[spots.group.isin(group)]
            for gsm, s in selected.groupby("gsm", sort=True):
                entries = [fn for fn in ar.getnames() if fn.startswith(gsm + "_")]
                xy = _position_table(_read_member(ar, entries, "_tissue_positions"))
                unit = _geometry(xy)
                scale = json.loads(_read_member(ar, entries, "_scalefactors_json.json"))
                pos = xy.loc[s.barcode]
                if not (
                    pos.in_tissue.eq(1).all()
                    and np.array_equal(s[["pxl_row", "pxl_col"]].values, pos[["y_px", "x_px"]].values)
                ):
                    raise ValueError("Registration mismatch for " + gsm)
                if gsm in EXAMPLES:
                    pic = _read_member(ar, entries, "_tissue_lowres_image.png")
                    (target / (gsm + "_tissue_lowres_image.png")).write_bytes(pic)
                n, totals = _pool(pos, s)
                data = pd.DataFrame(
                    dict(
                        gsm=gsm,
                        barcode=s.barcode.to_numpy(),
                        row=pos.row.to_numpy(),
                        col=pos.col.to_numpy(),
                        x_px=pos.x_px.to_numpy(),
                        y_px=pos.y_px.to_numpy(),
                        category=s.cls_event.map(CLS).to_numpy(),
                        pooled_spots=n,
                        pooled_MAOB=totals[:, 0],
                        pooled_markers=totals[:, 1],
                        pooled_UMI=totals[:, 2],
                    )
                )
                if (
                    data.category.isna().any()
                    or not data.category.eq("unclassified").eq(s.group.iloc[0] == "IDH-A").all()
                ):
                    raise ValueError("Unexpected event assignment for " + gsm)
                pieces.append(data)
                m = s[
                    ["gsm", "group", "patient", "sample", "grade", "section_grade", "region"]
                ].drop_duplicates()
                if len(m) != 1:
                    raise ValueError("Non-unique sample metadata for " + gsm)
                sections.append(
                    dict(
                        **m.iloc[0].to_dict(),
                        spots=len(s),
                        um_per_fullres_px=unit,
                        lowres_scale=scale["tissue_lowres_scalef"],
                        example=int(gsm in EXAMPLES),
                    )
                )
    table = pd.concat(pieces, ignore_index=True)
    section_table = pd.DataFrame(sections)
    if len(table) != len(spots) or section_table.example.sum() != 4:
        raise ValueError("Incomplete map cache")
    table.to_csv(target / FILENAME, index=False, compression={"method": "gzip", "mtime": 0})
    section_table.to_csv(target / INDEX, index=False, float_format="%.12g")
    print("Map cache:", len(sections), "sections and", len(table), "spots")


def _load(dest_dir):
    d = Path(dest_dir)
    meta = pd.read_csv(d / INDEX).set_index("gsm")
    maps = pd.read_csv(d / FILENAME)
    maps["maob"] = 1e5 * maps.pooled_MAOB / maps.pooled_UMI
    maps["markers"] = 1e3 * maps.pooled_markers / maps.pooled_UMI
    um = maps.gsm.map(meta.um_per_fullres_px)
    maps["x"] = maps.x_px * um
    maps["y"] = maps.y_px * um
    return meta, {gsm: g for gsm, g in maps.groupby("gsm")}


class _Plate:
    def __init__(self, fig, rect):
        self.fig = fig
        self.W, self.H = fig.get_size_inches() * 25.4
        self.l, self.t, self.w, self.h = rect

    def f(self, x, y):
        return (self.l + x) / self.W, 1 - (self.t + y) / self.H

    def text(self, x, y, text, sz=7, bold=False, ha="center", va="center", **kw):
        return self.fig.text(
            *self.f(x, y),
            text,
            color="black",
            ha=ha,
            va=va,
            fontsize=sz,
            fontweight="bold" if bold else "normal",
            **kw,
        )

    def line(self, x1, y1, x2, y2, lw=0.55, c="black"):
        self.fig.add_artist(
            Line2D(
                *zip(self.f(x1, y1), self.f(x2, y2)),
                lw=lw,
                solid_capstyle="butt",
                color=c,
                transform=self.fig.transFigure,
            )
        )

    def box(self, x, y, w, h, fc="none", ec="black", lw=0.5):
        self.fig.add_artist(
            Rectangle(
                self.f(x, y + h),
                w / self.W,
                h / self.H,
                fc=fc,
                ec=ec,
                lw=lw,
                transform=self.fig.transFigure,
            )
        )

    def axes(self, x, y, w, h):
        ax = self.fig.add_axes([*self.f(x, y + h), w / self.W, h / self.H])
        ax.set_axis_off()
        return ax

    def scale(self, x, y, w, cmap, ticks, unit):
        ax = self.axes(x, y, w, 1.8)
        ax.imshow(
            np.linspace(0, 1, 512)[None, :],
            cmap=cmap,
            interpolation="nearest",
            aspect="auto",
            extent=[0, 1, 0, 1],
        )
        self.box(x, y, w, 1.8, lw=0.35)
        for v in ticks:
            vx = x + v / ticks[-1] * w
            self.line(vx, y + 1.8, vx, y + 2.4, 0.45)
            self.text(vx, y + 3.9, ("≥" if v == ticks[-1] else "") + str(v), 6.3)
        self.text(x + w / 2, y + 7.1, unit, 6.45)


def _limits(d, w, h, fixed=None):
    """Field centred on retained spots. All panels in one row use the same field."""
    mx, my = (d.x.max() + d.x.min()) / 2, (d.y.max() + d.y.min()) / 2
    s = (
        fixed
        if fixed is not None
        else min((w - 0.7) / (d.x.max() - d.x.min() + 140), (h - 0.7) / (d.y.max() - d.y.min() + 140))
    )
    return s, (mx - w / (2 * s), mx + w / (2 * s)), (my + h / (2 * s), my - h / (2 * s))


def _draw(ax, d, mode, limits, group=None, hist=None):
    s, xx, yy = limits
    if mode == "hist":
        image, unit = hist
        h, w = image.shape[:2]
        ax.imshow(
            image,
            extent=[-0.5 * unit, (w - 0.5) * unit, (h - 0.5) * unit, -0.5 * unit],
            aspect="auto",
            origin="upper",
            interpolation="none",
        )
    else:
        if mode == "event":
            colours = d.category.replace({"event-high": group}).map(EVENT)
        elif mode == "maob":
            colours = GREENS(np.clip(d.maob.values / 30.0, 0.0, 1.0))
        elif mode == "markers":
            colours = PURPLES(np.clip(d.markers.values / 50.0, 0.0, 1.0))
        else:
            raise ValueError(mode)
        # Circle size is graphical, not the physical diameter of a capture spot.
        ax.scatter(
            d.x.values,
            d.y.values,
            c=np.asarray(colours),
            marker="o",
            s=(94 * s * 72 / 25.4) ** 2,
            rasterized=True,
            linewidths=0,
        )
    ax.set_xlim(xx)
    ax.set_ylim(yy)


def examples(fig, rect, dest_dir):
    """Four examples from three diagnoses. Target area 180 x 137 mm."""
    p = _Plate(fig, rect)
    meta, maps = _load(dest_dir)
    p.text(2, 4.6, "A", 10, True, "left")
    margin = 31.0
    width = (p.w - margin - 2.0) / 4
    height = (p.h - 20.0) / 4
    for i, title in enumerate(["H&E", "RNA-based classification", "MAOB", "Astrocyte markers"]):
        p.text(
            margin + (i + 0.5) * width, 4.6, title, 8, True, fontstyle="italic" if i == 2 else "normal"
        )
    for j, gsm in enumerate(EXAMPLES):
        h = height - 1.6
        w = width - 2.0
        y = 7.5 + j * height
        d = maps[gsm]
        info = meta.loc[gsm]
        lims = _limits(d, w, h)
        pic = mpimage.imread(Path(dest_dir) / (gsm + "_tissue_lowres_image.png"))
        hist = pic, info.um_per_fullres_px / info.lowres_scale
        for i, mode in enumerate(["hist", "event", "maob", "markers"]):
            ax = p.axes(margin + i * width + 1, y, w, h)
            _draw(ax, d, mode, lims, info.group, hist)
        if j:
            p.line(2, y - 0.8, p.w - 2, y - 0.8, 0.4, "#D4DDE1")
        mid = y + h / 2
        dx = margin / 2
        p.text(
            dx,
            mid - 6.4,
            ["Glioblastoma", "Glioblastoma", "Astrocytoma", "Oligodendroglioma"][j],
            7.35,
            True,
        )
        p.text(
            dx,
            mid - 2.7,
            ["Contrast-enhancing", "Infiltrating", "Tumour grade 4", "Tumour grade 3"][j],
            7.0,
        )
        p.text(dx, mid + 0.7, info.patient if j < 2 else info["sample"], 7.0)
        p.line(dx - 500 * lims[0], mid + 5.3, dx + 500 * lims[0], mid + 5.3, 1.55)
        p.text(dx, mid + 8.0, "1 mm", 6.4)
    y = p.h - 10.7
    for cx, cy, cat, name in [
        (2, y + 1.0, "GBM", "High (+7/−10)"),
        (2, y + 5.8, "IDH-O", "High (1p/19q loss)"),
        (34, y + 1.0, "intermediate", "Intermediate"),
        (34, y + 5.8, "event-low", "Low"),
        (56, y + 1.0, "unclassified", "Unclassified"),
    ]:
        p.box(cx, cy - 1.0, 2.0, 2.0, fc=EVENT[cat], ec="none")
        p.text(cx + 3.1, cy, name, 6.65, ha="left")
    for i, args in enumerate(
        [
            (GREENS, [0, 10, 20, 30], "Counts per 100,000 UMIs"),
            (PURPLES, [0, 25, 50], "Counts per 1,000 UMIs"),
        ]
    ):
        cx = margin + (2.5 + i) * width
        p.scale(cx - 13.5, y, 27.0, *args)


def atlas(fig, rect, dest_dir):
    """One common spatial magnification for all 31 sections, 180 x 83 mm."""
    p = _Plate(fig, rect)
    meta, maps = _load(dest_dir)
    p.text(2, 4.6, "A", 10, True, "left")
    p.text(8, 4.6, "MAOB", 8, True, "left", fontstyle="italic")
    p.text(17.8, 4.6, "across 31 tissue sections", 8, True, "left")
    order = {"infiltrating": 0, "T1 contrast-enhancing": 1, "necrotic": 2, "bulk": 3, "unannotated": 4}
    margin = 25.0
    pitch = (p.w - margin - 2.0) / 13.0
    row = (p.h - 8.0) / 3.0
    w = pitch - 0.5
    h = row - 11.6
    base = min(_limits(d, w, h)[0] for d in maps.values())
    for j, group in enumerate(["GBM", "IDH-A", "IDH-O"]):
        m = meta[meta.group.eq(group)].copy()
        m["order"] = m.region.map(order)
        m = (
            m.sort_values(["patient", "order"], kind="stable")
            if j == 0
            else m.sort_values(["grade", "sample"])
        )
        key = "patient" if j == 0 else "grade"
        y = 8.0 + j * row - (1.7 if j == 1 else 0.0)
        p.text(
            2,
            y + 6.0 + h / 2,
            ["Glioblastoma", "Astrocytoma", "Oligodendroglioma"][j],
            6.7 if j == 2 else 7.0,
            True,
            ha="left",
            linespacing=1.08,
        )
        i = 0
        for label, section in m.groupby(key, sort=False):
            n = len(section)
            x = margin + pitch * i
            p.text(
                x + n * pitch / 2, y + 1.6, label if j == 0 else f"Tumour grade {int(label)}", 6.65, True
            )
            p.line(x + 0.4, y + 3.75, x + pitch * n - 0.4, y + 3.75, 0.55)
            for gsm, entry in section.iterrows():
                x = margin + pitch * i
                d = maps[gsm]
                ax = p.axes(x + 0.25, y + 5.05, w, h)
                _draw(ax, d, "maob", _limits(d, w, h, base))
                if gsm in EXAMPLES:
                    p.box(x + 0.20, y + 5.0, w + 0.1, h + 0.1, lw=0.65)
                sub = REGION[entry.region] if j == 0 else entry["sample"]
                if sub == "Bulk" and section.region.eq("bulk").sum() > 1:
                    sub = "Bulk " + entry["sample"].split("_")[1].split()[0]
                p.text(x + pitch / 2, y + row - 4.4, sub, 6.25)
                if j > 0:
                    p.text(x + pitch / 2, y + row - 1.75, "(" + entry.patient + ")", 6.05)
                i += 1
    p.scale(96, y + 8.0, 30, GREENS, [0, 10, 20, 30], "Counts per 100,000 UMIs")
    p.line(141 - base * 1000, y + 9.0, 141 + base * 1000, y + 9.0, 1.55)
    p.text(141, y + 13.3, "2 mm", 6.5)
    p.box(152, y + 7.3, 3.4, 3.4, lw=0.65)
    p.text(157, y + 9.0, "Shown in Fig. S12A", 6.5, ha="left")
