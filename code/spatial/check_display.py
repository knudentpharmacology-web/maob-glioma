"""Independent check of display-only neighbourhood counts via the exact lattice norm."""

from pathlib import Path
import gzip, tarfile, sys
import pandas as pd
import numpy as np

cache = Path(sys.argv[1])
src = Path(sys.argv[2])
geo = Path(sys.argv[3])
maps = pd.read_csv(cache / "map_spots.csv.gz")
meta = pd.read_csv(cache / "map_sections.csv")
spots = pd.read_csv(
    src, usecols=["gsm", "barcode", "total", "MAOB_n", "astro_n", "cls_event"], keep_default_na=False
)
merged = maps.merge(spots, on=["gsm", "barcode"], validate="one_to_one")
assert len(merged) == len(spots) == len(maps)
print("Rechecking", len(merged), "spot neighbourhoods on", len(meta), "sections")
for gsm, d in merged.groupby("gsm"):
    # distance^2 in um = 2,500*(3*dr^2+dc^2), 200 um -> 16
    offsets = [
        (dr, dc)
        for dr in range(-2, 3)
        for dc in range(-4, 5)
        if (dr + dc) % 2 == 0 and 3 * dr * dr + dc * dc <= 16
    ]
    assert len(offsets) == 19
    grid = np.zeros((90, 180, 4), np.int64)
    i, j = d.row.to_numpy() + 3, d.col.to_numpy() + 5
    grid[i, j, :] = np.column_stack([d.total, d.MAOB_n, d.astro_n, np.ones(len(d), int)])
    pooled = sum(grid[i + dr, j + dc, :] for dr, dc in offsets)
    assert (pooled == d[["pooled_UMI", "pooled_MAOB", "pooled_markers", "pooled_spots"]].values).all()
    assert np.array_equal(
        d.category,
        d.cls_event.map(
            {
                "malignant": "event-high",
                "mixed": "intermediate",
                "non-malignant": "event-low",
                "": "unclassified",
            }
        ),
    )
print("Pooled counts, lattice neighbourhood size and event categories match every row")
for a in ("GSE237183", "GSE341225"):
    with tarfile.open(geo / (a + "_RAW.tar")) as ar:
        for name in ar.getnames():
            if "_tissue_lowres_image.png.gz" not in name:
                continue
            g = name.split("_")[0]
            if g in meta.loc[meta.example.eq(1), "gsm"].values:
                assert (cache / (g + "_tissue_lowres_image.png")).read_bytes() == gzip.decompress(
                    ar.extractfile(name).read()
                )
                print("GEO H&E bytes identical", g)
print("PASS")
