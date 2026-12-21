"""Audit Fig. S4 by aggregating unpooled spots and enumerating patient ranks.
Run from the full package after generating the panel CSVs. No external packages.
"""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import csv
import gzip
from statistics import median
from math import comb, isclose

if not __debug__:
    raise RuntimeError("Run without -O so the verification assertions are enabled.")
base = Path(__file__).resolve().parents[1]
data = defaultdict(Counter)
seen = set()
with gzip.open(base / "inputs/Visium/spots.csv.gz", "rt") as f:
    for row in csv.DictReader(f):
        key = (row["gsm"], row["barcode"])
        assert key not in seen and int(row["total"]) >= 500
        seen.add(key)
        for where in (
            "All",
            {"malignant": "High", "non-malignant": "Low"}.get(row["cls_event"], "Other")
            if row["group"] != "IDH-A"
            else "Unclassified",
        ):
            d = data[row["patient"], where]
            d.update(
                spots=1,
                MAOB_UMI=int(float(row["MAOB_n"])),
                total_UMI=int(row["total"]),
                marker_UMI=int(float(row["astro_n"])),
            )
assert len(seen) == 68743


def ranksum(x, y):
    pool = sorted(x + y)
    assert len(set(pool)) == len(pool)
    obs = sum(pool.index(v) + 1 for v in x)
    extreme = abs(2 * obs - (len(pool) + 1) * len(x))
    count = sum(
        abs(2 * sum(c) - (len(pool) + 1) * len(x)) >= extreme
        for c in combinations(range(1, len(pool) + 1), len(x))
    )
    return count / comb(len(pool), len(x))


def signed_rank(high, low):
    """Two-sided exact null distribution of signed ranks for five pairs."""
    diffs = [high[k] - low[k] for k in sorted(high)]
    magnitudes = sorted(abs(x) for x in diffs)
    assert len(diffs) == 5 and 0 not in magnitudes and len(set(magnitudes)) == 5
    obs = abs(sum((1 if x > 0 else -1) * (magnitudes.index(abs(x)) + 1) for x in diffs))
    signs = product((-1, 1), repeat=5)
    return sum(abs(sum(j * s for j, s in enumerate(z, 1))) >= obs for z in signs) / 32


def near(a, b):
    assert isclose(float(a), float(b), rel_tol=1e-9), (a, b)


for panel, variable, factor, den in (
    ("B", "MAOB_cp100k", 100000, "total_UMI"),
    ("C", "MAOB_per_1k_astro", 1000, "marker_UMI"),
):
    with open(base / f"source_data/csv/FigureS4{panel}.csv") as f:
        records = list(csv.DictReader(f))
    for analysis in ("As plotted", "All spots"):
        vals = defaultdict(dict)
        samples = defaultdict(list)
        for r in records:
            if r["analysis"] != analysis:
                continue
            pid = r["patient"]
            k = r["group"]
            if k == "IDH-A":
                k += "4" if r["grade"] == "4" else "23"
            if r["stratum"] == "Low":
                k = "paired"
            assert pid not in vals[k]
            a = data[pid, r["stratum"]]
            for key in ("MAOB_UMI", "spots", "total_UMI", "marker_UMI"):
                near(r[key], a[key])
            value = factor * a["MAOB_UMI"] / a[den]
            near(r[variable], value)
            vals[k][pid] = value
            samples[k].append(r)
        labs = ("IDH-A23", "IDH-A4", "IDH-O")
        assert [len(vals[k]) for k in ("GBM",) + labs] == [5, 7, 3, 5]
        for k in vals:
            for r in samples[k]:
                near(r["median"], median(vals[k].values()))
        if analysis == "As plotted":
            assert vals["GBM"].keys() == vals["paired"].keys()
            matched = signed_rank(vals["GBM"], vals["paired"])
            for r in samples["paired"]:
                near(r["P_exact"], matched)
                assert not r["P_Holm"]
            print("S4" + panel, "paired P", matched)
        else:
            assert sum(int(r["spots"]) for k in vals for r in samples[k]) == len(seen)
        p = {k: ranksum(list(vals["GBM"].values()), list(vals[k].values())) for k in labs}
        holm = 0.0
        for i, k in enumerate(sorted(p, key=p.get)):
            holm = min(1.0, max(holm, p[k] * (3 - i)))
            for r in samples[k]:
                near(r["P_exact"], p[k])
                near(r["P_Holm"], holm)
            print("S4" + panel, analysis, k, "P and Holm P", round(p[k], 7), round(holm, 7))
print(
    "PASS. Checked 68,743 spot keys, patient totals, medians, 12 independent-group tests and two paired tests."
)
