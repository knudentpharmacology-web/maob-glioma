#!/usr/bin/env python3
"""Audit the eight spatial comparisons and calculate Holm-adjusted P values.

Usage: python verify_spatial.py tests.csv --out spatial_summary.csv
       python verify_spatial.py tests.csv --patients patients.csv

Python 3.9+ standard library. The rank-sum comparisons form one family of three
per denominator. The two paired comparisons are reported separately, unadjusted.
The grid check assumes no ties and no zero paired differences. A match confirms
compatibility with an exact null distribution, not the observed ranks, medians
or underlying spot calls. With --patients, patient counts, medians and two-sided
P values are checked independently from the patient summaries. Ties or zero
differences in that optional input require an explicit reanalysis.
"""

import argparse
import csv
import math
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from statistics import median

PANELS = {"MAOB_cp100k": "B", "MAOB_per_1k_astro": "C"}
COMPARISONS = {
    "GBM malignant vs IDH-A grade 2-3, all spots": ("Grade 2-3 astrocytoma, all eligible spots", 7),
    "GBM malignant vs IDH-A grade 4, all spots": ("Grade 4 astrocytoma, all eligible spots", 3),
    "GBM malignant vs IDH-O malignant": ("Oligodendroglioma, high evidence for 1p and 19q loss", 5),
    "GBM malignant vs GBM non-malignant": ("Glioblastoma, low chr7 - chr10 score, paired", 5),
}
PAIRED = "GBM malignant vs GBM non-malignant"
TESTS = {True: "Wilcoxon signed-rank, paired by patient, exact", False: "Wilcoxon rank-sum, exact"}
P_TOL = Fraction(5, 1_000_000)  # The supplied table rounds P values to five decimal places.
M_TOL = 0.00005001  # Patient values may be rounded to four decimal places.


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def null_grid(n, m, paired):
    """Map the smaller rank statistic to its exact two-sided tail probability."""
    if paired:
        require(n == m, "Paired counts differ")
        counts = Counter(sum(x) for k in range(n + 1) for x in combinations(range(1, n + 1), k))
        total = 2**n
    else:
        counts = Counter(sum(x) - n * (n + 1) // 2 for x in combinations(range(1, n + m + 1), n))
        total = math.comb(n + m, n)
    require(sum(counts.values()) == total, "Incomplete enumeration")
    require(all(counts[v] == counts[max(counts) - v] for v in counts), "Asymmetric null")
    tail = 0
    grid = {}
    for v in range(max(counts) // 2 + 1):
        tail += counts[v]
        grid[v] = min(Fraction(1), Fraction(2 * tail, total))
    return grid


def holm(p):
    """Step-down, monotonically nondecreasing adjusted probabilities."""
    out = {}
    running = Decimal(0)
    for i, key in enumerate(sorted(p, key=p.get)):
        running = max(running, min(Decimal(1), (len(p) - i) * p[key]))
        out[key] = running
    return out


def from_patients(rows, metric, comparison, stat, record):
    """Use individual, unsmoothed patient summaries from spatial_maob.py if supplied."""

    def subset(group, label, grades=None):
        pairs = [
            (r["patient"], float(r[metric]))
            for r in rows
            if r["group"] == group
            and r["set"] == label
            and (grades is None or float(r["grade"]) in grades)
        ]
        require(len(dict(pairs)) == len(pairs), "Duplicate patient within a group")
        require(all(i and math.isfinite(v) for i, v in pairs), "Missing ID or invalid value")
        return dict(pairs)

    a = subset("GBM", "malignant")
    if comparison == PAIRED:
        b = subset("GBM", "non-malignant")
        require(a.keys() == b.keys(), "Unmatched patient IDs")
        diff = [a[k] - b[k] for k in a]
        require(0 not in diff and len(set(map(abs, diff))) == len(a), "Paired zeros or ties")
        positive = sum(i for i, v in enumerate(sorted(diff, key=abs), 1) if v > 0)
        value = min(positive, len(a) * (len(a) + 1) // 2 - positive)
    else:
        if "IDH-O" in comparison:
            b = subset("IDH-O", "malignant")
        else:
            b = subset("IDH-A", "all spots", {4} if "grade 4" in comparison else {2, 3})
        require(not a.keys() & b.keys(), "Unexpected shared patient ID")
        require(len(set(a.values()) | set(b.values())) == len(a) + len(b), "Rank-sum ties")
        u = sum(x > y for x in a.values() for y in b.values())
        value = min(u, len(a) * len(b) - u)
    for name, group in (("a", a), ("b", b)):
        require(len(group) == int(record["n_" + name]), "Patient count mismatch")
        require(
            abs(median(group.values()) - float(record["median_" + name])) <= M_TOL,
            "Patient median mismatch",
        )
    require(value == stat, "Patient rank statistic disagrees with P value")


def audit(rows, patients=None):
    records = {(x["metric"], x["comparison"]): x for x in rows}
    require(
        len(rows) == 8 and set(records) == {(m, c) for m in PANELS for c in COMPARISONS},
        "Expected exactly two metrics and four distinct comparisons per metric",
    )
    results = []
    for metric, panel in PANELS.items():
        p = {c: Decimal(records[metric, c]["p_exact"]) for c in COMPARISONS}
        require(all(v.is_finite() and 0 <= v <= 1 for v in p.values()), "Invalid P value")
        adj = holm({key: v for key, v in p.items() if key != PAIRED})
        require(
            len(set(Decimal(records[metric, c]["median_a"]) for c in p)) == 1,
            "Inconsistent glioblastoma reference medians",
        )
        for c, (label, expected) in COMPARISONS.items():
            r = records[metric, c]
            paired = c == PAIRED
            require(r["test"] == TESTS[paired], "Incorrect pairing or test label")
            n, m = int(r["n_a"]), int(r["n_b"])
            require((n, m) == (5, expected), "Unexpected sample sizes")
            require(
                all(math.isfinite(float(r[k])) and float(r[k]) >= 0 for k in ["median_a", "median_b"]),
                "Invalid median",
            )
            grid = null_grid(n, m, paired)
            compatible = [k for k, v in grid.items() if abs(v - Fraction(p[c])) <= P_TOL]
            require(len(compatible) == 1, f"{metric} / {c}: P value incompatible with unique grid point")
            stat = compatible[0]
            if patients is not None:
                from_patients(patients, metric, c, stat, r)
            results.append(
                dict(
                    panel=panel,
                    metric=metric,
                    reference="Glioblastoma, high chr7 - chr10 score",
                    comparator=label,
                    n_reference=n,
                    n_comparator=m,
                    median_reference=r["median_a"],
                    median_comparator=r["median_b"],
                    test=r["test"],
                    p_reported=str(p[c]),
                    p_holm_from_reported=str(adj.get(c, "")),
                    family="Paired, separate"
                    if paired
                    else f"Panel {panel}, three between-group contrasts",
                    min_possible_p=f"{float(grid[0]):.10f}",
                    exact_grid_compatible="yes",
                    patient_summary_checked="yes" if patients is not None else "no",
                )
            )
    return results


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("tests", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--patients", type=Path)
    args = parser.parse_args()
    results = audit(read_csv(args.tests), None if args.patients is None else read_csv(args.patients))
    if args.out:
        require(
            all(args.out.resolve() != p.resolve() for p in (args.tests, args.patients) if p),
            "Output must differ from input",
        )
        with args.out.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(results)
    for r in results:
        print(
            r["panel"],
            r["comparator"],
            "P =",
            r["p_reported"],
            "Holm =",
            r["p_holm_from_reported"] or "not applied",
        )
    print(
        "PASS: eight tests, consistent sample sizes and test labels, all compatible with no-ties exact grids."
    )
    print("Holm adjustment uses the input P values, with one family of three contrasts per metric.")
    if args.patients is None:
        print("Summary-only check. Patient ranks, medians and spot data were not rederived.")
    else:
        print(
            "Counts, medians and exact rank statistics also matched patient summaries. Spot data were not checked."
        )


if __name__ == "__main__":
    main()
