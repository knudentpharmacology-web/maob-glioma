"""Check grade-specific TCGA location shifts by ordered pairwise differences."""

import argparse
from collections import Counter
import csv
from math import ceil, sqrt, isclose
from statistics import NormalDist
import sys

from openpyxl import load_workbook
from scipy.stats import mannwhitneyu


def bounds(x, y):
    d = sorted(a - b for a in x for b in y)
    m, n = len(d), len(x) + len(y)
    ties = sum(t**3 - t for sample in (x, y) for t in Counter(sample).values())
    sd = sqrt(m * (n + 1 - ties / (n * (n - 1))) / 12)
    k = ceil(m / 2 - 0.5 - NormalDist().inv_cdf(0.975) * sd)
    if not 1 <= k <= m // 2:
        raise ValueError("Confidence limits unavailable")
    return (d[(m - 1) // 2], d[m // 2]), (d[k - 1], d[-k])


def check(path, patients):
    wb = load_workbook(path, read_only=True, data_only=True)
    seen = set()
    tol = sys.float_info.epsilon**0.25
    for r in wb["Table S2"].values:
        if (
            r[1] != "TCGA"
            or r[2] != "Wilcoxon rank-sum test"
            or r[4] != "MAOB expression (VST)"
            or r[0] != "Bulk RNA expression"
            or r[5] not in {"Grades 2–3", "Grade 4"}
        ):
            continue
        grade = r[5]
        codes = {"G2", "G3"} if grade == "Grades 2–3" else {"G4"}
        groups = [
            [float(p["MAOB"]) for p in patients if p["grade"] in codes and p["idh"] == g]
            for g in ("wt", "mut")
        ]
        x, y = groups
        if grade in seen or (len(x), len(y)) != tuple(r[8:10]):
            raise ValueError(f"{grade}: sample counts")
        seen.add(grade)
        median, ci = bounds(x, y)
        p = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic").pvalue
        print(f"{grade} n={len(x)}/{len(y)} shift={r[12]:.9g} median={median} CI={ci} P={p:.9g}")
        if not isclose(p, r[15], rel_tol=1e-8):
            raise ValueError(f"{grade}: Wilcoxon P")
        if not median[0] - tol <= r[12] <= median[1] + tol:
            raise ValueError(f"{grade}: location shift")
        if max(abs(a - b) for a, b in zip(ci, r[13:15])) > tol:
            raise ValueError(f"{grade}: confidence limits")
    wb.close()
    if seen != {"Grades 2–3", "Grade 4"}:
        raise ValueError(f"Missing grade groups: {seen}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("patients")
    p.add_argument("workbooks", nargs="+")
    args = p.parse_args()
    with open(args.patients, encoding="utf-8-sig") as stream:
        patients = list(csv.DictReader(stream))
    for i, wb in enumerate(args.workbooks, 1):
        print(f"Workbook {i}")
        check(wb, patients)
