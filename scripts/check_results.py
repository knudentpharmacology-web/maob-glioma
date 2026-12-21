"""Check reported estimates and derived statistics in the supplementary workbook.

Uses summary data only. No individual-level models are fitted.
"""

import argparse
from collections import namedtuple
from math import erfc, exp, hypot, isclose, log, sqrt
from statistics import NormalDist

from openpyxl import load_workbook


def read(sheet, fields):
    values = iter(sheet.values)
    headers = next(values)
    Row = namedtuple("Row", fields)
    if len(headers) != len(Row._fields):
        raise ValueError(f"{sheet.title}: unexpected number of columns")
    return [Row(*row) for row in values]


def one(rows, **criteria):
    matches = [r for r in rows if all(getattr(r, k) == v for k, v in criteria.items())]
    if len(matches) != 1:
        raise ValueError(f"{criteria}: {len(matches)} rows")
    return matches[0]


class Checks:
    def __init__(self):
        self.n = 0

    def __call__(self, name, actual, expected):
        if isinstance(expected, float):
            ok = isclose(actual, expected, rel_tol=1e-8)
        else:
            ok = actual == expected
        if not ok:
            raise ValueError(f"{name}: {actual!r} != {expected!r}")
        self.n += 1

    def holm(self, rows, n, name):
        self(name, len(rows), n)
        previous = 0
        for i, r in enumerate(sorted(rows, key=lambda x: x.p)):
            previous = min(1.0, max(previous, (n - i) * r.p))
            self(f"{name}, Holm rank {i + 1}", r.holm, float(previous))


def cells(check, rows, sets):
    sign = one(rows, analysis="Fig. 1d")
    check("GSE182109 positive pairs", sign.est, 8)
    check("Sign test, 8 of 8", sign.p, 2.0 ** (1 - sign.est))
    for label, rate in (("aneuploid", 25.4), ("diploid", 23.4)):
        r = one(rows, analysis="CopyKat and myeloid cells", a="Glioma, " + label)
        check(label, round(r.est, 1), rate)
    margin = one(rows, cohort="GSE84465", variable="Astrocyte")
    check("Margin", (round(margin.x * margin.n / 100), margin.n), (33, 87))
    counts = []
    for group, expected in (("positive", 90.5), ("negative", 87.6)):
        r = one(rows, cohort="GSE131928", a="Malignant MAOB-" + group)
        counts.append(r.n)
        check("Chr7/10 " + group, round(100 * r.x / r.n, 1), expected)
    check("GSE131928", (counts[0], sum(counts)), (1131, 4905))

    check("Gene sets", len(sets), 65)
    ordered = sorted(sets, key=lambda x: x.p)
    q = 1.0
    for rank, r in reversed(list(enumerate(ordered, 1))):
        q = min(q, r.p * len(ordered) / rank)
        check("BH " + r.gene_set, r.q, q)
    states = [r for r in sets if r.gene_set.startswith("STATE_")]
    for state, raw, partial, nes, npos in (
        ("AC", 0.217, 0.056, 3.24, 18),
        ("MES1", 0.186, 0.061, 3.21, 16),
    ):
        variable = f"MAOB vs {state}-like"
        before = one(rows, variable=variable, subset="Unadjusted")
        after = one(rows, variable=variable, subset="Adjusted for the other five scores")
        check(state, (before.est, after.est, after.x, after.n), (raw, partial, 15, 15))
        r = one(states, gene_set="STATE_" + state)
        check(
            state + " GSEA", (round(r.nes, 2), r.positive, r.total, r.q < 0.001), (nes, npos, 18, True)
        )


def idh(check, rows, atlas):
    smart = [r for r in rows if r.analysis == "Smart-seq2 detection"]
    all_cells = one(smart, subset="Primary comparison")
    upper = one(smart, subset="Upper tertile of the astrocytic score")
    for r, digits, expected in ((all_cells, 2, (20, 16, 19.9, 0.65)), (upper, 1, (19, 15, 24.8, 1.1))):
        check(r.subset, (r.n, r.m, round(r.x, 1), round(r.y, digits)), expected)
    check("Upper tertile P", round(upper.p, 7), 4.3e-6)

    for family, n in (("Four MAOB contrasts", 4), ("Two genes", 2)):
        check.holm([r for r in atlas if r.family == family], n, family)
    for r in atlas:
        check(f"{r.assay} {r.group} {r.gene} HL", r.shift, (r.left + r.right) / 2)
    for assay, wt, mut in (("Atlas cells", 13.2, 0.33), ("Atlas nuclei", 51.7, 26.1)):
        r = one(atlas, assay=assay, group="Upper tertile, 10 genes", gene="MAOB")
        check(assay, (round(r.x, 1), round(r.y, 2 if mut < 1 else 1)), (wt, mut))
    matched = [r for r in rows if r.subset == "Donors eligible for both comparisons"]
    tertile = one(matched, variable="Upper tertile of the ten-gene astrocytic score")
    alpc = one(matched, variable="ALPC")
    delta = one(matched, a="Upper tertile")
    check("Matched donors", (tertile.n, tertile.m, alpc.n, alpc.m), (18, 9, 18, 9))
    check("ALPC difference", delta.est, tertile.est - alpc.est)
    full = one(atlas, assay="Atlas cells", group="Upper tertile, 10 genes")
    check(
        "Donor selection",
        tuple(round(r, 1) for r in (full.shift, tertile.est, alpc.est)),
        (11.2, 8.2, 7.9),
    )


def tissue(check, rows):
    bulk = [r for r in rows if r.cohort == "TCGA" and r.variable == "MAOB expression (VST)"]
    for subset, reported in (
        ("All patients", (2.24, 2.0, 2.48)),
        ("Adjusted for purity, sex, age, grade", (2.59, 2.21, 2.97)),
    ):
        r = one(bulk, subset=subset)
        check(subset, tuple(round(v, 2) for v in (r.est, r.lo, r.hi)), reported)
    methyl = [r for r in rows if r.analysis == "Fig. 4e"]
    check.holm(methyl, 6, "Promoter methylation")
    check("Complete cases", sum(r.n for r in methyl), 582)
    mutant = [r.est for r in methyl if r.subset.startswith("IDH-mutant")]
    check(
        "Mutant strata", (len(mutant), round(min(mutant), 2), round(max(mutant), 2)), (4, -0.77, -0.51)
    )
    for sex, value in (("male", 0.08), ("female", 0.16)):
        r = one(methyl, subset=f"IDH-wildtype, {sex}")
        check(sex, round(r.est, 2), value)
    for analysis, n in (("Background methylation", 4), ("Promoter probe sensitivity", 28)):
        rho = [r.est for r in rows if r.analysis == analysis and r.subset.startswith("IDH-mutant")]
        check(analysis, (len(rho), max(rho) < 0), (n, True))

    grades = [r for r in rows if r.analysis == "Expression by grade"]
    check.holm(grades, 3, "Grade")
    check("Grade medians", all(r.x > r.y for r in grades), True)
    trend = [r for r in rows if r.analysis == "Fig. 5e" and r.subset == "Grades 2–4"]
    for label, n, rho in (("All", 777, 0.31), ("IDH-mutant", 439, -0.09), ("IDH-wildtype", 338, -0.29)):
        r = one(trend, a=label)
        check("Grade " + label, (r.n, round(r.est, 2)), (n, rho))


def spatial(check, rows):
    groups = ("Grade 2–3 astrocytoma", "Grade 4 astrocytoma", "Oligodendroglioma, high score")
    for panel, expected in (("Fig. S4b", (0.220, 0.786, 0.444)), ("Fig. S4c", (0.015, 0.071, 0.032))):
        family = [r for r in rows if r.analysis == panel and r.holm is not None]
        check.holm(family, 3, panel)
        for group, n, p in zip(groups, (7, 3, 5), expected):
            r = one(family, b=group)
            check(group, (r.n, r.m, round(r.holm, 3)), (5, n, p))
    paired = one(rows, analysis="Fig. S4b", b="Glioblastoma, low score")
    check(
        "GBM pairs",
        (paired.n, paired.m, round(paired.x, 1), round(paired.y, 1), paired.p),
        (5, 5, 9.9, 10.6, 0.4375),
    )
    r = one(rows, analysis="Spatial correlations", variable="MAOB vs chromosome 7 minus 10 score")
    check("Regional score", (r.n, round(r.est, 3)), (11, 0.036))


def survival(check, rows):
    z = NormalDist().inv_cdf(0.975)
    stratified = "Age, grade and sex. Stratified by IDH and 1p/19q subtype."
    all_patients = "All patients"

    def model(cohort, adjustment, population=all_patients, endpoint="OS"):
        return one(
            rows,
            cohort=cohort,
            population=population,
            adjustment=adjustment,
            endpoint=endpoint,
            gene="MAOB",
        )

    def se(r):
        return log(r.hi / r.lo) / (2 * z)

    for r, expected in (
        (model("TCGA", "Unadjusted"), (768, 1.83, 1.61, 2.08)),
        (model("TCGA", stratified), (768, 1.01, 0.87, 1.18)),
        (model("GLASS", stratified), (132, 0.71, 0.55, 0.91)),
        (model("TCGA", stratified, endpoint="PFS"), (767, 0.98, 0.86, 1.12)),
        (one(rows, population="IDH-wildtype, grade 4"), (188, 0.96, 0.82, 1.14)),
    ):
        check(
            f"{r.cohort} {r.endpoint} {r.adjustment}",
            (r.n, round(r.hr, 2), round(r.lo, 2), round(r.hi, 2)),
            expected,
        )
    ratios = [r for r in rows if r.cohort == "GLASS / TCGA"]
    check.holm(ratios, 2, "Survival ratios")
    for r in ratios:
        tcga = model("TCGA", r.adjustment, r.population)
        glass = model("GLASS", r.adjustment, r.population)
        ratio = glass.hr / tcga.hr
        error = hypot(se(glass), se(tcga))
        check(r.population, r.ratio, ratio)
        check("Ratio lower CI", r.lo, ratio * exp(-z * error))
        check("Ratio upper CI", r.hi, ratio * exp(z * error))
        check("Ratio Wald P", r.p, erfc(abs(log(ratio)) / (sqrt(2) * error)))
    r = one(ratios, population=all_patients)
    check(
        "Adjusted ratio",
        (round(r.ratio, 2), round(r.lo, 2), round(r.hi, 2), round(r.holm, 3)),
        (0.70, 0.52, 0.94, 0.036),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", required=True, metavar="tables.xlsx")
    args = parser.parse_args()
    wb = load_workbook(args.tables, data_only=True, read_only=True)
    try:
        rows = read(
            wb["Table S2"],
            "analysis cohort method measure variable subset a b n m x y est lo hi p holm notes",
        )
        atlas = read(
            wb["Table S2b"],
            "assay family group gene control n m profiles_wt profiles_mut x y shift lo hi u p holm left right",
        )
        sets = read(
            wb["Table S3"],
            "gene_set genes es nes p q leading total positive adj q_adj pooled q_pool prior sign",
        )
        cox = read(
            wb["Table S4"],
            "cohort endpoint gene population adjustment n events hr ratio lo hi p holm ph notes",
        )
    finally:
        wb.close()
    check = Checks()
    cells(check, rows, sets)
    idh(check, rows, atlas)
    tissue(check, rows)
    spatial(check, rows)
    survival(check, cox)
    print(f"{check.n} checks passed (Tables S2, S2b, S3 and S4)")


if __name__ == "__main__":
    main()
