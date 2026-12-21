"""Validate Fig. 5E, intermediate Fig. S5A and the six TCGA grade estimates in Table S2.

Run from the extracted full package with python verification/grade_validation.py.
Add --bootstrap to check the percentile limits using NumPy and 10,000 patient
resamples. No network access or output files are needed. The expression values
come from the supplied TCGA patient table. This check does not refit DESeq2.
"""

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path
from statistics import correlation, median

ROOT = Path(__file__).resolve().parents[1]
GROUPS = (("All", None), ("IDH-mutant", "mut"), ("IDH-wildtype", "wt"))
GRADES = ("G2", "G3", "G4")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def by_patient(path):
    data = rows(path)
    index = {r["patient"]: r for r in data}
    check("" not in index and len(index) == len(data), f"Missing or repeated patient in {path}")
    return index


def clinical(study, entity, field):
    path = ROOT / "inputs/data/cbioportal" / f"clin__{study}__{entity}.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    return {r[entity.lower() + "Id"]: r["value"] for r in data if r["clinicalAttributeId"] == field}


def cohort():
    """Reconstruct project, historical grade, IDH and subtype from cached clinical records."""
    data = by_patient("inputs/recalc/bulk_idh_patients_TCGA.csv")
    pan = "lgggbm_tcga_pub"
    study = clinical(pan, "PATIENT", "STUDY")
    grade = clinical(pan, "SAMPLE", "GRADE")
    lgg = clinical("lgg_tcga_pan_can_atlas_2018", "SAMPLE", "GRADE")
    status = clinical(pan, "SAMPLE", "IDH_STATUS")
    subtype = clinical(pan, "SAMPLE", "IDH_CODEL_SUBTYPE")
    projects = {"Glioblastoma multiforme": "GBM", "Brain Lower Grade Glioma": "LGG"}
    for patient, r in data.items():
        sample = r["sample"]
        project = projects[study[patient]]
        g = "G4" if project == "GBM" else lgg.get(sample, grade.get(sample, "NA"))
        idh = {"WT": "wt", "Mutant": "mut", None: "NA"}[status.get(sample)]
        group = subtype.get(sample, "IDHwt" if idh == "wt" else "NA")
        check(
            sample == patient + "-01" and math.isfinite(float(r["MAOB"])), f"Sample or MAOB: {patient}"
        )
        check(
            (project, g, idh, group) == (r["project"], r["grade"], r["idh"], r["idh3"]),
            f"Clinical annotation mismatch: {patient}",
        )
    check(len(data) == 798 and sum(r["idh"] == "NA" for r in data.values()) == 20, "IDH denominator")
    check(sum(r["grade"] == "NA" for r in data.values()) == 1, "Grade denominator")
    graded = {k: r for k, r in data.items() if r["idh"] != "NA" and r["grade"] != "NA"}
    classified = {k: r for k, r in graded.items() if r["idh3"] != "NA"}
    omitted = [r for k, r in graded.items() if k not in classified]
    check(
        len(graded) == 777
        and len(classified) == 775
        and all((r["grade"], r["idh"]) == ("G4", "mut") for r in omitted),
        "Fig. 5E and intermediate S5A eligibility",
    )
    return graded, classified


def check_panel(name, expected):
    prefix = "intermediate/" if name == "S5A" and (ROOT / "intermediate").is_dir() else ""
    panel = by_patient(prefix + f"source_data/csv/Figure{name}.csv")
    check(panel.keys() == expected.keys(), f"Patients in Fig. {name}")
    for key, r in expected.items():
        row = panel[key]
        fields = ("grade", "idh", "project") if name == "5E" else ("grade",)
        check(
            all(row[f] == r[f] for f in fields)
            and (row["idh_1p19q"] or "NA") == r["idh3"]
            and math.isclose(float(row["MAOB"]), float(r["MAOB"]), rel_tol=1e-9),
            f"Fig. {name} data mismatch: {key}",
        )


def midranks(x):
    freq = Counter(x)
    ranks = {}
    n = 0
    for value, count in sorted(freq.items()):
        ranks[value] = n + (count + 1) / 2
        n += count
    return [ranks[v] for v in x]


def bootstrap(x, y, rng):
    """Use sampling frequencies to reconstruct tied midranks in each replicate."""
    import numpy as np

    n = len(x)
    gx = np.unique(x, return_inverse=True)[1]
    order = np.argsort(y)
    check(len(set(y)) == n, "The reference MAOB values must be distinct for this implementation")
    # Rows are resamples in the original TCGA patient order. Columns are sorted by MAOB.
    groups = np.eye(gx.max() + 1)[gx[order]]
    values = []
    for _ in range(50):
        draws = rng.integers(n, size=(200, n)) + np.arange(200)[:, None] * n
        w = np.bincount(draws.ravel(), minlength=200 * n).reshape(200, n)[:, order]
        h = w @ groups
        # Subtract (n + 1)/2 to centre the midranks.
        a = (h.cumsum(1) - (h + n) / 2)[:, gx[order]]
        b = w.cumsum(1) - (w + n) / 2
        den = np.sqrt((w * a**2).sum(1) * (w * b**2).sum(1))
        values.extend((w * a * b).sum(1) / den)
    check(np.isfinite(values).all(), "Undefined bootstrap correlation")
    return np.quantile(values, [0.025, 0.975])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bootstrap", action="store_true", help="Verify percentile CIs (requires NumPy)"
    )
    args = parser.parse_args()
    if args.bootstrap:
        import numpy as np

        rng = np.random.default_rng(20261218)
    a, b = cohort()
    check_panel("5E", a)
    check_panel("S5A", b)
    print(
        "TCGA: 798 patients, 20 without IDH and 1 other without grade. Fig. 5E n=777, intermediate S5A n=775."
    )
    for grade, expected in zip(GRADES, [(21, 226), (73, 192), (244, 21)]):
        s = [r for r in a.values() if r["grade"] == grade]
        check({r["project"] for r in s} == {"GBM" if grade == "G4" else "LGG"}, grade + " project")
        wt, mut = [[float(r["MAOB"]) for r in s if r["idh"] == g] for g in ("wt", "mut")]
        check(
            (len(wt), len(mut)) == expected and median(wt) > median(mut),
            grade + " composition or medians",
        )
        print(
            f"{grade}: wildtype {len(wt)}/{len(s)} ({len(wt) / len(s):.1%}), "
            f"median MAOB {median(wt):.3f} vs {median(mut):.3f} in mutants"
        )
    table = [r for r in rows("tables/TableS2.csv") if r["source"] == "grade.py (Figure 5E)"]
    lookup = {(r["subset"], r["group_a"]): r for r in table}
    check(len(table) == len(lookup) == 6, "Expected six distinct grade rows in Table S2")
    for scope, grades in [("Grades 2–4", GRADES), ("Grades 2–3", GRADES[:2])]:
        for label, status in GROUPS:
            s = [
                r for r in a.values() if r["grade"] in grades and (status is None or r["idh"] == status)
            ]
            x = [int(r["grade"][1]) for r in s]
            y = [float(r["MAOB"]) for r in s]
            rho = correlation(midranks(x), midranks(y))
            t = lookup[scope, label]
            lo, hi = float(t["ci_low"]), float(t["ci_high"])
            check(
                t["cohort"] == "TCGA"
                and int(t["n_a"]) == len(s)
                and abs(float(t["estimate"]) - rho) < 1e-9
                and -1 <= lo <= rho <= hi <= 1,
                f"{scope} {label}",
            )
            if args.bootstrap:
                low, high = bootstrap(x, y, rng)
                check(max(abs(low - lo), abs(high - hi)) < 1e-9, f"Bootstrap limits: {scope} {label}")
            print(f"{scope}, {label}: n={len(s)}, Spearman rho={rho:.6f}")
    print(
        "PASS: clinical mappings, Fig. 5E and intermediate S5A, counts, medians and Table S2 correlations"
        + (" including bootstrap limits." if args.bootstrap else ".")
    )


if __name__ == "__main__":
    main()
