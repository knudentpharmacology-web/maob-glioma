"""Cross-check patient and donor estimates against the corresponding panel data."""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from statistics import median


def read(root, name):
    with (root / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def panel(root, name):
    if name in ("S4D", "S11C", "S6C"):
        return read(root, f"intermediate/source_data/csv/Figure{name}.csv")
    return read(root, f"source_data/csv/Figure{name}.csv")


def check(condition, label):
    if not condition:
        raise ValueError(label)


def equal(a, b, label, tolerance=1e-9):
    check(
        math.isclose(float(a), float(b), rel_tol=tolerance, abs_tol=1e-12),
        f"{label} differs ({a} vs {b})",
    )


def one(rows, **conditions):
    matches = [r for r in rows if all(r[k] == v for k, v in conditions.items())]
    check(len(matches) == 1, f"Expected a single match for {conditions}, got {len(matches)}")
    return matches[0]


def check_states(root):
    records = read(root, "verification/cells/validation/GSE182109_states.csv")
    adjusted = [r for r in panel(root, "2A") if r["data_set"] == "GSE182109"]
    summaries = panel(root, "S4D")
    table = read(root, "tables/TableS2.csv")
    estimators = {
        "Unadjusted": "unadj",
        "Given the other five modules": "adj",
        "Given the other five + log(genes per cell)": "depth",
    }
    check(len(adjusted) == len(records) == 90 and len(summaries) == 18, "State table sizes")
    for row in records:
        match = one(adjusted, patient=row["Patient"], module=row["module"] + "-like")
        equal(round(float(row["adj"]), 3), match["partial_rho"], "Figure 2A")
    print("Intermediate S4D | state | median Spearman rho (number positive/15)")
    print("Columns: unadjusted, other five states, other five states plus depth")
    for module in ("AC", "MES1", "MES2", "OPC", "NPC1", "NPC2"):
        patients = [r for r in records if r["module"] == module]
        check(len({r["Patient"] for r in patients}) == len(patients) == 15, module)
        detail = []
        for label, key in estimators.items():
            summary = one(summaries, row=module + "-like", estimate=label)
            vals = [float(r[key]) for r in patients]
            m, positive = round(median(vals), 3), sum(v > 0 for v in vals)
            equal(m, summary["median_rho"], module + " " + key)
            equal(positive, summary["patients_positive"], module + " positive")
            equal(len(vals), summary["patients"], module + " denominator")
            reported = one(
                table,
                cohort="GSE182109",
                analysis="Within-tumour correlations",
                variable="MAOB vs " + module + "-like",
                subset=label,
            )
            equal(m, reported["estimate"], "Table S2 state median")
            equal(positive, reported["value_a"], "Table S2 state count")
            detail.append(f"{m:.3f} ({positive}/15)")
        print(module, *detail, sep=" | ")


def check_atlas(root):
    records = read(root, "inputs/Zaman/zaman_donor_counts.csv")
    groups = ("IDHwt", "IDHmut")
    data = {}
    for r in records:
        key = (r["modality"], r["donor"])
        cell_group = data.setdefault(key, {"idh": r["idh"]})
        check(cell_group["idh"] == r["idh"] and r["idh"] in groups, "Donor IDH label")
        check(r["stratum"] not in cell_group, "Duplicate donor stratum")
        hits, n = int(r["MAOB_positive"]), int(r["n"])
        check(0 <= hits <= n, "Detection numerator")
        cell_group[r["stratum"]] = (hits, n)
    check(len({donor for _, donor in data}) == len(data) == 56, "Unique donors")
    for obs in data.values():
        obs["non_ALPC"] = tuple(a - b for a, b in zip(obs["all"], obs["ALPC"]))

    def compare(summary, mode, group, common=False):
        rates, totals = {k: [] for k in groups}, Counter()
        for (modality, _), obs in data.items():
            if modality != mode:
                continue
            if common and min(obs[g][1] for g in ("ALPC", "high_ac10")) < 20:
                continue
            hits, n = obs[group]
            if n < 20:
                continue
            label = obs["idh"]
            rates[label].append(100 * hits / n)
            totals[label] += n
        for label, suffix in zip(groups, ("wt", "mut")):
            equal(len(rates[label]), summary["n_" + suffix], "Donors")
            equal(totals[label], summary["cells_" + suffix], "Cells or nuclei")
            equal(median(rates[label]), summary["median_" + suffix + "_pct"], "Median")
        wt, mut = (rates[g] for g in groups)
        shift = median(x - y for x in wt for y in mut)
        equal(shift, summary["hl_pp"], "Hodges-Lehmann shift")
        print(
            f"{mode} {group}" + (" (common donors)" if common else ""),
            f"n={len(wt)}/{len(mut)}",
            f"medians={median(wt):.4f}%/{median(mut):.4f}%",
            f"shift={shift:.4f} pp",
            sep=" | ",
        )
        return shift

    print("S3D and intermediate S11C | donors, wildtype/mutant, and wildtype minus mutant")
    s3 = panel(root, "S3D")
    for mode in ("cell", "nucleus"):
        for group in ("all", "high_ac10"):
            compare(one(s3, modality=mode, gene="MAOB", analysis=group), mode, group)
    s11 = panel(root, "S11C")
    table = read(root, "tables/TableS2.csv")
    for row in s11:
        reported = one(table, cohort="Zaman atlas", variable=row["analysis"], subset=row["scope"])
        for key1, key2 in [
            ("n_wt", "n_a"),
            ("n_mut", "n_b"),
            ("hl_pp", "estimate"),
            ("median_wt_pct", "value_a"),
            ("median_mut_pct", "value_b"),
        ]:
            equal(row[key1], reported[key2], "Table S2 donor analysis " + key1)
    check(len(s11) == 6, "Intermediate S11C size")
    for label, group in (("All malignant cells", "all"), ("Excluding ALPC", "non_ALPC")):
        compare(one(s11, scope="All donors", analysis=label), "cell", group)
    common_shifts = []
    for label, group in (("Upper tertile", "high_ac10"), ("ALPC", "ALPC")):
        compare(one(s11, scope="Eligible per definition", analysis=label), "cell", group)
        common_row = one(s11, scope="Eligible for both", analysis=label)
        common_shifts.append(compare(common_row, "cell", group, common=True))
    contrast = common_shifts[0] - common_shifts[1]
    equal(contrast, common_row["upper_minus_alpc_HL_pp"], "Common donor contrast")
    reported = one(table, cohort="Zaman atlas", variable="MAOB detection", subset="Eligible for both")
    equal(contrast, reported["estimate"], "Table S2 donor contrast")
    print(f"Common donors, upper tertile minus ALPC shift = {contrast:.4f} pp")


def check_survival(root):
    models = panel(root, "5A")
    independent = read(root, "verification/results/cox_47.csv")
    check(len(models) == 10, "Figure 5A size")
    for m in models:
        intermediate = one(
            independent, cohort=m["cohort"], endpoint="OS", gene="MAOB", model=m["model_full"]
        )
        for key, calc in (
            ("HR_per_SD", "calc_hr"),
            ("ci_low", "calc_low"),
            ("ci_high", "calc_high"),
            ("n", "n"),
            ("events", "events"),
        ):
            equal(m[key], intermediate[calc], "Figure 5A " + key, 1e-7)
        if m["model"] == "Unadjusted" or "strata:idh3" in m["adjusted_for"]:
            print(
                f"5A {m['cohort']} {m['model']} | HR {float(m['HR_per_SD']):.3f} "
                f"({float(m['ci_low']):.3f} to {float(m['ci_high']):.3f})"
            )
    table = read(root, "tables/TableS4.csv")
    check(len(table) == 49, "Table S4 model and contrast count")
    ratios = panel(root, "S6C")
    check(len(ratios) == 2, "Intermediate S6C size")
    for row in ratios:
        tcga, glass = [
            float(one(models, cohort=c, model_full=row["model"])["HR_per_SD"]) for c in ("TCGA", "GLASS")
        ]
        equal(glass / tcga, row["hr_ratio_glass_over_tcga"], "Intermediate S6C HR ratio")
        reported = one(table, cohort="GLASS / TCGA", model=row["model"])
        for key in ("hr_ratio_glass_over_tcga", "ci_low", "ci_high", "p_holm"):
            equal(row[key], reported[key], "Table S4 cohort contrast " + key)
    cases = panel(root, "5B")
    split = median(float(r["MAOB"]) for r in cases)
    check(len({r["patient"] for r in cases}) == len(cases) == 768, "TCGA patients")
    counts, wildtype = Counter(), Counter()
    for row in cases:
        label = "High" if float(row["MAOB"]) > split else "Low"
        check(label == row["MAOB_group"], "Figure 5B median split")
        counts[label] += 1
        wildtype[label] += row["idh_1p19q"] == "IDHwt"
    check(counts == {"High": 384, "Low": 384}, "Figure 5B denominators")
    check(wildtype == {"High": 266, "Low": 70}, "Figure 5B IDH-wildtype counts")
    print("5B IDH-wildtype: 266/384 above median, 70/384 below median")


def check_methylation(root):
    a = panel(root, "4E")
    b = panel(root, "S6B")
    table = read(root, "tables/TableS2.csv")
    check(
        len(a) == 6 and len(b) == 12 and sum(int(row["n"]) for row in a) == 582,
        "Complete cases and number of estimates",
    )
    names = {"IDHwt": "IDH-wt", "IDHmut-codel": "IDH-mut codel", "IDHmut-non-codel": "IDH-mut non-codel"}
    vals = []
    for row in a:
        k = row["subtype"]
        reported = one(table, source="paper_figures.R (Figure 4E)", subset=names[k] + ", " + row["sex"])
        for col in ("ci_low", "ci_high", "p_holm", "p"):
            equal(row[col], reported[col], "Table S2 methylation " + col)
        equal(row["partial_rho_purity_grade"], reported["estimate"], "Table S2 methylation estimate")
        unadjusted_bg = one(b, idh=k, sex=row["sex"], analysis="all")
        equal(
            row["partial_rho_purity_grade"],
            unadjusted_bg["partial_spearman_rho"],
            "Figure 4E and S6B baseline",
        )
        adjusted_bg = one(b, idh=k, sex=row["sex"], analysis="background_adjusted")
        equal(row["n"], adjusted_bg["n"], "Figure 4E and S6B sample")
        if k.startswith("IDHmut"):
            vals.append(float(row["partial_rho_purity_grade"]))
            check(float(adjusted_bg["partial_spearman_rho"]) < 0, "Background adjustment")
    check(
        len(vals) == 4 and round(min(vals), 2) == -0.77 and round(max(vals), 2) == -0.51,
        "IDH-mutant correlation range",
    )
    print(f"4E and S6B | six strata, 582 patients, mutant rho range {min(vals):.3f} to {max(vals):.3f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path.cwd())
    root = parser.parse_args().root
    check_states(root)
    check_atlas(root)
    check_survival(root)
    check_methylation(root)
    print("PASS: selected panel estimates agree with the intermediate data.")


if __name__ == "__main__":
    main()
