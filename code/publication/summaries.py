"""Export supplementary tables from panel data."""

import csv
import gzip
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path
from statistics import median


def _read(p):
    with p.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _write(p, rows, fields=None):
    with p.open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=fields or list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def _check(x, y):
    if not math.isclose(float(x), float(y), rel_tol=1e-9, abs_tol=0):
        raise ValueError(f"Inconsistent panel and table values: {x} and {y}")


def _studies(data):
    panels = {
        "GSE84465": "1C, 2A",
        "GSE182109": "1A–E, 2A, S1A",
        "GSE131928": "1C, 2B–D, 4A–B, S1B, S2A–B, S3A and S3D",
        "GSE89567": "4A–B, S2A–B, S3A and S3D",
        "GSE70630": "4A–B, S1C, S2A–B, S3A and S3D",
        "Zaman diffuse glioma atlas": "S3B–D",
        "TCGA LGG and GBM": "3A, 3D–F, 4D–E, 5A–E, S6A–B",
        "GLASS": "3B, 3F, 5A",
        "CPTAC GBM": "3C, 3F, 4C",
        "Gene positions": "S1B–C, S2B, S4, S5",
        "Gene sets": "2A, 2D and Table S3",
        "GSE237183": "S4, S5",
        "GSE341225": "S4, S5",
    }
    output = []
    for row in data:
        name = row["Data set"]
        row["Figures"] = panels[name]
        if name == "TCGA LGG and GBM":
            row["Samples analysed"] = (
                "778 patients with MAOB RNA and IDH status, 776 with molecular class. "
                "Of 777 with grade and IDH status, 775 had a molecular class. "
                "783 patients had ASCAT copy numbers and 768 entered the main survival model. "
                "Of 594 with paired methylation and RNA, 588 had known IDH status, "
                "587 had a molecular class and 582 had all covariates for Fig. 4E."
            )
        if name == "CPTAC GBM":
            row["Samples analysed"] = (
                "98 tumours with MAO-B protein and IDH status, 90 with gene-level methylation."
            )
        if name == "GSE84465":
            row["Samples analysed"] = (
                "Four patients with primary glioblastoma reported as IDH1-negative. 3,534 cells from the tumour core and periphery after quality control."
            )
        if name == "GSE131928":
            row["Samples analysed"] = (
                "20 adult IDH-wildtype glioblastomas, 4,905 cells classified as malignant in this analysis. Eighteen tumours had ≥10 MAOB-positive malignant cells for gene set analysis."
            )
        if name == "GSE89567":
            row["Samples analysed"] = (
                "10 IDH-mutant astrocytomas, 5,173 cells classified as malignant in this analysis."
            )
        if name == "GSE70630":
            row["Samples analysed"] = (
                "6 IDH-mutant, 1p/19q-codeleted oligodendrogliomas, 4,054 cells classified as malignant in this analysis."
            )
        output.append(row)
    if len(output) != len(panels) or set(panels) != {r["Data set"] for r in output}:
        raise ValueError("Unexpected study inventory")
    return output


def _primary(data, panel):
    # Sex-specific unadjusted and purity-adjusted estimates and intervals in
    # the former panel 4E are already present. Verify them without duplicating.
    for r in panel("4E"):
        sub = "IDH-" + r["idh"] + ", " + r["sex"]
        method = (
            "Spearman correlation"
            if r["estimate"] == "Unadjusted"
            else "partial Spearman correlation given purity"
        )
        (q,) = [
            d
            for d in data
            if d["cohort"] == "TCGA"
            and d["subset"] == sub
            and d["variable"] == "MAOB promoter beta vs expression"
            and d["analysis"] == method
        ]
        for k in ("rho", "ci_low", "ci_high"):
            _check(q["estimate" if k == "rho" else k], r[k])
        q["estimate_type"] = "Spearman rho" if r["estimate"] == "Unadjusted" else "Partial Spearman rho"
    adjusted = panel("S5E")
    if sum(int(x["n"]) for x in adjusted) != 582:
        raise ValueError("Expected 582 complete TCGA records")
    grades = panel("S5A")
    # Comparisons by grade use subjects with known molecular class. Do not
    # use the 777-person grade analysis when recomputing these medians.
    if len(grades) != 775:
        raise ValueError("Unexpected grade-comparison sample")
    for d in data:
        src, v = d["source"], d["variable"]
        if "Figure S5E" in src:
            name = {
                "IDHwt": "IDH-wt",
                "IDHmut-codel": "IDH-mut codel",
                "IDHmut-non-codel": "IDH-mut non-codel",
            }
            (r,) = [q for q in adjusted if ", " + name[q["subtype"]] + ", " + q["sex"] + "," in v]
            for field in ("p", "p_holm", "estimate"):
                _check(d[field], r["partial_rho_purity_grade" if field == "estimate" else field])
            d.update(
                source="paper_figures.R (Figure 4E)",
                cohort="TCGA",
                n_a=r["n"],
                estimate_type="Partial Spearman rho",
                variable="MAOB promoter beta vs expression",
                subset=name[r["subtype"]] + ", " + r["sex"],
                ci_low=r["ci_low"],
                ci_high=r["ci_high"],
                note="Holm correction for the six sex-by-subtype comparisons.",
            )
        elif "Figure S5A" in src:
            grade = v[-1]
            med = [
                [
                    float(s["MAOB"])
                    for s in grades
                    if s["grade"] == "G" + grade and (s["idh_1p19q"] == "IDHwt") == flag
                ]
                for flag in (True, False)
            ]
            if [len(x) for x in med] != [int(t) for t in re.findall(r"\d+", d["note"])]:
                raise ValueError("Check molecular class and grade")
            d.update(
                source="paper_figures.R",
                cohort="TCGA",
                subset="Grade " + grade,
                estimate_type="Group medians",
                variable="MAOB, variance-stabilised expression",
                group_a="IDH-wt",
                group_b="IDH-mut",
                n_a=len(med[0]),
                n_b=len(med[1]),
                value_a=median(med[0]),
                value_b=median(med[1]),
                note="Known molecular class required. Holm correction across three grades.",
            )
        elif "Figure S7D" in src:
            d.update(
                source="paper_figures.R",
                cohort="Smart-seq2",
                subset="RNA chromosome scores",
                variable=v.replace(
                    "with the defining copy-number event",
                    "after applying the relevant RNA score threshold",
                ),
                note=d["note"] + ". All marker-defined malignant cells were retained in astrocytomas.",
            )
        elif src == "cna_check_maob.R":
            if d["analysis"] == "count":
                d["subset"] = (
                    "RNA chromosome score (Figure S1B)"
                    if d["cohort"] == "GBM_IDHwt"
                    else "RNA chromosome score (Figure S1C)"
                )
                d["estimate_type"] = "Cells beyond the RNA score threshold (%)"
                d["variable"] = (
                    "Chromosome 7 minus chromosome 10"
                    if d["cohort"] == "GBM_IDHwt"
                    else "Mean of 1p and 19q"
                )
                d["note"] = "value_a is the count passing the threshold. " + d["note"].capitalize() + "."
            elif d["analysis"] == "sign test":
                d["subset"] = (
                    "Glioblastomas with ≥50% of malignant cells above the chromosome 7 minus 10 threshold"
                )
                d["variable"] = (
                    "Malignant cells above the RNA threshold (%) by MAOB detection, per tumour"
                )
                d["note"] = "Three tied pairs omitted from the sign test."
            else:
                d["subset"] = "Chromosome score sensitivity analysis (Figure S2B)"
                if "defining copy-number event" in v:
                    d["variable"] = "MAOB detection (%) after RNA score filtering, per tumour"
                    d["note"] = (
                        "Chromosome 7 minus 10 in glioblastoma, mean 1p and 19q in oligodendroglioma, no filter in astrocytoma."
                    )
        elif "Figure S2C" in src or "Figure S6B" in src:
            d.update(source="paper_figures.R", cohort="GSE182109")
        elif "Figure S4C" in src:
            d.update(source="paper_figures.R (Table S3)", cohort="GSE131928")
        elif not d["cohort"] and "paper_figures.R" in src:
            d["cohort"] = "GSE182109" if "Figure 1" in src else "TCGA"
    return data


def _chromosome_specificity(source, dest):
    # Non-codeleted astrocytomas were retained without a chromosome filter in
    # Figure S2B. Their score distribution is a separate check of specificity.
    fname = "inputs/recalc/cna_check_cells.csv.gz"
    path = next(
        (
            folder / fname
            for folder in [dest, source, source.parent.parent]
            if (folder / fname).is_file()
        ),
        None,
    )
    if path is None:
        raise FileNotFoundError("Supply the chromosome-score input at " + str(dest / fname))
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as fp:
        rows = [
            r for r in csv.DictReader(fp) if r["dataset"] == "IDH_A" and r["celltype"] == "Malignant"
        ]
    patients = len({r["patient"] for r in rows})
    keys = {(r["patient"], r["cell"]) for r in rows}
    values = [r["loss1p19q"].upper() for r in rows]
    if not set(values) <= {"TRUE", "FALSE"} or len(keys) != len(rows) or patients != 10:
        raise ValueError("Check non-codeleted astrocytoma cells and 1p/19q scores")
    passed = values.count("TRUE")
    return dict(
        source="cna_check_maob.R",
        cohort="GSE89567",
        analysis="RNA chromosome score in non-codeleted tumours",
        estimate_type="Cells below the RNA score threshold (%)",
        variable="Mean of 1p and 19q",
        subset="IDH-mutant astrocytoma",
        group_a="Marker-defined malignant cells",
        n_a=len(rows),
        value_a=passed,
        estimate=100 * passed / len(rows),
        note=f"value_a is the number of cells below the threshold across {patients} tumours. "
        "An RNA score below the threshold does not establish codeletion.",
    )


def _cells(panel):
    for r in panel("S1B"):
        yield dict(
            source="paper_figures.R",
            cohort="GSE182109",
            analysis="CopyKat classification and myeloid reference",
            estimate_type="Detection (%)",
            variable="MAOB",
            subset="Newly diagnosed glioblastoma",
            group_a=r["group"],
            n_a=r["cells"],
            estimate=r["pct_detected"],
            note=f"Cells pooled across patients. Median detected genes per cell, {r['median_genes']}.",
        )
    ratios = {
        (r["data_set"].split()[0], r["cell_group"]): r["log2_ratio"]
        for r in panel("S3B")
        if r["level"] == "pooled cells"
    }
    for r in panel("S3A"):
        ratio = ratios[r["data_set"], r["cell_group"]]
        note = "n_a is the shared number of cells. Values A and B are detection percentages."
        if not math.isfinite(float(ratio)):
            if float(r["pct_MAOA"]) != 0:
                raise ValueError("Check MAOA ratio denominator")
            note += " The ratio is undefined as MAOA was undetectable."
            ratio = ""
        yield dict(
            source="paper_figures.R",
            cohort=r["data_set"],
            analysis="Pooled CPM ratio by cell type",
            estimate_type="log2(MAOB CPM / MAOA CPM)",
            variable=r["cell_group"],
            subset=(
                "Newly diagnosed glioblastoma"
                if r["data_set"] == "GSE182109"
                else ("Tumour core" if r["cell_group"] == "Malignant" else "Core and periphery")
            ),
            group_a="MAOB",
            group_b="MAOA",
            n_a=r["cells"],
            value_a=r["pct_MAOB"],
            value_b=r["pct_MAOA"],
            estimate=ratio,
            note=note,
        )
    for r in panel("S4D"):
        yield dict(
            source="paper_figures.R",
            cohort="GSE182109",
            analysis="Within-tumour correlations",
            estimate_type="Median Spearman rho"
            if r["estimate"] == "Unadjusted"
            else "Median partial Spearman rho",
            variable="MAOB vs " + r["row"],
            subset=r["estimate"],
            group_a="Tumours",
            n_a=r["patients"],
            value_a=r["patients_positive"],
            estimate=r["median_rho"],
            note="value_a is the number of positive correlations.",
        )
    for r in panel("S11C"):
        note = f"{r['cells_wt']} wildtype and {r['cells_mut']} mutant cells. "
        note += (
            "Holm correction over four atlas comparisons in Fig. S3."
            if r["p_holm"]
            else "Exploratory, nominal P."
        )
        yield dict(
            source="alpc.py",
            cohort="Zaman atlas",
            analysis="MAOB detection in malignant cells",
            estimate_type="Hodges–Lehmann shift, wildtype minus mutant (percentage points)",
            variable=r["analysis"],
            subset=r["scope"],
            group_a="IDH-wt",
            group_b="IDH-mut",
            n_a=r["n_wt"],
            n_b=r["n_mut"],
            value_a=r["median_wt_pct"],
            value_b=r["median_mut_pct"],
            estimate=r["hl_pp"],
            ci_low=r["ci_low_pp"],
            ci_high=r["ci_high_pp"],
            p=r["p_nominal"],
            p_holm=r["p_holm"],
            note="Donor medians (%). " + note,
        )
    same = {r["analysis"]: r for r in panel("S11C") if r["scope"] == "Eligible for both"}
    a, b = same["Upper tertile"], same["ALPC"]
    _check(float(a["hl_pp"]) - float(b["hl_pp"]), b["upper_minus_alpc_HL_pp"])
    yield dict(
        source="alpc.py",
        cohort="Zaman atlas",
        analysis="Difference in IDH shifts within the same donors",
        estimate_type="Upper tertile minus ALPC (percentage points)",
        variable="MAOB detection",
        subset="Eligible for both",
        group_a="Upper tertile",
        group_b="ALPC",
        n_a=int(a["n_wt"]) + int(a["n_mut"]),
        n_b=int(b["n_wt"]) + int(b["n_mut"]),
        value_a=a["hl_pp"],
        value_b=b["hl_pp"],
        estimate=b["upper_minus_alpc_HL_pp"],
        ci_low=b["difference_ci_low_pp"],
        ci_high=b["difference_ci_high_pp"],
        note=f"Both estimates use {a['n_wt']} wildtype and {a['n_mut']} mutant donors. "
        f"Paired 95% bootstrap interval from {int(float(b['bootstrap_replicates'])):,} resamples.",
    )


def _methylation(panel):
    status = panel("S5C")
    total = sum(int(s["patients"]) for s in status)
    match = sum(int(s["patients"]) for s in status if s["recorded_status"] == s["hotspot_call"])
    yield dict(
        source="paper_figures.R",
        cohort="TCGA",
        analysis="Agreement of recorded IDH status with hotspot calls",
        estimate_type="Patients with concordant assignments (%)",
        variable="IDH status",
        group_a="Patients",
        n_a=total,
        value_a=match,
        estimate=100 * match / total,
        note="value_a is the number of concordant assignments.",
    )
    for r in panel("S8A"):
        yield dict(
            source="prepare.py",
            cohort="TCGA",
            analysis="Difference between unadjusted Spearman correlations",
            estimate_type="Spearman rho, mutant minus wildtype",
            variable="MAOB promoter beta vs expression",
            subset=r["sex"],
            group_a="IDH-mut",
            group_b="IDH-wt",
            n_a=r["n_mut"],
            n_b=r["n_wt"],
            value_a=r["rho_mut"],
            value_b=r["rho_wt"],
            estimate=r["mut_minus_wt"],
            ci_low=r["low95"],
            ci_high=r["high95"],
            note=f"95% bootstrap interval from {int(r['bootstrap_replicates']):,} resamples.",
        )
    for r in panel("S8B") + panel("S8C"):
        probe = r.get("omitted_probe")
        if not probe and r["analysis"] != "background_adjusted":
            continue
        yield dict(
            source="prepare.py",
            cohort="TCGA",
            analysis="Omit " + probe if probe else "Background adjustment (Figure S6B)",
            estimate_type="Partial Spearman rho",
            variable="MAOB promoter beta vs expression",
            subset=r["idh"] + ", " + r["sex"],
            n_a=r["n"],
            estimate=r["partial_spearman_rho"],
            p=r["p_unadjusted_for_multiplicity"],
            note=(
                "Adjusted for purity and grade."
                if probe
                else "Adjusted for purity, grade and background methylation across 5,000 probes."
            )
            + " Nominal P.",
        )


def _spatial(panel):
    # The paired comparison is distinct from the family of three group tests.
    # Each repeated patient has one row per region in the paired comparison.
    labels = {
        "Low": "Glioblastoma, low score",
        "A23": "Grade 2–3 astrocytoma",
        "A4": "Grade 4 astrocytoma",
        "O": "Oligodendroglioma",
    }
    for letter, metric, variable in [
        ("B", "MAOB_cp100k", "MAOB per 100,000 total UMIs"),
        ("C", "MAOB_per_1k_astro", "MAOB per 1,000 astrocytic marker UMIs"),
    ]:
        rows = panel("S12" + letter)
        for mode in ("As plotted", "All spots"):
            subsets = defaultdict(list)
            for r in rows:
                if r["analysis"] != mode:
                    continue
                if r["group"] == "GBM":
                    k = "Low" if r["stratum"] == "Low" else "GBM"
                elif r["group"] == "IDH-A":
                    k = "A4" if r["grade"] == "4" else "A23"
                elif r["group"] == "IDH-O":
                    k = "O"
                else:
                    raise ValueError(r)
                subsets[k].append(r)
            ref = subsets["GBM"]
            group_a = "Glioblastoma, high score" if mode == "As plotted" else "Glioblastoma"
            for key, arm in subsets.items():
                vals = [float(q[metric]) for q in arm]
                _check(median(vals), arm[0]["median"])
                if len({q["patient"] for q in arm}) != len(arm):
                    raise ValueError("Repeated patient within the same arm")
                if key == "GBM":
                    continue
                b = arm[0]
                paired = key == "Low"
                if paired and {q["patient"] for q in ref} != {q["patient"] for q in arm}:
                    raise ValueError("Inconsistent glioblastoma pairs")
                group_b = labels[key] + (", high score" if key == "O" and mode == "As plotted" else "")
                yield dict(
                    source="spatial.py (Figure S4" + letter + ")",
                    cohort="GSE237183" if paired else "GSE237183 / GSE341225",
                    analysis="Exact signed-rank test" if paired else "Exact rank-sum test",
                    estimate_type="Patient medians in A and B",
                    variable=variable,
                    subset="Selected regions" if mode == "As plotted" else "All eligible spots",
                    group_a=group_a,
                    group_b=group_b,
                    n_a=len(ref),
                    n_b=len(arm),
                    value_a=ref[0]["median"],
                    value_b=b["median"],
                    p=b["P_exact"],
                    p_holm=b["P_Holm"],
                    note=(
                        "Same five patients, two regions. Nominal two-sided P."
                        if paired
                        else "Holm correction over three diagnoses for this denominator and spot selection."
                    ),
                )
    scores = defaultdict(list)
    for r in panel("S13D"):
        scores[r["feature"]].append(r)
    for feature, group in scores.items():
        values = [float(x["rho"]) for x in group]
        n_patients = len({x["patient"] for x in group})
        _check(median(values), group[0]["median_rho"])
        if len({x["gsm"] for x in group}) != len(group):
            raise ValueError("Inconsistent section list")
        yield dict(
            source="spatial.py",
            cohort="GSE237183",
            analysis="Within-section correlation adjusted for total UMIs",
            estimate_type="Median partial Spearman rho",
            variable="MAOB vs " + feature.replace("chr7_minus_chr10", "chromosome 7 minus 10"),
            subset="Glioblastoma sections with ≥200 high-scoring spots",
            group_a="Sections",
            n_a=len(group),
            value_a=sum(t > 0 for t in values),
            estimate=group[0]["median_rho"],
            note=f"Descriptive. Sections from {n_patients} patients. value_a counts positive correlations.",
        )


def _survival(cox, ratios):
    # Single-cohort HRs and between-cohort HR ratios occupy separate estimate
    # columns. Entries without a defined PH test are blank in that field.
    fields = [
        "cohort",
        "endpoint",
        "gene",
        "model",
        "adjusted_for",
        "n",
        "events",
        "hr_per_sd",
        "hr_ratio_glass_over_tcga",
        "ci_low",
        "ci_high",
        "p",
        "p_holm",
        "ph_test_p",
        "note",
    ]
    models = [dict(r) for r in cox]
    for r in ratios:
        for key in ("tcga", "glass"):
            (original,) = [
                q
                for q in cox
                if q["cohort"] == key.upper()
                and q["gene"] == "MAOB"
                and q["endpoint"] == "OS"
                and q["model"] == r["model"]
                and q["adjusted_for"] == r["adjusted_for"]
            ]
            for m in ("hr_per_sd", "n", "events"):
                _check(original[m], r[key + "_" + m])
        _check(float(r["glass_hr_per_sd"]) / float(r["tcga_hr_per_sd"]), r["hr_ratio_glass_over_tcga"])
        models.append(
            dict(
                cohort="GLASS / TCGA",
                endpoint="OS",
                gene="MAOB",
                model=r["model"],
                adjusted_for=r["adjusted_for"],
                hr_ratio_glass_over_tcga=r["hr_ratio_glass_over_tcga"],
                ci_low=r["ci_low"],
                ci_high=r["ci_high"],
                p=r["p_two_sided"],
                p_holm=r["p_holm"],
                note=f"Adjusted HR in GLASS divided by that in TCGA. GLASS {r['glass_events']}/{r['glass_n']} "
                f"and TCGA {r['tcga_events']}/{r['tcga_n']} deaths. Holm correction for two ratios.",
            )
        )
    return models, fields


def build(source: Path, dest: Path):
    """Write the publication tables to a directory separate from the input."""
    source, dest = Path(source), Path(dest)
    if source.resolve() == dest.resolve():
        raise ValueError("Use a destination distinct from the analysis exports")
    out = dest / "tables"
    out.mkdir(parents=True, exist_ok=True)

    def panel(name):
        return _read(source / "source_data" / "csv" / f"Figure{name}.csv")

    def table(i):
        return _read(source / "tables" / f"TableS{i}.csv")

    studies = _studies(table(1))
    estimates = _primary(table(2), panel)
    # Earlier grade exports include the RNG seed in the note. Keep it in
    # grade.py and leave the published interval and replicate count intact.
    for row in estimates:
        if row.get("source") == "grade.py (Figure 5E)":
            row["note"] = row["note"].replace(", seed 20261218.", ".")
    estimates.append(_chromosome_specificity(source, dest))
    estimates.extend(_cells(panel))
    estimates.extend(_methylation(panel))
    estimates.extend(_spatial(panel))
    models, fields = _survival(table(4), table(5))
    _write(out / "TableS1.csv", studies)
    _write(out / "TableS2.csv", estimates)
    shutil.copyfile(source / "tables" / "TableS3.csv", out / "TableS3.csv")
    _write(out / "TableS4.csv", models, fields)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    build(args.source, args.dest)
