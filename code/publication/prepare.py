"""Apply reporting labels and export the exploratory methylation panels."""

from pathlib import Path
import csv, pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def update_labels():
    for tab in ["TableS1", "TableS4"]:
        f = ROOT / "tables" / f"{tab}.csv"
        with f.open(encoding="utf-8-sig", newline="") as a:
            rows = list(csv.DictReader(a))
        if tab == "TableS1":
            with (ROOT / "inputs/ref/validation_datasets.csv").open(encoding="utf-8", newline="") as add:
                extra = list(csv.DictReader(add))
            rows = [item for item in rows if item["Data set"] not in {z["Data set"] for z in extra}]
            rows[5:5] = extra
        for row in rows:
            if (
                tab == "TableS1"
                and row["Data set"] in ("GSE131928", "GSE89567", "GSE70630")
                and "S9A" not in row["Figures"]
            ):
                row["Figures"] += ", S9A, S9D"
            if tab == "TableS1" and row["Data set"].startswith("Zaman"):
                row["Figures"] = "S9B–D, S11"
                row["Samples analysed"] = (
                    "CELLxGENE release, 66 specimens from 60 donor IDs. One specimen per eligible adult, 286,672 malignant cells (37 donors) and 31,538 malignant nuclei (19 donors)."
                )
            if tab == "TableS1" and row["Data set"] == "GSE182109":
                row["Samples analysed"] = (
                    "18 patients (11 newly diagnosed and 5 recurrent glioblastomas, 1 grade 2 IDH-mutant astrocytoma and 1 grade 2 IDH-mutant oligodendroglioma). 201,893 cells overall, including 94,357 from newly diagnosed glioblastomas."
                )
                row["Assay"] = (
                    "scRNA-seq, 10x Genomics 3′ (V1 or V3). GEO counts matched to SCP1985 cell types, UMAP and CopyKAT calls by sample and barcode."
                )
                row["Figures"] = "1A–E, 2A, S1, S2A–C, S3A, S3B, S4D, S6B"

            if tab == "TableS1" and row["Data set"] == "TCGA LGG and GBM":
                row["Samples analysed"] = (
                    "778 with IDH status and MAOB RNA, 776 with molecular class. Of 777 with grade and IDH (5E), 775 had a molecular class (S5A). 783 with ASCAT copy number. 594 with promoter methylation, including 588 with known IDH status, 587 with molecular subclass and 582 with subclass, sex, grade and purity data."
                )
                row["Figures"] = "3A, 3D–F, 4D, 4E, 5A–E, S5A, S5C–E, S6A, S6C, S8"
            if tab == "TableS1" and row["Data set"] == "GLASS":
                row["Figures"] = "3B, 3F, 5A, S6A, S6C"
                row["Samples analysed"] = (
                    "Primary tumour profiles from 133 patients outside TCGA, including 132 with overall survival data."
                )
            if tab == "TableS4" and row["note"].startswith("no covariate entered"):
                row["model"] = (
                    row["model"].split(",")[0] + ", no covariates entered (duplicate of unadjusted)"
                )
            if tab == "TableS4":
                row["note"] = row["note"].replace(
                    "proportional-hazards test (cox.zph)", "gene-term PH test (cox.zph)"
                )
        with f.open("w", encoding="utf-8", newline="") as a:
            w = csv.DictWriter(a, fieldnames=rows[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def s8():
    folder = ROOT / "verification" / "results"
    a = pd.read_csv(folder / "correlation_difference.csv", float_precision="round_trip")
    a["bootstrap_replicates"] = 10000
    a["random_seed"] = 20261216
    d = pd.read_csv(folder / "methylation_sensitivity.csv", float_precision="round_trip")
    mask = d.analysis.str.startswith("omit_")
    b = d.loc[~mask].copy()
    c = d.loc[mask].rename(columns={"analysis": "omitted_probe"}).copy()
    c["omitted_probe"] = c.omitted_probe.str.removeprefix("omit_")
    for panel, data in zip("ABC", [a, b, c]):
        data.to_csv(ROOT / "source_data" / "csv" / ("FigureS8" + panel + ".csv"), index=False)


if __name__ == "__main__":
    update_labels()
    import sys

    if "--labels" not in sys.argv:
        s8()
