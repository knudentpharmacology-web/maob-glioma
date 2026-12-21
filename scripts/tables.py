"""Export the five analysis tables."""

import argparse
import csv
import re
from collections import defaultdict
from math import isfinite
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

META = Path(__file__).resolve().parents[1] / "metadata" / "tables"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t" if path.suffix == ".tsv" else ","))


def cohorts(rows, stats, tumours):
    paired = next(r[8] for r in stats if r[0] == "RNA and protein" and "MAOB" in r[4])
    wt, mut = next(r[8:10] for r in stats if r[0] == "CPTAC by IDH status" and r[4] == "MAOB mRNA")
    mutant_count = "six" if int(mut) == 6 else mut
    for row in rows:
        row[3] = (
            row[3].replace("IDH/1p19q", "IDH and 1p/19q status").replace("log2 TPM + 1", "log2(TPM + 1)")
        )
        if row[0] == "GSE131928":
            row[4] = row[4].replace("glioblastomas, ", "glioblastomas and ").split(" cells classified")[
                0
            ] + (
                f" malignant cells. Each of the {tumours} tumours included in the gene set analysis had at least "
                "ten MAOB-positive and ten MAOB-negative malignant cells."
            )
        if row[0] == "CPTAC GBM":
            typed, methylated = re.findall(r"\d+", row[4])
            row[4] = (
                f"{paired} tumours with paired RNA and protein measurements. The IDH comparison "
                f"included {wt} IDH-wildtype and {mutant_count} IDH1 R132H tumours. MAOB methylation was available "
                f"for {methylated} of these {typed} tumours."
            )
        row[4] = row[4].replace("Fig. 4E", "Fig. 4e").replace("grade 4), five", "grade 4) and five")
        row[5] = re.sub(r"(?<=[0-9–])[A-F]\b", lambda m: m[0].lower(), row[5])
    return rows


def statistics(fields, rows):
    terms = defaultdict(list)
    for field, value, condition, label in read(META / "labels.tsv")[1:]:
        where = [test.split("=", 1) for test in condition.split("|") if test]
        terms[field, value].append((where, label))

    for row in rows:
        note = row[17]
        sizes = re.match(r"n: (\d+) / (\d+)", note)
        if sizes:
            row[8:10] = sizes.groups()
            row[17] = "Group sizes"
        elif note.startswith("Holm-adjusted P "):
            row[17] = ""
        elif note.startswith("n: ") and " cells, " in note:
            cells, patients = re.findall(r"\d+", note)
            row[17] = f"{int(cells):,} cells from {patients} patients with newly diagnosed glioblastoma."
        elif note.startswith("value_a is the count passing"):
            score = note.split("Median score ")[1].replace("-", "−")
            row[17] = f"Value A counts cells meeting the threshold. Median score {score}"
        elif note.startswith("Cells pooled across patients"):
            row[17] = note.replace(
                "Median detected genes per cell, ", "Median number of detected genes per cell was "
            )
        elif note.startswith("Donor medians"):
            note = note.replace("correction over", "correction for").replace("nominal P", "unadjusted P")
            row[17] = re.sub(r"\d{4,}", lambda m: f"{int(m[0]):,}", note)

        row[5] = row[5].replace(" (not for interpretation)", "")
        probe = re.match(r"Omit (cg\d+)", row[2])
        if probe:
            row[2] = "Omit cg"
        record = dict(zip(fields, row, strict=True))
        for j, field in enumerate(fields):
            for condition, label in terms[field, row[j]]:
                if all(record[key] == value for key, value in condition):
                    row[j] = label
                    break
        if probe:
            row[2] = f"Partial rank correlation excluding {probe[1]}"
        if row[0] == record["source"]:
            raise ValueError(f"Unmapped analysis: {record}")
    return rows


def atlas(rows):
    assays = {"cell": "Atlas cells", "nucleus": "Atlas nuclei"}
    groups = {
        "high_ac9": "Upper tertile, 9 genes",
        "high_ac10": "Upper tertile, 10 genes",
        "all": "All profiles",
        "depth_iqr": "Middle 50% by depth",
    }
    for row in rows:
        row[0] = assays.get(row[0], row[0])
        row[2] = groups.get(row[2], row[2])
    return rows


def survival(rows):
    groups = {
        "All patients": "All patients",
        "IDHwt": "IDH-wildtype",
        "IDHmut-non-codel": "IDH-mutant, 1p/19q non-codeleted",
        "IDHmut-codel": "IDH-mutant, 1p/19q codeleted",
        "IDHmut (all)": "All IDH-mutant tumours",
        "IDHwt grade 4": "IDH-wildtype, grade 4",
    }
    covariates = {
        "": "Unadjusted",
        "idh3": "IDH and 1p/19q subtype",
        "idh3, age, grade, sex": "IDH and 1p/19q subtype, age, grade and sex",
        "age, grade, sex, strata:idh3": "Age, grade and sex. Stratified by IDH and 1p/19q subtype.",
        "age, grade, sex": "Age, grade and sex",
        "age, grade": "Age and grade",
        "age": "Age",
        "mgmt, age, sex": "MGMT promoter methylation status, age and sex",
    }
    models = {}
    for row in rows:
        group = row[3].split(",")[0]
        row[3], row[4] = groups[group], covariates[row[4]]
        key = tuple(row[:5])
        if key in models:
            original = models[key]
            if "no covariate entered" not in row[14] or original[5:14] != row[5:14]:
                raise ValueError(f"Conflicting Cox models: {key}")
            original[14] = (
                f"With {row[6]} deaths, the adjusted model did not meet the requirement "
                "of 10 events per parameter."
            )
            continue
        models[key] = row
        row[14] = ""
        if group == "IDHmut (all)" and row[4].startswith("IDH and"):
            row[4] = "1p/19q codeletion, age, grade and sex"
            row[14] = (
                "One patient with unknown 1p/19q status was eligible only for the unadjusted analysis."
            )
        if row[0] == "GLASS / TCGA":
            glass, tcga = (models[(cohort, *key[1:])] for cohort in ("GLASS", "TCGA"))
            row[14] = (
                f"Deaths in GLASS and TCGA were {glass[6]}/{glass[5]} and {tcga[6]}/{tcga[5]}, "
                "respectively. Holm adjustment covers both HR ratios."
            )
    return list(models.values())


WIDTHS = [
    [25, 37, 40, 43, 64, 23],
    [24, 22, 30, 30, 36, 32, 24, 24, 12, 12, 15, 15, 15, 16, 16, 16, 18, 51],
    [18, 23, 23, 12, 20, 12, 12, 15, 15, 15, 16, 14, 16, 16, 14, 16, 17, 21, 21],
    [49, 12, 14, 14, 15, 16, 72, 15, 16, 20, 21, 17, 18, 18, 21],
    [17, 14, 12, 33, 40, 13, 13, 15, 21, 16, 16, 16, 18, 15, 50],
]
COUNTS = [(), (8, 9), (5, 6, 7, 8), (1, 7, 8, 14), (5, 6)]
NUMERIC = [(), range(8, 17), range(5, 19), (1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 14), range(5, 14)]


def number_format(sheet, column, row, value):
    if column in COUNTS[sheet]:
        return "#,##0"
    if sheet == 1:
        if column == 10 and "Value A counts" in row[17]:
            return "#,##0"
        if column == 12 and row[2] == "Two-sided paired sign test":
            return "#,##0"
        if column == 12 and row[0] == "CopyKat and myeloid cells":
            return "0.00"
    if sheet == 2 and column == 14:
        return "0.0"
    return "0.000E+00" if value and abs(value) < 0.001 else "0.0000"


def line_count(value, width):
    limit = int(1.02 * (width - 1))
    lines = 0
    for line in value.splitlines():
        lines += 1
        used = 0
        for word in line.split():
            length = len(word) - 0.57 * len(re.findall(r"[.,ilj:|]", word))
            length += 0.22 * len(re.findall(r"[A-Z0-9_]", word))
            if used and used + length > limit:
                used = 0
                lines += 1
            if length > limit:
                lines += int(length / limit)
                length %= limit
            used += length + 1
    return lines


def sheet(book, index, name, rows):
    ws = book.create_sheet(name)
    widths = WIDTHS[index]
    for j, width in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = width
    for i, row in enumerate(rows, 1):
        height = 42 if i == 1 else 30
        for j, (value, width) in enumerate(zip(row, widths, strict=True)):
            cell = ws.cell(i, j + 1)
            numeric = i > 1 and j in NUMERIC[index]
            if numeric:
                value = float(value) if value else None
                if value is not None and not isfinite(value):
                    raise ValueError(f"{name} {cell.coordinate}: non-finite value")
                cell.number_format = number_format(index, j, row, value)
            elif value:
                height = max(height, line_count(value, width) * 14 + 10)
            cell.value = value if value != "" else None
            cell.font = Font(name="Arial", size=10, bold=i == 1, color="FF000000")
            cell.alignment = Alignment(vertical="center", wrap_text=not numeric)
            if i == 1:
                cell.fill = PatternFill("solid", fgColor="FFBDD5DF")
        ws.row_dimensions[i].height = height
    ws.auto_filter.ref = ws.dimensions
    ws.freeze_panes = "B2"


def build(source, out):
    s1, s2, s3, s4 = (read(source / "tables" / f"TableS{i}.csv") for i in range(1, 5))
    stats = statistics(s2[0], s2[1:])
    assays = atlas(read(source / "source_data/csv/FigureS3D.csv")[1:])
    for row in s3[1:]:
        row[13] = {"TRUE": "1", "FALSE": "0"}[row[13]]
    tables = [cohorts(s1[1:], stats, s3[1][7]), stats, assays, s3[1:], survival(s4[1:])]
    book = Workbook()
    book.remove(book.active)
    for i, (head, data) in enumerate(zip(read(META / "headings.tsv"), tables, strict=True)):
        sheet(book, i, head[0], [head[1:], *data])
    out.parent.mkdir(parents=True, exist_ok=True)
    book.save(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    build(args.source, args.out)
