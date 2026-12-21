"""Build the 31-section Visium manifest from NCBI GEO sample fields.

Run with Python 3.9+ from any directory. Pass --out to specify the directory
for metadata and output. Reuses local series matrices if present. This script
does not download gene counts, histology images or sequencing data.
"""

from pathlib import Path
from urllib.request import urlopen
import argparse, csv, gzip, hashlib
from collections import Counter

SERIES = ("GSE237183", "GSE341225")


# Hoefflin et al., Cancer Cell 2026, Table S1 (publisher supplement p.12)
# https://ars.els-cdn.com/content/image/1-s2.0-S153561082600382X-mmc1.pdf
# GEO sample ID -> published PatientID, GradeTumor, GradeSection.
IDHM = {
    "IDHA01": ("P1", 4, 3),
    "IDHA02": ("P2", 4, 3),
    "IDHA03": ("P3", 2, 2),
    "IDHA04": ("P4", 2, 2),
    "IDHA06": ("P5", 2, 2),
    "IDHA07": ("P6", 3, 3),
    "IDHA08": ("P7", 4, 4),
    "IDHA09": ("P7", 4, 4),
    "IDHA10": ("P8", 3, 3),
    "IDHA11": ("P8", 3, 3),
    "IDHA12": ("P9", 3, 4),
    "IDHA13": ("P9", 3, 3),
    "IDHA14": ("P10", 3, 3),
    "IDHO01": ("P19", 3, 2),
    "IDHO02": ("P20", 2, 2),
    "IDHO03": ("P21", 3, 2),
    "IDHO06": ("P24", 3, 3),
    "IDHO08": ("P26", 2, 2),
}


def series_url(gse):
    return (
        f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/matrix/{gse}_series_matrix.txt.gz"
    )


def matrix(out, gse):
    src = series_url(gse)
    path = out / src.split("/")[-1]
    if not path.is_file():
        with urlopen(src, timeout=120) as r:
            payload = r.read()
        gzip.decompress(payload)
        path.write_bytes(payload)
    print(gse, hashlib.sha256(path.read_bytes()).hexdigest(), src)
    with gzip.open(path, "rt", encoding="utf-8") as h:
        lines = [r for r in csv.reader(h, delimiter="\t") if r and r[0].startswith("!Sample_")]
    n = next(len(r) - 1 for r in lines if r[0] == "!Sample_geo_accession")
    for col in range(1, n + 1):
        row = {r[0][8:]: r[col] for r in lines if r[0] != "!Sample_characteristics_ch1"}
        for r in lines:
            if r[0] == "!Sample_characteristics_ch1":
                key, _, value = r[col].partition(": ")
                row[key] = value
        yield row


def build(out):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for gse in SERIES:
        for r in matrix(out, gse):
            title = r["title"]
            if gse == "GSE237183":
                if not title.startswith("GBM "):
                    continue
                assert r["tissue"] == "human glioblastoma"
                group = "GBM"
                # ZH881_1A, ZH881_1B and ZH881_2 are bulk specimens from ZH881.
                sample = title[4:]
                patient = sample.split()[0].split("_")[0]
                section_grade = ""
            else:
                assert r["tissue"] == "IDH mutant glioma"
                sample, histology = title.split()
                patient, grade, section_grade = IDHM[sample]
                assert grade == int(r["tumor stage"])
                group = {"astrocytoma": "IDH-A", "oligodendroglioma": "IDH-O"}[histology]
            rows.append(
                [
                    r["geo_accession"],
                    group,
                    patient,
                    int(r["tumor stage"]),
                    r["tumor region"],
                    sample,
                    section_grade,
                    gse,
                ]
            )
    assert len(rows) == len({r[0] for r in rows}) == 31
    assert len({r[2] for r in rows}) == 20
    assert len({r[2] for r in rows if r[1] == "IDH-A" and r[3] < 4}) == 7
    assert len({r[2] for r in rows if r[1] == "IDH-A" and r[3] == 4}) == 3
    assert len({r[2] for r in rows if r[1] == "GBM"}) == 5
    assert len({r[2] for r in rows if r[1] == "IDH-O"}) == 5
    assert Counter((r[1], r[3]) for r in rows) == {
        ("GBM", 4): 13,
        ("IDH-A", 2): 3,
        ("IDH-A", 3): 6,
        ("IDH-A", 4): 4,
        ("IDH-O", 2): 2,
        ("IDH-O", 3): 3,
    }
    p = out / "spatial_maob_sections_patient.csv"
    with p.open("w", encoding="utf-8", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["gsm", "group", "patient", "grade", "region", "sample", "section_grade", "series"])
        wr.writerows(rows)
    print("31 sections and 20 patients", hashlib.sha256(p.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("."))
    build(parser.parse_args().out)
