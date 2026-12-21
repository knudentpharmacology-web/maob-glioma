"""Convert the two author annotation files from SCP1985, preserving the metadata row order.

Download Meta_GBM.txt.gz and Cluster_GBM.txt.gz using your authorised portal account.
The GEO integer counts are obtained separately. No SCP expression file is needed.
"""

import argparse, csv, gzip, hashlib, io, math, re
from pathlib import Path
from collections import Counter


def read(path, keys):
    op = gzip.open if path.name.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        header = f.readline()
        separator = "\t" if "\t" in header else ","
        f.seek(0)
        table = csv.DictReader(f, delimiter=separator)
        if not set(keys) <= set(table.fieldnames):
            raise ValueError("Expected fields " + ",".join(keys))
        for row in table:
            if row["NAME"] == "TYPE":
                continue
            yield [row[field] for field in keys]


def import_data(meta, coords, dest):
    xy = {}
    for cell, x, y in read(coords, ["NAME", "X", "Y"]):
        if cell in xy or not all(math.isfinite(float(v)) for v in (x, y)):
            raise ValueError("Duplicate or invalid coordinates")
        xy[cell] = (x, y)
    if dest.exists():
        raise FileExistsError(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["cell", "patient", "type", "sex", "celltype", "ck", "X", "Y"])
    groups = set()
    donors = set()
    calls = Counter()
    n = 0
    for cell, patient, diagnosis, sex, label, ck in read(
        meta, ["NAME", "Patient", "Type", "sex", "Assignment", "CopyKatPrediction"]
    ):
        if cell not in xy or not re.fullmatch(r"GSM\d+_[ACGT]+-\d+", cell):
            raise ValueError("Invalid, unmatched or duplicated cell identifier")
        if any(v in (None, "", "NA") for v in [patient, diagnosis, sex, label]):
            raise ValueError("Missing metadata")
        if ck == "NA":
            ck = ""
        calls[ck] += 1
        groups.add(cell.split("_")[0])
        donors.add(patient)
        n += 1
        writer.writerow([cell, patient, diagnosis, sex, label, ck, *xy.pop(cell)])
    if (n, len(groups), len(donors), len(xy)) != (201986, 44, 18, 0) or calls != Counter(
        {"diploid": 104358, "aneuploid": 69803, "": 27825}
    ):
        raise ValueError("The annotation release differs from the reference. Review before proceeding.")
    data = output.getvalue().encode("utf8")
    with dest.open("xb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:
            gz.write(data)
    print(
        "Cells:",
        n,
        "libraries:",
        len(groups),
        "patients:",
        len(donors),
        "uncompressed SHA256:",
        hashlib.sha256(data).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("coordinates", type=Path)
    p.add_argument("--out", type=Path, default=Path("inputs/data/SCP1985/cell_annotations.csv.gz"))
    a = p.parse_args()
    import_data(a.metadata, a.coordinates, a.out)
