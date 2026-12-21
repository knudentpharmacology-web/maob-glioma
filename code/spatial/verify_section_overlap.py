"""Verify Visium overlap directly from both GEO RAW tar archives.

Standard library only. Pass --gbm GSE237183_RAW.tar --mut GSE341225_RAW.tar.
The two sets of files use different naming conventions. GSE341225 provides
filtered matrices for all deposited samples, and some unfiltered matrices.
For GSE237183 the deposited MTX files already correspond to filtered spots.
All identifiers in the output are the published study sample identifiers.
Hashes and matrix dimensions use the decompressed GEO file contents.
"""

import argparse, csv, gzip, hashlib, re, tarfile
from pathlib import Path

FILES = ("matrix.mtx", "barcodes.tsv", "features.tsv")


def signature(tar, name):
    digest = hashlib.sha256()
    with gzip.open(tar.extractfile(name), "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def profiles(path, filtered):
    seen = {}
    with tarfile.open(path) as tar:
        for member in tar:
            suffix = "_filtered_matrix.mtx.gz" if filtered else "_matrix.mtx.gz"
            if not member.name.endswith(suffix) or not member.isfile():
                continue
            prefix = member.name[: -len("matrix.mtx.gz")]
            if not filtered and "_filtered_" in prefix:
                continue
            accession, section = member.name[: -len(suffix)].split("_", 1)
            if not re.fullmatch(r"GSM[0-9]+", accession):
                raise ValueError(f"Unexpected accession {accession}")
            filenames = [prefix + f + ".gz" for f in FILES]
            with gzip.open(tar.extractfile(filenames[0]), "rt") as f:
                dims = tuple(int(x) for x in next(l for l in f if not l.startswith("%")).split())
            key = tuple(signature(tar, f) for f in filenames)
            if key in seen:
                raise ValueError(f"Duplicate profiles within {path}: {accession} and {seen[key][0]}")
            seen[key] = (accession, section.upper(), *dims)
    return seen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gbm", type=Path, default=Path("GSE237183_RAW.tar"))
    p.add_argument("--mut", type=Path, default=Path("GSE341225_RAW.tar"))
    p.add_argument("--out", type=Path, default=Path("spatial_section_overlap.csv"))
    a = p.parse_args()
    first = profiles(a.gbm, False)
    second = profiles(a.mut, True)
    overlap = sorted(set(first) & set(second), key=lambda h: first[h][0])
    if (len(first), len(second), len(overlap)) != (19, 18, 6):
        raise ValueError(
            f"Unexpected archive sizes or overlap: {len(first)}, {len(second)}, {len(overlap)}"
        )
    if {first[k][0] for k in overlap} != {f"GSM759660{i}" for i in range(6)}:
        raise ValueError("The matched accessions differ from the archived analysis.")
    with a.out.open("w", encoding="utf-8", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(
            [
                "gsm_GSE237183",
                "section_GSE237183",
                "gsm_GSE341225",
                "section_GSE341225",
                "n_features",
                "n_barcodes",
                "nonzero_entries",
                "matrix_sha256",
                "barcodes_sha256",
                "features_sha256",
            ]
        )
        for k in overlap:
            row = (*first[k][:2], *second[k][:2], *first[k][2:])
            wr.writerow([*row, *k])
            print(*row)
    print(
        f"PASS. {len(first)} + {len(second)} - {len(overlap)} = {len(set(first) | set(second))} distinct section profiles."
    )


if __name__ == "__main__":
    main()
