"""Extract cell-state modules from Neftel et al. (2019), Table S2."""

import argparse
import csv
import hashlib
from io import BytesIO, StringIO
from pathlib import Path
from urllib.request import Request, urlopen

from openpyxl import load_workbook

FILE = "1-s2.0-S0092867419306877-mmc2.xlsx"
URL = "https://ars.els-cdn.com/content/image/" + FILE
XLSX_SHA256 = "208e73ab3d22c494caf85c867d69dc6be38df3fc62ab1f043d7fcc5441066277"
CSV_SHA256 = "03b7cd622920aea2c7cee7e78f0832077df0a146ecef0626b7f7f35e505e4cc2"


def workbook(cache, offline):
    path = cache / FILE
    if path.is_file() or offline:
        data = path.read_bytes()
    else:
        request = Request(
            URL,
            headers={
                "User-Agent": "MAOB-glioma/1.0 (research data retrieval; Neftel et al. 2019 Table S2)"
            },
        )
        with urlopen(request, timeout=120) as source:
            data = source.read()
    if hashlib.sha256(data).hexdigest() != XLSX_SHA256:
        raise ValueError(f"Checksum mismatch for {FILE}")
    if not path.is_file():
        cache.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return data


def extract(data, out):
    book = load_workbook(BytesIO(data), read_only=True, data_only=True)
    try:
        rows = book["Table S2"].iter_rows(min_row=5, max_col=8, values_only=True)
        columns = list(zip(*rows))
    finally:
        book.close()

    stream = StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(["module", "gene"])
    for module, *genes in columns:
        writer.writerows((module, gene) for gene in genes if gene)
    result = stream.getvalue().encode("utf-8")
    if hashlib.sha256(result).hexdigest() != CSV_SHA256:
        raise ValueError("Unexpected module table")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    extract(workbook(args.cache, args.offline), args.out)
