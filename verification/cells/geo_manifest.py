"""Use GEO SOFT metadata to resolve original 10x file names and links locally."""

import gzip, pathlib, urllib.request, csv, re, argparse

here = pathlib.Path(__file__).resolve().parent
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("soft", type=pathlib.Path, help="Cache path for GSE182109_family.soft.gz")
a = p.parse_args()
a.soft.parent.mkdir(exist_ok=True, parents=True)
if not a.soft.exists():
    urllib.request.urlretrieve(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182109/soft/GSE182109_family.soft.gz",
        a.soft,
    )
urls = {}
with gzip.open(a.soft, "rt") as f:
    for line in f:
        if not line.startswith("!Sample_supplementary_file_"):
            continue
        url = line.strip().split(" = ", 1)[1].replace("ftp://", "https://", 1)
        match = re.fullmatch(
            r"https://ftp\.ncbi\.nlm\.nih\.gov/geo/samples/GSM5518nnn/(GSM\d+)/suppl/(\1_[\w.-]+_(matrix.mtx.gz|barcodes.tsv.gz|features.tsv.gz))",
            url,
        )
        if not match:
            continue
        acc, file, suffix = match.groups()
        if (acc, suffix) in urls:
            raise ValueError("Repeated file type")
        urls[acc, suffix] = ("b/" + file, url)
if len(urls) != 132:
    raise ValueError("Expected 132 linked files")
with (here / "checksums.csv").open() as src:
    rows = list(csv.DictReader(src))
for row in rows:
    if row["file"].startswith("GSM"):
        row["file"], row["url"] = urls[tuple(row["file"].split("_"))]
with (here / "geo_cells_inputs.csv").open("w", newline="") as dst:
    w = csv.DictWriter(dst, fieldnames=rows[0])
    w.writeheader()
    w.writerows(rows)
print("GEO file links resolved:", len(rows))
