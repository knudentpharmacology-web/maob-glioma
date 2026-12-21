"""Resolve GDC public file checksums into a local manifest. No study barcodes are shipped."""

import json, urllib.request, urllib.parse, argparse, csv
from pathlib import Path

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("cache", type=Path)
a = parser.parse_args()
a.cache.mkdir(exist_ok=True, parents=True)
filters = {
    "rnaseq": {"data_type": "Gene Expression Quantification", "analysis.workflow_type": "STAR - Counts"},
    "meth": {"data_type": "Methylation Beta Value", "platform": "Illumina Human Methylation 450"},
}
with (here / "file_checksums.csv").open() as stream:
    ranks = {(r["assay"], r["md5sum"]): int(r["analysis_order"]) for r in csv.DictReader(stream)}
rows = []
for k, c in filters.items():
    path = a.cache / (k + "_aliq.json")
    if not path.exists():
        d = {"cases.project.project_id": ["TCGA-GBM", "TCGA-LGG"], **c}
        fl = {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": f, "value": v if isinstance(v, list) else [v]}}
                for f, v in d.items()
            ],
        }
        p = {
            "filters": json.dumps(fl, separators=(",", ":")),
            "fields": "file_id,file_name,md5sum,file_size,analysis.workflow_type,cases.project.project_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.portions.analytes.aliquots.submitter_id,platform",
            "size": 4000,
            "format": "JSON",
        }
        url = "https://api.gdc.cancer.gov/files?" + urllib.parse.urlencode(p)
        with urllib.request.urlopen(url, timeout=120) as response:
            path.write_bytes(response.read())
    assay = "rna" if k == "rnaseq" else "meth"
    for r in json.loads(path.read_bytes())["data"]["hits"]:
        key = (assay, r["md5sum"])
        if key not in ranks:
            continue
        (c,) = r["cases"]
        (s,) = c["samples"]
        if s["sample_type"] != "Primary Tumor":
            continue
        b = s["portions"][0]["analytes"][0]["aliquots"][0]["submitter_id"]
        rows.append(
            dict(
                assay=assay,
                project=c["project"]["project_id"],
                aliquot=b,
                analysis_order=ranks[key],
                id=r["id"],
                md5sum=r["md5sum"],
                file_size=r["file_size"],
                file_name=r["file_name"],
            )
        )
rows.sort(key=lambda x: (x["assay"], x["analysis_order"], x["aliquot"]))
if len(rows) != 1544 or len(set(r["md5sum"] for r in rows)) != 1544:
    raise ValueError("GDC file inventory has changed")
with (here / "tcga_files.csv").open("w", newline="") as fp:
    w = csv.DictWriter(fp, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print("Resolved", len(rows), "GDC files. Only positive analysis_order entries are used.")
