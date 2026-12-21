"""Compare two sets of cBioPortal records independently of row order."""

from pathlib import Path
from urllib.request import urlopen, Request
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from collections import Counter
import json, csv, argparse, time

API = "https://www.cbioportal.org/api"
studies = (
    "lgggbm_tcga_pub",
    "lgg_tcga_pan_can_atlas_2018",
    "gbm_tcga_pan_can_atlas_2018",
    "gbm_cptac_2021",
    "difg_glass",
)


def targets():
    for s in studies:
        for level in ("SAMPLE", "PATIENT"):
            yield (
                f"clin__{s}__{level}.json",
                f"{API}/studies/{s}/clinical-data?clinicalDataType={level}&projection=SUMMARY&pageSize=10000000",
                int(not (s == studies[2] and level == "SAMPLE")),
            )
    for s in studies[1:]:
        suffixes = (
            ["rna_seq_v2_mrna"]
            if s in studies[1:3]
            else ["rna_seq_mrna"]
            if s == "difg_glass"
            else ["methylation_epic", "mrna", "protein_quantification"]
        )
        if s in studies[1:3]:
            suffixes.append("mutations")
            yield (f"seq__{s}.json", f"{API}/sample-lists/{s}_sequenced/sample-ids", 1)
        for suff in suffixes:
            mut = suff == "mutations"
            for gene in [3417, 3418] if mut else [4128, 4129]:
                path = "mutations" if mut else "molecular-data"
                prof = f"{s}_{suff}"
                yield (
                    f"{'mut' if mut else 'mol'}__{prof}__{gene}.json",
                    f"{API}/molecular-profiles/{prof}/{path}?sampleListId={s}_all&entrezGeneId={gene}&projection=SUMMARY",
                    1,
                )


def fetch(url, path, offline):
    if path.exists():
        return path.read_bytes()
    if offline:
        raise FileNotFoundError(path.name)
    for i in range(3):
        try:
            with urlopen(
                Request(
                    url,
                    headers={"Accept": "application/json", "User-Agent": "MAOB-Source-Verification/1.0"},
                ),
                timeout=100,
            ) as resp:
                data = resp.read()
            assert isinstance(json.loads(data), list), "Expected a JSON array"
            path.write_bytes(data)
            return data
        except Exception:
            if i == 2:
                raise
            time.sleep(2 ** (i + 1))


def compare(job, cache, inputs, offline):
    name, url, used = job
    old = (inputs / name).read_bytes()
    a = json.loads(old)
    report = {
        "snapshot": name,
        "used_by_R": used,
        "snapshot_rows": len(a),
        "download_rows": None,
        "fields_checked": None,
        "matched_rows": None,
        "snapshot_only": None,
        "download_only": None,
        "byte_identical": None,
        "result": "ERROR",
        "sha256_snapshot": sha256(old).hexdigest(),
        "sha256_download": None,
        "url": url,
        "error": None,
    }
    try:
        new = fetch(url, cache / name, offline)
        b = json.loads(new)
        assert isinstance(b, list) and len(b) > 0
        if name.startswith("seq__"):
            x, y = Counter(a), Counter(b)
            fields = ["sampleId"]
        else:
            fields = sorted(set().union(*(row.keys() for row in a)))

            def rows(r):
                return Counter(tuple(row.get(f) for f in fields) for row in r)

            x, y = rows(a), rows(b)
        report.update(
            download_rows=len(b),
            fields_checked="|".join(fields),
            matched_rows=sum((x & y).values()),
            snapshot_only=sum((x - y).values()),
            download_only=sum((y - x).values()),
            byte_identical=int(new == old),
            result="MATCH" if x == y else "DIFFERENT",
            sha256_download=sha256(new).hexdigest(),
        )
    except Exception as ex:
        report["error"] = f"{type(ex).__name__}: {ex}"
    print(name, report["result"], report["matched_rows"], "/", len(a), report["error"] or "", flush=True)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package", type=Path, default=Path("."))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--offline", action="store_true")
    args = p.parse_args()
    cache = args.out / "cbioportal"
    inp = (args.package / "inputs/data/cbioportal").resolve()
    if cache.resolve() == inp:
        raise ValueError("Please select a separate output folder.")
    cache.mkdir(parents=True, exist_ok=True)
    jobs = list(targets())
    assert set(j[0] for j in jobs) == set(f.name for f in inp.glob("*.json"))
    with ThreadPoolExecutor(3) as pool:
        results = list(pool.map(lambda job: compare(job, cache, inp, args.offline), jobs))
    with (args.out / "cbioportal_checks.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)
    print("Results:", Counter(r["result"] for r in results))
    print(
        "All rows:",
        sum(r["snapshot_rows"] for r in results),
        "Analysed:",
        sum(r["snapshot_rows"] for r in results if r["used_by_R"]),
    )
    if any(r["result"] != "MATCH" for r in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
