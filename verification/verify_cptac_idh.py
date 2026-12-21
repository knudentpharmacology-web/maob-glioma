"""Compare CPTAC labels with the cBioPortal mutation calls."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import argparse, csv, json, hashlib
from verify_cbioportal import fetch, API


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--package", type=Path, default=Path("."))
    p.add_argument("--offline", action="store_true")
    args = p.parse_args()
    local = args.out / "CPTAC"
    local.mkdir(parents=True, exist_ok=True)
    base = API + "/molecular-profiles/gbm_cptac_2021_mutations/mutations?sampleListId=gbm_cptac_2021_all"
    links = {
        "IDH1": base + "&entrezGeneId=3417&projection=SUMMARY",
        "IDH2": base + "&entrezGeneId=3418&projection=SUMMARY",
        "sequenced": API + "/sample-lists/gbm_cptac_2021_sequenced/sample-ids",
    }
    source = {}
    with (args.out / "cptac_idh_sources.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["data", "rows", "sha256", "url"])
        for k, url in links.items():
            data = fetch(url, local / (k + ".json"), args.offline)
            source[k] = json.loads(data)
            w.writerow([k, len(source[k]), hashlib.sha256(data).hexdigest(), url])
    assert not source["IDH2"], "Inspect new IDH2 calls"
    records = source["IDH1"]
    variants = {r["sampleId"]: r["proteinChange"] for r in records}
    assert len(variants) == len(records) and set(variants.values()) == {"R132H", "R222C"}
    seq = set(source["sequenced"])
    expected = args.package / "inputs/recalc/bulk_idh_patients_CPTAC.csv"
    with expected.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    assert seq == set(r["sample"] for r in rows) and set(variants).issubset(seq)
    groups = {s: ("mut" if variants.get(s) == "R132H" else "NA" if s in variants else "wt") for s in seq}
    assert all(groups[r["sample"]] == r["idh"] for r in rows)
    with (args.out / "cptac_idh_check.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "sequenced",
                "IDH1_R132H",
                "IDH1_R222C_excluded",
                "IDH2_mutation_calls",
                "other_sequenced",
                "matching_labels",
            ]
        )
        w.writerow(
            [
                len(seq),
                list(groups.values()).count("mut"),
                list(groups.values()).count("NA"),
                len(source["IDH2"]),
                list(groups.values()).count("wt"),
                len(rows),
            ]
        )
    print("CPTAC classifications matched all", len(rows), "sequenced specimens.")


if __name__ == "__main__":
    main()
