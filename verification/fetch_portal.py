"""Obtain study-level cBioPortal records and the CPTAC mutation data locally."""

import argparse, sys, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_cbioportal import API, targets, fetch

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("cache", type=Path)
p.add_argument("--offline", action="store_true")
a = p.parse_args()
for folder in ["cbioportal", "CPTAC"]:
    (a.cache / folder).mkdir(exist_ok=True, parents=True)
for name, url, _ in targets():
    if not json.loads(fetch(url, a.cache / "cbioportal" / name, a.offline)):
        raise ValueError(name)
for name, gene in [("IDH1", 3417), ("IDH2", 3418)]:
    url = f"{API}/molecular-profiles/gbm_cptac_2021_mutations/mutations?sampleListId=gbm_cptac_2021_all&entrezGeneId={gene}&projection=SUMMARY"
    b = fetch(url, a.cache / "CPTAC" / (name + ".json"), a.offline)
    if len(json.loads(b)) != (7 if name == "IDH1" else 0):
        raise ValueError("Recheck CPTAC identity calls")
print("Acquired 28 cBioPortal records and two CPTAC mutation profiles.")
