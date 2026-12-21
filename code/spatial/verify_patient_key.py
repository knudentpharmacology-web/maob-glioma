"""Check the 18 GEO IDH-mutant sections against Table S1 of Hoefflin et al.

Use python verify_patient_key.py [--pdf FILE] [--manifest CSV].
Dependencies: Python 3.9+ and PyMuPDF. The published table is read directly
from the publisher's PDF, or a local copy if --pdf is supplied.
"""

import argparse, csv, hashlib, re
from pathlib import Path
from urllib.request import Request, urlopen
import fitz

URL = "https://ars.els-cdn.com/content/image/1-s2.0-S153561082600382X-mmc1.pdf"
SHA = "aeea0001c2c14df4641f4d62fbec6b59630a7c0b8250bc84dbf0363d295cc843"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", type=Path)
    p.add_argument("--manifest", type=Path, default=Path("spatial_maob_sections_patient.csv"))
    a = p.parse_args()
    if a.pdf is not None:
        data = a.pdf.read_bytes()
    else:
        with urlopen(
            Request(URL, headers={"User-Agent": "MAOB-glioma/1.0 (research data retrieval)"}),
            timeout=120,
        ) as resp:
            data = resp.read()
    print(URL)
    print("Supplement PDF SHA-256", hashlib.sha256(data).hexdigest())
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Check the version of the supplementary PDF before validating.")
    with fitz.open(stream=data, filetype="pdf") as doc:
        page = doc[11].get_text()
    if not re.search(r"Table S1[.] Patient and sample metadata", page):
        raise ValueError("Table S1 not found on supplementary page 12.")
    matches = re.findall(r"\b(IDH[AO]\d+)\s+(P\d+)\s+(IDH_[AO])\s+([234])\s+([234])\b", page)
    if len(set(k for k, *_ in matches)) != len(matches) or not matches:
        raise ValueError("Unrecognised or duplicated identifier in Table S1.")
    ref = {k: (who, kind.replace("_", "-"), tum, sec) for k, who, kind, tum, sec in matches}
    with a.manifest.open(newline="", encoding="utf-8-sig") as h:
        selected = [r for r in csv.DictReader(h) if r["group"] in ("IDH-A", "IDH-O")]
    grouped = {}
    if len(selected) != 18 or len(set(r["sample"] for r in selected)) != 18:
        raise ValueError("Unexpected selection of IDH-mutant samples.")
    for r in selected:
        obs = (r["patient"], r["group"], r["grade"], r["section_grade"])
        if ref[r["sample"]] != obs:
            raise ValueError("Patient key or grade mismatch for " + r["sample"])
        grouped.setdefault(r["patient"], []).append(r["sample"])
    if len(grouped) != 15:
        raise ValueError("Unexpected number of patients.")
    for patient, samples in grouped.items():
        if len(samples) > 1:
            print("Repeated specimen collection", patient, ", ".join(samples))
    print(
        "PASS. All 18 specimen labels, 15 distinct patient IDs, diagnoses, tumour and section grades match Table S1."
    )


if __name__ == "__main__":
    main()
