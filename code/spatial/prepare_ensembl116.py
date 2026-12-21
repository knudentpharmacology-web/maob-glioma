"""Rebuild ensembl_protein_coding_genes.tsv from two official archived Ensembl 116 BioMart exports.

Example: python prepare_ensembl116.py --out . --cache ./ensembl116_cache
This script requires only Python 3.9+ standard library functions. Compressed inputs
are checked against the archived hashes before reading. The schema is available
at https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/ensembl_mart_116.sql.gz.
"""

import argparse, csv, gzip, hashlib, urllib.request
from pathlib import Path
from collections import defaultdict

URL = "https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/"
MAIN = "hsapiens_gene_ensembl__gene__main.txt.gz"
HGNC = "hsapiens_gene_ensembl__ox_hgnc__dm.txt.gz"
HASH = {
    MAIN: "9d74e175bd1c0663d30a7af8d88b71ae327a480d5e8bb0cbfee98b4b6a25c863",
    HGNC: "9e5b491ffbbbeaf8e73f107165de31e40d801eb4819b7bf319e60ca58a6ae48f",
}
FIELDS = [
    "ensembl_gene_id",
    "external_gene_name",
    "hgnc_symbol",
    "chromosome_name",
    "start_position",
    "end_position",
    "band",
]


def rows(cache, name):
    path = cache / name
    if not path.is_file():
        with urllib.request.urlopen(URL + name, timeout=180) as handle:
            data = handle.read()
        if hashlib.sha256(data).hexdigest() != HASH[name]:
            raise RuntimeError("Unexpected download for " + name)
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASH[name]:
        raise RuntimeError("Input hash mismatch for " + name)
    with gzip.open(path, "rt", encoding="latin-1") as handle:
        for line in handle:
            yield ["" if v == "\\N" else v for v in line.rstrip("\n").split("\t", 14)[:14]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("ensembl116_cache"))
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    labels = defaultdict(set)
    for key, _, symbol, _ in rows(args.cache, HGNC):
        if symbol:
            labels[key].add(symbol)
    result = set()
    # gene_id_1020_key -> HGNC display_label_1074. Include genes without HGNC assignment.
    for v in rows(args.cache, MAIN):
        if v[2] != "protein_coding":
            continue
        for symbol in labels.get(v[1], {""}):
            result.add((v[6], v[7], symbol, v[11], v[13], v[9], v[3]))
    dest = args.out / "ensembl_protein_coding_genes.tsv"
    with dest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(sorted(result))
    autosomes = {str(i) for i in range(1, 23)}
    eligible = [g for g in result if g[3] in autosomes and g[6].startswith(("p", "q"))]
    assert len({v[0] for v in eligible}) > 18000
    assert len({v[0] for v in eligible}) == len({(v[0], v[3], v[4], v[5], v[6][0]) for v in eligible})
    print("BioMart 116 rows:", len(result))
    print("Autosomal protein-coding gene IDs with arm assignments:", len({v[0] for v in eligible}))
    print(hashlib.sha256(dest.read_bytes()).hexdigest(), dest)


if __name__ == "__main__":
    main()
