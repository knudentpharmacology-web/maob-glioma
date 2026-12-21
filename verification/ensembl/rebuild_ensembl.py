"""Reconstruct all eight BioMart columns from the Ensembl 116 GRCh38 database.
Usage: python rebuild_ensembl.py CACHE_DIRECTORY OUTPUT_DIRECTORY
Requires Python 3.12, standard library only. Network used only for uncached files.
"""

from collections import defaultdict
from pathlib import Path
import argparse, bisect, csv, gzip, hashlib, shutil, urllib.request, time

BASE = "https://ftp.ensembl.org/pub/release-116/mysql/homo_sapiens_core_116_38/"
SHA = {
    "coord_system": "2da07d726d796d0d858dafc2172f3ab9bbfa2c82140e6b2ac156c192d49d97a6",
    "gene": "fb0ca106d50bcdc987875d1fc3136d911e2f520e768f0f4678e8a645f24e4bce",
    "external_db": "53c09826c928731795be5f49d768cc6e6ec9e651042369748347cf0ef8400975",
    "karyotype": "751908f827280f3a9095eaab7fbb3646c194702f7712179ebea4755fb7574948",
    "object_xref": "9ba600672329672e30ec6a376d268a7431eeeadfbe335124131a93eba0b34ffd",
    "seq_region": "df6455451139f123b4efcc52da324d94185c434b07a73a98369d8327d31d9b3d",
    "xref": "461368596c14f4fcc7a55745aab6b5b8ae033e9f2758cd912f0a26a8029a8961",
}
HEADER = b"ensembl_gene_id\texternal_gene_name\thgnc_symbol\tgene_biotype\tchromosome_name\tstart_position\tend_position\tband"
SORTED = "c3476c6830a18d117d3580373a2ac6fa79556335854f925da4f4fac16e362678"
TARGET = "e276a8e569016dba8631f59ecc48233450e67bde06980e2619967644821ce344"
ORDER = "34b94fee9c9c760d2bc83ea2d2838c4a1524960c0161fb09fc91b06f9a103795"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(cache, table):
    name = table + ".txt.gz"
    file = cache / name
    if not file.is_file():
        tmp = file.with_suffix(".part")
        for retry in range(3):
            try:
                with urllib.request.urlopen(BASE + name, timeout=150) as remote, tmp.open("wb") as fp:
                    shutil.copyfileobj(remote, fp)
                if digest(tmp) != SHA[table]:
                    raise ValueError("Unexpected checksum for " + name)
                tmp.replace(file)
                break
            except OSError:
                if retry == 2:
                    raise
                time.sleep(2**retry)
    if digest(file) != SHA[table]:
        raise ValueError("Cache checksum mismatch: " + name)
    with gzip.open(file, "rb") as stream:
        for line in stream:
            yield line.rstrip(b"\n").split(b"\t")


def extract(cache):
    # Column positions follow the MySQL schema in homo_sapiens_core_116_38.sql.gz.
    def read(name):
        return rows(cache, name)

    chroms = {str(n).encode() for n in range(1, 23)} | {b"X"}
    (cs,) = [r[0] for r in read("coord_system") if r[2:4] == [b"chromosome", b"GRCh38"]]
    seq = {r[0]: r[1] for r in read("seq_region") if r[2] == cs and r[1] in chroms}
    bands = defaultdict(list)
    for _, reg, a, b, band, c in read("karyotype"):
        bands[reg].append((int(a), int(b), band))
    for x in bands.values():
        x.sort()
    db = {r[0]: r for r in read("gene") if r[3] in seq}
    wanted = {r[7] for r in db.values()}
    (hgnc_id,) = [r[0] for r in read("external_db") if r[1] == b"HGNC"]
    xref = {}
    hgnc = {}
    for r in read("xref"):
        if r[0] in wanted:
            xref[r[0]] = r[3]
        if r[1] == hgnc_id:
            hgnc[r[0]] = r[3]
    aliases = defaultdict(set)
    for r in read("object_xref"):
        if r[2] == b"Gene" and r[3] in hgnc:
            aliases[r[1]].add(hgnc[r[3]])
    for r in db.values():
        arr = bands[r[3]]
        # Cytoband at transcription start. Positional sorting in the R analysis
        # independently uses genomic start on both strands.
        pos = int(r[4] if r[6] == b"1" else r[5])
        a, b, band = arr[bisect.bisect_right(arr, (pos, 10**10)) - 1]
        if not a <= pos <= b:
            raise ValueError("Unmapped position")
        for alias in aliases.get(r[0], {b""}):
            yield (r[12], xref.get(r[7], b""), alias, r[1], seq[r[3]], r[4], r[5], band)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    for folder in (a.cache, a.output):
        folder.mkdir(parents=True, exist_ok=True)
    full = sorted(b"\t".join(r) for r in extract(a.cache))
    sorted_hash = hashlib.sha256(b"\n".join(full) + b"\n").hexdigest()
    if sorted_hash != SORTED:
        raise ValueError("One or more source fields differ")
    order_file = Path(__file__).with_name("biomart_order.txt.gz")
    if digest(order_file) != ORDER:
        raise ValueError("Invalid order index")
    with gzip.open(order_file, "rt") as f:
        order = [int(s) for s in f]
    if sorted(order) != list(range(len(full))):
        raise ValueError("Incomplete permutation")
    result = b"\n".join([HEADER] + [full[i] for i in order]) + b"\n"
    checksum = hashlib.sha256(result).hexdigest()
    if checksum != TARGET:
        raise ValueError("Output checksum mismatch")
    dst = a.output / "gene_positions_ensembl.tsv"
    if dst.exists() and digest(dst) != TARGET:
        raise ValueError("Use a separate output folder")
    dst.write_bytes(result)
    data = [r.split(b"\t") for r in full]
    names = defaultdict(set)
    for r in data:
        if r[4] == b"X":
            continue
        for name in r[1:3]:
            if name:
                names[name].add((r[4], r[5], r[7][:1]))
    with (a.output / "ensembl_check.csv").open("w", newline="") as fp:
        wr = csv.writer(fp)
        wr.writerow(
            [
                "release",
                "rows",
                "gene_ids",
                "autosomal_rows",
                "autosomal_symbols",
                "symbols_with_multiple_positions",
                "sorted_body_sha256",
                "file_sha256",
            ]
        )
        wr.writerow(
            [
                116,
                len(data),
                len(set(r[0] for r in data)),
                sum(r[4] != b"X" for r in data),
                len(names),
                sum(len(v) > 1 for v in names.values()),
                sorted_hash,
                checksum,
            ]
        )
    print("Reconstructed", len(full), "rows from Ensembl 116. SHA-256", checksum)


if __name__ == "__main__":
    main()
