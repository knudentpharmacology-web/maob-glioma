# Human gene coordinates for the Visium analysis

The spatial workflow uses the GRCh38 annotation in Ensembl Genes release 116. The seven-column table was reconstructed on 19 December 2026 from the archived human BioMart database. It retains all distinct protein-coding records across reference sequences and alternate contigs. The analysis selects chromosomes 1–22 with an assigned p or q arm. All 19,166 autosomal gene IDs in this release have a cytoband and a single coordinate and arm assignment. The spatial script intersects these with the matrix features before choosing 6,000 genes by expression.

## Rebuild

Run the following command in a new directory containing the script, using Python 3.9 or later.

```sh
python prepare_ensembl116.py --cache ensembl116_cache --out .
```

The script verifies the SHA-256 digests of the two compressed tables. To rebuild offline, place both files in the cache directory first. The output is a UTF-8 TSV with a header and 23,272 data rows, sorted by the seven columns. Its SHA-256 digest is `57acc72d099e6b9d7758f4e511c3cde77855dd0c75e0e3613dda78700c055273`.

## Sources

- [BioMart gene table](https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/hsapiens_gene_ensembl__gene__main.txt.gz)
- [BioMart HGNC cross-references](https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/hsapiens_gene_ensembl__ox_hgnc__dm.txt.gz)
- [Database schema for release 116](https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/ensembl_mart_116.sql.gz)

The gene table supplies the stable ID, gene name, chromosome, start, end and cytoband. The HGNC display label is joined by the BioMart gene key. Missing HGNC symbols are left blank. Gene selection uses the `protein_coding` biotype. Coordinates are 1-based and inclusive. The first character of the reported cytoband defines the chromosome arm.
