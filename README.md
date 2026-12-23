About 45,600 human genes have an official name, and only 19,300 of them make proteins. This is the full list, with each gene's symbol, name, type, chromosome, earlier symbols, approval date and ids in the main gene databases. It comes from the HUGO Gene Nomenclature Committee (HGNC), which approves the names.

## What stands out

- **Most named genes don't make proteins.** 19,302 of 45,633 do (42%). Another 14,699 are pseudogenes, which are disabled copies of genes, and 10,629 make RNA that is never turned into protein.
- **Chromosome 19 is packed.** It has 1,397 protein-coding genes, more than chromosome 2, which is four times as long. That is 24 per million DNA bases; chromosome 17 comes next with 14, and Y has 1. The mitochondrion's tiny loop of DNA has 13.
- **Excel got 27 gene symbols changed.** Spreadsheets turned symbols such as MARCH1 and SEPT2 into dates, so in 2019 HGNC renamed them MARCHF1, SEPTIN2 and so on. A [2016 study](https://doi.org/10.1186/s13059-016-1044-7) found gene names garbled this way in about a fifth of genomics papers with Excel gene lists.
- **Naming has moved on from protein-coding genes.** They were 76% of the entries first approved in 2004, and 2 of 962 in 2025. RNA genes made up 816 of the 2025 total.

Counts are from HGNC's file of 18 December 2026.

## Data

- `genes.csv`: one row per gene, with ids in NCBI Gene, Ensembl and UniProt.
- `genes-by-chromosome.csv`: genes of each type on each chromosome, with its length.
- `approvals-by-year.csv`: genes by type and the year they were first approved, since 1986.
- `date-like-symbols.csv`: the 27 symbols replaced because spreadsheets read them as dates.

Join on `hgnc_id`: it stays the same when a symbol changes.

## Caveats

- This is not every gene found. The [GENCODE catalogue](https://www.gencodegenes.org/human/stats.html) lists about 78,700, with a similar number of protein-coding genes; many have no official name.
- About 1,000 entries are of other types, and some, such as fragile sites and control regions, are not genes in the usual sense.
- Dates show when an entry was first approved, not when the gene was discovered. The 306 entries dated 1 January 1986 look like a stand-in for an unknown early date.
- Withdrawn entries are not in the list, so yearly counts cover only entries still approved.
- 36 genes sit on both X and Y and are counted on each. Another 36 have no chromosome given. About 120 lie outside the main reference genome, and `location` says so.
- Some alternative symbols, such as OCT4 and DEC1, still turn into dates in Excel. Import the symbol columns as text.

## Source and licence

[HGNC complete set](https://www.genenames.org/download/archive/), released under [CC0](https://www.genenames.org/about/license/): free to use for anything, with attribution recommended. HGNC explains the Excel renames in its [August 2020 newsletter](https://blog.genenames.org/newsletters/2020/08/28/Summer_newsletter/). Chromosome lengths are from the [Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc/human/data) (GRCh38.p14); the mitochondrion's is from NCBI's reference sequence. DataHub calculated the counts. The source's links to OMIM, COSMIC and other databases with narrower terms are left out.

## Upkeep

Updated monthly from HGNC's current file, which changes about once a week.
