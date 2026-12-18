# config

Inputs to the analysis that we chose ourselves, kept as files so they can be
read and checked without opening the code.

- `caa_aria_gene_sets.csv` lists the curated CAA and ARIA genes. Each row is
  one gene in one set, with the evidence for it and the source paper. A gene
  can be in more than one set.
- `caa_aria_tiers.csv` describes how strong the evidence behind each set is.
- `caa_aria_excluded.csv` lists genes we looked at and left out, and why.

`scripts/03_gene_sets.R` reads these files, and `06_proteomics.R` uses the
same sets.
