# scripts

The R code for the analysis. Run everything with `pixi run reproduce` from the
project folder.

## Data

- `download_data.R` downloads the raw data listed in `metadata/sources.tsv`,
  checks each file against `metadata/checksums.sha256` and makes it read-only.
  Run it with `pixi run download`. `pixi run verify-data` checks the files
  without downloading anything.

## Analysis

`run_all.R` runs these scripts in order, in one R session. Each script uses
objects made by the ones before it, so they must run together and in this
order.

| Script | What it does |
|--------|--------------|
| `00_setup.R` | Loads packages, sets the random seed and the data and results folders |
| `01_load_and_pseudobulk.R` | Loads the Seurat object, maps donors, donor QC, and sums counts per donor and cell type |
| `02_differential_expression.R` | edgeR differential expression, comparison with the published results, positive controls |
| `03_gene_sets.R` | Gene sets, fry and camera tests, CAA and ARIA sets, why the two diseases differ |
| `04_sensitivity.R` | Ambient RNA, leave one donor out, cell type composition |
| `05_bulk.R` | Bulk RNA-seq cross-check (E-MTAB-14179) and enrichment |
| `06_proteomics.R` | Proteomics: APOE and APP, differential abundance, figures, leave one out, pathways, CAA and ARIA sets |
| `07_integration.R` | Protein against bulk RNA, and RNA against protein per cell type |

## Optional

- `string_network.R` builds a STRING protein network of the DSAD-specific
  proteins. It needs internet access and the STRING website, so it is not part
  of `reproduce`. Run it after `pixi run reproduce` with `pixi run string`.
