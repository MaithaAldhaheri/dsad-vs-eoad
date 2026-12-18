# DSAD vs EOAD

[![Reproduce](https://github.com/MaithaAldhaheri/dsad-vs-eoad/actions/workflows/reproduce.yml/badge.svg)](https://github.com/MaithaAldhaheri/dsad-vs-eoad/actions/workflows/reproduce.yml)

Pseudobulk snRNA-seq and proteomics comparison of Down syndrome Alzheimer's disease (DSAD) and early-onset Alzheimer's disease (EOAD).

Course project for CBIO 7102.

Authors: Maitha Aldhaheri and Jawaher Basalma.

## What the analysis does

This project reanalyzes public data from Farrell et al. (2025) to ask which neurovascular and immune cell types in DSAD frontal cortex show altered expression of genes implicated in ARIA risk and anti-amyloid antibody response, and how do those differences compare with age-matched euploid early-onset AD at transcript and protein level

- **Single-nucleus RNA-seq.** Counts are summed per donor and cell type (pseudobulk) and tested with edgeR. Results are compared with the published differential expression.
- **Gene sets.** Gene-set tests (camera, fry and fgsea), including sets related to cerebral amyloid angiopathy (CAA) and ARIA.
- **Sensitivity checks.** Ambient RNA, leaving out one donor at a time, and cell type composition.
- **Bulk RNA-seq.** An independent dataset (E-MTAB-14179) analysed with limma-voom, as a cross-check.
- **Proteomics.** Protein abundances analysed with weighted limma.
- **Integration.** Agreement between the RNA and protein results.

## Reproduce the results

You need [Pixi](https://pixi.prefix.dev/latest/), an internet connection and about 6 GB of free disk space (the single-nucleus data alone is 3 GB). Then, from this folder:

```bash
pixi install --locked # builds the exact R environment recorded in pixi.lock
pixi run reproduce    # downloads the data, runs the analysis and builds the report
```

Results are written to `results/`, and the report to `reports/results.html`.
Open the report in a browser. It shows every figure, table, and number, all
read from `results/`.

Approximate times on a MacBook Pro:

| Step | Time |
|------|------|
| `pixi install --locked` | a few minutes the first time |
| Downloading the data (about 3 GB) | about 10 minutes, depending on the connection |
| Running the analysis | about 4 minutes |
| Building the report | about 10 seconds |

Later runs check the data against its checksums instead of downloading it
again, so `pixi run reproduce` then takes about 5 minutes.

### Other tasks

| Command | What it does |
|---------|--------------|
| `pixi run check` | Checks that R and the main packages load |
| `pixi run download` | Downloads the raw data and checks it |
| `pixi run verify-data` | Checks the raw data without downloading |
| `pixi run analysis` | Downloads the data and runs all analysis scripts |
| `pixi run report` | Rebuilds the report from the existing results |
| `pixi run string` | Optional. STRING protein network of the DSAD-specific proteins. Needs internet and the STRING website, so it is not part of `reproduce`. Run it after `reproduce`. |

## What is where

| Folder | What is in it |
|--------|---------------|
| `scripts/` | The R code. `run_all.R` runs the analysis scripts in order. |
| `reports/` | `results.qmd`, the Quarto report of all results. |
| `config/` | The curated CAA and ARIA gene sets, with the source for every gene. |
| `metadata/` | Donor table, data sources, checksums and a data dictionary. |
| `data/raw/` | Downloaded data, read-only. Not committed. |
| `results/` | Figures and tables made by the code. Not committed. |
| `docs/` | Analysis decisions. |
| `envs/` | A Conda environment file for people without Pixi, generated from `pixi.toml`. |

Each folder has its own `README.md` with more detail.

## Data

All data are public and are downloaded by a script.

- **Single-nucleus RNA-seq:** the published Seurat object from Farrell et al.
  (2025), GEO accession GSE284141. 16 donors: 8 Down syndrome with Alzheimer's
  disease (DSAD), 4 early-onset Alzheimer's disease (EOAD) and 4 healthy
  ageing controls (HA).
- **Proteomics:** protein abundances from supplementary file 2 of the same
  paper (PRIDE accession PXD058779). 15 donors; EOAD4 was excluded by the
  authors for poor peptide separation. The raw mass-spectrometry files are not
  used.
- **Cell type labels and published differential expression:** supplementary
  file 3 of the same paper.
- **Bulk RNA-seq:** read counts and metadata for ArrayExpress E-MTAB-14179
  (Thorwald et al., 2025), used as an independent cross-check.
- **Donor metadata:** transcribed from Table 1 of the paper into
  `metadata/sample_metadata.csv`, as it is not available as a file.

Sources, download links, checksums and licences are in `metadata/`.

## References

- Farrell C, Buhidma Y, Mumford P, et al. (2025). Apolipoprotein E abundance
  is elevated in the brains of individuals with Down syndrome–Alzheimer's
  disease. *Acta Neuropathologica* 149, 49.
  <https://doi.org/10.1007/s00401-025-02889-0>
- Thorwald MA, Godoy-Lugo JA, et al. (2025). Down syndrome with Alzheimer's
  disease brains have increased iron and associated lipid peroxidation
  consistent with ferroptosis. *Alzheimer's & Dementia*.
  <https://doi.org/10.1002/alz.70322>

The methods and the sources of the curated gene sets are cited in the
report (`reports/results.html`), and each gene's source is in
`config/caa_aria_gene_sets.csv`.

## How to cite

See `CITATION.cff`. GitHub shows a "Cite this repository" button for it.

## License

MIT, see `LICENSE`.

---
Project layout from the Reproducible and Open Science project template
(<https://github.com/khan-lab/cbio7501-f26/tree/main/templates/cookiecutter-repro-project>).
