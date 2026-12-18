# metadata

Small text files that describe the data. All are committed.

- `sources.tsv` lists every raw file: a short name, the download link, the
  provider's md5 if one is published (`none` otherwise), whether it is
  unzipped after download, and where it is saved.
- `checksums.sha256` holds the SHA-256 checksum of each raw file. The download
  script stops if a file does not match, so the analysis always runs on the
  same data.
- `sample_metadata.csv` is the donor table, transcribed from Table 1 of
  Farrell et al. (2025). One row per donor (DSAD1–8, EOAD1–4, HA1–4).

## Donor table columns

| Column | Meaning |
|--------|---------|
| `sample_id` | Donor ID used in the paper |
| `group` | DSAD, EOAD or HA |
| `sex` | Sex of the donor |
| `age_at_death_years` | Age at death in years |
| `pmi_hours` | Post-mortem interval in hours |
| `apoe_genotype` | APOE genotype |
| `braak_stage` | Braak stage |
| `cerad_score` | CERAD score |
| `ad_onset_age_years` | Age at onset of Alzheimer's disease in years |
| `pathology_diagnosis` | Neuropathological diagnosis |
| `included_proteomics` | TRUE if the donor is in the proteomics data |
| `exclusion_reason` | Why a donor was left out of the proteomics, if it was |

## Where the data come from

| Data | Source | Terms |
|------|--------|-------|
| Single-nucleus RNA-seq (Seurat object) | GEO GSE284141 | Public GEO data |
| Supplementary files 2 and 3 | Published with Farrell et al. (2025) by Springer Nature | Downloaded from the publisher, not redistributed here |
| Bulk RNA-seq read counts | ArrayExpress E-MTAB-14179 | Public ArrayExpress data |
| Bulk RNA-seq metadata and gene annotation | GitHub `rahel31/transcriptomics_AD`, pinned to commit `e4f4734` | MIT licence |
