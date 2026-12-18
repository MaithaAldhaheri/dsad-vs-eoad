# reports

| File | What it is |
|------|------------|
| `results.qmd` | The results report. Every number, table and figure is read from `results/`, so nothing is typed in by hand |
| `references.bib` | References cited in the report, built from their DOIs |

`pixi run reproduce` builds the report at the end of the analysis, and
`pixi run report` rebuilds it from existing results. The output,
`results.html`, is not committed because it can always be rebuilt.
