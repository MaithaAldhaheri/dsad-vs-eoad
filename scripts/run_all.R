# Runs the analysis scripts in order, in one R session, so each script can
# use what the scripts before it made. Run from the project folder.

scripts <- c("00_setup.R",
             "01_load_and_pseudobulk.R",
             "02_differential_expression.R",
             "03_gene_sets.R",
             "04_sensitivity.R",
             "05_bulk.R",
             "06_proteomics.R",
             "07_integration.R")

for (s in scripts) {
  message("\n==== Running ", s, " ====")
  source(file.path("scripts", s), print.eval = TRUE)
}
message("\nDone. All results are in results/")
