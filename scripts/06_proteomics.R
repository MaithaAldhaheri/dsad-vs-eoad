# --------------------------------------------------------------------------
# 17  Proteomics: reproduce the published APOE and APP abundances
# --------------------------------------------------------------------------
# Linear model adjusted for sex, age and PMI, with Bonferroni post-hoc contrasts.
# The proteomic positive control, matching the transcriptomic one above.

id_col    <- "sample_id"
group_col <- "group"
sex_col   <- "sex"
age_col   <- "age_at_death_years"
pmi_col   <- "pmi_hours"

use_log2 <- FALSE

group_levels  <- c("HA", "EOAD", "DSAD")
group_colours <- c(HA = "#009E73", EOAD = "#0072B2", DSAD = "#D55E00")

library(ggplot2)
library(emmeans)

# The abundance table is not distributed as a file: it is sheet "All proteins
# identified by MS" of the paper's supplementary MOESM2, extracted here so the
# analysis runs from the published source. 2,855 proteins x 15 donors (the
# authors had already excluded EOAD4).
build_protein_table <- function() {
  f <- file.path(SUPP, "401_2025_2889_MOESM2_ESM.xlsx")
  raw <- as.data.frame(readxl::read_excel(f, sheet = "All proteins identified by MS"),
                       check.names = FALSE)
  don <- c(paste0("DSAD", 1:8), paste0("EOAD", 1:3), paste0("HA", 1:4))
  stopifnot(all(don %in% names(raw)))
  out <- data.frame(uniprot_accession = trimws(raw$Accession),
                    gene_symbol       = trimws(raw$`Gene name`),
                    protein_name      = trimws(raw$`Protein name`),
                    stringsAsFactors = FALSE, check.names = FALSE)
  out[don] <- lapply(raw[don], as.numeric)
  out
}
protein <- build_protein_table()

protein_metadata <- read.csv(
  PROT_META,
  stringsAsFactors = FALSE
)

rna_metadata <- data.frame(sample_id = donor_meta$donor_id,
                           stringsAsFactors = FALSE)

protein_ids <- grep("^(DSAD|EOAD|HA)[0-9]+$", names(protein), value = TRUE)
rna_ids     <- unique(rna_metadata$sample_id)

excluded <- protein_metadata[!as.logical(protein_metadata$included_proteomics),
                             c("sample_id", "exclusion_reason")]
cat("Excluded from proteomics:\n"); print(excluded, row.names = FALSE)
protein_ids <- setdiff(protein_ids, excluded$sample_id)

print(c(protein_donors = length(protein_ids),
        rna_donors     = length(rna_ids)))

cat("In RNA but not protein:\n");  print(setdiff(rna_ids, protein_ids))
cat("In protein but not RNA:\n");  print(setdiff(protein_ids, rna_ids))

print(head(protein[, c("uniprot_accession", "gene_symbol", "protein_name")]))

identifier_checks <- c(
  protein_rows = nrow(protein),
  missing_uniprot_ids = sum(
    is.na(protein$uniprot_accession) |
      trimws(protein$uniprot_accession) == ""
  ),
  duplicated_uniprot_ids = sum(duplicated(protein$uniprot_accession))
)
print(identifier_checks)

if (identifier_checks["duplicated_uniprot_ids"] > 0) {
  warning("Duplicated UniProt IDs found; row names will be made unique. ",
          "Inspect these rows before genome-wide analysis.")
}

abundance <- as.matrix(protein[, protein_ids])
storage.mode(abundance) <- "numeric"
rownames(abundance) <- make.unique(protein$uniprot_accession)

groups <- sub("[0-9]+$", "", colnames(abundance))

sample_checks <- data.frame(
  sample         = colnames(abundance),
  group          = groups,
  missing_values = colSums(is.na(abundance)),
  zero_values    = colSums(abundance == 0, na.rm = TRUE)
)
print(sample_checks, row.names = FALSE)

if (any(abundance < 0, na.rm = TRUE) || any(is.infinite(abundance))) {
  stop("Negative or infinite values found. Check them before continuing.")
}

plot_values <- abundance
plot_values[plot_values == 0] <- NA
plot_values <- log2(plot_values)

boxplot(
  plot_values,
  las = 2,
  outline = FALSE,
  col = unname(group_colours[groups]),
  ylab = "Log2 normalised protein abundance",
  main = "Protein abundance distributions by sample"
)

target_proteins <- protein[
  protein$gene_symbol %in% c("APOE", "APP"),
  c("uniprot_accession", "gene_symbol", "protein_name"),
  drop = FALSE
]
target_proteins$row_name <- rownames(abundance)[
  protein$gene_symbol %in% c("APOE", "APP")
]
print(target_proteins, row.names = FALSE)

not_found <- setdiff(c("APOE", "APP"), target_proteins$gene_symbol)
if (length(not_found) > 0) stop("Not found: ", paste(not_found, collapse = ", "))

pick_row <- function(gene) {
  rows <- target_proteins$row_name[target_proteins$gene_symbol == gene]
  if (length(rows) > 1) {
    n_missing <- rowSums(is.na(abundance[rows, , drop = FALSE]))
    chosen <- rows[which.min(n_missing)]
    message(gene, ": ", length(rows), " rows found; using ", chosen)
    return(chosen)
  }
  rows
}

print(names(protein_metadata))
print(head(protein_metadata))

needed_cols <- c(id_col, group_col, sex_col, age_col, pmi_col)
missing_cols <- setdiff(needed_cols, names(protein_metadata))
if (length(missing_cols) > 0) {
  stop("Edit the column settings in section 0. Not found: ",
       paste(missing_cols, collapse = ", "))
}

meta <- protein_metadata[match(protein_ids, protein_metadata[[id_col]]), needed_cols]
names(meta) <- c("sample_id", "group", "sex", "age", "pmi")

if (any(is.na(meta$sample_id))) {
  stop("Some protein samples have no metadata: ",
       paste(protein_ids[is.na(meta$sample_id)], collapse = ", "))
}
stopifnot(identical(meta$sample_id, protein_ids))

if (!all(meta$group == groups)) {
  warning("Metadata group labels disagree with sample ID prefixes:")
  print(meta[meta$group != groups, ])
}

meta$group <- factor(meta$group, levels = group_levels)
meta$sex   <- factor(meta$sex)

print(table(meta$group))

print(aggregate(cbind(age, pmi) ~ group, data = meta, FUN = mean))
print(table(meta$group, meta$sex))

models <- list()
posthoc <- list()

for (gene in c("APOE", "APP")) {
  d <- meta
  d$abundance <- abundance[pick_row(gene), protein_ids]
  if (use_log2) d$abundance <- log2(d$abundance)

  models[[gene]] <- lm(abundance ~ group + sex + age + pmi, data = d)

  cat("\n==========", gene, "==========\n")
  print(summary(models[[gene]]))
  print(drop1(models[[gene]], test = "F"))

  posthoc[[gene]] <- as.data.frame(
    pairs(emmeans(models[[gene]], ~ group),
          adjust = "bonferroni", reverse = TRUE)
  )
  print(posthoc[[gene]])
}

par(mfrow = c(2, 2))
for (gene in names(models)) {
  plot(models[[gene]], which = 1:2, main = gene)
}
par(mfrow = c(1, 1))

overall_p <- sapply(models, function(m) drop1(m, test = "F")["group", "Pr(>F)"])

plot_data <- do.call(rbind, lapply(names(models), function(gene) {
  means <- as.data.frame(confint(emmeans(models[[gene]], ~ group)))
  means$panel <- paste0(gene, "\nOverall group p = ",
                        format.pval(overall_p[gene], digits = 3))
  means
}))
plot_data$group <- factor(plot_data$group, levels = group_levels)

caption_line <- function(gene) {
  if (overall_p[gene] >= 0.05) {
    return(paste0(gene, ": no post-hoc comparisons because overall p > 0.05."))
  }
  ph <- posthoc[[gene]]
  paste0(gene, " Bonferroni-adjusted p-values: ",
         paste0(ph$contrast, " = ", formatC(ph$p.value, format = "f", digits = 4),
                collapse = "; "), ".")
}
plot_caption <- paste(sapply(names(models), caption_line), collapse = "\n")

y_label <- if (use_log2) {
  "Adjusted log2 normalised protein abundance"
} else {
  "Adjusted normalised protein abundance"
}

protein_plot <- ggplot(plot_data, aes(x = group, y = emmean, colour = group)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.15, linewidth = 0.8) +
  geom_point(size = 4) +
  facet_wrap(~ panel, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = group_colours) +
  scale_y_continuous(
    labels = function(x) format(x, big.mark = ",", scientific = FALSE)
  ) +
  labs(
    title = "APOE and APP abundance across diagnostic groups",
    subtitle = "Adjusted for sex, age and PMI; points show means, bars show 95% CIs",
    x = NULL,
    y = y_label,
    caption = plot_caption
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position  = "none",
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    plot.caption     = element_text(hjust = 0),
    plot.title       = element_text(face = "bold")
  )

print(protein_plot)

ggsave(file.path(folder, "figures", "APOE_APP_adjusted_means.png"),
       protein_plot, width = 8, height = 5, dpi = 300)

posthoc_table <- do.call(rbind, lapply(names(posthoc), function(g) {
  cbind(gene = g, posthoc[[g]])
}))
write.csv(posthoc_table,
          file.path(folder, "results", "APOE_APP_posthoc_bonferroni.csv"),
          row.names = FALSE)

write.csv(sample_checks,
          file.path(folder, "results", "protein_sample_qc.csv"),
          row.names = FALSE)

# --------------------------------------------------------------------------
# 18  Proteomics: differential abundance, shared and disease-specific
# --------------------------------------------------------------------------
# Weighted limma over the detected proteins. EOAD3 and DSAD6 are down-weighted by
# arrayWeights rather than dropped: with three EOAD donors, dropping one leaves two.

use_weights <- TRUE

out_dir <- file.path(folder, "results",
                     if (use_weights) "shared_vs_distinct_weighted"
                     else "shared_vs_distinct")
dir.create(out_dir, showWarnings = FALSE)

p_cut  <- 0.05
fc_cut <- log2(1.25)   # 1.25-fold, the cut-off used by Farrell et al.

group_levels <- c("HA", "EOAD", "DSAD")
cat_levels   <- c("Shared AD", "DSAD-specific", "EOAD-specific",
                  "Other change", "No change")
cat_colours  <- c("Shared AD"     = "#6A3D9A",
                  "DSAD-specific" = "#D55E00",
                  "EOAD-specific" = "#0072B2",
                  "Other change"  = "#B8B8B8",
                  "No change"     = "#E6E6E6")

library(limma)
library(ggplot2)
library(ggrepel)

stopifnot(exists("protein"))   # built from MOESM2 in the section above
samples <- read.csv(PROT_META,
                    stringsAsFactors = FALSE)

samples <- samples[as.logical(samples$included_proteomics), ]
meta <- data.frame(
  sample_id = samples$sample_id,
  group     = factor(samples$group, levels = group_levels),
  sex       = factor(samples$sex),
  age       = samples$age_at_death_years,
  pmi       = samples$pmi_hours
)
print(table(meta$group))   # expect HA 4, EOAD 3, DSAD 8

abundance <- as.matrix(protein[, meta$sample_id])
rownames(abundance) <- protein$uniprot_accession
stopifnot(identical(colnames(abundance), meta$sample_id))

cat("Zero values set to NA:", sum(abundance == 0), "\n")
abundance[abundance == 0] <- NA
log_abund <- log2(abundance)

run_limma <- function(adjust) {
  design <- if (adjust) {
    model.matrix(~ 0 + group + sex + age + pmi, data = meta)
  } else {
    model.matrix(~ 0 + group, data = meta)
  }
  colnames(design) <- sub("^group", "", colnames(design))

  if (use_weights) {
    w <- arrayWeights(log_abund, design)
    names(w) <- colnames(log_abund)
    cat("\nDonor weights (", if (adjust) "adjusted" else "main", " model):\n", sep = "")
    print(round(w, 2))
    fit <- lmFit(log_abund, design, weights = w)
  } else {
    fit <- lmFit(log_abund, design)
  }
  contrasts <- makeContrasts(
    DSAD_HA   = DSAD - HA,
    EOAD_HA   = EOAD - HA,
    DSAD_EOAD = DSAD - EOAD,
    levels = design
  )
  fit2 <- eBayes(contrasts.fit(fit, contrasts), trend = TRUE, robust = TRUE)

  out <- data.frame(uniprot_accession = rownames(log_abund))
  for (co in colnames(contrasts)) {
    tt <- topTable(fit2, coef = co, number = Inf, sort.by = "none")
    stopifnot(identical(rownames(tt), rownames(log_abund)))
    out[[paste0("logFC_",   co)]] <- tt$logFC
    out[[paste0("P.Value_", co)]] <- tt$P.Value
    out[[paste0("FDR_",     co)]] <- tt$adj.P.Val
  }
  out
}

res     <- run_limma(adjust = FALSE)   # main analysis
res_adj <- run_limma(adjust = TRUE)    # sensitivity analysis

res <- cbind(protein[, c("gene_symbol", "protein_name")], res)
res$gene_symbol <- trimws(res$gene_symbol)

print(res[res$gene_symbol %in% c("APOE", "APP"),
          c("gene_symbol", "logFC_DSAD_HA", "P.Value_DSAD_HA",
            "logFC_DSAD_EOAD", "P.Value_DSAD_EOAD")])

# HSA21 proteins from sheet "HSA21 proteins identified" of supplementary file 2
# (skip = 1 skips the title row above the column names)
hsa21 <- as.data.frame(readxl::read_excel(
  file.path(SUPP, "401_2025_2889_MOESM2_ESM.xlsx"),
  sheet = "HSA21 proteins identified", skip = 1), check.names = FALSE)
hsa21_genes <- unique(trimws(hsa21[[1]]))
res$chr21 <- res$gene_symbol %in% hsa21_genes

cat("HSA21 proteins in the list:", length(hsa21_genes),
    "| matched in data:", sum(res$chr21), "\n")
unmatched <- setdiff(hsa21_genes, res$gene_symbol)
if (length(unmatched) > 0) {
  warning("HSA21 genes not matched by symbol: ", paste(unmatched, collapse = ", "))
}

classify <- function(r) {
  changed <- function(co) {
    p  <- r[[paste0("P.Value_", co)]]
    fc <- r[[paste0("logFC_", co)]]
    !is.na(p) & !is.na(fc) & p < p_cut & abs(fc) >= fc_cut
  }
  dh <- changed("DSAD_HA")
  eh <- changed("EOAD_HA")
  de <- changed("DSAD_EOAD")
  s_dh <- sign(r$logFC_DSAD_HA)
  s_eh <- sign(r$logFC_EOAD_HA)
  s_de <- sign(r$logFC_DSAD_EOAD)

  k <- rep("No change", nrow(r))
  k[dh | eh | de] <- "Other change"
  k[dh & eh & s_dh == s_eh] <- "Shared AD"
  k[dh & !eh & de & s_de == s_dh]  <- "DSAD-specific"
  k[eh & !dh & de & s_de == -s_eh] <- "EOAD-specific"
  factor(k, levels = cat_levels)
}

res$category     <- classify(res)
res$category_adj <- classify(res_adj)
res$direction    <- ifelse(res$category == "EOAD-specific",
                           ifelse(res$logFC_EOAD_HA > 0, "up", "down"),
                           ifelse(res$logFC_DSAD_HA > 0, "up", "down"))
res$robust_to_covariates <- res$category == res$category_adj

print(table(res$category, res$direction)[, c("up", "down")])

print(table(res$category, chr21 = res$chr21))

print(table(main = res$category, adjusted = res$category_adj))

rho_all <- cor(res$logFC_DSAD_HA, res$logFC_EOAD_HA,
               method = "spearman", use = "complete.obs")
chg <- res$category != "No change"
rho_chg <- cor(res$logFC_DSAD_HA[chg], res$logFC_EOAD_HA[chg],
               method = "spearman", use = "complete.obs")
cat("\nSpearman rho, DSAD-vs-HA vs EOAD-vs-HA log2FC:\n",
    " all proteins:     ", round(rho_all, 3), "\n",
    " changed proteins: ", round(rho_chg, 3), "\n")

cat("\nMedian DSAD vs HA log2FC: chr21 =",
    round(median(res$logFC_DSAD_HA[res$chr21], na.rm = TRUE), 3),
    "| other =",
    round(median(res$logFC_DSAD_HA[!res$chr21], na.rm = TRUE), 3),
    "| expected from dosage =", round(log2(1.5), 3), "\n")
print(wilcox.test(logFC_DSAD_HA ~ chr21, data = res))
print(wilcox.test(logFC_DSAD_EOAD ~ chr21, data = res))

beyond_dosage <- res[res$category == "DSAD-specific" & !res$chr21, ]
beyond_dosage <- beyond_dosage[order(beyond_dosage$P.Value_DSAD_EOAD), ]
cat("\nDSAD-specific proteins not on chr21:", nrow(beyond_dosage), "\n")
print(head(beyond_dosage[, c("gene_symbol", "logFC_DSAD_HA",
                             "logFC_DSAD_EOAD", "P.Value_DSAD_EOAD",
                             "robust_to_covariates")], 20))

pdf(file.path(out_dir, "shared_vs_distinct_plots.pdf"), width = 9, height = 7)

plot_df <- res[order(res$category, decreasing = TRUE), ]  # coloured on top
label_df <- do.call(rbind, lapply(c("Shared AD", "DSAD-specific", "EOAD-specific"),
  function(k) {
    d <- res[res$category == k, ]
    p <- if (k == "EOAD-specific") d$P.Value_EOAD_HA else d$P.Value_DSAD_HA
    head(d[order(p), ], 8)
  }))
label_df <- rbind(label_df, res[res$gene_symbol %in% c("APOE", "APP") &
                                  !res$gene_symbol %in% label_df$gene_symbol, ])

scatter <- ggplot(plot_df, aes(logFC_EOAD_HA, logFC_DSAD_HA)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = category), size = 1.6, alpha = 0.85) +
  geom_point(data = res[res$chr21, ], shape = 21, size = 3,
             colour = "black", fill = NA, stroke = 0.7) +
  geom_text_repel(data = label_df, aes(label = gene_symbol),
                  size = 3, max.overlaps = 30, min.segment.length = 0) +
  scale_colour_manual(values = cat_colours, drop = FALSE) +
  labs(
    title = "Shared and distinct protein changes in DSAD and EOAD",
    subtitle = paste0("Each point is a protein; black rings = chromosome 21 proteins. ",
                      "Spearman rho = ", round(rho_all, 2)),
    x = "log2 fold change, EOAD vs HA",
    y = "log2 fold change, DSAD vs HA",
    colour = NULL,
    caption = paste0("Changed = nominal p < ", p_cut, " and |fold change| >= 1.25. ",
                     "Specific changes also require a significant direct DSAD vs EOAD test.")
  ) +
  coord_equal() +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0))
print(scatter)
ggsave(file.path(out_dir, "scatter_shared_vs_distinct.png"),
       scatter, width = 9, height = 8, dpi = 300)

long <- rbind(
  data.frame(comparison = "DSAD vs HA",   logFC = res$logFC_DSAD_HA,   chr21 = res$chr21),
  data.frame(comparison = "DSAD vs EOAD", logFC = res$logFC_DSAD_EOAD, chr21 = res$chr21),
  data.frame(comparison = "EOAD vs HA",   logFC = res$logFC_EOAD_HA,   chr21 = res$chr21)
)
long$comparison <- factor(long$comparison,
                          levels = c("DSAD vs HA", "DSAD vs EOAD", "EOAD vs HA"))
long$chr21 <- factor(ifelse(long$chr21, "Chromosome 21", "Other chromosomes"),
                     levels = c("Other chromosomes", "Chromosome 21"))

dosage <- ggplot(long, aes(chr21, logFC, fill = chr21)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_hline(yintercept = log2(1.5), linetype = "dashed", colour = "#D55E00") +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(data = long[long$chr21 == "Chromosome 21", ],
              width = 0.12, size = 1.4, alpha = 0.8) +
  facet_wrap(~ comparison) +
  coord_cartesian(ylim = c(-1.5, 2)) +
  scale_fill_manual(values = c("Other chromosomes" = "grey85",
                               "Chromosome 21"     = "#E69F00")) +
  labs(title = "Chromosome 21 dosage effect",
       subtitle = "Dashed line = 1.5-fold, expected from three gene copies",
       x = NULL, y = "log2 fold change") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
print(dosage)
ggsave(file.path(out_dir, "chr21_dosage.png"), dosage, width = 9, height = 5, dpi = 300)

counts <- as.data.frame(table(category = res$category, chr21 = res$chr21))
counts <- counts[counts$category != "No change", ]
counts$chr21 <- ifelse(counts$chr21 == "TRUE", "Chromosome 21", "Other chromosomes")
bars <- ggplot(counts, aes(category, Freq, fill = chr21)) +
  geom_col() +
  geom_text(aes(label = ifelse(Freq > 0, Freq, "")),
            position = position_stack(vjust = 0.5), size = 3.5) +
  scale_fill_manual(values = c("Other chromosomes" = "grey70",
                               "Chromosome 21"     = "#E69F00")) +
  labs(title = "Number of proteins per category", x = NULL,
       y = "Proteins", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")
print(bars)

dev.off()

write.csv(res, file.path(out_dir, "limma_results_all_proteins.csv"), row.names = FALSE)
write.csv(res_adj, file.path(out_dir, "limma_results_adjusted_sex_age_pmi.csv"),
          row.names = FALSE)
write.csv(res[res$category %in% c("Shared AD", "DSAD-specific", "EOAD-specific"), ],
          file.path(out_dir, "shared_and_specific_proteins.csv"), row.names = FALSE)
write.csv(beyond_dosage, file.path(out_dir, "DSAD_specific_not_chr21.csv"),
          row.names = FALSE)

cat("\nDone. Results saved in:", out_dir, "\n")

# --------------------------------------------------------------------------
# 19  Proteomics: figures
# --------------------------------------------------------------------------
# PCA, volcano, heatmap and the shared-against-specific scatter.

res_dir <- file.path(folder, "results/shared_vs_distinct_weighted")   # weighted results
fig_dir <- file.path(res_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)

p_cut  <- 0.05
fc_cut <- log2(1.25)
low_quality <- c("EOAD3", "DSAD6")   # donors flagged as noisy in QC

group_levels  <- c("HA", "EOAD", "DSAD")
group_colours <- c(HA = "#009E73", EOAD = "#0072B2", DSAD = "#D55E00")
cat_levels  <- c("Shared AD", "DSAD-specific", "EOAD-specific",
                 "Other change", "No change")
cat_colours <- c("Shared AD"     = "#6A3D9A",
                 "DSAD-specific" = "#D55E00",
                 "EOAD-specific" = "#0072B2",
                 "Other change"  = "#B8B8B8",
                 "No change"     = "#E6E6E6")

library(ggplot2)
library(ggrepel)
library(pheatmap)
library(grid)

theme_fig <- theme_classic(base_size = 12) +
  theme(plot.title       = element_text(face = "bold"),
        plot.caption     = element_text(hjust = 0, colour = "grey30"),
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

res <- read.csv(file.path(res_dir, "limma_results_all_proteins.csv"),
                stringsAsFactors = FALSE)
res$category <- factor(res$category, levels = cat_levels)

stopifnot(exists("protein"))   # built from MOESM2 in the section above
samples <- read.csv(PROT_META,
                    stringsAsFactors = FALSE)
samples <- samples[as.logical(samples$included_proteomics), ]
samples$group <- factor(samples$group, levels = group_levels)
samples <- samples[order(samples$group), ]   # columns ordered HA, EOAD, DSAD

abund <- as.matrix(protein[, samples$sample_id])
abund[abund == 0] <- NA
log_abund <- log2(abund)
rownames(log_abund) <- protein$uniprot_accession
stopifnot(identical(rownames(log_abund), res$uniprot_accession))

ann_col <- data.frame(group = samples$group, row.names = samples$sample_id)
group_gaps <- cumsum(table(samples$group))[1:2]   # lines between groups

complete <- log_abund[complete.cases(log_abund), ]
pca <- prcomp(t(complete), center = TRUE, scale. = TRUE)
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

pca_df <- data.frame(sample_id = colnames(complete),
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     group = samples$group)

fig_pca <- ggplot(pca_df, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey88") +
  geom_vline(xintercept = 0, colour = "grey88") +
  geom_point(aes(colour = group), size = 3.5) +
  geom_text_repel(aes(label = sample_id), size = 3.2, colour = "grey20", seed = 1) +
  scale_colour_manual(values = group_colours) +
  labs(title = "Sample overview: PCA of all proteins",
       subtitle = "Donors close together have similar protein profiles",
       x = paste0("PC1 (", var_exp[1], "% of variance)"),
       y = paste0("PC2 (", var_exp[2], "% of variance)"),
       colour = NULL) +
  theme_fig +
  theme(legend.position = "top")

cors <- cor(log_abund, use = "pairwise.complete.obs")
diag(cors) <- NA   # self-correlation (1) would dominate the colour scale

print(round(sort(rowMeans(cors, na.rm = TRUE)), 3))

fig_cor <- pheatmap(
  cors,
  cluster_rows = FALSE, cluster_cols = FALSE,
  color = colorRampPalette(c("#F7FBFF", "#6BAED6", "#08306B"))(100),
  na_col = "white", border_color = NA,
  annotation_col = ann_col, annotation_row = ann_col,
  annotation_colors = list(group = group_colours),
  annotation_names_row = FALSE, annotation_names_col = FALSE,
  gaps_row = group_gaps, gaps_col = group_gaps,
  main = "Donor-to-donor correlation (log2 protein abundance)",
  silent = TRUE
)

comparisons <- list(c("DSAD_HA", "DSAD vs HA"),
                    c("EOAD_HA", "EOAD vs HA"),
                    c("DSAD_EOAD", "DSAD vs EOAD"))
vol <- do.call(rbind, lapply(comparisons, function(x) {
  data.frame(gene_symbol = res$gene_symbol,
             category    = res$category,
             comparison  = x[2],
             logFC       = res[[paste0("logFC_", x[1])]],
             p           = res[[paste0("P.Value_", x[1])]])
}))
vol$comparison <- factor(vol$comparison, levels = sapply(comparisons, `[`, 2))
vol <- vol[order(vol$category, decreasing = TRUE), ]   # coloured points on top

vol_lab <- do.call(rbind, lapply(split(vol, vol$comparison), function(d) {
  d <- d[d$p < p_cut & abs(d$logFC) >= fc_cut, ]
  head(d[order(d$p), ], 6)
}))
extra <- vol[vol$gene_symbol %in% c("APOE", "APP"), ]
extra <- extra[!paste(extra$gene_symbol, extra$comparison) %in%
                 paste(vol_lab$gene_symbol, vol_lab$comparison), ]
vol_lab <- rbind(vol_lab, extra)

fig_vol <- ggplot(vol, aes(logFC, -log10(p))) +
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", colour = "grey60") +
  geom_point(aes(colour = category), size = 1.3, alpha = 0.85) +
  geom_text_repel(data = vol_lab, aes(label = gene_symbol), size = 2.8,
                  max.overlaps = 30, min.segment.length = 0, seed = 1) +
  facet_wrap(~ comparison, nrow = 1) +
  scale_colour_manual(values = cat_colours, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Volcano plots for the three comparisons",
       subtitle = "Colour = each protein's overall category; dashed lines = p 0.05 and 1.25-fold",
       x = "log2 fold change", y = "-log10 p-value", colour = NULL) +
  theme_fig +
  theme(legend.position = "bottom")

top_n <- 20
pick <- function(k, p_col) {
  d <- res[res$category == k, ]
  d <- head(d[order(d[[p_col]]), ], top_n)                 # strongest top_n
  d[order(d$direction, d[[p_col]]), "uniprot_accession"]   # shown grouped up/down
}
sel <- c(pick("Shared AD",     "P.Value_DSAD_HA"),
         pick("DSAD-specific", "P.Value_DSAD_EOAD"),
         pick("EOAD-specific", "P.Value_EOAD_HA"))
idx <- match(sel, res$uniprot_accession)

z <- t(scale(t(log_abund[sel, samples$sample_id])))   # z-score per protein
z[z >  2.5] <-  2.5
z[z < -2.5] <- -2.5
rownames(z) <- make.unique(res$gene_symbol[idx])

ann_row <- data.frame(
  category = factor(res$category[idx], levels = cat_levels[1:3]),
  chr21    = ifelse(res$chr21[idx], "Yes", "No"),
  row.names = rownames(z)
)

fig_heat <- pheatmap(
  z,
  cluster_rows = FALSE, cluster_cols = FALSE,
  color  = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101),
  breaks = seq(-2.5, 2.5, length.out = 102),
  border_color = NA,
  annotation_col = ann_col, annotation_row = ann_row,
  annotation_colors = list(group    = group_colours,
                           category = cat_colours[1:3],
                           chr21    = c(Yes = "#E69F00", No = "grey92")),
  gaps_col = group_gaps,
  gaps_row = cumsum(table(ann_row$category))[1:2],
  fontsize_row = 7,
  main = paste0("Top ", top_n, " proteins per category (z-score across donors)"),
  silent = TRUE
)

key_genes <- c("APOE", "APP", "PDXK", "CSTB",          # paper + chr21
               "ISG15", "LGALS3BP", "PTN", "WASL",     # DSAD-specific
               "MAPT", "CLU", "SQSTM1", "NRGN")        # shared AD
key_genes <- key_genes[key_genes %in% res$gene_symbol]

dots <- do.call(rbind, lapply(key_genes, function(g) {
  i <- which(res$gene_symbol == g)[1]
  data.frame(gene = g,
             label = paste0(g, " (", res$category[i], ")"),
             sample_id = samples$sample_id,
             group = samples$group,
             value = log_abund[i, samples$sample_id])
}))
dots$label <- factor(dots$label, levels = unique(dots$label))

dots$x <- NA
for (g in unique(dots$gene)) for (k in group_levels) {
  i <- which(dots$gene == g & dots$group == k)
  dots$x[i] <- match(k, group_levels) + (seq_along(i) - (length(i) + 1) / 2) * 0.08
}
means <- aggregate(value ~ label + group, data = dots, FUN = mean)
means$x <- match(as.character(means$group), group_levels)

fig_dots <- ggplot(dots, aes(x, value)) +
  geom_segment(data = means,
               aes(x = x - 0.32, xend = x + 0.32, y = value, yend = value),
               colour = "grey35", linewidth = 0.6) +
  geom_point(aes(colour = group), size = 2.2) +
  geom_point(data = dots[dots$sample_id %in% low_quality, ],
             shape = 21, size = 3.8, colour = "black", fill = NA, stroke = 0.6) +
  facet_wrap(~ label, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = 1:3, labels = group_levels) +
  scale_colour_manual(values = group_colours) +
  labs(title = "Key proteins, donor by donor",
       subtitle = paste("Each point is a donor; lines = group means;",
                        "ringed points = EOAD3 and DSAD6 (flagged in QC)"),
       x = NULL, y = "log2 abundance") +
  theme_fig +
  theme(legend.position = "none")

save_heat <- function(ph, name, w, h) {
  png(file.path(fig_dir, paste0(name, ".png")), width = w, height = h,
      units = "in", res = 300)
  grid.newpage()
  grid.draw(ph$gtable)
  dev.off()
}

ggsave(file.path(fig_dir, "fig1_pca.png"), fig_pca, width = 7, height = 6, dpi = 300)
save_heat(fig_cor, "fig2_correlation", 8, 7)
ggsave(file.path(fig_dir, "fig3_volcano.png"), fig_vol, width = 13, height = 5.5, dpi = 300)
save_heat(fig_heat, "fig4_heatmap", 8, 11)
ggsave(file.path(fig_dir, "fig5_key_proteins.png"), fig_dots, width = 12, height = 8, dpi = 300)

pdf(file.path(fig_dir, "all_figures.pdf"), width = 11, height = 8.5)
print(fig_pca)
grid.newpage(); grid.draw(fig_cor$gtable)
print(fig_vol)
grid.newpage(); grid.draw(fig_heat$gtable)
print(fig_dots)
dev.off()

cat("\nFigures saved in:", fig_dir, "\n")

# --------------------------------------------------------------------------
# 20  Proteomics sensitivity: leave one donor out
# --------------------------------------------------------------------------
# The protein-side version of the transcriptomic check. The feature count moves by
# an order of magnitude while the effect estimates barely change.

out_dir <- file.path(folder, "results/leave_one_out")
dir.create(out_dir, showWarnings = FALSE)

group_levels <- c("HA", "EOAD", "DSAD")
targets <- c(APOE = "P02649", APP = "P05067")   # UniProt accessions

library(limma)
library(ggplot2)

stopifnot(exists("protein"))   # built from MOESM2 in the section above
samples <- read.csv(PROT_META,
                    stringsAsFactors = FALSE)
samples <- samples[as.logical(samples$included_proteomics), ]

meta <- data.frame(sample_id = samples$sample_id,
                   group = factor(samples$group, levels = group_levels))

abundance <- as.matrix(protein[, meta$sample_id])
rownames(abundance) <- protein$uniprot_accession
abundance[abundance == 0] <- NA
log_abund <- log2(abundance)
stopifnot(all(targets %in% rownames(log_abund)))

fit_one <- function(keep) {
  x <- log_abund[, keep]
  m <- droplevels(meta[keep, ])
  m$group <- factor(m$group, levels = group_levels)
  design <- model.matrix(~ 0 + group, data = m)
  colnames(design) <- sub("^group", "", colnames(design))

  w   <- arrayWeights(x, design)
  fit <- lmFit(x, design, weights = w)
  contr <- makeContrasts(DSAD_HA   = DSAD - HA,
                         DSAD_EOAD = DSAD - EOAD,
                         EOAD_HA   = EOAD - HA,
                         levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contr), trend = TRUE, robust = TRUE)

  rows <- list()
  for (cn in c("DSAD_HA", "DSAD_EOAD")) {
    tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "none", confint = TRUE)
    for (g in names(targets)) {
      r <- tt[targets[[g]], ]
      rows[[length(rows) + 1]] <- data.frame(
        protein = g, comparison = cn,
        logFC = r$logFC, CI.L = r$CI.L, CI.R = r$CI.R,
        P.Value = r$P.Value, FDR = r$adj.P.Val)
    }
  }
  n_sig <- sapply(c("DSAD_HA", "DSAD_EOAD", "EOAD_HA"), function(cn)
    sum(topTable(fit2, coef = cn, number = Inf)$adj.P.Val < 0.05, na.rm = TRUE))
  list(rows = do.call(rbind, rows), n_sig = n_sig)
}

runs <- c("None (all 15)", meta$sample_id)
res_list <- list(); nsig_list <- list()

for (left_out in runs) {
  keep <- if (left_out == "None (all 15)") rep(TRUE, nrow(meta))
          else meta$sample_id != left_out
  out <- fit_one(keep)
  out$rows$left_out <- left_out
  res_list[[left_out]] <- out$rows
  nsig_list[[left_out]] <- data.frame(left_out = left_out, t(out$n_sig))
  cat("Done:", left_out, "\n")
}

res  <- do.call(rbind, res_list)
nsig <- do.call(rbind, nsig_list)
res$left_out_group <- ifelse(res$left_out == "None (all 15)", "All donors",
                             as.character(meta$group[match(res$left_out, meta$sample_id)]))
res$fold <- 2^res$logFC
res$fold_CI.L <- 2^res$CI.L
res$fold_CI.R <- 2^res$CI.R

write.csv(res,  file.path(out_dir, "loo_APOE_APP.csv"), row.names = FALSE)
write.csv(nsig, file.path(out_dir, "loo_n_significant.csv"), row.names = FALSE)

loo_only <- res[res$left_out != "None (all 15)", ]
full     <- res[res$left_out == "None (all 15)", ]
summ <- do.call(rbind, lapply(split(loo_only, list(loo_only$protein, loo_only$comparison)),
  function(d) {
    f <- full[full$protein == d$protein[1] & full$comparison == d$comparison[1], ]
    data.frame(protein = d$protein[1], comparison = d$comparison[1],
               fold_all_donors = round(f$fold, 2),
               fold_min = round(min(d$fold), 2), fold_max = round(max(d$fold), 2),
               runs_FDR_below_0.05 = sum(d$FDR < 0.05),
               runs_p_below_0.05 = sum(d$P.Value < 0.05),
               of_runs = nrow(d),
               most_influential_donor = d$left_out[which.max(abs(d$logFC - f$logFC))])
  }))
write.csv(summ, file.path(out_dir, "loo_summary.csv"), row.names = FALSE)

print(summ, row.names = FALSE)
print(nsig, row.names = FALSE)

group_cols <- c("All donors" = "black", HA = "#009E73", EOAD = "#0072B2", DSAD = "#D55E00")
res$left_out <- factor(res$left_out, levels = rev(runs))
res$comparison <- factor(res$comparison, levels = c("DSAD_HA", "DSAD_EOAD"),
                         labels = c("DSAD vs HA", "DSAD vs EOAD"))
res$sig <- ifelse(res$FDR < 0.05, "FDR < 0.05", "FDR ≥ 0.05")

p <- ggplot(res, aes(fold, left_out, colour = left_out_group)) +
  geom_vline(xintercept = 1, colour = "grey60") +
  geom_errorbarh(aes(xmin = fold_CI.L, xmax = fold_CI.R), height = 0.25) +
  geom_point(aes(shape = sig), size = 2.6) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR ≥ 0.05" = 1)) +
  scale_colour_manual(values = group_cols) +
  scale_x_log10() +
  facet_grid(~ protein + comparison, scales = "free_x") +
  labs(title = "Leave-one-out check: APOE and APP",
       subtitle = "Each row refits the weighted limma model without one donor; bars = 95% CI",
       x = "Fold change (log scale)", y = "Donor left out",
       colour = "Left-out donor's group", shape = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "fig_loo_forest.png"), p, width = 12, height = 6.5, dpi = 300)
cat("\nDone. Results in:", out_dir, "\n")

# --------------------------------------------------------------------------
# 21  Proteomics: pathway analysis
# --------------------------------------------------------------------------
# GO biological process testing, plus the pre-specified focused sets.

out_dir <- file.path(folder, "results/pathway_analysis")
dir.create(out_dir, showWarnings = FALSE)

group_levels <- c("HA", "EOAD", "DSAD")

suppressPackageStartupMessages({
  library(limma)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GO.db)
  library(ggplot2)
})

stopifnot(exists("protein"))   # built from MOESM2 in the section above
samples <- read.csv(PROT_META,
                    stringsAsFactors = FALSE)
samples <- samples[as.logical(samples$included_proteomics), ]
group <- factor(samples$group, levels = group_levels)

abund <- as.matrix(protein[, samples$sample_id])
rownames(abund) <- protein$uniprot_accession
abund[abund == 0] <- NA
log_abund <- log2(abund)

keep <- complete.cases(log_abund)
y <- log_abund[keep, ]
symbols <- trimws(protein$gene_symbol[keep])
cat("Proteins used:", nrow(y), "of", nrow(log_abund), "\n")

design <- model.matrix(~ 0 + group)
colnames(design) <- group_levels
w <- arrayWeights(y, design)
names(w) <- colnames(y)
cat("\nDonor weights:\n"); print(round(w, 2))

contrasts <- makeContrasts(DSAD_vs_HA   = DSAD - HA,
                           EOAD_vs_HA   = EOAD - HA,
                           DSAD_vs_EOAD = DSAD - EOAD,
                           levels = design)
fit <- lmFit(y, design, weights = w)
fit <- eBayes(contrasts.fit(fit, contrasts), trend = TRUE, robust = TRUE)
tt <- lapply(colnames(contrasts), function(co)
  topTable(fit, coef = co, number = Inf, sort.by = "none"))
names(tt) <- colnames(contrasts)

entrez <- setNames(rep(NA_character_, length(symbols)), rownames(y))
ok <- symbols %in% keys(org.Hs.eg.db, keytype = "SYMBOL")
entrez[ok] <- mapIds(org.Hs.eg.db, symbols[ok], column = "ENTREZID",
                     keytype = "SYMBOL", multiVals = "first")
ok2 <- is.na(entrez) & symbols %in% keys(org.Hs.eg.db, keytype = "ALIAS")
entrez[ok2] <- mapIds(org.Hs.eg.db, symbols[ok2], column = "ENTREZID",
                      keytype = "ALIAS", multiVals = "first")
cat("\nProteins mapped to genes:", sum(!is.na(entrez)), "of", length(entrez), "\n")

go_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = unique(na.omit(entrez)), keytype = "ENTREZID",
  columns = c("GOALL", "ONTOLOGYALL")))
go_map <- unique(go_map[!is.na(go_map$GOALL), c("ENTREZID", "GOALL", "ONTOLOGYALL")])

acc_by_entrez <- split(names(entrez)[!is.na(entrez)], entrez[!is.na(entrez)])
go_sets <- lapply(split(go_map$ENTREZID, go_map$GOALL),
                  function(e) unique(unlist(acc_by_entrez[e])))
go_ont <- tapply(go_map$ONTOLOGYALL, go_map$GOALL, `[`, 1)

go_term <- function(ids) {
  out <- setNames(rep(NA_character_, length(ids)), ids)
  valid <- ids %in% keys(GO.db)
  out[valid] <- Term(ids[valid])
  out
}

focused_go <- data.frame(
  theme = c(rep("Amyloid", 3), rep("Inflammation", 5), rep("Vascular", 6)),
  go_id = c("GO:0042982",  # amyloid precursor protein metabolic process
            "GO:1902003",  # regulation of amyloid-beta formation
            "GO:0097242",  # amyloid-beta clearance
            "GO:0006954",  # inflammatory response
            "GO:0006956",  # complement activation
            "GO:0060337",  # type I interferon signalling
            "GO:0060333",  # interferon-gamma (type II) signalling
            "GO:0001774",  # microglial cell activation
            "GO:0001525",  # angiogenesis
            "GO:0043114",  # regulation of vascular permeability
            "GO:0035633",  # maintenance of blood-brain barrier
            "GO:0048010",  # VEGF receptor signalling
            "GO:0007596",  # blood coagulation
            "GO:0030198"), # extracellular matrix organisation
  stringsAsFactors = FALSE
)
focused_go$name <- go_term(focused_go$go_id)
missing_go <- focused_go$go_id[is.na(focused_go$name) | !focused_go$go_id %in% names(go_sets)]
if (length(missing_go) > 0) {
  message("GO terms not found in this annotation version (skipped): ",
          paste(missing_go, collapse = ", "))
}
focused_go <- focused_go[!focused_go$go_id %in% missing_go, ]

sets_focused <- go_sets[focused_go$go_id]
names(sets_focused) <- focused_go$name
theme_of <- setNames(focused_go$theme, focused_go$name)

acc_by_symbol <- split(rownames(y), symbols)
curated <- list(
  "Vascular cell markers (endothelial, pericyte, smooth muscle)" =
    c("CLDN5", "FLT1", "PECAM1", "VWF", "CDH5", "SLC2A1", "TFRC", "OCLN",
      "PDGFRB", "RGS5", "KCNJ8", "ABCC9", "NOTCH3", "MCAM",
      "ACTA2", "MYH11", "TAGLN", "CNN1", "DES", "MYL9"),
  "CAA / ARIA-related proteins (curated)" =
    c("APOE", "CLU", "APP", "CST3", "HTRA1", "APCS", "LRP1", "VTN",
      "COL4A1", "COL4A2", "NID1", "TIMP3", "MMP2", "MMP9", "LAMC1", "SRPX1")
)
curated_theme <- c("Vascular", "ARIA / CAA")
for (i in seq_along(curated)) {
  found <- intersect(curated[[i]], symbols)
  cat("\n", names(curated)[i], ": ", length(found), " of ", length(curated[[i]]),
      " detected -> ", paste(found, collapse = ", "), "\n", sep = "")
  sets_focused[[names(curated)[i]]] <- unique(unlist(acc_by_symbol[found]))
  theme_of[names(curated)[i]] <- curated_theme[i]
}

sets_focused <- sets_focused[lengths(sets_focused) >= 3]
cat("\nFocused sets tested:\n"); print(lengths(sets_focused))

run_camera <- function(sets) {
  do.call(rbind, lapply(colnames(contrasts), function(co) {
    cam <- camera(y, index = sets, design = design, contrast = contrasts[, co],
                  weights = w, trend.var = TRUE, sort = FALSE)
    cam$set <- rownames(cam)
    cam$comparison <- co
    cam$mean_log2FC <- sapply(sets[cam$set], function(ids) mean(tt[[co]][ids, "logFC"]))
    cam$top_proteins <- sapply(sets[cam$set], function(ids) {
      d <- tt[[co]][ids, ]
      d <- d[d$P.Value < 0.05, ]
      if (nrow(d) == 0) return("")
      d <- head(d[order(-abs(d$logFC)), ], 6)
      paste0(symbols[match(rownames(d), rownames(y))], " (",
             sprintf("%+.2f", d$logFC), ")", collapse = ", ")
    })
    rownames(cam) <- NULL
    cam
  }))
}

focused_res <- run_camera(sets_focused)
focused_res$theme <- theme_of[focused_res$set]
focused_res <- focused_res[, c("theme", "set", "comparison", "NGenes", "Direction",
                               "mean_log2FC", "PValue", "FDR", "top_proteins")]

print(focused_res[focused_res$comparison == "DSAD_vs_EOAD",
                  c("theme", "set", "NGenes", "Direction", "PValue", "FDR", "top_proteins")],
      row.names = FALSE)

bp_sets <- go_sets[names(go_ont)[go_ont == "BP"]]
bp_sets <- bp_sets[lengths(bp_sets) >= 10 & lengths(bp_sets) <= 200]
cat("\nGO biological processes tested:", length(bp_sets), "\n")

bp_res <- run_camera(bp_sets)
bp_res$name <- go_term(bp_res$set)
bp_res <- bp_res[order(bp_res$comparison, bp_res$PValue), ]

for (co in colnames(contrasts)) {
  cat("\n--", co, "--\n")
  print(head(bp_res[bp_res$comparison == co,
                    c("name", "NGenes", "Direction", "PValue", "FDR")], 10),
        row.names = FALSE)
}

wrap <- function(x, width = 45) {
  sapply(x, function(s) paste(strwrap(s, width), collapse = "\n"))
}
comp_labels <- c(DSAD_vs_HA = "DSAD vs HA", EOAD_vs_HA = "EOAD vs HA",
                 DSAD_vs_EOAD = "DSAD vs EOAD")

fp <- focused_res
fp$comparison <- factor(comp_labels[fp$comparison], levels = comp_labels)
fp$set_label  <- wrap(fp$set, 50)
fp$theme <- factor(fp$theme, levels = c("Amyloid", "ARIA / CAA", "Inflammation", "Vascular"))
fp$significant <- ifelse(fp$FDR < 0.05, "FDR < 0.05", "not significant")
lim <- max(abs(fp$mean_log2FC))

fig_focused <- ggplot(fp, aes(comparison, set_label)) +
  geom_point(aes(size = -log10(PValue), fill = mean_log2FC, colour = significant),
             shape = 21, stroke = 0.9) +
  scale_fill_gradient2(low = "#2166AC", mid = "#E6E6E6", high = "#B2182B",
                       midpoint = 0, limits = c(-lim, lim),
                       name = "Mean log2 fold\nchange in set") +
  scale_colour_manual(values = c("FDR < 0.05" = "black", "not significant" = "grey75"),
                      name = NULL) +
  scale_size_continuous(range = c(2, 9), name = "-log10 p") +
  facet_grid(theme ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Focused pathway analysis",
       subtitle = "Red = set goes up, blue = set goes down; black ring = FDR < 0.05",
       x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text.y = element_text(angle = 0, face = "bold", hjust = 0),
        panel.grid.major = element_line(colour = "grey93"))

top_bp <- do.call(rbind, lapply(colnames(contrasts), function(co) {
  head(bp_res[bp_res$comparison == co, ], 10)
}))
top_bp$comparison <- factor(comp_labels[top_bp$comparison], levels = comp_labels)
top_bp$label <- wrap(top_bp$name, 50)
top_bp$label <- factor(paste(top_bp$comparison, top_bp$label, sep = "___"),
                       levels = rev(unique(paste(top_bp$comparison, top_bp$label, sep = "___"))))

fig_bp <- ggplot(top_bp, aes(-log10(PValue), label, fill = Direction)) +
  geom_col(width = 0.7) +
  facet_wrap(~ comparison, ncol = 1, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_fill_manual(values = c(Up = "#B2182B", Down = "#2166AC")) +
  labs(title = "Top 10 GO biological processes per comparison (unbiased)",
       x = "-log10 p-value", y = NULL, fill = NULL) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "top")

barcode_sets <- intersect(c("type I interferon-mediated signaling pathway",
                            "complement activation",
                            "angiogenesis",
                            "CAA / ARIA-related proteins (curated)"),
                          names(sets_focused))
draw_barcodes <- function() {
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  for (s in barcode_sets) {
    barcodeplot(tt$DSAD_vs_EOAD$t,
                index = match(sets_focused[[s]], rownames(tt$DSAD_vs_EOAD)),
                main = wrap(s, 40), xlab = "limma t-statistic, DSAD vs EOAD")
  }
  par(mfrow = c(1, 1))
}

ggsave(file.path(out_dir, "focused_pathways.png"), fig_focused,
       width = 9, height = 9, dpi = 300)
ggsave(file.path(out_dir, "top_GO_processes.png"), fig_bp,
       width = 9, height = 11, dpi = 300)
png(file.path(out_dir, "barcodes_DSAD_vs_EOAD.png"), width = 10, height = 8,
    units = "in", res = 300)
draw_barcodes()
dev.off()

pdf(file.path(out_dir, "pathway_plots.pdf"), width = 10, height = 10)
print(fig_focused)
print(fig_bp)
draw_barcodes()
dev.off()

write.csv(focused_res, file.path(out_dir, "focused_pathways.csv"), row.names = FALSE)
write.csv(bp_res[, c("name", "set", "comparison", "NGenes", "Direction",
                     "mean_log2FC", "PValue", "FDR", "top_proteins")],
          file.path(out_dir, "GO_biological_processes_all.csv"), row.names = FALSE)

membership <- do.call(rbind, lapply(names(sets_focused), function(s) {
  data.frame(set = s, uniprot_accession = sets_focused[[s]],
             gene_symbol = symbols[match(sets_focused[[s]], rownames(y))])
}))
write.csv(membership, file.path(out_dir, "focused_set_members.csv"), row.names = FALSE)

cat("\nDone. Results saved in:", out_dir, "\n")

# --------------------------------------------------------------------------
# 22  CAA and ARIA sets in the proteomic data
# --------------------------------------------------------------------------
# camera on the protein fit, using the tiered gene sets defined above rather than a
# second list, so both omics layers are tested against the same definitions.

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(ggplot2)
})

out_dir <- file.path(folder, "results/aria_gene_sets")
dir.create(out_dir, showWarnings = FALSE)
min_genes <- 3

stopifnot(exists("sets"))   # the tiered sets built in the CAA/ARIA section above
aria_sets    <- sets
CONTROL_SETS <- c("mimic", "miyoshi_m11")
aria_sets$All_ARIA_CAA <- unique(unlist(aria_sets[!names(aria_sets) %in% CONTROL_SETS]))

test_sets <- function(dataset, y, symbols, design, contrasts, weights = NULL, fit2) {
  index_all <- lapply(aria_sets, function(g) which(symbols %in% g))
  n_det <- sapply(index_all, length)
  cat("\n", dataset, ": genes detected per set\n", sep = "")
  print(data.frame(set = names(aria_sets), total = sapply(aria_sets, length),
                   detected = n_det), row.names = FALSE)

  index <- index_all[n_det >= min_genes]
  cam_res <- do.call(rbind, lapply(colnames(contrasts), function(co) {
    cam <- camera(y, index = index, design = design, contrast = contrasts[, co],
                  weights = weights, inter.gene.cor = NA, sort = FALSE)
    tt <- topTable(fit2, coef = co, number = Inf, sort.by = "none")
    data.frame(dataset = dataset, comparison = co, set = rownames(cam),
               n_detected = cam$NGenes, direction = cam$Direction,
               mean_log2FC = sapply(index[rownames(cam)], function(i) mean(tt$logFC[i])),
               PValue = cam$PValue,
               FDR = p.adjust(cam$PValue, "BH"))
  }))

  genes <- unique(unlist(aria_sets))
  per_gene <- do.call(rbind, lapply(colnames(contrasts), function(co) {
    tt <- topTable(fit2, coef = co, number = Inf, sort.by = "none")
    tt$gene <- symbols
    tt <- tt[tt$gene %in% genes, ]
    tt <- tt[order(-tt$AveExpr), ]; tt <- tt[!duplicated(tt$gene), ]
    data.frame(dataset = dataset, comparison = co, gene = tt$gene,
               sets = sapply(tt$gene, function(g)
                 paste(names(aria_sets)[sapply(aria_sets, function(s) g %in% s)
                                        & names(aria_sets) != "All_ARIA_CAA"], collapse = "; ")),
               fold = round(2^tt$logFC, 2), P.Value = signif(tt$P.Value, 3),
               FDR = signif(tt$adj.P.Val, 3))
  }))
  list(camera = cam_res, per_gene = per_gene)
}

stopifnot(exists("protein"))   # built from MOESM2 in the section above
samples <- read.csv(PROT_META,
                    stringsAsFactors = FALSE)
samples <- samples[as.logical(samples$included_proteomics), ]
group <- factor(samples$group, levels = c("HA", "EOAD", "DSAD"))

abund <- as.matrix(protein[, samples$sample_id])
rownames(abund) <- protein$uniprot_accession
abund[abund == 0] <- NA
log_abund <- log2(abund)
keep <- complete.cases(log_abund)                 # camera needs no missing values
yp <- log_abund[keep, ]
sym_p <- trimws(sub(";.*", "", protein$gene_symbol[keep]))

design_p <- model.matrix(~ 0 + group)
colnames(design_p) <- levels(group)
w <- arrayWeights(yp, design_p)
contr_p <- makeContrasts(DSAD_vs_EOAD = DSAD - EOAD, DSAD_vs_HA = DSAD - HA,
                         EOAD_vs_HA = EOAD - HA, levels = design_p)
fit_p <- eBayes(contrasts.fit(lmFit(yp, design_p, weights = w), contr_p),
                trend = TRUE, robust = TRUE)

prot <- test_sets("Proteomics", yp, sym_p, design_p, contr_p, weights = w, fit2 = fit_p)

# The bulk RNA arm reuses the fit from the bulk section above rather than
# building a third model.
bulk <- test_sets("Bulk RNA", bulk_v, bulk_sym, bulk_design, bulk_cm,
                  fit2 = bulk_fit)

cam_all  <- rbind(prot$camera, bulk$camera)
gene_all <- rbind(prot$per_gene, bulk$per_gene)
write.csv(cam_all,  file.path(out_dir, "aria_sets_camera.csv"), row.names = FALSE)
write.csv(gene_all, file.path(out_dir, "aria_genes_per_gene.csv"), row.names = FALSE)

show <- cam_all
show$mean_fold <- round(2^show$mean_log2FC, 2)
show$PValue <- signif(show$PValue, 2); show$FDR <- signif(show$FDR, 2)
print(show[, c("dataset", "comparison", "set", "n_detected", "direction",
               "mean_fold", "PValue", "FDR")], row.names = FALSE)

key <- gene_all[gene_all$comparison %in% c("DSAD_vs_EOAD", "DSAD_vs_AD_PC") &
                gene_all$P.Value < 0.05, ]
print(key[order(key$dataset, key$P.Value), ], row.names = FALSE)

cam_all$label <- paste(cam_all$dataset, cam_all$comparison, sep = "\n")
cam_all$signed <- ifelse(cam_all$direction == "Up", 1, -1) * -log10(cam_all$PValue)
cam_all$sig <- ifelse(cam_all$FDR < 0.05, "FDR < 0.05", "ns")
p <- ggplot(cam_all, aes(label, set)) +
  geom_point(aes(size = -log10(PValue), fill = signed, shape = sig), colour = "black") +
  scale_shape_manual(values = c("FDR < 0.05" = 23, "ns" = 21)) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
                       name = "Direction x\n-log10 p") +
  scale_size_continuous(range = c(2, 9), name = "-log10 p") +
  labs(title = "ARIA / CAA gene sets in proteomics and bulk RNA-seq",
       subtitle = sprintf("camera; sets with >= %d detected genes; diamonds = FDR < 0.05", min_genes),
       x = NULL, y = NULL, shape = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(size = 9), panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "fig_aria_sets.png"), p, width = 11, height = 6.5, dpi = 300)

cat("\nDone. Results in:", out_dir, "\n")

