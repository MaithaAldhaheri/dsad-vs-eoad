# --------------------------------------------------------------------------
# 04  Differential expression: pseudobulk, edgeR quasi-likelihood
# --------------------------------------------------------------------------
# edgeR quasi-likelihood on the pseudobulk matrix. Three contrasts; covariates are
# dropped automatically where the design matrix is rank-deficient.

MIN_NUCLEI <- 20   # a pseudobulk sum built from fewer nuclei is too noisy

run_de <- function(pb, meta, type) {
  m <- meta[meta$cell_type == type & meta$n_nuclei >= MIN_NUCLEI, ]
  per_group <- table(droplevels(m$case_type))
  if (length(per_group) < 3 || min(per_group) < 3) return(NULL)
  m$case_type <- droplevels(m$case_type)

  design <- model.matrix(~ case_type + age_at_death + pmi + sex, data = m)
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design))
    design <- model.matrix(~ case_type + age_at_death + pmi, data = m)
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design))
    design <- model.matrix(~ case_type, data = m)

  y <- DGEList(counts = pb[, m$sample_id, drop = FALSE], group = m$case_type)
  y <- y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)

  cn <- colnames(design)
  contr <- list()
  if (all(c("case_typeDSAD","case_typeEOAD") %in% cn))
    contr$DSAD_vs_EOAD <- makeContrasts(case_typeDSAD - case_typeEOAD, levels = design)
  if ("case_typeDSAD" %in% cn) contr$DSAD_vs_HA <- "case_typeDSAD"
  if ("case_typeEOAD" %in% cn) contr$EOAD_vs_HA <- "case_typeEOAD"

  out <- lapply(names(contr), function(nm) {
    cc <- contr[[nm]]
    res <- if (is.character(cc)) glmQLFTest(fit, coef = cc)
    else glmQLFTest(fit, contrast = cc)
    tt <- topTags(res, n = Inf)$table
    tt$gene <- rownames(tt); tt$cell_type <- type
    tt$contrast <- nm; tt$n_donors <- nrow(m)
    tt$bcv <- sqrt(y$common.dispersion)
    tt
  })
  do.call(rbind, out)
}

de_broad <- do.call(rbind, lapply(
  broad_summary$cell_type[broad_summary$testable],
  function(k) run_de(pb_broad, meta_broad, k)))

de_clust <- do.call(rbind, lapply(
  cluster_summary$cell_type[cluster_summary$testable],
  function(k) run_de(pb_clust, meta_clust, k)))

unique(de_broad[, c("cell_type", "bcv")])

summ <- aggregate(FDR ~ cell_type + contrast, de_broad, function(x) sum(x < 0.05))
names(summ)[3] <- "n_FDR05"
summ[order(summ$contrast, -summ$n_FDR05), ]

write.csv(summ, file.path(DE, "de_counts.csv"), row.names = FALSE)
write.csv(subset(de_broad, FDR < 0.05), file.path(DE, "de_significant.csv"),
          row.names = FALSE)
write.csv(unique(de_broad[, c("cell_type", "bcv")]), file.path(DE, "bcv.csv"),
          row.names = FALSE)

cnt <- aggregate(cbind(up   = logFC > 0 & FDR < 0.05,
                       down = logFC < 0 & FDR < 0.05) ~ cell_type + contrast,
                 de_broad, sum)
long <- reshape(cnt, direction = "long", varying = c("up","down"),
                v.names = "n", timevar = "direction", times = c("up","down"),
                idvar = c("cell_type","contrast"))
long$n <- ifelse(long$direction == "down", -long$n, long$n)
png(file.path(OUT, "fig3_DE_counts.png"), width = 11, height = 7, units = "in", res = 150)
print(ggplot(long, aes(reorder(cell_type, abs(n)), n, fill = direction)) +
        geom_col() + coord_flip() + facet_wrap(~ contrast) +
        scale_fill_manual(values = c(up = "#C5219B", down = "#1B7837")) +
        labs(x = NULL, y = "genes at FDR < 0.05 (up positive, down negative)") +
        theme_minimal())
dev.off()

volcano <- function(d, title) {
  d$sig <- ifelse(d$FDR >= 0.05, "Unchanged",
                  ifelse(d$logFC > 0, "Increased", "Decreased"))
  ggplot(d, aes(logFC, -log10(PValue))) +
    geom_point(aes(colour = sig), size = 0.8, alpha = 0.6) +
    scale_colour_manual(values = c(Unchanged = "grey75",
                                   Increased = "#C5219B", Decreased = "#1B7837")) +
    geom_text(data = head(d[order(d$PValue), ], 10), aes(label = gene),
              size = 3, vjust = -0.7) +
    labs(title = title, subtitle = paste0(sum(d$FDR < 0.05), " at FDR < 0.05"),
         x = expression(log[2]~FC), y = expression(-log[10]~P)) +
    theme_minimal() + theme(legend.title = element_blank())
}

# One volcano plot per cell type and comparison, each saved under its own name
VOLC <- file.path(OUT, "volcanoes")
dir.create(VOLC, showWarnings = FALSE)
for (k in unique(de_broad$cell_type))
  for (cn in c("DSAD_vs_HA","DSAD_vs_EOAD","EOAD_vs_HA")) {
    d <- de_broad[de_broad$cell_type == k & de_broad$contrast == cn, ]
    if (!nrow(d)) next
    png(file.path(VOLC, paste0(k, "_", cn, ".png")),
        width = 7, height = 5, units = "in", res = 150)
    print(volcano(d, paste0(k, " - ", sub("_", " ", cn))))
    dev.off()
  }

# --------------------------------------------------------------------------
# 05  Our counts against the published per-nucleus ones
# --------------------------------------------------------------------------
# Loads the paper's own DEG tables and compares effect sizes, FDR distributions and
# the relationship between DEG count and cell count. This is the pseudoreplication
# difference shown rather than asserted.

theirs <- read_excel(m3, sheet = "DEGs DSAD vs EOAD")
names(theirs) <- c("gene","cell_type","logFC","FDR","pct1","pct2")
unique(theirs$cell_type)

lab_map <- c(Endothelial = "endo", Pericytes = "peri", Fibroblasts = "fibro",
             Astro_1 = "astro_1", Astro_2 = "astro_2",
             Micro_1 = "micro_1", Micro_2 = "micro_2",
             Excit_1 = "excit_1", Excit_3 = "excit_3", Excit_4 = "excit_4",
             OPC_1 = "OPC_1", Olig_3 = "olig_3")

for (k in names(lab_map)) {
  t_k <- subset(theirs, cell_type == lab_map[k] & FDR < 0.05)
  m_k <- subset(de_clust, cell_type == k &
                  contrast == "DSAD_vs_EOAD" & FDR < 0.05)
  cat(sprintf("%-12s theirs %5d | ours %3d | overlap %3d\n", k,
              nrow(t_k), nrow(m_k), length(intersect(t_k$gene, m_k$gene))))
}

cmp <- data.frame(cell_type = names(lab_map), stringsAsFactors = FALSE)
cmp$n_nuclei   <- as.integer(colSums(ct)[match(cmp$cell_type,
                                               setNames(ref$ID, ref$Cluster)[colnames(ct)])])
cmp$deg_theirs <- sapply(lab_map, function(l)
  sum(theirs$cell_type == l & theirs$FDR < 0.05, na.rm = TRUE))
cmp$deg_ours   <- sapply(cmp$cell_type, function(k)
  sum(de_clust$cell_type == k &
        de_clust$contrast == "DSAD_vs_EOAD" &
        de_clust$FDR < 0.05))
cmp

write.csv(cmp, file.path(DE, "cellcount_vs_degs_cluster.csv"), row.names = FALSE)

r_theirs <- cor(cmp$n_nuclei, cmp$deg_theirs)
r_ours   <- cor(cmp$n_nuclei, cmp$deg_ours)
cat(sprintf("\nnuclei vs DEGs:  theirs r = %.2f | ours r = %.2f\n",
            r_theirs, r_ours))

png(file.path(OUT, "fig5_cellcount_vs_DEGs.png"), width = 10, height = 5, units = "in", res = 150)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))
plot(cmp$n_nuclei, cmp$deg_theirs, pch = 19, cex = 1.4, col = "tomato",
     xlab = "nuclei in cluster", ylab = "genes at FDR < 0.05",
     main = sprintf("Farrell et al. (per nucleus)\nr = %.2f", r_theirs))
abline(lm(deg_theirs ~ n_nuclei, cmp), col = "tomato")
text(cmp$n_nuclei, cmp$deg_theirs, cmp$cell_type, pos = 3, cex = 0.6)

plot(cmp$n_nuclei, cmp$deg_ours, pch = 19, cex = 1.4, col = "steelblue",
     xlab = "nuclei in cluster", ylab = "genes at FDR < 0.05",
     main = sprintf("Ours (per donor)\nr = %.2f", r_ours))
abline(lm(deg_ours ~ n_nuclei, cmp), col = "steelblue")
text(cmp$n_nuclei, cmp$deg_ours, cmp$cell_type, pos = 3, cex = 0.6)
dev.off()

library(ggplot2)

MU_OUT <- file.path(OUT, "murphy_comparison")
dir.create(MU_OUT, showWarnings = FALSE)

COL_OURS   <- "#1F4E79"   # dark blue
COL_THEIRS <- "#E8902A"   # orange

ours_clust <- subset(de_clust, contrast == "DSAD_vs_EOAD")
ours_broad <- subset(de_broad, contrast == "DSAD_vs_EOAD")

theirs$lfc2 <- theirs$logFC          # already log2
sig_t <- subset(theirs,     FDR < 0.05)
sig_o <- subset(ours_clust, FDR < 0.05)

fc <- rbind(
  data.frame(analysis  = "Farrell et al.",
             direction = ifelse(sig_t$lfc2 > 0, "Up", "Down"),
             lfc       = abs(sig_t$lfc2)),
  data.frame(analysis  = "Our analysis",
             direction = ifelse(sig_o$logFC > 0, "Up", "Down"),
             lfc       = abs(sig_o$logFC)))
fc$analysis  <- factor(fc$analysis, levels = c("Farrell et al.","Our analysis"))
fc$direction <- factor(fc$direction, levels = c("Down","Up"))

med_a <- aggregate(lfc ~ analysis + direction, fc, median)
cat("\n=== panel a: |log2FC| medians ===\n"); print(med_a, digits = 3)

sub_a <- sprintf("medians  ours %.2f up / %.2f down   ·   Farrell %.2f up / %.2f down",
                 med_a$lfc[med_a$analysis=="Our analysis"   & med_a$direction=="Up"],
                 med_a$lfc[med_a$analysis=="Our analysis"   & med_a$direction=="Down"],
                 med_a$lfc[med_a$analysis=="Farrell et al." & med_a$direction=="Up"],
                 med_a$lfc[med_a$analysis=="Farrell et al." & med_a$direction=="Down"])

p_a <- ggplot(fc, aes(lfc, direction, fill = analysis)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.4, width = 0.62) +
  coord_cartesian(xlim = c(0, 4)) +
  scale_fill_manual(values = c("Farrell et al." = COL_THEIRS,
                               "Our analysis"   = COL_OURS)) +
  labs(x = expression("|"*log[2]~"fold change|"), y = NULL, fill = NULL,
       title = "a   Effect sizes of the genes each analysis calls significant",
       subtitle = sub_a) +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -6, 0),
        panel.grid.major.y = element_blank())

fdr <- rbind(
  data.frame(analysis = "Farrell et al.", nlfdr = -log10(sig_t$FDR)),
  data.frame(analysis = "Our analysis",   nlfdr = -log10(sig_o$FDR)))
fdr$analysis <- factor(fdr$analysis, levels = c("Farrell et al.","Our analysis"))
fdr <- subset(fdr, is.finite(nlfdr))

med_b <- aggregate(nlfdr ~ analysis, fdr, median)
cat("\n=== panel b: -log10 FDR medians ===\n"); print(med_b, digits = 3)
cat("smallest FDR  theirs:", format(min(sig_t$FDR), digits = 3),
    " ours:", format(min(sig_o$FDR), digits = 3), "\n")

sub_b <- sprintf("medians  ours %.2f   ·   Farrell %.2f   ·   smallest FDR theirs %s, ours %s",
                 med_b$nlfdr[med_b$analysis=="Our analysis"],
                 med_b$nlfdr[med_b$analysis=="Farrell et al."],
                 format(min(sig_t$FDR), digits = 2),
                 format(min(sig_o$FDR), digits = 2))

p_b <- ggplot(fdr, aes(nlfdr, analysis, fill = analysis)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.4, width = 0.55,
               show.legend = FALSE) +
  coord_cartesian(xlim = c(0, 25)) +
  scale_fill_manual(values = c("Farrell et al." = COL_THEIRS,
                               "Our analysis"   = COL_OURS)) +
  labs(x = expression(-log[10]~"FDR"), y = NULL,
       title = "b   Confidence each analysis places in its own hits",
       subtitle = sub_b) +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        panel.grid.major.y = element_blank())

to_broad <- function(x) {
  b <- sub("_[0-9]+$", "", x)
  b[b == "endo"]   <- "Endothelial"; b[b == "peri"]  <- "Pericytes"
  b[b == "fibro"]  <- "Fibroblasts";  b[b == "T_cell"] <- "T.cells"
  b[b == "astro"]  <- "Astro";        b[b == "excit"] <- "Excit"
  b[b == "inhib"]  <- "Inhib";        b[b == "micro"] <- "Micro"
  b[b == "olig"]   <- "Olig"
  b
}
theirs$broad <- to_broad(theirs$cell_type)
sig_t$broad  <- to_broad(sig_t$cell_type)

nuclei <- table(auth$broad_type)
cmp <- data.frame(broad = names(nuclei), n_nuclei = as.integer(nuclei),
                  stringsAsFactors = FALSE)
cmp$deg_theirs <- sapply(cmp$broad, function(b)
  length(unique(sig_t$gene[sig_t$broad == b])))     # DISTINCT genes, not summed
cmp$deg_ours <- sapply(cmp$broad, function(b)
  sum(ours_broad$cell_type == b & ours_broad$FDR < 0.05))
cmp <- subset(cmp, broad %in% ours_broad$cell_type)

print(cmp, row.names = FALSE)

cmp2 <- subset(cmp, deg_theirs > 0)

rr <- function(d) c(theirs_p = cor(d$n_nuclei, d$deg_theirs),
                    ours_p   = cor(d$n_nuclei, d$deg_ours),
                    theirs_s = cor(d$n_nuclei, d$deg_theirs, method = "spearman"),
                    ours_s   = cor(d$n_nuclei, d$deg_ours,   method = "spearman"))
cat(sprintf("\nall %d types      Pearson: theirs %+.2f | ours %+.2f   Spearman: %+.2f | %+.2f\n",
            nrow(cmp), rr(cmp)[1], rr(cmp)[2], rr(cmp)[3], rr(cmp)[4]))
cat(sprintf("without Smooth.musc (%d)  Pearson: theirs %+.2f | ours %+.2f   Spearman: %+.2f | %+.2f\n",
            nrow(cmp2), rr(cmp2)[1], rr(cmp2)[2], rr(cmp2)[3], rr(cmp2)[4]))

PLOT_DAT <- cmp
r_t <- cor(PLOT_DAT$n_nuclei, PLOT_DAT$deg_theirs)
r_o <- cor(PLOT_DAT$n_nuclei, PLOT_DAT$deg_ours)

lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
  ggrepel::geom_text_repel(aes(label = broad), size = 2.9, seed = 1,
                           min.segment.length = 0.2, box.padding = 0.4,
                           segment.colour = "grey60", segment.size = 0.3)
} else {
  geom_text(aes(label = broad), size = 2.9, vjust = -1, check_overlap = TRUE)
}

panel_scatter <- function(y, ttl, r, col) {
  ggplot(PLOT_DAT, aes(n_nuclei, .data[[y]])) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "grey35",
                fill = "grey88", linewidth = 0.5) +
    geom_point(size = 2.8, colour = col) +
    lab_layer +
    annotate("text", x = Inf, y = Inf, hjust = 1.15, vjust = 1.8,
             label = sprintf("r = %+.2f", r), size = 3.8, fontface = "bold") +
    scale_x_continuous(labels = function(x) paste0(x / 1000, "K")) +
    labs(x = "Nuclei after QC", y = "Number of DEGs", title = ttl) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 11))
}

p_c <- panel_scatter("deg_theirs", "c   Farrell et al., per nucleus", r_t, COL_THEIRS)
p_e <- panel_scatter("deg_ours",   "d   Our analysis, per donor",     r_o, COL_OURS)

pdf(file.path(MU_OUT, "fig8_murphy_comparison.pdf"), width = 12, height = 8.5)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
  2, 2, heights = grid::unit(c(1, 1.45), "null"))))
vp <- function(r, c) grid::viewport(layout.pos.row = r, layout.pos.col = c)
print(p_a, vp = vp(1, 1)); print(p_b, vp = vp(1, 2))
print(p_c, vp = vp(2, 1)); print(p_e, vp = vp(2, 2))
dev.off()

png(file.path(MU_OUT, "fig8_murphy_comparison.png"),
    width = 12, height = 8.5, units = "in", res = 200)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
  2, 2, heights = grid::unit(c(1, 1.45), "null"))))
print(p_a, vp = vp(1, 1)); print(p_b, vp = vp(1, 2))
print(p_c, vp = vp(2, 1)); print(p_e, vp = vp(2, 2))
dev.off()

write.csv(cmp,   file.path(MU_OUT, "cellcount_vs_degs_broad.csv"), row.names = FALSE)
write.csv(med_a, file.path(MU_OUT, "effect_sizes.csv"), row.names = FALSE)
cat("\nwritten to", MU_OUT, "\n")

# --------------------------------------------------------------------------
# 06  Positive controls: APP, APOE, chromosome 21 dosage
# --------------------------------------------------------------------------
# Known biology has to come out right before anything else is believed.

show_gene <- function(de, g)
  de[de$gene == g, c("cell_type","contrast","logFC","PValue","FDR","n_donors")][
    order(de[de$gene == g, "contrast"], de[de$gene == g, "PValue"]), ]

show_gene(de_clust, "APP")

show_gene(de_clust, "APOE")

pb_cpm <- cpm(pb_clust, log = TRUE, prior.count = 1)
vasc <- c("Endothelial","Pericytes","Smooth.musc","Fibroblasts",
          "Astro_1","Astro_2","Micro_1","Micro_2")

per_donor_plot <- function(g) {
  if (!g %in% rownames(pb_cpm)) return(NULL)
  m <- meta_clust[meta_clust$cell_type %in% vasc &
                    meta_clust$n_nuclei >= MIN_NUCLEI, ]
  m$expr <- pb_cpm[g, m$sample_id]
  ggplot(m, aes(case_type, expr, fill = case_type)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5) +
    geom_jitter(width = 0.15, size = 2) +
    geom_text(aes(label = donor_id), size = 2.3, hjust = -0.25,
              check_overlap = TRUE) +
    facet_wrap(~ cell_type, scales = "free_y") +
    scale_fill_manual(values = case_cols) +
    labs(title = paste0(g, " -- one point per donor"), y = "log2 CPM", x = NULL) +
    theme_minimal() + theme(legend.position = "none")
}

png(file.path(OUT, "fig4_key_genes_%d.png"), width = 11, height = 8, units = "in", res = 150)
for (g in c("APOE","APP","CLU","LRP1")) {
  p <- per_donor_plot(g); if (!is.null(p)) print(p)
}
dev.off()

