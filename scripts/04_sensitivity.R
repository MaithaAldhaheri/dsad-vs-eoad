# --------------------------------------------------------------------------
# 12  Sensitivity: ambient RNA
# --------------------------------------------------------------------------
# Flags genes whose signal looks like transcript leaked from an abundant cell type.
# The refined flag (keep2) is the one used downstream; the broad flag is superseded.

library(edgeR)
library(ggplot2)

A_OUT <- file.path(DE, "ambient")
dir.create(A_OUT, showWarnings = FALSE)

VASC <- c("Pericytes", "Endothelial", "Fibroblasts", "Smooth.musc")

m <- subset(meta_broad, n_nuclei >= MIN_NUCLEI)
lc <- cpm(pb_broad[, m$sample_id, drop = FALSE], log = TRUE, prior.count = 1)

ct_expr <- sapply(split(m$sample_id, m$cell_type), function(s)
  rowMeans(lc[, s, drop = FALSE]))
cat(sprintf("\nexpression matrix: %d genes x %d cell types\n",
            nrow(ct_expr), ncol(ct_expr)))

n_nuc <- sort(tapply(m$n_nuclei, m$cell_type, sum))
print(n_nuc)

mk <- list(Oligodendrocyte = c("MBP", "PLP1", "MOBP", "CNP"),
           Excitatory      = c("SNAP25", "SYT1", "RBFOX3", "SLC17A7"),
           Inhibitory      = c("GAD1", "GAD2"),
           Astrocyte       = c("AQP4", "GFAP", "SLC1A2"))

leak <- do.call(rbind, lapply(names(mk), function(src) {
  g <- intersect(mk[[src]], rownames(ct_expr))
  if (!length(g)) return(NULL)
  own <- c(Oligodendrocyte = "Olig", Excitatory = "Excit",
           Inhibitory = "Inhib", Astrocyte = "Astro")[src]
  e <- colMeans(ct_expr[g, , drop = FALSE])
  data.frame(markers_of = src, n = length(g),
             in_own = round(e[own], 2),
             t(round(e[colnames(ct_expr) %in% VASC], 2)),
             stringsAsFactors = FALSE)
}))
print(leak, row.names = FALSE)

h <- subset(hits, select = c(gene, cell_type, lfc_DSAD_vs_EOAD, fdr_DSAD_vs_EOAD))
names(h)[3:4] <- c("logFC", "FDR")
h <- subset(h, gene %in% rownames(ct_expr))

h$expr_here  <- ct_expr[cbind(match(h$gene, rownames(ct_expr)),
                              match(h$cell_type, colnames(ct_expr)))]
oth <- t(sapply(seq_len(nrow(h)), function(i) {
  e <- ct_expr[h$gene[i], setdiff(colnames(ct_expr), h$cell_type[i])]
  c(max = max(e), which = which.max(e))
}))
h$expr_best_other <- round(as.numeric(oth[, "max"]), 2)
h$best_other <- sapply(seq_len(nrow(h)), function(i) {
  e <- ct_expr[h$gene[i], setdiff(colnames(ct_expr), h$cell_type[i])]
  names(e)[which.max(e)]
})
h$expr_here <- round(h$expr_here, 2)
h$gap <- round(h$expr_here - h$expr_best_other, 2)

h$flag <- h$gap < -2

print(table(cell_type = h$cell_type, flagged = h$flag))

cat(sprintf("\nflagged overall: %d of %d (%.0f%%)\n",
            sum(h$flag), nrow(h), 100 * mean(h$flag)))
for (k in VASC) {
  s <- subset(h, cell_type == k)
  if (nrow(s)) cat(sprintf("  %-12s %2d of %2d flagged (%.0f%%)\n",
                           k, sum(s$flag), nrow(s), 100 * mean(s$flag)))
}

print(sort(table(subset(h, flag)$best_other), decreasing = TRUE))

print(head(h[order(h$gap), c("gene","cell_type","logFC","expr_here",
                             "best_other","expr_best_other","gap")], 20),
      row.names = FALSE)

print(subset(h, cell_type %in% VASC & !flag,
             select = c(gene, cell_type, logFC, expr_here, best_other, gap)),
      row.names = FALSE)

d <- subset(de_broad, contrast == "DSAD_vs_EOAD")
h$lfc_source <- mapply(function(g, k) {
  z <- d$logFC[d$gene == g & d$cell_type == k]
  if (length(z)) z[1] else NA_real_
}, h$gene, h$best_other)

for (grp in c(TRUE, FALSE)) {
  s <- subset(h, flag == grp & !is.na(lfc_source))
  if (nrow(s) > 3) {
    ct <- cor.test(s$logFC, s$lfc_source)
    cat(sprintf("\n%s genes (n = %d): correlation with the source cell type r = %.2f, p = %.3g\n",
                if (grp) "FLAGGED" else "unflagged", nrow(s),
                unname(ct$estimate), ct$p.value))
  }
}

keep <- subset(h, !flag)
cat(sprintf("%d of %d gene-cell-type pairs survive\n", nrow(keep), nrow(h)))
print(table(keep$cell_type))
cat(sprintf("\nvascular share before: %.0f%%   after: %.0f%%\n",
            100 * mean(h$cell_type %in% VASC),
            100 * mean(keep$cell_type %in% VASC)))

print(subset(h, gene %in% c("MARCH1", "ADAMTS1"),
             select = c(gene, cell_type, expr_here, best_other, gap, flag)),
      row.names = FALSE)

h$panel <- ifelse(h$cell_type %in% VASC, "vascular cell types", "other cell types")
p <- ggplot(h, aes(expr_best_other, expr_here, colour = flag)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_abline(slope = 1, intercept = -2, linetype = 2, colour = "#E0463C",
              linewidth = 0.4) +
  geom_point(size = 1.8, alpha = 0.85) +
  facet_wrap(~ panel) +
  scale_colour_manual(values = c(`FALSE` = "#1F4E79", `TRUE` = "#E0463C"),
                      labels = c("plausible", "expressed elsewhere"), name = NULL) +
  labs(x = expression("highest log"[2]*" CPM in any other cell type"),
       y = expression("log"[2]*" CPM where the gene was called significant"),
       title = "Is each significant gene actually expressed where it was called?",
       subtitle = "points below the dashed line are at least 4-fold higher in another cell type") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        legend.position = "top", legend.justification = "left",
        strip.text = element_text(face = "bold"))

ggsave(file.path(A_OUT, "fig17_ambient.pdf"), p, width = 10, height = 5)
ggsave(file.path(A_OUT, "fig17_ambient.png"), p, width = 10, height = 5, dpi = 200)

write.csv(h[order(h$gap), ], file.path(A_OUT, "hits_ambient_check.csv"), row.names = FALSE)
write.csv(as.data.frame(ct_expr), file.path(A_OUT, "celltype_mean_expression.csv"))
cat("\nwritten to", A_OUT, "\n")

library(ggplot2)

M_OUT <- file.path(DE, "ambient_mechanism")
dir.create(M_OUT, showWarnings = FALSE)

stopifnot(exists("ct_expr"), exists("lc"), exists("m"))
VASC  <- c("Pericytes", "Endothelial", "Fibroblasts", "Smooth.musc")
RARE  <- c("Pericytes", "Endothelial", "Fibroblasts", "Smooth.musc")
ABUND <- c("Olig", "Excit", "Astro", "Inhib", "Micro", "OPC")

markers_of <- function(s, n = 50) {
  own <- ct_expr[, s]
  oth <- rowMeans(ct_expr[, setdiff(colnames(ct_expr), s), drop = FALSE])
  d <- own - oth
  ok <- own > 6 & d > 3 &
        apply(ct_expr, 1, function(z) names(which.max(z))[1]) == s
  names(sort(d[ok], decreasing = TRUE))[seq_len(min(n, sum(ok)))]
}
mk <- lapply(setNames(ABUND, ABUND), markers_of)
print(sapply(mk, length))

amb <- do.call(rbind, lapply(RARE, function(k) {
  s <- m$sample_id[m$cell_type == k]
  if (!length(s)) return(NULL)
  do.call(rbind, lapply(names(mk), function(src) {
    g <- intersect(mk[[src]], rownames(lc))
    if (length(g) < 5) return(NULL)
    data.frame(cell_type = k, source = src,
               donor_id = m$donor_id[match(s, m$sample_id)],
               case = as.character(m$case_type[match(s, m$sample_id)]),
               score = colMeans(lc[g, s, drop = FALSE]),
               stringsAsFactors = FALSE)
  }))
}))
amb$case <- factor(amb$case, levels = c("HA", "DSAD", "EOAD"))

print(round(tapply(amb$score, list(amb$cell_type, amb$source), mean), 2))

tst <- do.call(rbind, lapply(split(amb, list(amb$cell_type, amb$source), drop = TRUE),
  function(x) {
    x <- subset(x, case %in% c("DSAD", "EOAD"))
    if (length(unique(x$case)) < 2 || min(table(droplevels(x$case))) < 3) return(NULL)
    tt <- t.test(score ~ droplevels(case), data = x)
    data.frame(cell_type = x$cell_type[1], source = x$source[1],
               n_DSAD = sum(x$case == "DSAD"), n_EOAD = sum(x$case == "EOAD"),
               mean_DSAD = round(mean(x$score[x$case == "DSAD"]), 2),
               mean_EOAD = round(mean(x$score[x$case == "EOAD"]), 2),
               diff = round(mean(x$score[x$case == "DSAD"]) -
                            mean(x$score[x$case == "EOAD"]), 2),
               p = round(tt$p.value, 4), stringsAsFactors = FALSE)
  }))
tst <- tst[order(tst$p), ]
print(tst, row.names = FALSE)
cat(sprintf("\ncomparisons with p < 0.05: %d of %d\n", sum(tst$p < 0.05), nrow(tst)))

d <- subset(de_broad, contrast == "DSAD_vs_EOAD")
sig_sign <- do.call(rbind, lapply(RARE, function(k) {
  dk <- subset(d, cell_type == k)
  if (!nrow(dk)) return(NULL)
  do.call(rbind, lapply(ABUND, function(src) {
    g <- intersect(dk$gene, rownames(ct_expr))
    e <- ct_expr[g, src]
    f <- dk$logFC[match(g, dk$gene)]
    ct <- cor.test(e, f)
    data.frame(cell_type = k, source = src, genes = length(g),
               r = round(unname(ct$estimate), 3), p = ct$p.value,
               stringsAsFactors = FALSE)
  }))
}))
sig_sign <- sig_sign[order(-abs(sig_sign$r)), ]
print(head(sig_sign, 12), row.names = FALSE, digits = 3)

h2 <- subset(hits, select = c(gene, cell_type, lfc_DSAD_vs_EOAD))
names(h2)[3] <- "logFC"
h2 <- subset(h2, gene %in% rownames(ct_expr))
h2$expr_here <- round(ct_expr[cbind(match(h2$gene, rownames(ct_expr)),
                                    match(h2$cell_type, colnames(ct_expr)))], 2)
ab <- intersect(ABUND, colnames(ct_expr))
h2$best_abundant <- ab[apply(ct_expr[h2$gene, ab, drop = FALSE], 1, which.max)]
h2$expr_abundant <- round(apply(ct_expr[h2$gene, ab, drop = FALSE], 1, max), 2)
h2$gap <- round(h2$expr_here - h2$expr_abundant, 2)
h2$ambient <- h2$gap < -2 & !(h2$cell_type %in% ABUND)

print(table(cell_type = h2$cell_type, ambient = h2$ambient))
cat(sprintf("\nflagged: %d of %d (was %d under the broad rule)\n",
            sum(h2$ambient), nrow(h2), if (exists("h")) sum(h$flag) else NA))
cat("\nsources:\n"); print(sort(table(subset(h2, ambient)$best_abundant), decreasing = TRUE))

keep2 <- subset(h2, !ambient)
cat(sprintf("\nsurviving: %d of %d\n", nrow(keep2), nrow(h2)))
print(table(keep2$cell_type))
cat(sprintf("\nvascular share  before %.0f%%  after %.0f%%\n",
            100 * mean(h2$cell_type %in% VASC),
            100 * mean(keep2$cell_type %in% VASC)))

print(subset(h2, gene %in% c("MARCH1", "ADAMTS1"),
             select = c(gene, cell_type, expr_here, best_abundant, gap, ambient)),
      row.names = FALSE)

pa <- subset(amb, source == "Olig" & case %in% c("DSAD", "EOAD", "HA"))
p1 <- ggplot(pa, aes(case, score, colour = case)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.55,
               linewidth = 0.4, colour = "grey35") +
  geom_point(position = position_jitter(width = 0.12, seed = 1), size = 2) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_colour_manual(values = c(HA = "grey40", DSAD = "#E69F00", EOAD = "#56B4E9"),
                      guide = "none") +
  labs(x = NULL, y = expression("oligodendrocyte markers, mean log"[2]*" CPM"),
       title = "How much oligodendrocyte RNA is in each rare cell type?",
       subtitle = "one point per donor · a group difference here can create false hits") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        strip.text = element_text(face = "bold"))

ps <- subset(sig_sign, source == "Olig")
pb2 <- do.call(rbind, lapply(RARE, function(k) {
  dk <- subset(d, cell_type == k)
  g <- intersect(dk$gene, rownames(ct_expr))
  data.frame(cell_type = k, olig_expr = ct_expr[g, "Olig"],
             logFC = dk$logFC[match(g, dk$gene)])
}))
pb2$facet <- sprintf("%s  (r = %.2f)", pb2$cell_type,
                     ps$r[match(pb2$cell_type, ps$cell_type)])

p2 <- ggplot(pb2, aes(olig_expr, logFC)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(colour = "grey75", size = 0.4, alpha = 0.4) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#E0463C",
              fill = "#F2C3BF", linewidth = 0.5) +
  facet_wrap(~ facet, nrow = 1) +
  labs(x = expression("expression in oligodendrocytes, log"[2]*" CPM"),
       y = expression("DSAD vs EOAD log"[2]*" fold change in this cell type"),
       title = "Do genes the contaminant expresses strongly drift in one direction?",
       subtitle = "a sloped line is the signature of group-dependent contamination") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        strip.text = element_text(face = "bold", size = 9))

pdf(file.path(M_OUT, "fig18_ambient_mechanism.pdf"), width = 11, height = 9)
print(p1); print(p2); dev.off()
ggsave(file.path(M_OUT, "fig18a_contamination_by_group.png"), p1,
       width = 11, height = 4.5, dpi = 200)
ggsave(file.path(M_OUT, "fig18b_drift.png"), p2, width = 11, height = 4, dpi = 200)

write.csv(tst,      file.path(M_OUT, "contamination_by_group.csv"), row.names = FALSE)
write.csv(sig_sign, file.path(M_OUT, "drift_correlations.csv"), row.names = FALSE)
write.csv(h2,       file.path(M_OUT, "hits_refined_flag.csv"), row.names = FALSE)
cat("\nwritten to", M_OUT, "\n")

# --------------------------------------------------------------------------
# 13  Sensitivity: leave one donor out
# --------------------------------------------------------------------------
# Refits the whole pipeline 16 times, dropping one donor each time. Effect sizes
# are stable across refits; gene counts are not.

library(edgeR)
library(ggplot2)

C_OUT <- file.path(DE, "consensus")
dir.create(C_OUT, showWarnings = FALSE)

stopifnot(exists("pb_broad"), exists("meta_broad"),
          exists("run_de"), exists("MIN_NUCLEI"), exists("hits"))

hit_key <- paste(hits$gene, hits$cell_type)
donors  <- unique(meta_broad$donor_id)
cts     <- unique(hits$cell_type)

if (!exists("loo_detail")) {
  message("refitting ", length(donors), " x ", length(cts), " models...")
  loo_detail <- do.call(rbind, lapply(donors, function(dn) {
    md <- subset(meta_broad, donor_id != dn)
    r <- do.call(rbind, lapply(cts, function(k) {
      x <- suppressMessages(try(run_de(pb_broad, md, k), silent = TRUE))
      if (inherits(x, "try-error") || is.null(x) || !nrow(x)) return(NULL)
      if (!"contrast" %in% names(x)) return(NULL)
      x <- subset(x, contrast == "DSAD_vs_EOAD")
      x[, c("gene", "cell_type", "logFC", "PValue", "FDR")]
    }))
    if (is.null(r)) return(NULL)
    r$dropped <- dn
    r$case    <- as.character(meta_broad$case_type[match(dn, meta_broad$donor_id)])
    r
  }))
  message("done: ", nrow(loo_detail), " rows")
}

loo_detail$key <- paste(loo_detail$gene, loo_detail$cell_type)
loo_detail$sig <- loo_detail$FDR < 0.05
n_runs <- length(unique(loo_detail$dropped))

sub_loo  <- subset(loo_detail, key %in% hit_key)
cons <- aggregate(cbind(runs_tested = sig > -1, runs_sig = sig) ~ key, sub_loo, sum)
cons$gene      <- sub_loo$gene[match(cons$key, sub_loo$key)]
cons$cell_type <- sub_loo$cell_type[match(cons$key, sub_loo$key)]
cons$median_lfc <- round(tapply(sub_loo$logFC, sub_loo$key, median)[cons$key], 2)
cons <- cons[order(-cons$runs_sig, -abs(cons$median_lfc)), ]

cat(sprintf("\n=== how many of the %d refits keep each of the 109? ===\n", n_runs))
print(table(`runs significant` = cons$runs_sig))

for (k in c(n_runs, n_runs - 1, n_runs - 2, 12, 8)) {
  cat(sprintf("significant in >= %2d of %d runs: %3d genes\n",
              k, n_runs, sum(cons$runs_sig >= k)))
}

core <- subset(cons, runs_sig >= n_runs - 2)
cat(sprintf("\n=== the core set: significant in >= %d of %d refits ===\n",
            n_runs - 2, n_runs))
cat(sprintf("%d of 109 pairs, %d distinct genes\n\n",
            nrow(core), length(unique(core$gene))))
print(table(core$cell_type))
print(head(core[, c("gene", "cell_type", "runs_sig", "runs_tested", "median_lfc")], 25),
      row.names = FALSE)

VASC <- c("Pericytes", "Endothelial", "Fibroblasts", "Smooth.musc")

comp <- do.call(rbind, lapply(split(loo_detail, loo_detail$dropped), function(x) {
  s <- subset(x, sig)
  data.frame(dropped   = x$dropped[1],
             case      = x$case[1],
             n_sig     = nrow(s),
             n_vasc    = sum(s$cell_type %in% VASC),
             pct_vasc  = if (nrow(s)) round(100 * mean(s$cell_type %in% VASC), 1)
                         else NA_real_,
             n_neuronal = sum(s$cell_type %in% c("Excit", "Inhib")),
             stringsAsFactors = FALSE)
}))
comp <- comp[order(-comp$pct_vasc), ]

orig_pct <- round(100 * mean(hits$cell_type %in% VASC), 1)
cat(sprintf("original analysis: %d of %d significant genes vascular (%.1f%%)\n\n",
            sum(hits$cell_type %in% VASC), nrow(hits), orig_pct))
print(comp, row.names = FALSE)
cat(sprintf("\nacross refits: pct_vasc ranges %.1f to %.1f, median %.1f\n",
            min(comp$pct_vasc, na.rm = TRUE), max(comp$pct_vasc, na.rm = TRUE),
            median(comp$pct_vasc, na.rm = TRUE)))

new_hits <- subset(loo_detail, sig & !(key %in% hit_key))
cat(sprintf("\ngene-cell-type pairs significant in a refit but not originally: %d (%d distinct)\n",
            nrow(new_hits), length(unique(new_hits$key))))
if (nrow(new_hits)) print(sort(table(new_hits$cell_type), decreasing = TRUE))

if (nrow(core) > 0) {
  z_by_donor <- do.call(rbind, lapply(unique(core$cell_type), function(k) {
    m <- subset(meta_broad, cell_type == k & n_nuclei >= MIN_NUCLEI)
    g <- unique(core$gene[core$cell_type == k])
    g <- intersect(g, rownames(pb_broad))
    if (!length(g) || !nrow(m)) return(NULL)
    cp <- edgeR::cpm(pb_broad[, m$sample_id, drop = FALSE], log = TRUE,
                     prior.count = 1)[g, , drop = FALSE]
    z <- t(scale(t(cp)))                       # z-score across donors, per gene
    data.frame(cell_type = k, gene = rep(rownames(z), ncol(z)),
               donor_id  = rep(m$donor_id, each = nrow(z)),
               case      = rep(as.character(m$case_type), each = nrow(z)),
               z = as.vector(z), stringsAsFactors = FALSE)
  }))

  infl <- aggregate(z ~ donor_id + case, z_by_donor,
                    function(v) round(median(v, na.rm = TRUE), 2))
  infl <- infl[order(infl$case, infl$z), ]
  print(infl, row.names = FALSE)
  write.csv(z_by_donor, file.path(C_OUT, "core_gene_donor_z.csv"), row.names = FALSE)
}

p_ret <- ggplot(comp, aes(reorder(dropped, pct_vasc), pct_vasc, fill = case)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = orig_pct, linetype = 2, colour = "grey30") +
  coord_flip(ylim = c(0, 100)) +
  scale_fill_manual(values = c(HA = "grey50", DSAD = "#E69F00", EOAD = "#56B4E9")) +
  labs(x = "donor removed", y = "% of significant genes in vascular cell types",
       fill = NULL,
       title = "The cell-type pattern is stable even when the gene list is not",
       subtitle = sprintf("dashed line = the full analysis (%.1f%%)", orig_pct)) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        legend.position = "top", legend.justification = "left",
        panel.grid.major.y = element_blank())

p_cons <- ggplot(cons, aes(runs_sig)) +
  geom_histogram(binwidth = 1, fill = "#1F4E79", colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = n_runs - 2.5, linetype = 2, colour = "#E0463C") +
  scale_x_continuous(breaks = 0:n_runs) +
  labs(x = sprintf("refits (of %d) in which the gene stayed significant", n_runs),
       y = "genes",
       title = "How many of the 109 depend on a single donor",
       subtitle = "red line = the core set threshold") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"))

pdf(file.path(C_OUT, "fig14_consensus.pdf"), width = 11, height = 5)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_cons, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_ret,  vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
dev.off()
ggsave(file.path(C_OUT, "fig14a_consensus_hist.png"), p_cons, width = 6, height = 5, dpi = 200)
ggsave(file.path(C_OUT, "fig14b_vascular_stability.png"), p_ret, width = 6.5, height = 5, dpi = 200)

write.csv(cons, file.path(C_OUT, "consensus_genes.csv"), row.names = FALSE)
write.csv(comp, file.path(C_OUT, "composition_by_refit.csv"), row.names = FALSE)
write.csv(loo_detail, file.path(C_OUT, "leave_one_out_detail.csv"), row.names = FALSE)
cat("\nwritten to", C_OUT, "\n")

# --------------------------------------------------------------------------
# 14  Sensitivity: cell-type composition
# --------------------------------------------------------------------------
# Quasi-binomial GLM on per-donor proportions, against the whole-donor denominator
# and again within the vascular compartment.

stopifnot(exists("meta_broad"), exists("MIN_NUCLEI"))

P_OUT <- file.path(DE, "composition")
dir.create(P_OUT, recursive = TRUE, showWarnings = FALSE)

comp <- meta_broad[, c("donor_id", "cell_type", "case_type", "n_nuclei")]
comp$n_nuclei[is.na(comp$n_nuclei)] <- 0L

tot <- tapply(comp$n_nuclei, comp$donor_id, sum)
comp$n_total <- as.integer(tot[comp$donor_id])
comp$prop    <- comp$n_nuclei / comp$n_total

dn <- unique(comp[, c("donor_id", "case_type", "n_total")])
print(dn[order(dn$case_type, dn$donor_id), ], row.names = FALSE)

pm <- tapply(comp$prop, list(comp$cell_type, comp$case_type), mean)
print(round(pm * 100, 2))

comp_test <- function(type, groups = c("DSAD", "EOAD"), dat = comp) {
  m <- dat[dat$cell_type == type & dat$case_type %in% groups, ]
  m$case_type <- droplevels(m$case_type)
  if (length(unique(m$case_type)) < 2) return(NULL)
  if (any(table(m$case_type) < 3)) return(NULL)

  y <- cbind(m$n_nuclei, m$n_total - m$n_nuclei)
  fit <- try(glm(y ~ case_type, family = quasibinomial, data = m),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  s <- summary(fit)$coefficients
  if (nrow(s) < 2) return(NULL)

  mu <- tapply(m$prop, m$case_type, mean)
  data.frame(cell_type = type,
             n_donors  = nrow(m),
             mean_1    = round(as.numeric(mu[groups[1]]) * 100, 2),
             mean_2    = round(as.numeric(mu[groups[2]]) * 100, 2),
             diff_pp   = round((as.numeric(mu[groups[1]]) -
                                as.numeric(mu[groups[2]])) * 100, 2),
             logit_eff = round(-s[2, 1], 3),   # sign so positive = higher in groups[1]
             PValue    = signif(s[2, 4], 3),
             dispersion = round(summary(fit)$dispersion, 1),
             stringsAsFactors = FALSE)
}

types <- sort(unique(comp$cell_type))

cmp_de <- do.call(rbind, lapply(types, comp_test))
if (!is.null(cmp_de)) {
  names(cmp_de)[3:4] <- c("DSAD_pct", "EOAD_pct")
  cmp_de$FDR <- signif(p.adjust(cmp_de$PValue, "BH"), 3)
  print(cmp_de[order(cmp_de$PValue), ], row.names = FALSE)
}

cmp_dh <- do.call(rbind, lapply(types, comp_test,
                                groups = c("DSAD", "HA")))
if (!is.null(cmp_dh)) {
  names(cmp_dh)[3:4] <- c("DSAD_pct", "HA_pct")
  cmp_dh$FDR <- signif(p.adjust(cmp_dh$PValue, "BH"), 3)
  print(cmp_dh[order(cmp_dh$PValue), ], row.names = FALSE)
}

cmp_eh <- do.call(rbind, lapply(types, comp_test,
                                groups = c("EOAD", "HA")))
if (!is.null(cmp_eh)) {
  names(cmp_eh)[3:4] <- c("EOAD_pct", "HA_pct")
  cmp_eh$FDR <- signif(p.adjust(cmp_eh$PValue, "BH"), 3)
  print(cmp_eh[order(cmp_eh$PValue), ], row.names = FALSE)
}

VASC <- intersect(c("Endothelium", "Pericytes", "Smooth muscle",
                    "Fibroblasts", "Endothelial", "Pericyte", "SMC",
                    "Fibroblast"), types)

cat(sprintf("\nvascular cell types matched: %s\n",
            if (length(VASC)) paste(VASC, collapse = ", ") else "NONE"))

if (length(VASC) >= 2) {
  vc <- comp[comp$cell_type %in% VASC, ]
  vt <- tapply(vc$n_nuclei, vc$donor_id, sum)
  vc$n_total <- as.integer(vt[vc$donor_id])
  vc <- vc[vc$n_total > 0, ]
  vc$prop <- vc$n_nuclei / vc$n_total

  cmp_v <- do.call(rbind, lapply(VASC, comp_test, dat = vc))
  if (!is.null(cmp_v)) {
    names(cmp_v)[3:4] <- c("DSAD_pct", "EOAD_pct")
    cmp_v$FDR <- signif(p.adjust(cmp_v$PValue, "BH"), 3)
    print(cmp_v[order(cmp_v$PValue), ], row.names = FALSE)
    write.csv(cmp_v, file.path(P_OUT, "composition_vascular.csv"),
              row.names = FALSE)
  }
}

if (!is.null(cmp_de)) {
  donors <- unique(comp$donor_id[comp$case_type %in% c("DSAD", "EOAD")])
  loo_c <- do.call(rbind, lapply(cmp_de$cell_type, function(k) {
    est <- vapply(donors, function(d) {
      r <- comp_test(k, dat = comp[comp$donor_id != d, ])
      if (is.null(r)) NA_real_ else r$logit_eff
    }, numeric(1))
    est <- est[!is.na(est)]
    if (!length(est)) return(NULL)
    data.frame(cell_type = k,
               full      = cmp_de$logit_eff[cmp_de$cell_type == k],
               min_eff   = round(min(est), 3),
               max_eff   = round(max(est), 3),
               pct_same_sign = round(100 * mean(sign(est) ==
                 sign(cmp_de$logit_eff[cmp_de$cell_type == k])), 1),
               stringsAsFactors = FALSE)
  }))
  if (!is.null(loo_c)) {
    print(loo_c, row.names = FALSE)
    write.csv(loo_c, file.path(P_OUT, "composition_loo.csv"),
              row.names = FALSE)
  }
}

if (!is.null(cmp_de) && exists("de_broad")) {
  dd <- subset(de_broad, contrast == "DSAD_vs_EOAD" & FDR < 0.05)
  ng <- as.data.frame(table(cell_type = dd$cell_type),
                      stringsAsFactors = FALSE)
  names(ng)[2] <- "n_degs"
  j <- merge(cmp_de[, c("cell_type", "diff_pp", "logit_eff", "PValue")],
             ng, by = "cell_type", all.x = TRUE)
  j$n_degs[is.na(j$n_degs)] <- 0L
  j$abs_shift <- abs(j$logit_eff)

  print(j[order(-j$n_degs), ], row.names = FALSE)

  if (sum(j$n_degs > 0) >= 4 && sd(j$abs_shift) > 0) {
    ct <- suppressWarnings(cor.test(j$abs_shift, j$n_degs,
                                    method = "spearman"))
    cat(sprintf("\nSpearman |composition shift| vs DEG count: rho = %.3f, p = %.3f\n",
                as.numeric(ct$estimate), ct$p.value))
  }
  write.csv(j, file.path(P_OUT, "composition_vs_degs.csv"), row.names = FALSE)
}

if (!is.null(cmp_de)) write.csv(cmp_de,
  file.path(P_OUT, "composition_dsad_eoad.csv"), row.names = FALSE)
if (!is.null(cmp_dh)) write.csv(cmp_dh,
  file.path(P_OUT, "composition_dsad_ha.csv"), row.names = FALSE)
if (!is.null(cmp_eh)) write.csv(cmp_eh,
  file.path(P_OUT, "composition_eoad_ha.csv"), row.names = FALSE)
cat("\nwritten to", P_OUT, "\n")

