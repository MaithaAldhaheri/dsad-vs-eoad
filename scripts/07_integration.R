# --------------------------------------------------------------------------
# 24  Protein against bulk RNA
# --------------------------------------------------------------------------
# The protein-against-RNA comparison, run off the bulk fit in section 14 rather
# than a second model. logFC_DSAD_CTL is DSAD_vs_CTL_PC; logFC_DSAD_sAD is
# DSAD_vs_AD_PC.

BR_OUT <- file.path(DE, "protein_vs_bulk")
dir.create(BR_OUT, recursive = TRUE, showWarnings = FALSE)

prot <- read.csv(file.path(folder, "results/shared_vs_distinct_weighted",
                           "limma_results_all_proteins.csv"),
                 stringsAsFactors = FALSE)

one_per_symbol <- function(cn, tag) {
  d <- subset(bulk_res, contrast == cn & !is.na(symbol) & symbol != "")
  d <- d[order(-d$aveExpr), ]
  d <- d[!duplicated(d$symbol), c("symbol", "logFC", "PValue", "FDR")]
  names(d) <- c("gene_symbol", paste0(c("logFC_", "P.Value_", "FDR_"), tag))
  d
}
rna <- merge(one_per_symbol("DSAD_vs_CTL_PC", "DSAD_CTL"),
             one_per_symbol("DSAD_vs_AD_PC",  "DSAD_sAD"), by = "gene_symbol")

m <- merge(prot[, c("gene_symbol", "logFC_DSAD_HA", "P.Value_DSAD_HA",
                    "logFC_DSAD_EOAD", "category", "chr21")],
           rna, by = "gene_symbol")
cat(sprintf("\nproteins matched to a bulk RNA gene: %d of %d\n", nrow(m), nrow(prot)))

rho_ctl <- cor.test(m$logFC_DSAD_HA,   m$logFC_DSAD_CTL,
                    method = "spearman", exact = FALSE)
rho_ad  <- cor.test(m$logFC_DSAD_EOAD, m$logFC_DSAD_sAD,
                    method = "spearman", exact = FALSE)
cat(sprintf("protein vs RNA, DSAD against control: rho = %.2f (p = %.2g)\n",
            rho_ctl$estimate, rho_ctl$p.value))
cat(sprintf("protein (vs EOAD) vs RNA (vs AD):     rho = %.2f (p = %.2g)\n",
            rho_ad$estimate, rho_ad$p.value))

ds   <- m[m$category == "DSAD-specific", ]
same <- mean(sign(ds$logFC_DSAD_HA) == sign(ds$logFC_DSAD_CTL))
cat(sprintf("DSAD-specific proteins with the same direction in bulk RNA: %d of %d (%.0f%%)\n",
            round(same * nrow(ds)), nrow(ds), 100 * same))

write.csv(m[order(m$category, m$gene_symbol), ],
          file.path(BR_OUT, "protein_vs_bulk_rna.csv"), row.names = FALSE)

key_genes <- c("APOE", "APP", "CLU", "LRP1", "HTRA1", "PDXK", "CSTB", "S100B", "MAPT")
key_tab <- m[m$gene_symbol %in% key_genes | m$category == "DSAD-specific", ]
key_tab$protein_fold_vs_HA <- round(2^key_tab$logFC_DSAD_HA, 2)
key_tab$rna_fold_vs_CTL    <- round(2^key_tab$logFC_DSAD_CTL, 2)
key_tab$rna_fold_vs_AD     <- round(2^key_tab$logFC_DSAD_sAD, 2)
key_tab <- key_tab[order(!key_tab$gene_symbol %in% key_genes, key_tab$P.Value_DSAD_CTL),
                   c("gene_symbol", "category", "chr21", "protein_fold_vs_HA",
                     "rna_fold_vs_CTL", "FDR_DSAD_CTL", "rna_fold_vs_AD", "FDR_DSAD_sAD")]
write.csv(key_tab, file.path(BR_OUT, "key_genes_protein_vs_rna.csv"), row.names = FALSE)
print(head(key_tab, 12), row.names = FALSE)

cat_cols <- c("Shared AD" = "#6A3D9A", "DSAD-specific" = "#D55E00",
              "EOAD-specific" = "#0072B2", "Other change" = "grey60",
              "No change" = "grey85")
m$category <- factor(m$category, levels = names(cat_cols))
m$label    <- ifelse(m$gene_symbol %in% key_genes, m$gene_symbol, "")

p_pr <- ggplot(m[order(m$category, decreasing = TRUE), ],
               aes(logFC_DSAD_CTL, logFC_DSAD_HA, colour = category)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(size = 1.6, alpha = 0.8) +
  ggrepel::geom_text_repel(aes(label = label), size = 3, max.overlaps = 20,
                           show.legend = FALSE) +
  scale_colour_manual(values = cat_cols, drop = FALSE) +
  labs(x = expression(bulk~RNA~log[2]~FC~(DSAD~vs~CTL)),
       y = expression(protein~log[2]~FC~(DSAD~vs~HA)),
       title = "Protein against bulk RNA, DSAD versus control") +
  theme_minimal(base_size = 11)
ggsave(file.path(BR_OUT, "fig_protein_vs_bulk_rna.png"), p_pr,
       width = 7, height = 5.5, dpi = 200)


# 25  Transcript-protein concordance per cell type
# --------------------------------------------------------------------------
# Transcriptomic and proteomic fold changes for the same contrast. Requires the
# proteomics limma output written by section 18.

library(edgeR)
library(ggplot2)

K_OUT <- file.path(DE, "concordance")
dir.create(K_OUT, showWarnings = FALSE)

CONTRAST <- "DSAD_vs_EOAD"
CONTRAST_P <- "DSAD_EOAD"   # her column suffix for the same contrast

prot_f <- file.path(folder, "results/shared_vs_distinct_weighted",
                    "limma_results_all_proteins.csv")
stopifnot(file.exists(prot_f))
pr <- read.csv(prot_f, check.names = FALSE)

prot <- data.frame(gene     = pr$gene_symbol,
                   lfc_prot = pr[[paste0("logFC_",   CONTRAST_P)]],
                   PValue   = pr[[paste0("P.Value_", CONTRAST_P)]],
                   fdr_prot = pr[[paste0("FDR_",     CONTRAST_P)]],
                   stringsAsFactors = FALSE)
prot <- prot[!duplicated(prot$gene) & prot$gene != "" & !is.na(prot$gene), ]
prot <- prot[!is.na(prot$lfc_prot), ]

if (!exists("de_matched")) {
  md <- subset(meta_broad, donor_id != "EOAD4")
  de_matched <- do.call(rbind, lapply(unique(meta_broad$cell_type), function(k) {
    r <- suppressMessages(try(run_de(pb_broad, md, k), silent = TRUE))
    if (inherits(r, "try-error") || is.null(r) || !nrow(r)) return(NULL)
    subset(r, contrast == CONTRAST)
  }))
}
cat(sprintf("\ncell types testable on the matched 15 donors: %d of %d\n",
            length(unique(de_matched$cell_type)),
            length(unique(subset(de_broad, contrast == CONTRAST)$cell_type))))

corr_by_ct <- function(rna, label) {
  do.call(rbind, lapply(split(rna, rna$cell_type), function(x) {
    m <- merge(x[, c("gene", "logFC", "FDR")], prot[, c("gene", "lfc_prot", "fdr_prot")],
               by = "gene")
    if (nrow(m) < 50) return(NULL)
    ct <- cor.test(m$logFC, m$lfc_prot)
    data.frame(cohort = label, cell_type = x$cell_type[1], genes = nrow(m),
               r = round(unname(ct$estimate), 3), p = ct$p.value,
               same_dir = round(100 * mean(
                 sign(m$logFC) == sign(m$lfc_prot) &
                 abs(m$logFC) > 0.25 & abs(m$lfc_prot) > 0.25), 1),
               stringsAsFactors = FALSE)
  }))
}

cc <- rbind(corr_by_ct(subset(de_broad, contrast == CONTRAST), "all 16 donors"),
            corr_by_ct(de_matched, "matched 15"))
cc <- cc[order(cc$cohort, -cc$r), ]

print(cc, row.names = FALSE, digits = 3)

report <- function(genes, label, rna) {
  m <- merge(subset(rna, gene %in% genes)[, c("gene", "cell_type", "logFC", "FDR")],
             prot[, c("gene", "lfc_prot", "fdr_prot")], by = "gene")
  cat("\n=== ", label, " ===\n", sep = "")
  if (!nrow(m)) { cat("none measured in both\n"); return(invisible()) }
  m <- m[order(m$gene, -abs(m$logFC)), ]
  names(m) <- c("gene", "cell_type", "lfc_RNA", "fdr_RNA", "lfc_prot", "fdr_prot")
  print(m, row.names = FALSE, digits = 3)
}

report(c("APOE", "APP", "CLU", "LRP1"), "amyloid clearance", de_matched)

if (exists("hits")) {
  vg <- unique(hits$gene[hits$cell_type %in%
                         c("Pericytes", "Endothelial", "Fibroblasts", "Smooth.musc")])
  det <- intersect(vg, prot$gene)
  cat(sprintf("\n=== the vascular genes ===\nof %d, measured in the proteome: %d\n",
              length(vg), length(det)))
  if (length(det)) {
    m <- merge(subset(de_matched, gene %in% det)[, c("gene","cell_type","logFC","FDR")],
               prot[, c("gene","lfc_prot","fdr_prot")], by = "gene")
    m <- subset(m, cell_type %in% c("Pericytes","Endothelial","Fibroblasts","Smooth.musc"))
    if (nrow(m) > 2) {
      cat(sprintf("correlation across them: r = %.2f (n = %d)\n",
                  cor(m$logFC, m$lfc_prot), nrow(m)))
      cat(sprintf("same direction: %.0f%%\n",
                  100 * mean(sign(m$logFC) == sign(m$lfc_prot))))
      print(m[order(-abs(m$logFC)), ][1:min(15, nrow(m)), ], row.names = FALSE, digits = 3)
    }
  }
}

report(c("MARCH1", "MARCHF1", "ADAMTS1"), "our leave-one-out survivors", de_matched)

top_prot <- prot[order(prot$PValue), ][1:min(100, nrow(prot)), ]
src <- do.call(rbind, lapply(split(de_matched, de_matched$cell_type), function(x) {
  m <- merge(x[, c("gene", "logFC")], top_prot[, c("gene", "lfc_prot")], by = "gene")
  if (nrow(m) < 20) return(NULL)
  data.frame(cell_type = x$cell_type[1], genes = nrow(m),
             r = round(cor(m$logFC, m$lfc_prot), 3),
             same_dir = round(100 * mean(sign(m$logFC) == sign(m$lfc_prot)), 1),
             stringsAsFactors = FALSE)
}))
print(src[order(-src$r), ], row.names = FALSE, digits = 3)

best <- cc$cell_type[cc$cohort == "matched 15"][1]
pm <- merge(subset(de_matched, cell_type %in% unique(de_matched$cell_type))[
              , c("gene", "cell_type", "logFC", "FDR")],
            prot[, c("gene", "lfc_prot", "fdr_prot")], by = "gene")
lab <- setNames(sprintf("%s  (r = %.2f)", cc$cell_type[cc$cohort == "matched 15"],
                        cc$r[cc$cohort == "matched 15"]),
                cc$cell_type[cc$cohort == "matched 15"])
pm$facet <- lab[pm$cell_type]
pm <- pm[!is.na(pm$facet), ]
key <- c("APOE", "APP", "CLU", "LRP1")

p <- ggplot(pm, aes(logFC, lfc_prot)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point(colour = "grey70", size = 0.5, alpha = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#1F4E79",
              fill = "#B7C6D3", linewidth = 0.5) +
  geom_point(data = subset(pm, gene %in% key), colour = "#C5219B", size = 2) +
  facet_wrap(~ facet, ncol = 5) +
  labs(x = expression("transcript log"[2]*" fold change, DSAD vs EOAD"),
       y = expression("protein log"[2]*" fold change"),
       title = "Do transcript changes predict protein changes?",
       subtitle = "one point per gene · pink = APOE, APP, CLU, LRP1 · matched 15 donors") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        strip.text = element_text(face = "bold", size = 9),
        panel.grid.minor = element_blank())

ggsave(file.path(K_OUT, "fig16_concordance.pdf"), p, width = 13, height = 6)
ggsave(file.path(K_OUT, "fig16_concordance.png"), p, width = 13, height = 6, dpi = 200)

write.csv(cc,  file.path(K_OUT, "correlation_by_celltype.csv"), row.names = FALSE)
write.csv(src, file.path(K_OUT, "top_protein_sources.csv"), row.names = FALSE)
write.csv(pm,  file.path(K_OUT, "transcript_protein_merged.csv"), row.names = FALSE)
cat("\nwritten to", K_OUT, "\n")


