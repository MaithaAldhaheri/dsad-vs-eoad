# --------------------------------------------------------------------------
# 07  Curated gene sets
# --------------------------------------------------------------------------
# MSigDB positional sets plus hand-built vascular and amyloid-handling sets,
# including the chromosome 21 control set.

library(msigdbr)

msig <- function(cat) {
  if ("collection" %in% names(formals(msigdbr::msigdbr)))
    msigdbr(species = "Homo sapiens", collection = cat)
  else
    msigdbr(species = "Homo sapiens", category = cat)
}

m_go  <- msig("C5")   # Gene Ontology
m_cur <- msig("C2")   # curated, includes Reactome
m_pos <- msig("C1")   # positional (cytogenetic bands)

cat("MSigDB loaded:", nrow(m_go), "GO rows,", nrow(m_cur), "curated rows\n")

pull <- function(df, terms) {
  have <- intersect(terms, unique(df$gs_name))
  miss <- setdiff(terms, unique(df$gs_name))
  if (length(miss))
    message("  not in this MSigDB release: ", paste(miss, collapse = ", "))
  d <- as.data.frame(df[df$gs_name %in% have, c("gs_name", "gene_symbol")])
  names(d) <- c("source", "gene")
  unique(d)
}

bbb <- pull(m_go, c(
  "GOCC_BICELLULAR_TIGHT_JUNCTION",
  "GOBP_BICELLULAR_TIGHT_JUNCTION_ASSEMBLY",
  "GOBP_ESTABLISHMENT_OF_BLOOD_BRAIN_BARRIER",
  "GOBP_REGULATION_OF_BLOOD_BRAIN_BARRIER_PERMEABILITY",
  "GOBP_REGULATION_OF_VASCULAR_PERMEABILITY"))

vessel <- rbind(
  pull(m_go, c("GOBP_EXTRACELLULAR_MATRIX_DISASSEMBLY",
               "GOCC_BASEMENT_MEMBRANE",
               "GOBP_COLLAGEN_CATABOLIC_PROCESS")),
  pull(m_cur, c("REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX",
                "REACTOME_ACTIVATION_OF_MATRIX_METALLOPROTEINASES")))

compl <- rbind(
  pull(m_go, c("GOBP_COMPLEMENT_ACTIVATION",
               "GOBP_COMPLEMENT_ACTIVATION_CLASSICAL_PATHWAY")),
  pull(m_cur, c("REACTOME_COMPLEMENT_CASCADE",
                "REACTOME_REGULATION_OF_COMPLEMENT_CASCADE")))

ifn <- rbind(
  pull(m_go, c("GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
               "GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY",
               "GOBP_CELLULAR_RESPONSE_TO_INTERFERON_GAMMA")),
  pull(m_cur, c("REACTOME_INTERFERON_SIGNALING",
                "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING")))

amyloid <- rbind(
  pull(m_go, c("GOBP_AMYLOID_BETA_CLEARANCE",
               "GOBP_AMYLOID_BETA_METABOLIC_PROCESS",
               "GOBP_AMYLOID_PRECURSOR_PROTEIN_CATABOLIC_PROCESS")),
  pull(m_cur, c("REACTOME_PLASMA_LIPOPROTEIN_CLEARANCE")))

chr21 <- pull(m_pos, grep("^chr21", unique(m_pos$gs_name), value = TRUE))
chr21$source <- "MSigDB_C1_chr21"

review <- list(
  BBB_integrity      = c("AQP4"),                           # p6 "aquaporin 4"
  Vessel_remodelling = c("MMP2","MMP9","ADAMTS1","MFGE8"),  # p5-p6
  Complement         = c("C3"),                             # p6 raised serum C3
  APP_APOE_handling  = c("APP","APOE"))                     # p2; p4-5 (as e4)

mac <- data.frame(
  gene   = c("C6","C7","C8A","C8B","C9"),
  source = "MAC_expansion_ours_p6",
  stringsAsFactors = FALSE)

ifn_rec <- data.frame(
  gene   = c("IFNAR1","IFNAR2","IFNGR2","IL10RB"),
  source = "Sullivan2016_eLife_trisomy21_IFN",
  stringsAsFactors = FALSE)

drug_targets <- data.frame(
  gene   = c("ACHE","BCHE","CHAT","SLC5A7","SLC18A3",
             "GRIN1","GRIN2A","GRIN2B","GRIN2C","GRIN2D"),
  source = c(rep("drug_label_cholinesterase_inhibitor", 5),
             rep("drug_label_memantine", 5)),
  stringsAsFactors = FALSE)

build <- function(name, sourced, review_genes = character()) {
  out <- if (is.null(sourced)) data.frame(gene = character(), source = character())
  else sourced[, c("gene", "source")]
  if (length(review_genes))
    out <- rbind(out, data.frame(gene = review_genes, source = "Farrell2026",
                                 stringsAsFactors = FALSE))
  agg <- aggregate(source ~ gene, out, function(x) paste(sort(unique(x)), collapse = "; "))
  data.frame(gene_set = name, agg, stringsAsFactors = FALSE)
}

gene_sets <- rbind(
  build("BBB_integrity",       bbb,                review$BBB_integrity),
  build("Vessel_remodelling",  vessel,             review$Vessel_remodelling),
  build("Complement",          rbind(compl, mac),  review$Complement),
  build("IFN_receptors_Hsa21", ifn_rec),
  build("IFN_response",        ifn),
  build("APP_APOE_handling",   amyloid,            review$APP_APOE_handling),
  build("Hsa21_control",       chr21),
  build("Symptomatic_targets", drug_targets)
)

gene_sets$provenance <- ifelse(
  grepl("Farrell2026",   gene_sets$source), "review_named",
  ifelse(grepl("MAC_expansion", gene_sets$source), "our_expansion",
         ifelse(grepl("Sullivan2016",  gene_sets$source), "cited_primary",
                ifelse(grepl("^GO",           gene_sets$source), "GO",
                       ifelse(grepl("^REACTOME",     gene_sets$source), "Reactome",
                              ifelse(grepl("chr21",         gene_sets$source), "chr21", "drug_label"))))))

hsa21_paper <- c("APP","S100B","SYNJ1","CSTB","PDXK","CBR1","PFKL","DYRK1A",
                 "BACE2","ADAMTS1","IFNAR1","IFNAR2","IFNGR2","IL10RB",
                 "CCT8","USP16","SOD1","RCAN1","ITGB2","COL6A1","COL18A1",
                 "TIAM1","ETS2")
keep <- gene_sets$gene_set != "Hsa21_control" |
  gene_sets$gene %in% hsa21_paper
cat("\nHsa21 set trimmed from", sum(gene_sets$gene_set == "Hsa21_control"),
    "to", sum(gene_sets$gene_set == "Hsa21_control" & keep),
    "genes (those the paper reports; MOESM2 'HSA21 proteins identified')\n")
gene_sets <- gene_sets[keep, ]
gene_sets$source[gene_sets$gene_set == "Hsa21_control"] <-
  "MSigDB_C1_chr21; Farrell2025_MOESM2"

print(table(gene_sets$gene_set))

print(table(gene_sets$gene_set, gene_sets$provenance))

n_rev <- length(unique(gene_sets$gene[gene_sets$provenance == "review_named"]))
cat("\ngenes named by symbol in the review:", n_rev, "(expected 8)\n")
print(sort(unique(gene_sets$gene[gene_sets$provenance == "review_named"])))

for (g in c("PDGFRB","C1QA","C1QB","C1QC","LRP1","CLU")) {
  r <- gene_sets[gene_sets$gene == g, c("gene_set","source")]
  if (nrow(r)) { cat(g, ":\n"); print(r, row.names = FALSE) }
  else cat(g, ": not in any set\n")
}

print(sort(unique(unlist(strsplit(gene_sets$source, "; ")))))

hsa21_all <- unique(c(hsa21_paper,
                      gene_sets$gene[gene_sets$gene_set == "Hsa21_control"]))
gene_sets$hsa21 <- gene_sets$gene %in% hsa21_all

gene_sets$detected <- gene_sets$gene %in% rownames(pb_clust)
gene_sets$n_expr   <- ifelse(gene_sets$detected,
                             rowSums(pb_clust > 0)[gene_sets$gene], 0L)

det <- aggregate(cbind(n = detected >= 0, found = detected) ~ gene_set,
                 gene_sets, sum)
det$pct <- round(100 * det$found / det$n)
print(det, row.names = FALSE)

sp <- subset(gene_sets, detected & n_expr < 30)[, c("gene_set","gene","n_expr")]
print(sp, row.names = FALSE)

tab <- table(gene_sets$gene, gene_sets$gene_set)
multi <- names(which(rowSums(tab > 0) > 1))
print(gene_sets[gene_sets$gene %in% multi, c("gene","gene_set")], row.names = FALSE)

write.csv(gene_sets, file.path(OUT, "gene_sets.csv"), row.names = FALSE)

# --------------------------------------------------------------------------
# 08  Gene set scoring per cell type (self-contained, fry)
# --------------------------------------------------------------------------
# fry: did the set change at all?

library(limma)

GS_OUT <- file.path(OUT, "geneset_scores")
dir.create(GS_OUT, showWarnings = FALSE)

set_list <- split(gene_sets$gene, gene_sets$gene_set)

set_list$Amyloid_clearance_protein <- c("APOE", "APP", "CLU", "LRP1")

set_list$GO_amyloid_clearance <-
  subset(m_go, gs_name == "GOBP_AMYLOID_BETA_CLEARANCE")$gene_symbol

set_list$Amyloid_clearance_noAPP    <- c("APOE", "CLU", "LRP1")
set_list$GO_amyloid_clearance_noAPP <-
  setdiff(set_list$GO_amyloid_clearance, "APP")

print(sapply(set_list, length))
cat("\nof the 43-gene GO term, detected anywhere in the RNA:",
    sum(set_list$GO_amyloid_clearance %in% rownames(pb_clust)),
    "\n(the protein data detected 11)\n")

tidy_cam <- function(r, type, contrast_name) {
  if (is.null(r) || !nrow(r)) return(NULL)
  fdr <- if ("FDR" %in% names(r)) r$FDR else p.adjust(r$PValue, method = "BH")
  cor <- if ("Correlation" %in% names(r)) r$Correlation else NA_real_
  data.frame(cell_type   = type,
             contrast    = contrast_name,
             gene_set    = rownames(r),
             NGenes      = r$NGenes,
             Correlation = cor,
             Direction   = as.character(r$Direction),
             PValue      = r$PValue,
             FDR         = fdr,
             stringsAsFactors = FALSE, row.names = NULL)
}

score_sets <- function(pb, meta, type, sets) {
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
  v <- voom(y, design)          # camera wants log-expression, not counts

  idx <- ids2indices(sets, rownames(v))
  idx <- idx[sapply(idx, length) >= 3]      # a set of 1-2 genes says nothing
  if (!length(idx)) return(NULL)

  cn <- colnames(design)
  out <- list()

  if (all(c("case_typeDSAD", "case_typeEOAD") %in% cn)) {
    cc <- makeContrasts(case_typeDSAD - case_typeEOAD, levels = design)
    out$a <- tidy_cam(camera(v, idx, design, contrast = cc,
                             inter.gene.cor = NA),
                      type, "DSAD_vs_EOAD")
  }
  if ("case_typeDSAD" %in% cn)
    out$b <- tidy_cam(camera(v, idx, design,
                             contrast = which(cn == "case_typeDSAD"),
                             inter.gene.cor = NA),
                      type, "DSAD_vs_HA")
  if ("case_typeEOAD" %in% cn)
    out$c <- tidy_cam(camera(v, idx, design,
                             contrast = which(cn == "case_typeEOAD"),
                             inter.gene.cor = NA),
                      type, "EOAD_vs_HA")

  out <- out[!sapply(out, is.null)]
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

cam_broad <- do.call(rbind, lapply(
  broad_summary$cell_type[broad_summary$testable],
  function(k) score_sets(pb_broad, meta_broad, k, set_list)))
rownames(cam_broad) <- NULL

write.csv(cam_broad, file.path(GS_OUT, "camera_broad.csv"), row.names = FALSE)

cat(sprintf("\n=== significant rows: %d of %d (%.0f%%) ===\n",
            sum(cam_broad$FDR < 0.05), nrow(cam_broad),
            100 * mean(cam_broad$FDR < 0.05)))

print(round(tapply(cam_broad$Correlation, cam_broad$gene_set, median,
                   na.rm = TRUE), 3))

print(table(cam_broad$cell_type, cam_broad$contrast))

sig <- subset(cam_broad, FDR < 0.05)
print(sig[order(sig$FDR), ], row.names = FALSE)

amy_sets <- c("Amyloid_clearance_protein", "Amyloid_clearance_noAPP",
              "GO_amyloid_clearance",      "GO_amyloid_clearance_noAPP")

wide <- function(d, col) {
  w <- reshape(d[, c("cell_type", "gene_set", col)], idvar = "cell_type",
               timevar = "gene_set", direction = "wide")
  names(w) <- sub(paste0("^", col, "\\."), "", names(w))
  w[order(w[[2]]), ]
}

for (cn in c("DSAD_vs_EOAD", "DSAD_vs_HA", "EOAD_vs_HA")) {
  d <- subset(cam_broad, gene_set %in% amy_sets & contrast == cn)
  if (!nrow(d)) next
  cat("\n--- ", cn, ": FDR ---\n", sep = "")
  print(wide(d, "FDR"), row.names = FALSE, digits = 3)
  cat("\n--- ", cn, ": genes actually tested ---\n", sep = "")
  print(wide(d, "NGenes"), row.names = FALSE)
  cat("\n--- ", cn, ": direction ---\n", sep = "")
  print(wide(d, "Direction"), row.names = FALSE)
}

four <- c("APOE", "APP", "CLU", "LRP1")
tested_in <- function(k)
  four %in% de_broad$gene[de_broad$cell_type == k &
                            de_broad$contrast == "DSAD_vs_EOAD"]
surv <- t(sapply(sort(unique(de_broad$cell_type)), tested_in))
colnames(surv) <- four
print(surv)

h <- subset(cam_broad, gene_set == "Hsa21_control" & contrast != "EOAD_vs_HA")
print(h[order(h$contrast, h$PValue), ], row.names = FALSE)

i <- subset(cam_broad, gene_set %in% c("IFN_receptors_Hsa21", "IFN_response") &
              contrast == "DSAD_vs_EOAD")
print(i[order(i$gene_set, i$PValue), ], row.names = FALSE)

png(file.path(GS_OUT, "fig7_geneset_scores_%d.png"), width = 13, height = 7, units = "in", res = 150)
for (cn in c("DSAD_vs_EOAD", "DSAD_vs_HA", "EOAD_vs_HA")) {
  dd <- subset(cam_broad, contrast == cn)
  if (!nrow(dd)) next
  dd$signed <- -log10(dd$PValue) * ifelse(dd$Direction == "Up", 1, -1)
  p <- ggplot(dd, aes(gene_set, cell_type, fill = signed)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    scale_fill_gradient2(low = "#1B7837", mid = "white", high = "#C5219B",
                         midpoint = 0, name = "signed -log10 p") +
    labs(title = paste0("Gene set scores - ", sub("_", " ", cn)),
         subtitle = "* = FDR < 0.05 within that cell type", x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  if (any(dd$FDR < 0.05))
    p <- p + geom_text(data = subset(dd, FDR < 0.05), label = "*",
                       size = 7, vjust = 0.75)
  print(p)
}
dev.off()

cam_clust <- do.call(rbind, lapply(
  cluster_summary$cell_type[cluster_summary$testable],
  function(k) score_sets(pb_clust, meta_clust, k, set_list)))
rownames(cam_clust) <- NULL
write.csv(cam_clust, file.path(GS_OUT, "camera_cluster.csv"), row.names = FALSE)

cc <- subset(cam_clust, contrast == "DSAD_vs_EOAD" & FDR < 0.05)
if (nrow(cc)) print(cc[order(cc$FDR), ], row.names = FALSE)

ca <- subset(cam_clust, gene_set %in% amy_sets & contrast == "DSAD_vs_EOAD")
print(ca[order(ca$gene_set, ca$PValue), ], row.names = FALSE)

# --------------------------------------------------------------------------
# 09  CAA and ARIA gene sets with provenance
# --------------------------------------------------------------------------
# Sets built from the literature, each gene carrying its source and evidence tier.
# COL4A1, COL4A2 and NOTCH3 are the negative control, frozen before testing.

library(edgeR)
library(limma)
library(ggplot2)

A_OUT2 <- file.path(DE, "caa_aria")
dir.create(A_OUT2, showWarnings = FALSE)

stopifnot(exists("pb_broad"), exists("meta_broad"),
          exists("MIN_NUCLEI"), exists("de_broad"))

# Curated CAA and ARIA gene sets, with the evidence and source for each gene
caa <- read.csv("config/caa_aria_gene_sets.csv", stringsAsFactors = FALSE,
                strip.white = TRUE)

PRIORITY <- c("aria_gwas", "aria_brain", "trem2_liver", "aria_vascular",
              "aria_micro", "aria_redist", "caa_ab", "caa_nonab",
              "miyoshi_m11", "mimic")
caa$rank <- match(caa$set, PRIORITY)
prim <- caa[order(caa$gene, caa$rank), ]
prim <- prim[!duplicated(prim$gene), c("gene", "set")]
names(prim)[2] <- "primary"
caa <- merge(caa, prim, by = "gene", all.x = TRUE)

tiers <- read.csv("config/caa_aria_tiers.csv", stringsAsFactors = FALSE,
                  strip.white = TRUE)

excluded <- read.csv("config/caa_aria_excluded.csv", stringsAsFactors = FALSE,
                     strip.white = TRUE)

panelapp_green <- c("APP", "CST3", "ITM2B", "PRNP", "PSEN1", "TTR")
panelapp_amber <- c("PSEN2")
caa$panelapp <- ifelse(caa$gene %in% panelapp_green, "green",
                ifelse(caa$gene %in% panelapp_amber, "amber", "not on panel"))

print(table(set = caa$set))
print(merge(tiers, data.frame(set = names(table(caa$set)),
                              n = as.integer(table(caa$set))), by = "set"),
      row.names = FALSE)
print(caa[order(caa$rank, caa$gene), c("gene", "set", "panelapp", "source")],
      row.names = FALSE)

print(excluded, row.names = FALSE)

mono <- unique(caa$gene[caa$set %in% c("caa_ab", "caa_nonab")])
cat(sprintf("our monogenic CAA genes: %s\n", paste(sort(mono), collapse = ", ")))
cat(sprintf("green on the panel:      %s\n",
            paste(sort(intersect(mono, panelapp_green)), collapse = ", ")))
cat(sprintf("amber on the panel:      %s\n",
            paste(sort(intersect(mono, panelapp_amber)), collapse = ", ")))
cat(sprintf("in Banerjee but NOT on the panel: %s\n",
            paste(sort(setdiff(mono, c(panelapp_green, panelapp_amber))),
                  collapse = ", ")))

gset <- function(x) unique(caa$gene[caa$set %in% x])
sets <- list(aria_gwas      = gset("aria_gwas"),
             aria_micro     = gset("aria_micro"),
             aria_redist    = gset("aria_redist"),
             aria_vascular  = gset("aria_vascular"),
             aria_all       = gset(c("aria_gwas", "aria_micro",
                                     "aria_redist", "aria_vascular")),
             aria_brain     = gset("aria_brain"),
             trem2_liver    = gset("trem2_liver"),
             caa_ab         = gset("caa_ab"),
             caa_nonab      = gset("caa_nonab"),
             caa_all        = gset(c("caa_ab", "caa_nonab")),
             miyoshi_m11    = gset("miyoshi_m11"),
             mimic          = gset("mimic"))

det <- data.frame(set = names(sets),
                  n = vapply(sets, length, integer(1)),
                  detected = vapply(sets, function(g)
                    sum(g %in% rownames(pb_broad)), integer(1)),
                  stringsAsFactors = FALSE)
det$missing <- vapply(sets, function(g)
  paste(setdiff(g, rownames(pb_broad)), collapse = ", "), character(1))

print(det, row.names = FALSE)

g_all <- unique(caa$gene)
res30 <- subset(de_broad, gene %in% g_all)

if (nrow(res30)) {
  res30$set <- prim$primary[match(res30$gene, prim$gene)]
  d1 <- subset(res30, contrast == "DSAD_vs_EOAD",
               select = c(gene, set, cell_type, logFC, PValue, FDR))
  d1 <- d1[order(d1$PValue), ]
  print(head(d1, 30), row.names = FALSE, digits = 3)
  cat(sprintf("\nreaching FDR < 0.05: %d of %d gene-cell-type pairs\n",
              sum(d1$FDR < 0.05), nrow(d1)))
  cat(sprintf("reaching p < 0.05 unadjusted: %d\n", sum(d1$PValue < 0.05)))

  for (cn in c("DSAD_vs_HA", "EOAD_vs_HA")) {
    dd <- subset(res30, contrast == cn)
    if (!nrow(dd)) next
    cat(sprintf("\n=== %s: pairs at p < 0.05 ===\n\n", cn))
    dp <- subset(dd, PValue < 0.05,
                 select = c(gene, set, cell_type, logFC, PValue, FDR))
    if (nrow(dp)) print(dp[order(dp$PValue), ], row.names = FALSE, digits = 3)
  }
}

design_for <- function(m) {
  for (f in list(~ case_type + age_at_death + pmi + sex,
                 ~ case_type + age_at_death + pmi,
                 ~ case_type)) {
    d <- try(model.matrix(f, data = m), silent = TRUE)
    if (inherits(d, "try-error")) next
    if (qr(d)$rank == ncol(d) && nrow(d) - ncol(d) >= 3) return(d)
  }
  NULL
}

fry_one <- function(type) {
  m <- meta_broad[meta_broad$cell_type == type &
                  meta_broad$n_nuclei >= MIN_NUCLEI, ]
  m$case_type <- droplevels(m$case_type)
  pg <- table(m$case_type)
  if (length(pg) < 3 || min(pg) < 3) return(NULL)
  design <- design_for(m); if (is.null(design)) return(NULL)

  y <- DGEList(counts = pb_broad[, m$sample_id, drop = FALSE], group = m$case_type)
  y <- y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  v <- voom(y, design)

  cn  <- colnames(design)
  ctr <- rep(0, ncol(design))
  ctr[grep("case_typeDSAD", cn, fixed = TRUE)] <-  1
  ctr[grep("case_typeEOAD", cn, fixed = TRUE)] <- -1

  idx <- lapply(sets, function(g) which(rownames(v) %in% g))
  idx <- idx[vapply(idx, length, integer(1)) >= 2]
  if (!length(idx)) return(NULL)

  r <- fry(v, index = idx, design = design, contrast = ctr)
  data.frame(cell_type = type, set = rownames(r), n_genes = r$NGenes,
             direction = r$Direction, PValue = r$PValue.Mixed,
             FDR = r$FDR.Mixed, stringsAsFactors = FALSE)
}

if (!exists("fry30")) {
  fry30 <- do.call(rbind, lapply(unique(meta_broad$cell_type), function(k) {
    r <- suppressMessages(try(fry_one(k), silent = TRUE))
    if (inherits(r, "try-error") || is.null(r)) return(NULL)
    r
  }))
}

if (!is.null(fry30) && nrow(fry30)) {
  fry30$FDR_all <- p.adjust(fry30$PValue, "BH")
  f1 <- fry30[order(fry30$PValue), ]
  print(head(f1[, c("cell_type", "set", "n_genes", "direction",
                    "PValue", "FDR_all")], 25), row.names = FALSE, digits = 3)
  cat(sprintf("\nsets at FDR < 0.05 across all tests: %d of %d\n",
              sum(f1$FDR_all < 0.05), nrow(f1)))
}

if (!is.null(fry30) && nrow(fry30)) {
  cmp30 <- reshape(subset(fry30, set %in% c("caa_all", "mimic"),
                          select = c(cell_type, set, PValue)),
                   idvar = "cell_type", timevar = "set", direction = "wide")
  names(cmp30) <- sub("PValue.", "p_", names(cmp30))
  print(cmp30, row.names = FALSE, digits = 3)
}

d1b <- subset(de_broad, contrast == "DSAD_vs_EOAD" & gene %in% g_all)
if (nrow(d1b)) {
  d1b$set <- prim$primary[match(d1b$gene, prim$gene)]
  d1b$grp <- ifelse(d1b$set == "mimic", "mimic", "CAA or ARIA")
  print(do.call(rbind, lapply(split(d1b, d1b$grp), function(x)
    data.frame(group = x$grp[1], pairs = nrow(x),
               median_abs_lfc = round(median(abs(x$logFC)), 3),
               p_under_05 = sum(x$PValue < 0.05),
               stringsAsFactors = FALSE))), row.names = FALSE)
  if (length(unique(d1b$grp)) == 2) {
    wt30 <- wilcox.test(abs(logFC) ~ grp, data = d1b)
    cat(sprintf("\nWilcoxon on |logFC|: p = %.3f\n", wt30$p.value))
  }
}

t2 <- subset(de_broad, gene == "TREM2")
if (nrow(t2)) {
  print(t2[order(t2$contrast, t2$PValue),
           c("gene", "cell_type", "contrast", "logFC", "PValue", "FDR")],
        row.names = FALSE, digits = 3)
  mt <- subset(t2, cell_type == "Micro")
  if (nrow(mt)) {
    print(mt[, c("contrast", "logFC", "PValue", "FDR")],
          row.names = FALSE, digits = 3)
  }
} else {
}

pd <- subset(de_broad, contrast == "DSAD_vs_EOAD" & gene %in% g_all)
if (nrow(pd)) {
  pd$set <- prim$primary[match(pd$gene, prim$gene)]
  pd$lab <- factor(pd$set,
                   levels = c("aria_gwas", "aria_brain", "trem2_liver",
                              "aria_vascular", "aria_micro", "aria_redist",
                              "caa_ab", "caa_nonab", "miyoshi_m11", "mimic"),
                   labels = c("ARIA GWAS (measured)", "ARIA brain model (Taylor)",
                              "TREM2 chain (from liver)", "ARIA: vascular integrity",
                              "ARIA: microglial reactivity", "ARIA: amyloid redistribution",
                              "monogenic CAA, amyloid beta",
                              "monogenic CAA, other protein",
                              "DSAD glial module M11 (Miyoshi)", "mimics (control)"))
  p7 <- ggplot(pd, aes(logFC, gene, colour = PValue < 0.05)) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4) +
    geom_point(size = 2, alpha = 0.85) +
    facet_grid(lab ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#E0463C"),
                        labels = c("not significant", "p < 0.05"), name = NULL) +
    labs(x = expression("log"[2]*" fold change, DSAD vs EOAD"), y = NULL,
         title = "CAA and ARIA genes across cell types",
         subtitle = "one point per cell type · bottom panel is the negative control") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9, colour = "grey30"),
          strip.text.y = element_text(angle = 0, face = "bold", size = 8),
          legend.position = "top", legend.justification = "left",
          panel.grid.major.y = element_line(linewidth = 0.2))

  ggsave(file.path(A_OUT2, "fig20_caa_aria.png"), p7, width = 8.5, height = 8, dpi = 200)
  pdf(file.path(A_OUT2, "fig20_caa_aria.pdf"), width = 8.5, height = 8)
  print(p7); dev.off()
}

write.csv(caa,      file.path(A_OUT2, "gene_table_with_sources.csv"), row.names = FALSE)
write.csv(excluded, file.path(A_OUT2, "excluded_genes.csv"), row.names = FALSE)
write.csv(det,      file.path(A_OUT2, "detection.csv"), row.names = FALSE)
if (exists("d1") && nrow(d1))
  write.csv(d1, file.path(A_OUT2, "per_gene_DSAD_vs_EOAD.csv"), row.names = FALSE)
if (!is.null(fry30) && nrow(fry30))
  write.csv(fry30, file.path(A_OUT2, "fry_set_tests.csv"), row.names = FALSE)
cat("\nwritten to", A_OUT2, "\n")

# --------------------------------------------------------------------------
# 10  Competitive gene set tests (camera)
# --------------------------------------------------------------------------
# camera: did the set change more than other genes? inter.gene.cor is estimated
# rather than assumed.

MIN_DF_S <- 3

LADDER_S <- list(
  "case_type + age + pmi + sex" = c("age_at_death", "pmi", "sex"),
  "case_type + age + pmi"       = c("age_at_death", "pmi"),
  "case_type + age"             = c("age_at_death"),
  "case_type"                   = character(0))

mm_s <- function(terms, extra, m)
  model.matrix(as.formula(paste("~", paste(c("case_type", terms, extra),
                                           collapse = " + "))), data = m)

ok_design <- function(m, terms, extra = NULL) {
  d <- try(mm_s(terms, extra, m), silent = TRUE)
  if (inherits(d, "try-error")) return(NULL)
  if (qr(d)$rank < ncol(d) || nrow(d) - ncol(d) < MIN_DF_S) return(NULL)
  d
}

stopifnot(exists("pb_broad"), exists("meta_broad"), exists("sets"),
          exists("LADDER_S"), exists("ok_design"), exists("MIN_NUCLEI"))

CP_OUT <- file.path(DE, "competitive_sets")
dir.create(CP_OUT, recursive = TRUE, showWarnings = FALSE)

fit_all <- function(type, md = meta_broad) {
  m <- md[md$cell_type == type & md$n_nuclei >= MIN_NUCLEI, ]
  if (!nrow(m)) return(NULL)
  m$case_type <- droplevels(m$case_type)
  tb <- table(m$case_type)
  if (length(tb) < 3 || min(tb) < 3) return(NULL)

  tsel <- NULL; tname <- NA_character_
  for (nm in names(LADDER_S))
    if (!is.null(ok_design(m, LADDER_S[[nm]], NULL))) {
      tsel <- LADDER_S[[nm]]; tname <- nm; break
    }
  if (is.null(tsel)) return(NULL)
  d <- ok_design(m, tsel, NULL); if (is.null(d)) return(NULL)

  y <- DGEList(counts = pb_broad[, m$sample_id, drop = FALSE],
               group = m$case_type)
  y <- y[filterByExpr(y, design = d), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  v <- voom(y, d)
  cn  <- colnames(d)
  ctr <- rep(0, ncol(d))
  ctr[grep("case_typeDSAD", cn, fixed = TRUE)] <-  1
  ctr[grep("case_typeEOAD", cn, fixed = TRUE)] <- -1
  list(v = v, design = d, contrast = ctr, donors = nrow(m),
       covariates = tname, n_genes = nrow(v))
}

ct_list <- sort(unique(meta_broad$cell_type))
fits <- setNames(lapply(ct_list, function(k)
  suppressWarnings(suppressMessages(fit_all(k)))), ct_list)
fits <- fits[!vapply(fits, is.null, logical(1))]

cat(sprintf("\nfits built for %d cell types\n\n", length(fits)))
print(data.frame(cell_type = names(fits),
                 donors    = vapply(fits, function(f) f$donors, integer(1)),
                 genes     = vapply(fits, function(f) f$n_genes, integer(1)),
                 covariates = vapply(fits, function(f) f$covariates,
                                     character(1)),
                 stringsAsFactors = FALSE), row.names = FALSE)

INTER_GENE_COR <- 0.01

both_tests <- function(fit, lst, type) {
  idx <- lapply(lst, function(g) which(rownames(fit$v) %in% g))
  idx <- idx[vapply(idx, length, integer(1)) >= 2]
  if (!length(idx)) return(NULL)

  fr <- fry(fit$v, index = idx, design = fit$design, contrast = fit$contrast)
  cm <- camera(fit$v, index = idx, design = fit$design,
               contrast = fit$contrast, inter.gene.cor = INTER_GENE_COR)
  ce <- camera(fit$v, index = idx, design = fit$design,
               contrast = fit$contrast, inter.gene.cor = NA)

  s <- rownames(fr)
  data.frame(cell_type       = type,
             set             = s,
             n_genes         = fr$NGenes,
             direction       = fr$Direction,
             fry_p           = signif(fr$PValue.Mixed[match(s, rownames(fr))], 3),
             camera_p        = signif(cm$PValue[match(s, rownames(cm))], 3),
             camera_FDR      = signif(cm$FDR[match(s, rownames(cm))], 3),
             camera_p_estcor = signif(ce$PValue[match(s, rownames(ce))], 3),
             stringsAsFactors = FALSE)
}

cmp_sets <- do.call(rbind, lapply(names(fits), function(k)
  suppressWarnings(both_tests(fits[[k]], sets, k))))

if (!is.null(cmp_sets)) {
  cmp_sets$fry_sig    <- cmp_sets$fry_p    < 0.05
  cmp_sets$camera_sig <- cmp_sets$camera_p < 0.05

  print(cmp_sets[order(cmp_sets$camera_p),
                 c("cell_type", "set", "n_genes", "direction",
                   "fry_p", "camera_p", "camera_FDR")], row.names = FALSE)

  print(data.frame(
    test = c("fry (self-contained)", "camera (competitive)"),
    n_p_under_05 = c(sum(cmp_sets$fry_sig, na.rm = TRUE),
                     sum(cmp_sets$camera_sig, na.rm = TRUE)),
    n_tested = nrow(cmp_sets),
    stringsAsFactors = FALSE), row.names = FALSE)

  lost <- cmp_sets[cmp_sets$fry_sig & !cmp_sets$camera_sig, ]
  if (nrow(lost)) {
    print(lost[, c("cell_type", "set", "n_genes", "fry_p", "camera_p")],
          row.names = FALSE)
  }

  held <- cmp_sets[cmp_sets$camera_sig, ]
  if (nrow(held)) {
    print(held[order(held$camera_p),
               c("cell_type", "set", "n_genes", "direction",
                 "camera_p", "camera_FDR")], row.names = FALSE)
  } else {
  }
  write.csv(cmp_sets, file.path(CP_OUT, "self_vs_competitive.csv"),
            row.names = FALSE)
}

KEY <- intersect(c("caa_all", "caa_ab", "caa_nonab", "aria_all",
                   "aria_brain", "mimic"), names(sets))

if (!is.null(cmp_sets) && length(KEY) >= 2) {
  k <- cmp_sets[cmp_sets$set %in% KEY, ]
  w <- reshape(k[, c("cell_type", "set", "camera_p")],
               idvar = "cell_type", timevar = "set", direction = "wide")
  names(w) <- sub("^camera_p\\.", "", names(w))
  print(w, row.names = FALSE)

  write.csv(w, file.path(CP_OUT, "caa_vs_mimic_competitive.csv"),
            row.names = FALSE)
}

TIER_ORDER <- c("aria_gwas", "aria_brain", "aria_micro", "aria_redist",
                "trem2_liver", "mimic")
TIER_RANK  <- c(aria_gwas = 1, aria_brain = 2, aria_micro = 3,
                aria_redist = 3, trem2_liver = 4, mimic = 5)

if (!is.null(cmp_sets)) {
  t2 <- cmp_sets[cmp_sets$set %in% TIER_ORDER, ]
  if (nrow(t2)) {
    t2$tier <- TIER_RANK[t2$set]
    agg <- aggregate(cbind(camera_p, fry_p) ~ set + tier, data = t2,
                     FUN = function(x) signif(median(x, na.rm = TRUE), 3))
    print(agg[order(agg$tier), ], row.names = FALSE)

    if (length(unique(t2$tier)) >= 3) {
      ct <- suppressWarnings(cor.test(t2$tier, -log10(t2$camera_p),
                                      method = "spearman"))
      cat(sprintf("\nSpearman tier vs -log10(competitive p): rho = %.3f, p = %.3f\n",
                  as.numeric(ct$estimate), ct$p.value))
    }
    write.csv(t2, file.path(CP_OUT, "tier_vs_effect.csv"), row.names = FALSE)
  }
}

if (!requireNamespace("fgsea", quietly = TRUE)) {
  cat('  BiocManager::install("fgsea")\n')
} else if (exists("de_broad")) {
  library(fgsea)

  dd <- subset(de_broad, contrast == "DSAD_vs_EOAD")
  fg <- do.call(rbind, lapply(sort(unique(dd$cell_type)), function(k) {
    d <- dd[dd$cell_type == k, ]
    d <- d[!is.na(d$logFC) & !is.na(d$F) & !is.na(d$PValue), ]
    if (nrow(d) < 500) return(NULL)
    st <- sign(d$logFC) * sqrt(pmax(d$F, 0))
    st <- st[!duplicated(d$gene)]
    names(st) <- d$gene[!duplicated(d$gene)]
    st <- sort(st[is.finite(st)], decreasing = TRUE)

    set.seed(1)   # fgsea uses random permutations
    r <- try(suppressWarnings(fgsea::fgseaMultilevel(
      pathways = sets, stats = st, minSize = 3, maxSize = 500, nproc = 1)),
      silent = TRUE)
    if (inherits(r, "try-error") || !nrow(r)) return(NULL)
    data.frame(cell_type = k, set = r$pathway, size = r$size,
               NES = round(r$NES, 3), pval = signif(r$pval, 3),
               padj = signif(r$padj, 3), stringsAsFactors = FALSE)
  }))

  if (!is.null(fg)) {
    print(fg[order(fg$pval), ], row.names = FALSE)

    if (!is.null(cmp_sets)) {
      mm <- merge(cmp_sets[, c("cell_type", "set", "fry_p", "camera_p")],
                  fg[, c("cell_type", "set", "NES", "pval")],
                  by = c("cell_type", "set"))
      if (nrow(mm) >= 6) {
        cc <- suppressWarnings(cor(-log10(mm$camera_p), -log10(mm$pval),
                                   method = "spearman",
                                   use = "complete.obs"))
        cat(sprintf("\ncamera vs fgsea agreement: Spearman rho = %.3f over %d set-cell-type pairs\n",
                    cc, nrow(mm)))
        write.csv(mm, file.path(CP_OUT, "camera_vs_fgsea.csv"),
                  row.names = FALSE)
      }
    }
    write.csv(fg, file.path(CP_OUT, "fgsea_preranked.csv"), row.names = FALSE)
  }
}

cat("\nwritten to", CP_OUT, "\n")

# --------------------------------------------------------------------------
# 11  Why the two diseases differ more than either differs from ageing
# --------------------------------------------------------------------------
# Tests whether healthy ageing sits between the two diseases, which is why the
# disease-vs-disease contrast yields more genes than either disease vs ageing.

library(ggplot2)

O_OUT <- file.path(DE, "opposite_directions")
dir.create(O_OUT, showWarnings = FALSE)

w <- reshape(de_broad[, c("gene", "cell_type", "contrast", "logFC", "PValue", "FDR")],
             idvar = c("gene", "cell_type"), timevar = "contrast",
             direction = "wide")
names(w) <- sub("^logFC\\.",  "lfc_", names(w))
names(w) <- sub("^PValue\\.", "p_",   names(w))
names(w) <- sub("^FDR\\.",    "fdr_", names(w))

need <- c("lfc_DSAD_vs_EOAD", "lfc_DSAD_vs_HA", "lfc_EOAD_vs_HA")
stopifnot(all(need %in% names(w)))
w <- w[complete.cases(w[, need]), ]

resid <- with(w, lfc_DSAD_vs_EOAD - (lfc_DSAD_vs_HA - lfc_EOAD_vs_HA))
cat(sprintf("\ncontrast consistency check, max |residual| = %.2e\n", max(abs(resid))))

w$ha_between <- sign(w$lfc_DSAD_vs_HA) != sign(w$lfc_EOAD_vs_HA)
w$hit        <- w$fdr_DSAD_vs_EOAD < 0.05

tb <- table(significant = ifelse(w$hit, "the 109", "all others"),
            ha_between  = ifelse(w$ha_between, "HA between", "HA outside"))
print(tb)

pct <- round(100 * prop.table(tb, 1)[, "HA between"], 1)
cat(sprintf("\nHA between: %.1f%% of the significant genes, %.1f%% of the rest\n",
            pct["the 109"], pct["all others"]))

ft <- fisher.test(tb)
cat(sprintf("Fisher exact p = %.3g, odds ratio = %.2f\n", ft$p.value, ft$estimate))
write.csv(data.frame(group = rownames(tb),
                     ha_between = tb[, "HA between"],
                     ha_outside = tb[, "HA outside"],
                     fisher_p = ft$p.value, odds_ratio = unname(ft$estimate)),
          file.path(O_OUT, "ha_between_test.csv"), row.names = FALSE)

h <- subset(w, hit)
hits <- h          # the ambient and bulk sections below refer to this name
h$share_dsad <- abs(h$lfc_DSAD_vs_HA) /
                (abs(h$lfc_DSAD_vs_HA) + abs(h$lfc_EOAD_vs_HA))

cat(sprintf("n = %d gene x cell-type pairs, %d distinct genes\n",
            nrow(h), length(unique(h$gene))))
cat(sprintf("HA between the two diseases: %d (%.0f%%)\n",
            sum(h$ha_between), 100 * mean(h$ha_between)))
cat(sprintf("median share of the gap contributed by DSAD: %.2f\n",
            median(h$share_dsad)))
print(aggregate(cbind(n = hit, ha_between = ha_between) ~ cell_type, h, sum),
      row.names = FALSE)

cors <- do.call(rbind, lapply(split(w, w$cell_type), function(x) {
  ct <- cor.test(x$lfc_DSAD_vs_HA, x$lfc_EOAD_vs_HA)
  xs <- subset(x, hit)
  data.frame(cell_type = x$cell_type[1],
             genes     = nrow(x),
             r_all     = round(unname(ct$estimate), 3),
             p_all     = ct$p.value,
             n_hits    = nrow(xs),
             r_hits    = if (nrow(xs) > 3)
                           round(cor(xs$lfc_DSAD_vs_HA, xs$lfc_EOAD_vs_HA), 3)
                         else NA_real_,
             pct_between = round(100 * mean(x$ha_between), 1),
             stringsAsFactors = FALSE)
}))
print(cors[order(cors$r_all), ], row.names = FALSE, digits = 3)

pl <- w[sample(nrow(w)), ]          # shuffle so hits are not hidden under grey
lim <- quantile(abs(c(pl$lfc_DSAD_vs_HA, pl$lfc_EOAD_vs_HA)), 0.999)

p_sc <- ggplot(pl, aes(lfc_DSAD_vs_HA, lfc_EOAD_vs_HA)) +
  annotate("rect", xmin = -lim, xmax = 0, ymin = 0,    ymax = lim,
           fill = "#1F4E79", alpha = 0.06) +
  annotate("rect", xmin = 0,    xmax = lim, ymin = -lim, ymax = 0,
           fill = "#1F4E79", alpha = 0.06) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(data = subset(pl, !hit), colour = "grey82", size = 0.4, alpha = 0.5) +
  geom_point(data = subset(pl,  hit), colour = "#C5219B", size = 1.6) +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  facet_wrap(~ cell_type, ncol = 5) +
  labs(x = expression(log[2]~"fold change, DSAD vs healthy ageing"),
       y = expression(log[2]~"fold change, EOAD vs healthy ageing"),
       title = "Healthy ageing sits between the two diseases",
       subtitle = paste("pink = significant for DSAD vs EOAD · shaded quadrants =",
                        "the diseases moved in opposite directions from healthy ageing")) +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        strip.text = element_text(face = "bold", size = 9),
        panel.grid.minor = element_blank())

ggsave(file.path(O_OUT, "fig12_opposite_directions.pdf"), p_sc,
       width = 13, height = 6)
ggsave(file.path(O_OUT, "fig12_opposite_directions.png"), p_sc,
       width = 13, height = 6, dpi = 200)

write.csv(cors, file.path(O_OUT, "contrast_correlations.csv"), row.names = FALSE)
write.csv(h[order(h$fdr_DSAD_vs_EOAD),
            c("gene","cell_type","lfc_DSAD_vs_EOAD","lfc_DSAD_vs_HA",
              "lfc_EOAD_vs_HA","ha_between","share_dsad","fdr_DSAD_vs_EOAD")],
          file.path(O_OUT, "significant_genes_three_contrasts.csv"), row.names = FALSE)
cat("\nwritten to", O_OUT, "\n")

