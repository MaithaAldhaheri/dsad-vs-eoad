# --------------------------------------------------------------------------
# 15  Bulk RNA-seq cross-check (E-MTAB-14179)
# --------------------------------------------------------------------------
# An independent bulk dataset, used only to check the direction of the mimic genes.

library(edgeR)
library(limma)
library(ggplot2)

# BULK is set in the download section above
B_OUT <- file.path(DE, "bulk_check")
dir.create(B_OUT, showWarnings = FALSE)

stopifnot(dir.exists(BULK))

cnt <- read.delim(file.path(BULK, "DSAD-ApoE125_readcounts.txt"),
                  skip = 1, quote = "", check.names = FALSE)
rownames(cnt) <- make.unique(as.character(cnt$Geneid))
chrom <- setNames(sub(";.*$", "", as.character(cnt$Chr)), rownames(cnt))
cnt <- as.matrix(cnt[, grepl("Aligned", colnames(cnt))])
colnames(cnt) <- sub("_Aligned.*$", "", colnames(cnt))
suppressWarnings(storage.mode(cnt) <- "numeric")

bad <- rowSums(is.na(cnt)) > 0
if (any(bad)) cat(sprintf("dropping %d malformed rows\n", sum(bad)))
cnt <- cnt[!bad, , drop = FALSE]

mr <- read.csv(file.path(BULK, "EMTAB14179_metadata.csv"), check.names = FALSE)
bm <- data.frame(
  sample_name = gsub(" ", "_", mr$`Source Name`),
  age         = as.numeric(mr$`Characteristics[age]`),
  region      = ifelse(mr$`Characteristics[organism part]` == "prefrontal cortex",
                       "PC", "Cer"),
  sex         = mr$`Characteristics[sex]`,
  braak       = mr$Braak,
  pmi         = mr$PMI,
  site        = mr$ADRC,
  R_number    = sub("^(R[0-9]+).*$", "\\1", mr$`Comment[SUBMITTED_FILE_NAME]`),
  disease     = c("normal" = "CTL",
                  "Alzheimer's disease" = "AD",
                  "Down syndrome with Alzheimer's disease" = "DSAD")[
                    mr$`Characteristics[disease]`],
  stringsAsFactors = FALSE)

fix <- c(CTL_2_Cbl = "R54_2", DSAD_21_Ctx = "R115_2", sAD_9_Cbl = "R61_2")
bm$R_number[bm$sample_name %in% names(fix)] <- fix[bm$sample_name[bm$sample_name %in% names(fix)]]

bm$donor <- sub("_(Cbl|Ctx)$", "", bm$sample_name)
bm$grp   <- paste(bm$disease, bm$region, sep = "_")
bm <- unique(bm)
miss <- setdiff(colnames(cnt), bm$R_number)
if (length(miss)) {
  cat("count columns with no metadata row:\n"); print(miss)
  stop("join failed -- see the ids above")
}
bm <- bm[match(colnames(cnt), bm$R_number), ]
stopifnot(identical(colnames(cnt), bm$R_number))

print(table(disease = bm$disease, region = bm$region))
print(table(disease = bm$disease, site = bm$site))
cat(sprintf("\ndonors with both regions: %d of %d\n",
            sum(table(bm$donor) == 2), length(unique(bm$donor))))

ann_f <- file.path(BULK, "gene_annotation.rds")
if (!file.exists(ann_f)) stop("gene_annotation.rds not found under ", BULK)
ann <- as.data.frame(readRDS(ann_f))

idc <- intersect(c("ensembl_gene_id", "gene_id", "ENSEMBL"), names(ann))[1]
syc <- intersect(c("external_gene_name", "hgnc_symbol", "symbol", "SYMBOL"),
                 names(ann))[1]
if (is.na(idc) || is.na(syc))
  stop("unexpected annotation columns: ", paste(names(ann), collapse = ", "))

ann <- ann[!duplicated(ann[[idc]]), ]
sym <- setNames(ann[[syc]], ann[[idc]])

cat(sprintf("\nannotation columns used: %s -> %s\n", idc, syc))
cat(sprintf("genes with a symbol: %d of %d\n",
            sum(!is.na(sym[rownames(cnt)]) & sym[rownames(cnt)] != ""), nrow(cnt)))
cat(sprintf("genes on chromosome 21: %d\n", sum(chrom[rownames(cnt)] == "21")))

y <- DGEList(counts = cnt, group = factor(bm$grp))
keep <- filterByExpr(y, group = bm$grp)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
cat(sprintf("genes kept: %d of %d\n", nrow(y), length(keep)))

design <- model.matrix(~ 0 + grp + sex, data = bm)
colnames(design) <- make.names(sub("^grp", "", colnames(design)))

v  <- voom(y, design)
dc <- duplicateCorrelation(v, design, block = bm$donor)
cat(sprintf("within-donor correlation: %.3f\n", dc$consensus))
v  <- voom(y, design, block = bm$donor, correlation = dc$consensus)
dc <- duplicateCorrelation(v, design, block = bm$donor)
fit <- lmFit(v, design, block = bm$donor, correlation = dc$consensus)

cm <- makeContrasts(
  DSAD_interaction = (DSAD_PC - DSAD_Cer) - (CTL_PC - CTL_Cer),
  AD_interaction   = (AD_PC   - AD_Cer)   - (CTL_PC - CTL_Cer),
  DSAD_vs_CTL_PC   = DSAD_PC - CTL_PC,
  AD_vs_CTL_PC     = AD_PC   - CTL_PC,
  DSAD_vs_AD_PC    = DSAD_PC - AD_PC,
  levels = design)
fit2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)

res <- do.call(rbind, lapply(colnames(cm), function(cn) {
  t <- topTable(fit2, coef = cn, number = Inf, sort.by = "none")
  data.frame(ensembl = rownames(v), symbol = unname(sym[rownames(v)]),
             contrast = cn, logFC = t$logFC, PValue = t$P.Value,
             FDR = t$adj.P.Val, aveExpr = fit2$Amean, stringsAsFactors = FALSE)
}))

print(table(res$contrast, res$FDR < 0.05))

# Kept under distinct names: `v`, `design` and `fit2` are reused by later
# sections, and the ARIA set tests below run on this same bulk fit.
bulk_v <- v; bulk_design <- design; bulk_cm <- cm; bulk_fit <- fit2
bulk_res <- res
bulk_sym <- unname(sym[rownames(v)]); bulk_sym[is.na(bulk_sym)] <- ""

look <- function(genes, label) {
  r <- subset(res, symbol %in% genes &
                   contrast %in% c("DSAD_interaction", "DSAD_vs_CTL_PC"))
  if (!nrow(r)) { cat("\n", label, ": none detected\n", sep = ""); return(invisible()) }
  w <- reshape(r[, c("symbol", "contrast", "logFC", "PValue", "FDR")],
               idvar = "symbol", timevar = "contrast", direction = "wide")
  cat("\n=== ", label, " ===\n", sep = "")
  print(w, row.names = FALSE, digits = 3)
}

look(c("APP"), "APP (positive control: expect main effect, no interaction)")

look(c("MARCH1", "MARCHF1", "ADAMTS1"), "our two leave-one-out survivors")

look(c("APOE", "CLU", "LRP1"), "APOE and amyloid clearance partners")

idx <- list()

c21 <- rownames(v)[chrom[rownames(v)] %in% c("21", "chr21")]
if (length(c21) > 10) idx$chr21 <- c21
cat(sprintf("\nchr21 genes passing the expression filter: %d\n", length(c21)))

if (exists("hits")) {
  vg <- unique(hits$gene[hits$cell_type %in%
                         c("Pericytes", "Endothelial", "Fibroblasts", "Smooth.musc")])
  m <- rownames(v)[sym[rownames(v)] %in% vg]
  if (length(m) > 3) idx$our_vascular <- m
  cat(sprintf("\nour vascular genes detected in bulk: %d of %d\n", length(m), length(vg)))
}

vm <- c("CLDN5","FLT1","PECAM1","VWF","CDH5","SLC2A1","PDGFRB","RGS5",
        "KCNJ8","NOTCH3","ACTA2","MYH11","TAGLN","DES","MYL9")
m <- rownames(v)[sym[rownames(v)] %in% vm]
if (length(m) > 3) idx$vascular_markers <- m
cat(sprintf("generic vascular markers detected: %d of %d\n", length(m), length(vm)))

if (length(idx)) {
  cam <- do.call(rbind, lapply(colnames(cm), function(cn) {
    z <- camera(v, idx, design, contrast = cm[, cn], inter.gene.cor = NA)
    z$set <- rownames(z); z$contrast <- cn; rownames(z) <- NULL
    z[, c("set", "contrast", "NGenes", "Direction", "PValue", "FDR")]
  }))
  print(cam[order(cam$set, cam$contrast), ], row.names = FALSE, digits = 3)
} else cat("\n(no gene sets built)\n")

pg <- c("APP", "APOE", "ADAMTS1", "MARCH1", "MARCHF1", "CLU")
pe <- rownames(v)[sym[rownames(v)] %in% pg]
if (length(pe)) {
  lc <- cpm(y, log = TRUE, prior.count = 1)[pe, , drop = FALSE]
  pd <- data.frame(
    gene    = rep(unname(sym[pe]), ncol(lc)),
    expr    = as.vector(lc),
    disease = rep(bm$disease, each = nrow(lc)),
    region  = rep(ifelse(bm$region == "PC", "prefrontal cortex", "cerebellum"),
                  each = nrow(lc)))
  pd$disease <- factor(pd$disease, levels = c("CTL", "AD", "DSAD"))

  p <- ggplot(pd, aes(disease, expr, colour = disease)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.55,
                 linewidth = 0.4, colour = "grey35") +
    geom_point(position = position_jitter(width = 0.12, seed = 1), size = 2) +
    facet_grid(gene ~ region, scales = "free_y") +
    scale_colour_manual(values = c(CTL = "grey40", AD = "#56B4E9", DSAD = "#E69F00"),
                        guide = "none") +
    labs(x = NULL, y = expression(log[2]~"CPM"),
         title = "Bulk RNA-seq: key genes by group and region",
         subtitle = "cerebellum acts as the within-donor control for site, age and Braak stage") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9, colour = "grey30"),
          strip.text = element_text(face = "bold", size = 9))

  ggsave(file.path(B_OUT, "fig15_bulk_key_genes.pdf"), p, width = 7,
         height = 2 + 1.5 * length(unique(pd$gene)))
  ggsave(file.path(B_OUT, "fig15_bulk_key_genes.png"), p, width = 7,
         height = 2 + 1.5 * length(unique(pd$gene)), dpi = 200)
}

write.csv(res, file.path(B_OUT, "bulk_results_all.csv"), row.names = FALSE)
write.csv(bm,  file.path(B_OUT, "bulk_cohort.csv"), row.names = FALSE)
cat("\nwritten to", B_OUT, "\n")

# --------------------------------------------------------------------------
# 16  Three contrasts and enrichment on the hit list
# --------------------------------------------------------------------------
# Gene counts for all three contrasts, and over-representation on the hit list
# before and after ambient filtering.

stopifnot(exists("de_broad"))

E_OUT <- file.path(DE, "enrichment")
dir.create(E_OUT, recursive = TRUE, showWarnings = FALSE)

sig <- subset(de_broad, FDR < 0.05)
tab <- table(cell_type = sig$cell_type, contrast = sig$contrast)

all_ct <- sort(unique(de_broad$cell_type))
wide <- matrix(0L, nrow = length(all_ct), ncol = 3,
               dimnames = list(all_ct,
                               c("DSAD_vs_EOAD", "DSAD_vs_HA", "EOAD_vs_HA")))
for (cn in colnames(wide))
  if (cn %in% colnames(tab))
    wide[rownames(tab), cn] <- as.integer(tab[, cn])

print(wide)
cat(sprintf("\ntotals:  DSAD vs EOAD %d   DSAD vs HA %d   EOAD vs HA %d\n",
            sum(wide[, 1]), sum(wide[, 2]), sum(wide[, 3])))

write.csv(data.frame(cell_type = rownames(wide), wide),
          file.path(E_OUT, "three_contrasts.csv"), row.names = FALSE)

get_msig <- function(coll, sub = NULL) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) return(NULL)
  f <- function(...) tryCatch(as.data.frame(msigdbr::msigdbr(...)),
                              error = function(e) NULL)
  d <- f(species = "Homo sapiens", collection = coll, subcollection = sub)
  if (is.null(d)) d <- f(species = "Homo sapiens", category = coll,
                         subcategory = sub)
  if (is.null(d)) d <- f(species = "Homo sapiens", collection = coll)
  if (is.null(d)) return(NULL)
  nm <- if ("gs_name" %in% names(d)) "gs_name" else names(d)[1]
  sy <- if ("gene_symbol" %in% names(d)) "gene_symbol" else
        if ("human_gene_symbol" %in% names(d)) "human_gene_symbol" else NA
  if (is.na(sy)) return(NULL)
  split(d[[sy]], d[[nm]])
}

GOBP <- get_msig("C5", "GO:BP")
HALL <- get_msig("H")

if (is.null(GOBP) && is.null(HALL)) {
  cat('  install.packages("msigdbr")\n')
} else {
  msig <- c(if (!is.null(GOBP)) GOBP, if (!is.null(HALL)) HALL)
  msig <- msig[vapply(msig, function(g) length(unique(g)), integer(1)) >= 10]
  msig <- msig[vapply(msig, function(g) length(unique(g)), integer(1)) <= 500]
  cat(sprintf("\n%d gene sets loaded (10-500 genes)\n", length(msig)))

  enrich <- function(query, background, sets = msig, min_hit = 3) {
    query <- unique(intersect(query, background))
    if (length(query) < 5) return(NULL)
    N <- length(background); n <- length(query)
    r <- do.call(rbind, lapply(names(sets), function(s) {
      g <- unique(intersect(sets[[s]], background))
      K <- length(g); if (K < 10) return(NULL)
      ov <- intersect(query, g); k <- length(ov)
      if (k < min_hit) return(NULL)
      data.frame(set = s, set_size = K, n_query = n, overlap = k,
                 expected = round(n * K / N, 2),
                 fold = round((k / n) / (K / N), 2),
                 PValue = phyper(k - 1, K, N - K, n, lower.tail = FALSE),
                 genes = paste(sort(ov), collapse = "/"),
                 stringsAsFactors = FALSE)
    }))
    if (is.null(r) || !nrow(r)) return(NULL)
    r$FDR <- p.adjust(r$PValue, "BH")
    r[order(r$PValue), ]
  }

  BG <- unique(subset(de_broad, contrast == "DSAD_vs_EOAD")$gene)
  cat(sprintf("background: %d genes tested in at least one cell type\n",
              length(BG)))

  hits109 <- unique(subset(de_broad, contrast == "DSAD_vs_EOAD" &
                             FDR < 0.05)$gene)
  cat(sprintf("query: %d distinct genes from the %d gene-cell-type pairs\n",
              length(hits109), nrow(subset(de_broad,
                contrast == "DSAD_vs_EOAD" & FDR < 0.05))))

  e_all <- enrich(hits109, BG)

  if (is.null(e_all)) {
  } else {
    print(head(e_all[, c("set", "set_size", "overlap", "expected", "fold",
                         "PValue", "FDR")], 20), row.names = FALSE)
    cat(sprintf("\n%d sets at FDR < 0.05\n", sum(e_all$FDR < 0.05)))
    write.csv(e_all, file.path(E_OUT, "enrichment_unfiltered.csv"),
              row.names = FALSE)
  }

  if (exists("keep2") && "gene" %in% names(keep2)) {
    clean <- unique(keep2$gene)
    flagged <- setdiff(hits109, clean)
    cat(sprintf("\nambient-clean genes: %d   flagged and removed: %d\n",
                length(clean), length(flagged)))

    e_cln <- enrich(clean, BG)

    if (is.null(e_cln)) {
    } else {
      print(head(e_cln[, c("set", "set_size", "overlap", "expected", "fold",
                           "PValue", "FDR")], 20), row.names = FALSE)
      cat(sprintf("\n%d sets at FDR < 0.05\n", sum(e_cln$FDR < 0.05)))
      write.csv(e_cln, file.path(E_OUT, "enrichment_ambient_filtered.csv"),
                row.names = FALSE)
    }

    if (!is.null(e_all) && !is.null(e_cln)) {
      a <- subset(e_all, FDR < 0.05)$set
      b <- subset(e_cln, FDR < 0.05)$set
      lost <- setdiff(a, b); held <- intersect(a, b); new <- setdiff(b, a)

      if (length(lost)) {
        print(head(subset(e_all, set %in% lost)[, c("set", "overlap",
                                                    "fold", "FDR")], 15),
              row.names = FALSE)
      } else cat("none\n")

      if (length(held))
        print(head(subset(e_cln, set %in% held)[, c("set", "overlap",
                                                    "fold", "FDR")], 15),
              row.names = FALSE)
      else cat("none -- nothing survives the filter\n")

      if (length(new))
        print(head(subset(e_cln, set %in% new)[, c("set", "overlap",
                                                   "fold", "FDR")], 15),
              row.names = FALSE)
      else cat("none\n")

    }

    if (length(flagged) >= 5) {
      e_flg <- enrich(flagged, BG)
      if (is.null(e_flg)) cat("nothing reaches the minimum overlap\n") else {
        print(head(e_flg[, c("set", "overlap", "fold", "PValue", "FDR")], 12),
              row.names = FALSE)
        write.csv(e_flg, file.path(E_OUT, "enrichment_flagged_only.csv"),
                  row.names = FALSE)
      }
    }
  } else {
  }

  per <- do.call(rbind, lapply(sort(unique(sig$cell_type)), function(k) {
    q  <- unique(subset(de_broad, contrast == "DSAD_vs_EOAD" &
                          FDR < 0.05 & cell_type == k)$gene)
    bg <- unique(subset(de_broad, contrast == "DSAD_vs_EOAD" &
                          cell_type == k)$gene)
    if (length(q) < 10) {
      cat(sprintf("\n%-12s %d genes -- too few, skipped\n", k, length(q)))
      return(NULL)
    }
    r <- enrich(q, bg)
    cat(sprintf("\n%-12s %d genes, background %d\n", k, length(q), length(bg)))
    if (is.null(r)) { cat("  nothing\n"); return(NULL) }
    print(head(r[, c("set", "overlap", "fold", "PValue", "FDR")], 5),
          row.names = FALSE)
    data.frame(cell_type = k, r[1:min(5, nrow(r)),
               c("set", "overlap", "fold", "PValue", "FDR")],
               stringsAsFactors = FALSE)
  }))
  if (!is.null(per))
    write.csv(per, file.path(E_OUT, "enrichment_per_cell_type.csv"),
              row.names = FALSE)
}

cat("\nwritten to", E_OUT, "\n")

