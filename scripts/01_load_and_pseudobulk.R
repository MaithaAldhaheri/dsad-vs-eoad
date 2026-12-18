# --------------------------------------------------------------------------
# 01  Data: Seurat object, donor mapping, donor-level QC
# --------------------------------------------------------------------------
# Loads the published Seurat object, maps GEO sample numbers to the donor IDs
# used in the paper, and checks that sequencing depth is not confounded with group.

rds <- file.path(GEO, "GSE284141_Farrell_seurat_object.rds")

auth <- SeuratObject::UpdateSeuratObject(readRDS(rds))

dim(auth)                   # 31,743 genes x 89,649 nuclei -- matches the paper
names(auth@assays)          # RNA (raw counts) and SCT
Reductions(auth)            # pca, umap

stopifnot(all(as.integer(sub(".*-", "", colnames(auth))) == auth$sample_number))

paper_id <- c(
  "1"="DSAD8",  "2"="EOAD2",  "3"="DSAD6",  "4"="DSAD4",
  "5"="HA2",    "6"="DSAD1",  "7"="HA1",    "8"="EOAD1",
  "9"="DSAD5", "10"="EOAD4", "11"="DSAD7", "12"="DSAD2",
  "13"="HA4",   "14"="DSAD3", "15"="HA3",   "16"="EOAD3")

auth$donor_id     <- unname(paper_id[as.character(auth$sample_number)])
auth$case_type    <- unname(c(ADDS="DSAD", ctrl="HA", EOAD="EOAD")[
  as.character(auth$Disease_subtype)])
auth$age_at_death <- as.numeric(as.character(auth$AAD))
auth$pmi          <- as.numeric(as.character(auth$PMD))

stopifnot(all(sub("[0-9]+$", "", auth$donor_id) == auth$case_type))

donor_meta <- unique(data.frame(
  donor_id = auth$donor_id, case_type = auth$case_type,
  sex = as.character(auth$sex), age_at_death = auth$age_at_death,
  pmi = auth$pmi, batch = as.character(auth$batch)))
donor_meta <- donor_meta[order(donor_meta$case_type, donor_meta$donor_id), ]
stopifnot(nrow(donor_meta) == 16)
donor_meta

m3   <- file.path(SUPP, "401_2025_2889_MOESM3_ESM.xlsx")
ref  <- as.data.frame(read_excel(m3, sheet = "Cell cluster ID + nuclei number"),
                      check.names = FALSE)
# header has stray spaces, some of them non-breaking: " HA1", "EOAD3 "
names(ref)  <- trimws(names(ref), whitespace = "[\\h\\v]")
ref         <- ref[1:38, ]
ref$Cluster <- as.character(ref$Cluster)

tmp_ct <- table(auth$donor_id, auth$seurat_clusters)
mine   <- tmp_ct[, order(as.integer(colnames(tmp_ct))), drop = FALSE]
agree  <- sapply(intersect(rownames(mine), names(ref)), function(d)
  all(mine[d, ] == as.numeric(ref[[d]][match(colnames(mine), ref$Cluster)])))
agree

auth$cell_type <- unname(setNames(ref$ID, ref$Cluster)[
  as.character(auth$seurat_clusters)])
stopifnot(!anyNA(auth$cell_type))

if (!"percent.mt" %in% colnames(auth@meta.data))
  auth[["percent.mt"]] <- PercentageFeatureSet(auth, pattern = "^MT-", assay = "RNA")

donor_qc <- aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~
                        donor_id + case_type, auth@meta.data, median)
names(donor_qc)[3:5] <- c("median_UMI", "median_genes", "median_pct_mt")
donor_qc$n_nuclei <- as.vector(table(auth$donor_id)[donor_qc$donor_id])
donor_qc

cor.test(donor_qc$median_UMI, donor_qc$n_nuclei)   # r = 0.15, p = 0.57
aggregate(median_UMI ~ case_type, donor_qc, mean)  # 1470 / 1670 / 1449

case_cols <- c(HA = "grey40", DSAD = "#E69F00", EOAD = "#56B4E9")

# --------------------------------------------------------------------------
# 03  Cell types and pseudobulk aggregation
# --------------------------------------------------------------------------
# Collapses the 38 clusters to 11 broad types and sums counts per donor x cell
# type. The donor, not the nucleus, is the unit of replication.

ct  <- table(auth$donor_id, auth$seurat_clusters)
grp <- donor_qc$case_type[match(rownames(ct), donor_qc$donor_id)]

cluster_summary <- data.frame(
  cluster   = colnames(ct),
  cell_type = setNames(ref$ID, ref$Cluster)[colnames(ct)],
  total     = colSums(ct),
  min_per_group = apply(ct, 2, function(x)
    min(tapply(x, grp, function(g) sum(g >= 20)))))
cluster_summary$testable <- cluster_summary$min_per_group >= 3
cluster_summary <- cluster_summary[order(-cluster_summary$min_per_group,
                                         -cluster_summary$total), ]
cluster_summary

auth$broad_type <- sub("_[0-9]+$", "", auth$cell_type)
auth$broad_type[grepl("_Inhib$", auth$cell_type)] <- "Inhib"

broad_tab <- table(auth$donor_id, auth$broad_type)
broad_summary <- data.frame(
  cell_type = colnames(broad_tab),
  total     = colSums(broad_tab),
  min_per_group = apply(broad_tab, 2, function(x)
    min(tapply(x, grp, function(g) sum(g >= 20)))))
broad_summary$testable <- broad_summary$min_per_group >= 3
broad_summary[order(-broad_summary$total), ]

write.csv(donor_meta, file.path(QCR, "donor_meta.csv"), row.names = FALSE)
write.csv(donor_qc, file.path(QCR, "donor_qc.csv"), row.names = FALSE)
write.csv(data.frame(donor_id = names(agree), matches_paper = agree),
          file.path(QCR, "cluster_counts_vs_paper.csv"), row.names = FALSE)
write.csv(broad_summary, file.path(QCR, "broad_cell_types.csv"), row.names = FALSE)
write.csv(cluster_summary, file.path(QCR, "cluster_cell_types.csv"), row.names = FALSE)

markers <- c("RBFOX3","SATB2","GAD2","ALDH1L1","AQP4","TYROBP","P2RY12",
             "MOBP","PDGFRA","CD34","CLDN5","PDGFRB","DCN","ACTA2","CD3E")
markers <- markers[markers %in% rownames(auth)]

png(file.path(OUT, "fig2_celltypes.png"), width = 12, height = 6, units = "in", res = 150)
print(DotPlot(auth, features = markers, group.by = "broad_type", assay = "RNA") +
        RotatedAxis() + ggtitle("Canonical markers by broad cell type"))
dev.off()

make_pseudobulk <- function(obj, group_col) {
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
  key <- paste(obj$donor_id, obj@meta.data[[group_col]], sep = "__")
  mm  <- Matrix::sparse.model.matrix(~ 0 + factor(key))
  colnames(mm) <- levels(factor(key))
  as.matrix(counts %*% mm)
}

pb_meta <- function(pb, group_col) {
  parts <- do.call(rbind, strsplit(colnames(pb), "__", fixed = TRUE))
  d <- data.frame(sample_id = colnames(pb), donor_id = parts[,1],
                  cell_type = parts[,2], stringsAsFactors = FALSE)
  m <- match(d$donor_id, donor_meta$donor_id)
  d$case_type    <- factor(donor_meta$case_type[m], levels = c("HA","DSAD","EOAD"))
  d$age_at_death <- donor_meta$age_at_death[m]
  d$pmi          <- donor_meta$pmi[m]
  d$sex          <- factor(donor_meta$sex[m])
  n <- table(paste(auth$donor_id, auth@meta.data[[group_col]], sep = "__"))
  d$n_nuclei <- as.integer(n[d$sample_id])
  d
}

pb_broad    <- make_pseudobulk(auth, "broad_type")
meta_broad  <- pb_meta(pb_broad, "broad_type")
pb_clust    <- make_pseudobulk(auth, "cell_type")
meta_clust  <- pb_meta(pb_clust, "cell_type")

dim(pb_broad)    # 33,738 genes x 176 (16 donors x 11 broad types)
dim(pb_clust)    # 33,738 genes x 518 (16 donors x 38 clusters)

