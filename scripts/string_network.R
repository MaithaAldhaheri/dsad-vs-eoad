# --------------------------------------------------------------------------
# 23  Proteomics: STRING network
# --------------------------------------------------------------------------
# Network and enrichment for the DSAD-specific proteins. Needs network access.

protein_set   <- "DSAD-specific"
min_score     <- 400   # STRING combined score, 400 = medium confidence

string_url <- "https://version-12-0.string-db.org/api"

library(httr)
library(igraph)

out_dir <- file.path(folder, "results/string_network", gsub(" ", "_", protein_set))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

string_api <- function(method, ids, ..., format = "tsv") {
  body <- list(identifiers = paste(ids, collapse = "\r"),
               species = 9606, caller_identity = "cbio7102_student_project", ...)
  r <- POST(paste0(string_url, "/", format, "/", method), body = body, encode = "form")
  stop_for_status(r)
  if (format != "tsv") return(content(r, "raw"))
  txt <- content(r, "text", encoding = "UTF-8")
  if (!nzchar(trimws(txt))) return(data.frame())
  read.delim(text = txt, stringsAsFactors = FALSE, quote = "")
}

res <- read.csv(file.path(folder, "results/shared_vs_distinct_weighted",
                          "limma_results_all_proteins.csv"), stringsAsFactors = FALSE)
res$gene <- sub(";.*", "", res$gene_symbol)
res <- res[!is.na(res$gene) & res$gene != "", ]

sel <- switch(protein_set,
  "DSAD-specific"   = res$category == "DSAD-specific",
  "Shared AD"       = res$category == "Shared AD",
  "FDR significant" = res$FDR_DSAD_HA < 0.05 | res$FDR_DSAD_EOAD < 0.05)
input <- res[sel, ]
cat("Proteins in set '", protein_set, "': ", nrow(input), "\n", sep = "")

map_ids <- function(genes) {
  m <- string_api("get_string_ids", genes, echo_query = 1, limit = 1)
  m <- m[!duplicated(m$queryItem), c("queryItem", "stringId", "preferredName")]
  names(m) <- c("gene", "string_id", "string_name")
  m
}
mapped <- map_ids(input$gene)
cat("Mapped to STRING:", nrow(mapped), "of", nrow(input), "\n")
input <- merge(input, mapped, by = "gene")

background <- map_ids(unique(res$gene))
cat("Background proteins mapped:", nrow(background), "\n")

edges <- string_api("network", input$string_id, required_score = min_score)
if (nrow(edges) > 0) {
  edges <- edges[!duplicated(t(apply(edges[, c("stringId_A", "stringId_B")], 1, sort))), ]
  name_map <- setNames(input$gene, input$string_name)
  edges$gene_A <- ifelse(edges$preferredName_A %in% names(name_map),
                         name_map[edges$preferredName_A], edges$preferredName_A)
  edges$gene_B <- ifelse(edges$preferredName_B %in% names(name_map),
                         name_map[edges$preferredName_B], edges$preferredName_B)
}
write.csv(edges, file.path(out_dir, "network_edges.csv"), row.names = FALSE)
cat("Interactions (score >=", min_score / 1000, "):", nrow(edges), "\n")

ppi <- string_api("ppi_enrichment", input$string_id, required_score = min_score)
write.csv(ppi, file.path(out_dir, "ppi_enrichment.csv"), row.names = FALSE)
cat(sprintf("\nPPI enrichment: %d edges observed vs %.1f expected (p = %.2g)\n",
            ppi$number_of_edges, ppi$expected_number_of_edges, ppi$p_value))

g <- graph_from_data_frame(
  if (nrow(edges) > 0) edges[, c("gene_A", "gene_B", "score")] else
    data.frame(gene_A = character(), gene_B = character(), score = numeric()),
  directed = FALSE, vertices = data.frame(name = input$gene))

V(g)$degree  <- degree(g)
set.seed(1)
cl <- cluster_louvain(g, weights = E(g)$score)
V(g)$cluster <- membership(cl)

nodes <- data.frame(gene = V(g)$name, degree = V(g)$degree, cluster = V(g)$cluster)
nodes <- merge(nodes, input[, c("gene", "category", "chr21", "logFC_DSAD_HA",
                                "logFC_DSAD_EOAD", "FDR_DSAD_HA", "FDR_DSAD_EOAD")],
               by = "gene")
nodes$fold_DSAD_vs_HA   <- round(2^nodes$logFC_DSAD_HA, 2)
nodes$fold_DSAD_vs_EOAD <- round(2^nodes$logFC_DSAD_EOAD, 2)
nodes <- nodes[order(-nodes$degree), ]
csize <- table(nodes$cluster)
nodes$cluster[nodes$cluster %in% names(csize)[csize == 1]] <- NA
write.csv(nodes, file.path(out_dir, "network_nodes.csv"), row.names = FALSE)

cat("\nConnected proteins:", sum(nodes$degree > 0), "of", nrow(nodes), "\n")
print(head(nodes[nodes$degree > 0, c("gene", "degree", "cluster", "fold_DSAD_vs_HA",
                                     "fold_DSAD_vs_EOAD", "chr21")], 15), row.names = FALSE)

for (k in sort(unique(na.omit(nodes$cluster)))) {
  cat(sprintf("  Cluster %s: %s\n", k, paste(nodes$gene[which(nodes$cluster == k)], collapse = ", ")))
}

key <- c("APOE", "APP", "CLU", "LRP1", "HTRA1")
for (k in intersect(key, V(g)$name)) {
  nb <- names(neighbors(g, k))
  cat(sprintf("  %s (degree %d): %s\n", k, length(nb),
              if (length(nb)) paste(nb, collapse = ", ") else "no partners in this set"))
}

enr <- string_api("enrichment", input$string_id,
                  background_string_identifiers = paste(background$string_id, collapse = "\r"))
if (nrow(enr) > 0) {
  enr <- enr[order(enr$fdr), c("category", "term", "description", "number_of_genes",
                               "number_of_genes_in_background", "fdr", "preferredNames")]
  write.csv(enr, file.path(out_dir, "functional_enrichment.csv"), row.names = FALSE)
  top <- enr[enr$fdr < 0.05 & enr$category %in% c("Process", "Component", "KEGG", "Reactome"), ]
  if (nrow(top)) print(head(top[, c("category", "description", "number_of_genes", "fdr")], 15),
                       row.names = FALSE)
  else cat("  none\n")
} else cat("\nNo functional enrichment returned.\n")

gc <- induced_subgraph(g, V(g)[degree(g) > 0])
if (vcount(gc) > 0) {
  lfc <- nodes$logFC_DSAD_EOAD[match(V(gc)$name, nodes$gene)]
  pal <- colorRampPalette(c("#0072B2", "#F2F2F2", "#D55E00"))(101)
  lim <- max(abs(lfc), na.rm = TRUE)
  V(gc)$color <- pal[round((lfc + lim) / (2 * lim) * 100) + 1]
  is21 <- nodes$chr21[match(V(gc)$name, nodes$gene)] %in% c(TRUE, "TRUE")
  V(gc)$frame.color <- ifelse(is21, "black", "grey50")
  V(gc)$frame.width <- ifelse(is21, 3, 1)
  V(gc)$size <- 6 + 2.5 * sqrt(degree(gc))
  E(gc)$width <- 0.5 + 2.5 * (E(gc)$score - min_score / 1000) / (1 - min_score / 1000)

  png(file.path(out_dir, "fig_network.png"), width = 2400, height = 2200, res = 250)
  set.seed(1)
  plot(gc, layout = layout_with_fr(gc),
       vertex.label.color = "black", vertex.label.cex = 0.75,
       vertex.label.family = "sans", edge.color = "grey65",
       main = sprintf("STRING network: %s proteins", protein_set))
  mtext(sprintf("%d of %d proteins connected; %d edges vs %.1f expected (PPI p = %.2g). Thick border = chr21.",
                vcount(gc), nrow(nodes), ppi$number_of_edges,
                ppi$expected_number_of_edges, ppi$p_value), side = 1, cex = 0.8)
  legend("bottomleft", title = "DSAD vs EOAD", bty = "n", pt.cex = 2, pch = 21,
         pt.bg = pal[c(101, 51, 1)], legend = c("higher in DSAD", "no change", "lower in DSAD"))
  dev.off()
}

img <- string_api("network", input$string_id, required_score = min_score,
                  network_flavor = "confidence", hide_disconnected_nodes = 1,
                  format = "highres_image")
writeBin(img, file.path(out_dir, "fig_network_STRING.png"))

cat("\nDone. Results in:", out_dir, "\n")

