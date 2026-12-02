# CC3 (2 December 2026): overlap between ESTIMATE signature genes (Yoshihara et al., 2013)
# and the two pre-specified primary gene sets, recorded before any TCGA analysis (D7, D7a).
# Run from the repo root: Rscript tools/cc3_estimate_overlap.R
suppressPackageStartupMessages({ library(estimate); library(jsonlite) })
data(SI_geneset, package = "estimate")
sig <- lapply(rownames(SI_geneset), function(r) {
  g <- unlist(SI_geneset[r, -1], use.names = FALSE); unique(g[!is.na(g) & g != ""]) })
names(sig) <- rownames(SI_geneset)
gs <- jsonlite::fromJSON("cisplatin_response_genes_HGSOC.json")$genesets
sets <- c("cheon2014_collagen", "resistance_up_intrinsic")
out <- do.call(rbind, lapply(sets, function(s) {
  genes <- unlist(gs[[s]])
  do.call(rbind, lapply(names(sig), function(e) data.frame(
    gene_set = s, n_set = length(genes), estimate_signature = e, n_estimate = length(sig[[e]]),
    n_overlap = length(intersect(genes, sig[[e]])),
    overlap_genes = paste(sort(intersect(genes, sig[[e]])), collapse = ";"))))
}))
write.table(out, "results/cc3_estimate_overlap.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(out, row.names = FALSE)
cat("estimate version", as.character(packageVersion("estimate")), "\n")
