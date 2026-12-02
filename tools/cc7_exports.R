# CC7 (2 December 2026): display exports for figure storyboard panels 3A, 3B, 3C and 4E.
# Display only: nothing here is a test, and no analysis output is changed.
# Run from the repo root: SIM_PROFILE=real Rscript tools/cc7_exports.R
# OUTPUT results/cc7_exports/:
#   umap_coords.csv.gz          3A/3B: UMAP of all 42,126 analysed cells (computed here from the
#                               stored PCA; sce_clustered.rds holds no UMAP)
#   infercnv_heatmap.csv.gz     3C: Stage 01 inferCNV values (run.final object), stratified cell
#                               subsample x 50-gene windows within chromosomes
#   infercnv_heatmap_cells.csv  3C: annotation of the subsampled cells
#   infercnv_heatmap_windows.csv 3C: chromosome and position of each window
#   per_patient_set_scores.csv  4E: per-patient P1 (CAF) and P2 (malignant) set scores,
#                               treatment-naive pseudobulks included in stage 06
#   cc7_sessionInfo.txt
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(scater); library(data.table)
  library(edgeR); library(limma); library(jsonlite); library(infercnv)
})
source("R/utils.R"); source("R/adapters.R")
cfg <- load_config(); pc <- cfg$primary
out <- "results/cc7_exports"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
SEED <- 1000L

sce <- readRDS(pc$input_sce)
cd <- as.data.table(as.data.frame(colData(sce)))

# ---- 3A/3B: UMAP from the stored PCA (scater defaults, seed fixed) -------------------
set.seed(SEED)
sce <- runUMAP(sce, dimred = "PCA")
um <- reducedDim(sce, "UMAP")
fwrite(data.table(cell = colnames(sce), sample = cd$sample, patient_id = cd$patient_id,
                  treatment_phase = cd$treatment_phase, celltype = cd$celltype,
                  author_subtype = cd$cell_subtype, cnv_call = cd$cnv_call,
                  UMAP1 = um[, 1], UMAP2 = um[, 2]),
       file.path(out, "umap_coords.csv.gz"))
log_msg("UMAP:", nrow(um), "cells; PCA dims used:", ncol(reducedDim(sce, "PCA")))

# ---- 4E: per-patient set scores (same pseudobulks, filter and normalisation as stage 06) --
labels <- fread(pc$labels, colClasses = "character")
gs <- jsonlite::fromJSON(pc$genesets)$genesets
score_one <- function(population, set, id) {
  ix <- which(cd$celltype == population & cd$treatment_phase == "treatment-naive")
  pb <- pseudobulk_counts(sce, ix)
  m <- as.data.table(pb$meta)[, col := rownames(pb$meta)]
  m[, pfi_group := labels$pfi_group[match(patient_id, labels$patient_id)]]
  m <- m[n_cells >= pc$min_cells]
  g <- factor(m$pfi_group, levels = c("sensitive", "resistant"))
  y <- DGEList(pb$counts[, m$col, drop = FALSE])
  y <- calcNormFactors(y[filterByExpr(y, group = g), , keep.lib.sizes = FALSE], method = "TMM")
  E <- voom(y, model.matrix(~ g))$E
  genes <- intersect(gs[[set]], rownames(E))
  Z <- t(scale(t(E[genes, , drop = FALSE])))
  data.table(analysis_id = id, population, gene_set = set, patient_id = m$patient_id,
             pfi_group = m$pfi_group, n_cells = m$n_cells, n_genes = length(genes),
             genes = paste(genes, collapse = ";"), set_score = colMeans(Z))
}
sc <- rbind(score_one("fibroblast", pc$p1_set, "P1"), score_one("malignant", pc$p2_set, "P2"))
sc[, score_definition := "mean over set genes of per-gene z-scored voom log-CPM across included patients (display only)"]
fwrite(sc, file.path(out, "per_patient_set_scores.csv"))
log_msg("set scores:", paste(sc[, .N, by = analysis_id][, paste(analysis_id, N)], collapse = ", "))
rm(sce); invisible(gc())

# ---- 3C: inferCNV heatmap export ------------------------------------------------------
obj <- readRDS("results/infercnv/run.final.infercnv_obj")
X <- obj@expr.data; go <- as.data.table(obj@gene_order, keep.rownames = "gene")
go <- go[gene %in% rownames(X)]
chr_lv <- unique(go$chr); go[, chr := factor(chr, levels = chr_lv)]
setorder(go, chr, start)
go[, window := paste0(chr, "_w", sprintf("%03d", (seq_len(.N) - 1L) %/% 50L + 1L)), by = chr]
win <- go[, .(chr = chr[1], start = min(start), end = max(stop), n_genes = .N), by = window]
ann <- data.table(cell = colnames(X))[cd, on = "cell", nomatch = 0,
                                      .(cell, sample, patient_id, treatment_phase, celltype, cnv_call)]
set.seed(SEED)
keep <- ann[, .SD[sample(.N, min(.N, 40L))], by = .(sample, celltype)]$cell   # <= 40 cells per sample x type
Xs <- as.matrix(X[go$gene, keep, drop = FALSE])
W <- rowsum(Xs, group = factor(go$window, levels = win$window)) / win$n_genes
fwrite(data.table(window = rownames(W), W), file.path(out, "infercnv_heatmap.csv.gz"))
fwrite(ann[match(keep, cell)], file.path(out, "infercnv_heatmap_cells.csv"))
fwrite(win, file.path(out, "infercnv_heatmap_windows.csv"))
log_msg("inferCNV export:", length(keep), "cells x", nrow(W), "windows")

save_session_info(file.path(out, "cc7_sessionInfo.txt"))
