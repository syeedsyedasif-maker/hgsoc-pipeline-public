# ============================================================================
# 07_composition.R  —  cell-type composition, resistant v sensitive (GSE165897)
# ----------------------------------------------------------------------------
# WHAT:  Plan s6.6 as specified in DEVIATIONS.md D6 and D8.
#        Primary: speckle::propeller (logit), treatment-naive samples, PFI
#        groups, BH across the 16 author cell types, on all 51,786 annotated
#        cells (not data/sce_clustered.rds).
#        D8(a) sensitivity: propeller.ttest with design ~ PFI group + baseline
#        site (peritoneum v other), BH across the same 16 types.
#        D8(b): if the two disagree, the primary result stands.
#        D8(c): total CAFs (CAF-1+2+3) descriptive only, no test.
# INPUT: ../GSE165897_cellInfo_HGSOC.tsv.gz, metadata/gse165897_labels.csv,
#        metadata/gse165897_sample_flags.csv
# OUTPUT (results/07_composition/, or $HGSOC_OUT_DIR):
#        07_cell_counts.csv              cells per sample x type (all 22 samples)
#        07_proportions_by_sample.csv    per-sample proportions, all 22 samples (Figure 5A)
#        07_propeller_primary.csv        primary test, 16 rows
#        07_propeller_site_adjusted.csv  D8(a) sensitivity, 16 rows
#        07_total_caf_descriptive.csv    D8(c) per-patient proportions + group medians
#        07_sessionInfo.txt
# TEST MODE: HGSOC_SHUFFLE_LABELS=<seed> permutes pfi_group across patients
#        (code check without seeing the true comparison); refuses config's out_dir.
# CAVEAT: n = 11 patients (7 resistant / 4 sensitive). Hypothesis-generating.
# Run:   SIM_PROFILE=real Rscript 07_composition.R
# ============================================================================

suppressPackageStartupMessages({ library(data.table); library(speckle); library(limma) })
source("R/utils.R")
options(warn = 1)
cfg <- load_config()
if (cfg$.profile != "real" || is.null(cfg$composition))
  stop("07_composition.R must run with SIM_PROFILE=real (needs config real: composition:)")
init_script("07_composition.R — composition (plan s6.6 + D6, D8)", cfg)
cc <- cfg$composition

# ---- 0. output location + test mode ------------------------------------------
abs_path <- function(p) { p <- path.expand(p); if (!startsWith(p, "/")) p <- file.path(getwd(), p)
                          gsub("/+", "/", sub("/+$", "", p)) }
out_dir <- Sys.getenv("HGSOC_OUT_DIR", cc$out_dir)
shuffle <- Sys.getenv("HGSOC_SHUFFLE_LABELS", "")
if (nzchar(shuffle) && startsWith(paste0(abs_path(out_dir), "/"), paste0(abs_path(cc$out_dir), "/")))
  stop("Shuffled-label runs must set HGSOC_OUT_DIR outside ", cc$out_dir)
run_mode <- if (nzchar(shuffle)) paste0("SHUFFLED_LABELS_seed", shuffle) else "TRUE_LABELS"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_msg("run mode:", run_mode, "| outputs ->", out_dir)

# ---- 1. inputs -----------------------------------------------------------------
ci <- fread(cc$cellinfo)
stopifnot("D6: expected 51,786 annotated cells" = nrow(ci) == 51786L)
labels <- fread(cc$labels, colClasses = "character")
stopifnot(setequal(labels$patient_id, unique(ci$patient_id)),
          all(labels$pfi_group %in% c("resistant", "sensitive")))
if (nzchar(shuffle)) {
  set.seed(as.integer(shuffle)); labels[, pfi_group := sample(pfi_group)]
  log_msg("LABEL-SHUFFLE TEST MODE: pfi_group permuted -- NOT the true comparison")
}
flags <- fread(cc$sample_flags)
stopifnot("sample flags must match cellInfo samples" = setequal(flags$sample, unique(ci$sample)))
fw <- dcast(flags, patient_id ~ timepoint, value.var = "site")
baseline_site <- setNames(ifelse(fw$TN == "Peritoneum", "peritoneum", "other"), fw$patient_id)

# ---- 2. D6 cell-type level: author subtypes, all EOC clusters -> malignant -----
ci[, celltype := fifelse(cell_type == "EOC", "malignant", cell_subtype)]
types16 <- c("malignant", "CAF-1", "CAF-2", "CAF-3", "Mesothelial", "Endothelial",
             "Macrophages", "T-cells", "B-cells", "Plasma-cells", "NK", "Mast-cells",
             "DC-1", "DC-2", "pDC", "ILC")
stopifnot("D6: cell types are not the 16 listed" = setequal(unique(ci$celltype), types16))

# ---- 3. descriptive tables, all 22 samples ---------------------------------------
counts <- dcast(ci[, .N, by = .(sample, patient_id, treatment_phase, celltype)],
                sample + patient_id + treatment_phase ~ celltype, value.var = "N", fill = 0L)
setcolorder(counts, c("sample", "patient_id", "treatment_phase", types16))
counts[, total_cells := rowSums(.SD), .SDcols = types16]
counts <- merge(counts, labels[, .(patient_id, pfi_group)], by = "patient_id")
counts[, baseline_site := baseline_site[patient_id]][, run_mode := run_mode]
fwrite(counts, file.path(out_dir, "07_cell_counts.csv"))
props <- copy(counts)[, (types16) := lapply(.SD, function(x) x / total_cells), .SDcols = types16]
fwrite(props, file.path(out_dir, "07_proportions_by_sample.csv"))

# ---- 4. primary test: propeller, treatment-naive, PFI groups (plan s6.6, D6) -----
tn <- ci[treatment_phase == cc$timepoint]
tn <- merge(tn, labels[, .(patient_id, pfi_group)], by = "patient_id")
stopifnot("one treatment-naive sample per patient" = uniqueN(tn$sample) == uniqueN(tn$patient_id))
grp_n <- table(unique(tn[, .(sample, pfi_group)])$pfi_group)
log_msg(sprintf("treatment-naive: %d cells, %d samples (%s)", nrow(tn), uniqueN(tn$sample),
                paste(names(grp_n), grp_n, collapse = ", ")))
prim <- propeller(clusters = tn$celltype, sample = tn$sample, group = tn$pfi_group,
                  transform = cc$transform, robust = cc$robust, trend = cc$trend)
prim <- data.table(celltype = rownames(prim), prim)
prim[, `:=`(analysis = "primary (plan s6.6, D6)", adjustment = "BH across 16 types", run_mode = run_mode)]
stopifnot(nrow(prim) == 16L)
fwrite(prim, file.path(out_dir, "07_propeller_primary.csv"))

# ---- 5. D8(a) sensitivity: + baseline site -------------------------------------------
pl <- getTransformedProps(clusters = tn$celltype, sample = tn$sample, transform = cc$transform)
smp <- unique(tn[, .(sample, patient_id, pfi_group)])
smp <- smp[match(colnames(pl$Counts), smp$sample)]
grp  <- factor(smp$pfi_group, levels = c("resistant", "sensitive"))
site <- factor(baseline_site[smp$patient_id], levels = c("other", "peritoneum"))
design <- model.matrix(~ 0 + grp + site)
colnames(design) <- c("resistant", "sensitive", "site_peritoneum")
contr <- c(1, -1, 0)   # resistant minus sensitive, adjusted for baseline site
adj <- propeller.ttest(prop.list = pl, design = design, contrasts = contr,
                       robust = cc$robust, trend = cc$trend, sort = TRUE)
adj <- data.table(celltype = rownames(adj), adj)
adj[, `:=`(analysis = "sensitivity D8(a): + baseline site", adjustment = "BH across 16 types",
           run_mode = run_mode)]
stopifnot(nrow(adj) == 16L)
fwrite(adj, file.path(out_dir, "07_propeller_site_adjusted.csv"))

# ---- 6. D8(c) total CAFs, descriptive only (no test) ----------------------------
tn_counts <- counts[treatment_phase == cc$timepoint]
tcaf <- tn_counts[, .(patient_id, sample, pfi_group, baseline_site,
                      total_caf_cells = rowSums(.SD), total_cells), .SDcols = cc$caf_types]
tcaf[, total_caf_prop := total_caf_cells / total_cells]
med <- tcaf[, .(patient_id = "group_median", total_caf_prop = median(total_caf_prop)), by = pfi_group]
tcaf <- rbind(tcaf, med, fill = TRUE)
tcaf[, `:=`(note = "D8(c): descriptive only, no test", run_mode = run_mode)]
fwrite(tcaf, file.path(out_dir, "07_total_caf_descriptive.csv"))

save_session_info(file.path(out_dir, "07_sessionInfo.txt"))
log_msg("done: primary and site-adjusted tables written (16 rows each); statistics not printed")
