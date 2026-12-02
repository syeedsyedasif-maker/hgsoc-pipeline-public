# ============================================================================
# 08_tcga_validation.R  —  TCGA-OV test of the two pre-specified gene sets
# ----------------------------------------------------------------------------
# WHAT:  Plan s7 (run once) as amended by DEVIATIONS.md D7 and D7a; Methods 2.10.
#        Literature-set tests of cheon2014_collagen and resistance_up_intrinsic
#        (no gene reselected, reweighted or tuned on TCGA), each against
#        (1) platinum status, logistic regression (resistant v sensitive), and
#        (2) progression-free survival (CDR PFI), Cox regression;
#        both adjusted for age, stage (I-III v IV) and residual disease
#        (optimal v suboptimal). Holm across the four tests. Effect per SD of
#        GSVA score. A test counts as positive only if Holm p < alpha AND the
#        estimate is > 1 (higher score -> resistance / shorter PFS).
#        Sensitivity: the same four models + ESTIMATE stromal score (per SD).
#        Proportional-hazards check (cox.zph). Median-split KM curves for
#        display only (no test).
# INPUT: ../tcga_bulk_data/gene_count_matrix.tsv (GDC STAR counts),
#        ../tcga_bulk_data/clinical_2026-12-02/ (D7a sources; see SOURCES.txt):
#          TCGA-CDR-SupplementalTableS1.xlsx        PFI, PFI.time, age, clinical stage
#          TCGA-OV-Clinical-Table_S1.2.xlsx         PlatinumStatus
#          nationwidechildrens.org_clinical_patient_ov.txt  residual_disease_largest_nodule
#        cisplatin_response_genes_HGSOC.json
# OUTPUT (results/08_tcga/, or $HGSOC_OUT_DIR):
#        08_sample_flow.csv            counts at each exclusion
#        08_geneset_coverage.csv       set genes found in TCGA
#        08_scores.csv                 per-patient GSVA + ESTIMATE scores and clinical data
#        08_primary_tests.csv          the four tests, Holm-adjusted
#        08_estimate_sensitivity.csv   the four models + ESTIMATE stromal score
#        08_ph_check.csv               cox.zph results
#        08_km_median_split.png / 08_km_median_split.csv   display only
#        08_sessionInfo.txt
# TEST MODE: HGSOC_SHUFFLE_LABELS=<seed> permutes the scores across patients
#        before modelling (code check without the true association); it
#        refuses to write into config's out_dir.
# Run:   SIM_PROFILE=real Rscript 08_tcga_validation.R
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(readxl); library(survival); library(GSVA)
  library(edgeR); library(jsonlite); library(estimate)
})
source("R/utils.R"); source("R/adapters.R")
options(warn = 1)
cfg <- load_config()
if (cfg$.profile != "real" || is.null(cfg$tcga))
  stop("08_tcga_validation.R must run with SIM_PROFILE=real (needs config real: tcga:)")
init_script("08_tcga_validation.R — TCGA-OV literature-set tests (plan s7 + D7, D7a)", cfg)
tc <- cfg$tcga

# ---- 0. output location + test mode ------------------------------------------
abs_path <- function(p) { p <- path.expand(p); if (!startsWith(p, "/")) p <- file.path(getwd(), p)
                          gsub("/+", "/", sub("/+$", "", p)) }
out_dir <- Sys.getenv("HGSOC_OUT_DIR", tc$out_dir)
shuffle <- Sys.getenv("HGSOC_SHUFFLE_LABELS", "")
if (nzchar(shuffle) && startsWith(paste0(abs_path(out_dir), "/"), paste0(abs_path(tc$out_dir), "/")))
  stop("Shuffled-label runs must set HGSOC_OUT_DIR outside ", tc$out_dir)
run_mode <- if (nzchar(shuffle)) paste0("SHUFFLED_LABELS_seed", shuffle) else "TRUE_LABELS"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_msg("run mode:", run_mode, "| outputs ->", out_dir)
flow <- list(); add_flow <- function(step, n) { flow[[length(flow) + 1]] <<- data.table(step = step, n_patients = n)
                                                log_msg(sprintf("%-62s %d", step, n)) }

# ---- 1. expression: one primary tumour (sample type 01) per patient (D7a) ------
bulk <- fread(tc$counts)
mat <- as.matrix(bulk[, -1]); rownames(mat) <- bulk[[1]]; rm(bulk)
add_flow("GDC STAR count columns (all sample types)", ncol(mat))
st <- substr(colnames(mat), 14, 15)
mat <- mat[, st == "01", drop = FALSE]
pid <- substr(colnames(mat), 1, 12)
add_flow("sample type 01 (primary tumour) columns", ncol(mat))
ord <- order(pid, colnames(mat))                         # several 01 vials -> first in sort order
mat <- mat[, ord, drop = FALSE]; pid <- pid[ord]
mat <- mat[, !duplicated(pid), drop = FALSE]; colnames(mat) <- pid[!duplicated(pid)]
add_flow("patients with a primary tumour (one column each)", ncol(mat))
mat <- harmonize_bulk_to_symbols(mat)
mat <- mat[rowSums(mat) > 0, , drop = FALSE]
storage.mode(mat) <- "integer"

# ---- 2. scores: GSVA (Poisson, raw counts) + ESTIMATE stromal -------------------
gs_all <- jsonlite::fromJSON(tc$genesets)$genesets
sets <- c(tc$sets)
gs <- lapply(setNames(sets, sets), function(s) unlist(gs_all[[s]]))
cov <- rbindlist(lapply(sets, function(s) data.table(gene_set = s, n_set = length(gs[[s]]),
  n_found = sum(gs[[s]] %in% rownames(mat)),
  missing = paste(setdiff(gs[[s]], rownames(mat)), collapse = ";"))))
fwrite(cov, file.path(out_dir, "08_geneset_coverage.csv"))
gp <- gsvaParam(exprData = mat, geneSets = gs, kcdf = "Poisson", minSize = tc$min_set_genes, maxDiff = TRUE)
n_workers <- as.integer(Sys.getenv("HGSOC_GSVA_WORKERS", "8"))   # speed only; scores do not depend on it
gsva_sc <- gsva(gp, verbose = FALSE, BPPARAM = BiocParallel::MulticoreParam(n_workers))  # sets x patients

lcpm <- edgeR::cpm(edgeR::DGEList(mat), log = TRUE, prior.count = 1)
est_in <- tempfile(fileext = ".txt"); est_flt <- tempfile(fileext = ".gct"); est_out <- tempfile(fileext = ".gct")
write.table(data.frame(GeneSymbol = rownames(lcpm), lcpm, check.names = FALSE),
            est_in, sep = "\t", quote = FALSE, row.names = FALSE)
invisible(capture.output(filterCommonGenes(input.f = est_in, output.f = est_flt, id = "GeneSymbol")))
invisible(capture.output(estimateScore(input.ds = est_flt, output.ds = est_out, platform = "illumina")))
est <- read.table(est_out, skip = 2, header = TRUE, sep = "\t", check.names = FALSE)
# estimate writes sample names through make.names(); its columns keep input order
stopifnot(ncol(est) - 2 == ncol(lcpm),
          all(colnames(est)[-(1:2)] == colnames(lcpm) | colnames(est)[-(1:2)] == make.names(colnames(lcpm))))
stromal <- setNames(as.numeric(est[est$NAME == "StromalScore", -(1:2)]), colnames(lcpm))

z <- function(x) (x - mean(x)) / sd(x)                    # per SD across all scored primary tumours
sc <- data.table(patient = colnames(gsva_sc))
for (s in sets) sc[, (paste0("z_", s)) := z(gsva_sc[s, ])]
sc[, z_stromal := z(stromal[patient])]
if (nzchar(shuffle)) {
  set.seed(as.integer(shuffle))
  perm <- sample(nrow(sc)); cols <- setdiff(names(sc), "patient")
  sc[, (cols) := lapply(.SD, function(x) x[perm]), .SDcols = cols]
  set.seed(cfg$seed)
  log_msg("LABEL-SHUFFLE TEST MODE: scores permuted across patients -- NOT the true association")
}

# ---- 3. clinical data (D7a) --------------------------------------------------------
na_str <- function(x) { x[x %in% c("[Not Available]", "[Not Applicable]", "[Unknown]", "[Discrepancy]", "#N/A", "NA", "")] <- NA; x }
cdr <- as.data.table(read_excel(file.path(tc$clinical_dir, tc$cdr_file), sheet = "TCGA-CDR", col_types = "text"))
cdr <- cdr[type == "OV", .(patient = bcr_patient_barcode,
                           age = as.numeric(na_str(age_at_initial_pathologic_diagnosis)),
                           stage = na_str(clinical_stage),
                           pfi = as.integer(na_str(PFI)), pfi_time = as.numeric(na_str(PFI.time)))]
cdr[, stage_iv := fifelse(stage == "Stage IV", 1L, fifelse(grepl("^Stage I", stage), 0L, NA_integer_))]
plat <- as.data.table(read_excel(file.path(tc$clinical_dir, tc$platinum_file), sheet = 1, col_types = "text"))
plat <- plat[, .(patient = BCRPATIENTBARCODE, platinum_status = PlatinumStatus)]
bt <- fread(file.path(tc$clinical_dir, tc$residual_file), colClasses = "character")[-(1:2)]
bt <- bt[, .(patient = bcr_patient_barcode, residual = na_str(residual_disease_largest_nodule))]
bt[, suboptimal := fifelse(residual %in% c("No Macroscopic disease", "1-10 mm"), 0L,
                   fifelse(residual %in% c("11-20 mm", ">20 mm"), 1L, NA_integer_))]
stopifnot(!anyDuplicated(cdr$patient), !anyDuplicated(plat$patient), !anyDuplicated(bt$patient))

d <- merge(sc, cdr, by = "patient", all.x = TRUE)
d <- merge(d, plat, by = "patient", all.x = TRUE)
d <- merge(d, bt, by = "patient", all.x = TRUE)
d[, resistant := fifelse(platinum_status == "Resistant", 1L, fifelse(platinum_status == "Sensitive", 0L, NA_integer_))]
d[, run_mode := run_mode]
fwrite(d, file.path(out_dir, "08_scores.csv"))

covs_ok <- d[, !is.na(age) & !is.na(stage_iv) & !is.na(suboptimal)]
add_flow("  with age, stage and residual disease", sum(covs_ok))
add_flow("platinum: resistant or sensitive (too early/missing excluded)", d[, sum(!is.na(resistant))])
dp <- d[covs_ok & !is.na(resistant)]
add_flow("platinum: analysed (complete case)", nrow(dp))
add_flow("PFS: PFI and PFI.time available (time > 0)", d[, sum(!is.na(pfi) & !is.na(pfi_time) & pfi_time > 0)])
ds <- d[covs_ok & !is.na(pfi) & !is.na(pfi_time) & pfi_time > 0]
add_flow("PFS: analysed (complete case)", nrow(ds))
fwrite(rbindlist(flow)[, run_mode := run_mode], file.path(out_dir, "08_sample_flow.csv"))

# ---- 4. models --------------------------------------------------------------------
wald <- function(est, se) list(est = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
                               p = 2 * pnorm(-abs(est / se)))
fit_one <- function(set, outcome, extra = NULL) {
  terms <- c(paste0("z_", set), "age", "stage_iv", "suboptimal", extra)
  if (outcome == "platinum") {
    f <- glm(reformulate(terms, "resistant"), family = binomial, data = dp)
    co <- summary(f)$coefficients; n <- nobs(f); ev <- sum(dp$resistant)
    measure <- "OR (resistant v sensitive) per SD"
  } else {
    f <- coxph(reformulate(terms, "Surv(pfi_time, pfi)"), data = ds)
    co <- summary(f)$coefficients; co <- co[, c("coef", "se(coef)", "z", "Pr(>|z|)")]
    n <- f$n; ev <- f$nevent; measure <- "HR (progression) per SD"
  }
  w <- wald(co[terms[1], 1], co[terms[1], 2])
  out <- data.table(gene_set = set, outcome = outcome, measure = measure, n = n, events = ev,
                    estimate = w$est, ci_low = w$lo, ci_high = w$hi, p = w$p,
                    covariates = paste(terms[-1], collapse = " + "))
  if (!is.null(extra)) { we <- wald(co[extra, 1], co[extra, 2])
    out[, `:=`(stromal_estimate = we$est, stromal_ci_low = we$lo, stromal_ci_high = we$hi, stromal_p = we$p)] }
  list(table = out, fit = f)
}
grid <- CJ(gene_set = sets, outcome = c("platinum", "pfs"), sorted = FALSE)

prim_fits <- lapply(seq_len(nrow(grid)), function(i) fit_one(grid$gene_set[i], grid$outcome[i]))
prim <- rbindlist(lapply(prim_fits, `[[`, "table"))
prim[, p_holm := p.adjust(p, "holm")]
prim[, positive := p_holm < tc$alpha & estimate > 1]
prim[, `:=`(analysis = "primary (plan s7, D7, D7a)", run_mode = run_mode)]
fwrite(prim, file.path(out_dir, "08_primary_tests.csv"))

sens <- rbindlist(lapply(seq_len(nrow(grid)), function(i)
  fit_one(grid$gene_set[i], grid$outcome[i], extra = "z_stromal")$table))
sens[, p_holm := p.adjust(p, "holm")]
sens[, `:=`(analysis = "sensitivity: + ESTIMATE stromal score", run_mode = run_mode)]
fwrite(sens, file.path(out_dir, "08_estimate_sensitivity.csv"))

ph <- rbindlist(lapply(prim_fits[grid$outcome == "pfs"], function(r) {
  zz <- cox.zph(r$fit)$table
  data.table(gene_set = r$table$gene_set, term = rownames(zz), chisq = zz[, "chisq"], df = zz[, "df"], p = zz[, "p"])
}))[, run_mode := run_mode]
fwrite(ph, file.path(out_dir, "08_ph_check.csv"))

# ---- 5. median-split KM curves (display only, no test) ------------------------------
png(file.path(out_dir, "08_km_median_split.png"), width = 2400, height = 1100, res = 300)
op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1), cex = 0.75)
km_rows <- list()
for (s in sets) {
  v <- ds[[paste0("z_", s)]]; grp <- factor(ifelse(v > median(v), "above median", "at or below median"),
                                             levels = c("at or below median", "above median"))
  kd <- data.frame(months = ds$pfi_time / 30.4375, event = ds$pfi, grp = grp)
  k <- survfit(Surv(months, event) ~ grp, data = kd)
  plot(k, col = c("#0072B2", "#D55E00"), lwd = 1.6, xlab = "Months", ylab = "Progression-free",
       main = s, mark.time = TRUE)
  legend("topright", legend = paste0(levels(grp), " (n = ", as.integer(table(grp)), ")"),
         col = c("#0072B2", "#D55E00"), lwd = 1.6, bty = "n")
  sk <- summary(k, censored = TRUE)
  km_rows[[s]] <- data.table(gene_set = s, group = sub("^grp=", "", as.character(sk$strata)),
                             time_months = sk$time, n_risk = sk$n.risk, n_event = sk$n.event, surv = sk$surv)
}
par(op); invisible(dev.off())
fwrite(rbindlist(km_rows)[, run_mode := run_mode], file.path(out_dir, "08_km_median_split.csv"))

save_session_info(file.path(out_dir, "08_sessionInfo.txt"))
log_msg(sprintf("done: %d primary tests written; statistics not printed", nrow(prim)))
