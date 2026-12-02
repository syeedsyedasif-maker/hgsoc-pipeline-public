# CC8 (2 December 2026): rebuild every R data panel of the figure storyboard from committed files.
# Display only: no test is run here; every number shown is read from a committed results file
# (or, for S6, from the analysed input object). Run from the repo root:
#   Rscript figs/make_figures.R
# Output: figs/cc8/<panel>.png (300 dpi) and .pdf. Widths: 180 mm (full) or 88 mm (half).
# Panel S1B is not drawn: the simulation metrics are not committed on this branch
# (Supplementary Table S1 carries them).
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel); library(scales); library(survival)
})
OUT <- "figs/cc8"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FULL <- 180; HALF <- 88                                         # mm
COL_GRP <- c(resistant = "#D55E00", sensitive = "#0072B2")
OKABE <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999", "#000000")
theme_set(theme_classic(base_size = 8, base_family = "sans") +
          theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                plot.title = element_text(face = "bold", size = 9), legend.key.size = unit(3, "mm")))
save_panel <- function(p, name, w = FULL, h = 90) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  message("  wrote ", name)
}
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "fg", digits = 2))))

lab   <- fread("metadata/gse165897_labels.csv")
flags <- fread("metadata/gse165897_sample_flags.csv")
lab[, patient_id := factor(patient_id, levels = lab[order(pfi_days)]$patient_id)]
pt_lv <- levels(lab$patient_id)

# ---- 1B: PFI defines 7 resistant, 4 sensitive --------------------------------------
fw <- dcast(flags, patient_id ~ timepoint, value.var = c("site", "frozen"))
ann <- merge(lab[, .(patient_id = as.character(patient_id), crs, pfi_group)], fw, by = "patient_id")
annl <- melt(ann, id.vars = c("patient_id", "pfi_group"),
             measure.vars = c("crs", "site_TN", "site_PN", "frozen_TN", "frozen_PN"),
             variable.name = "feature", value.name = "value", value.factor = FALSE)
annl[, value := as.character(value)]
annl[, feature := factor(feature, levels = c("crs", "site_TN", "site_PN", "frozen_TN", "frozen_PN"),
                         labels = c("CRS", "Site TN", "Site PN", "Frozen TN", "Frozen PN"))]
annl[, patient_id := factor(patient_id, levels = pt_lv)]
p1b_bar <- ggplot(lab, aes(pfi_days, patient_id, fill = pfi_group)) + geom_col(width = 0.7) +
  geom_vline(xintercept = 183, linetype = 2, linewidth = 0.3) +
  annotate("text", x = 190, y = 0.6, label = "183 days", hjust = 0, size = 2.3) +
  scale_fill_manual(values = COL_GRP, name = "PFI group") +
  labs(x = "Platinum-free interval (days)", y = NULL) + theme(legend.position = "bottom")
p1b_ann <- ggplot(annl, aes(feature, patient_id)) + geom_tile(fill = "grey95", colour = "white") +
  geom_text(aes(label = value), size = 2.2) + labs(x = NULL, y = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1))
save_panel(p1b_bar + p1b_ann + plot_layout(widths = c(1.4, 1)) +
           plot_annotation(title = "PFI defines 7 resistant and 4 sensitive patients"), "1B", FULL, 80)

# ---- 1C: PFI and CRS disagree for 6 of 11 --------------------------------------------
cx <- lab[, .(n = .N, who = paste(sort(as.character(patient_id)), collapse = "\n")), by = .(pfi_group, crs_group)]
cx[, discordant := (pfi_group == "resistant" & crs_group == "response") | (pfi_group == "sensitive" & crs_group == "poor_response")]
p1c <- ggplot(cx, aes(crs_group, pfi_group)) + geom_tile(aes(fill = discordant), colour = "white", linewidth = 1) +
  geom_text(aes(label = paste0("n = ", n, "\n", who)), size = 2.2, lineheight = 0.9) +
  scale_fill_manual(values = c(`TRUE` = "#F6D7C3", `FALSE` = "grey92"), labels = c("concordant", "discordant"), name = NULL) +
  labs(x = "CRS group", y = "PFI group",
       title = sprintf("PFI and CRS disagree for %d of %d patients", cx[discordant == TRUE, sum(n)], nrow(lab)))
save_panel(p1c, "1C", HALF, 80)

# ---- 2B: decisions dated before results (dates from DEVIATIONS.md and the commit log) ---
tl <- data.table(
  date = as.Date(c("2026-09-23", "2026-09-23", "2026-10-29", "2026-10-29", "2026-10-29", "2026-12-02", "2026-12-02", "2026-12-02", "2026-12-02", "2026-12-02")),
  item = c("Plan v1.1 committed", "Deviations 1-4 (gene sets, liana-py)", "D1-D6 committed", "Stage 06 true-label run",
           "D3 cut-off (24 Nov) passes: liana-py to future work", "D7, D7a (TCGA sets, sources)", "D8 (composition sensitivity)",
           "Composition run (stage 07)", "TCGA-OV run (stage 08)", ""),
  kind = c("decision", "decision", "decision", "result", "decision", "decision", "decision", "result", "result", NA))[item != ""]
tl[item == "D3 cut-off (24 Nov) passes: liana-py to future work", date := as.Date("2026-11-24")]
tl[, order := seq_len(.N)]
p2b <- ggplot(tl, aes(date, -order, colour = kind)) + geom_segment(aes(xend = date, y = -order, yend = 0), linewidth = 0.2, colour = "grey70") +
  geom_point(size = 2) + geom_text(aes(label = item), hjust = 0, nudge_x = 2, size = 2.3, colour = "black") +
  scale_colour_manual(values = c(decision = "#4B3F9E", result = "#E69F00"), name = NULL) +
  scale_x_date(date_labels = "%d %b", date_breaks = "2 weeks", expand = expansion(add = c(3, 40))) +
  labs(x = NULL, y = NULL, title = "Every decision was dated and committed before the result it affects") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), legend.position = "bottom")
save_panel(p2b, "2B", FULL, 70)

# ---- 3A/3B: UMAP ---------------------------------------------------------------------
um <- fread("results/cc7_exports/umap_coords.csv.gz")
ct_col <- c(malignant = "#D55E00", fibroblast = "#0072B2", macrophage = "#009E73", Tcell = "#999999", endothelial = "#CC79A7")
um <- um[sample(.N)]
p3a <- ggplot(um, aes(UMAP1, UMAP2, colour = celltype)) + geom_point(size = 0.05, stroke = 0) +
  scale_colour_manual(values = ct_col, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 2))) +
  coord_equal() + labs(title = sprintf("%s cells from 11 patients", comma(nrow(um)))) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
save_panel(p3a, "3A", HALF, 80)
um[, treatment_phase := factor(treatment_phase, levels = c("treatment-naive", "post-NACT"))]
save_panel(p3a + facet_wrap(~ treatment_phase) + labs(title = "Split by timepoint"), "3B", FULL, 80)

# ---- 3C: inferCNV heatmap (subsample from CC7) ------------------------------------------
hm <- fread("results/cc7_exports/infercnv_heatmap.csv.gz"); win <- fread("results/cc7_exports/infercnv_heatmap_windows.csv")
hc <- fread("results/cc7_exports/infercnv_heatmap_cells.csv")
hml <- melt(hm, id.vars = "window", variable.name = "cell", value.name = "cnv", variable.factor = FALSE)
hml <- merge(hml, win[, .(window, chr)], by = "window")
hml[, chr := factor(chr, levels = unique(win$chr))]
hml[, window := factor(window, levels = win$window)]
hc[, row_group := fifelse(celltype == "malignant", "Malignant (author label)", "Non-malignant (reference)")]
setorder(hc, row_group, celltype, sample)
hml <- merge(hml, hc[, .(cell, row_group)], by = "cell")
hml[, cell := factor(cell, levels = hc$cell)]
p3c <- ggplot(hml, aes(window, cell, fill = pmin(pmax(cnv, 0.9), 1.1))) + geom_raster() +
  facet_grid(row_group ~ chr, scales = "free", space = "free", switch = "x") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 1, name = "inferCNV\nvalue") +
  labs(x = NULL, y = NULL, title = sprintf("inferCNV (Stage 01), %s subsampled cells", comma(nrow(hc)))) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.spacing.x = unit(0.2, "mm"),
        strip.text.x = element_text(size = 5, angle = 90), strip.text.y = element_text(size = 6, angle = 0),
        strip.placement = "outside")
save_panel(p3c, "3C", FULL, 100)

# ---- 3D: inferCNV agreement with author labels -------------------------------------------
ia <- fread("results/diagnostics/infercnv_vs_author.csv")
ov <- ia[level == "overall"]
pd <- melt(ia[level == "patient_x_timepoint"], id.vars = c("patient_id", "treatment_phase"), measure.vars = c("precision", "recall"))
p3d <- ggplot(pd, aes(variable, value)) + geom_boxplot(outlier.shape = NA, width = 0.4, colour = "grey50") +
  geom_point(aes(colour = treatment_phase), position = position_jitter(width = 0.12, seed = 1), size = 1.2) +
  geom_point(data = data.table(variable = c("precision", "recall"), value = c(ov$precision, ov$recall)), shape = 23, size = 2.5, fill = "black") +
  scale_colour_manual(values = c(`treatment-naive` = "#56B4E9", `post-NACT` = "#E69F00"), name = NULL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Against author malignant labels",
       title = "inferCNV v author labels", subtitle = sprintf("Overall %.3f and %.3f (diamonds)", ov$precision, ov$recall)) +
  theme(legend.position = "bottom")
save_panel(p3d, "3D", HALF, 80)

# ---- 4A, 4B, 4F: set-level tests from stage 06 -----------------------------------------
gt <- fread("results/06_primary/06_geneset_tests.csv")[tested == TRUE]
gt[, label := paste0(analysis_id, ": ", population, ", ", gene_set)]
pc <- gt[gene_set == "stress_IEG_state_GSE165897"]
pc[, what := factor(analysis_id, levels = c("PC", "D4-PC", "D5a-PC"),
                    labels = c("All pairs", "Without freezing-discordant pairs (D4)", "Site-matched only (D5a)"))]
p4a <- ggplot(pc, aes(mean_log2FC, what)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_point(size = 2.5, colour = "#E69F00") +
  geom_text(aes(label = paste0(n_patients_test, " pairs, ", fmt_p(PValue))), vjust = -1.1, size = 2.3) +
  scale_x_continuous(limits = c(-0.2, 1.8)) + scale_y_discrete(limits = rev) +
  labs(x = "Mean log2FC, post-NACT v naive", y = NULL,
       title = "Positive control passes", subtitle = "FOS, JUN, NR4A1, malignant cells")
save_panel(p4a, "4A", HALF, 70)
pr <- gt[analysis_id %in% c("P1", "P2")]
pr[, what := paste0(analysis_id, ": ", fifelse(analysis_id == "P1", "collagen set in CAFs", "intrinsic set in malignant cells"),
                    "\n", n_patients_test, " resistant v ", n_patients_ref, " sensitive")]
p4b <- ggplot(pr, aes(mean_log2FC, what)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_point(size = 2.5, colour = "#4B3F9E") +
  geom_text(aes(label = paste0(fmt_p(PValue), "; Holm p = ", formatC(p_adj, format = "f", digits = 2))), vjust = -1.1, size = 2.3) +
  scale_x_continuous(limits = c(-1, 1)) + scale_y_discrete(limits = rev) +
  labs(x = "Mean log2FC, resistant minus sensitive", y = NULL, title = "Primary tests", subtitle = "No evidence of a difference")
save_panel(p4b, "4B", HALF, 70)
sec <- gt[!analysis_id %in% c("PC", "D4-PC", "D5a-PC")]
sec[, family := factor(family)]
p4f <- ggplot(sec, aes(mean_log2FC, reorder(label, -as.integer(factor(analysis_id, levels = unique(sec$analysis_id)))), colour = family)) +
  geom_vline(xintercept = 0, linewidth = 0.3) + geom_point(size = 2) +
  geom_text(aes(label = paste0(fmt_p(PValue), ifelse(is.na(p_adj), "", paste0("; adj ", formatC(p_adj, format = "f", digits = 2))))),
            hjust = -0.15, size = 2.1, colour = "black") +
  scale_colour_manual(values = OKABE, name = NULL) + scale_x_continuous(expand = expansion(add = c(0.2, 0.9))) +
  labs(x = "Mean log2 fold change (set genes)", y = NULL, title = "The null holds across secondary and sensitivity analyses")
save_panel(p4f, "4F", FULL, 85)

# ---- 4C, 4D: gene level with 95% CIs (moderated-t df recovered as in Figure 1) ------------
gene_ci <- function(ct, genes) {
  d <- fread(sprintf("results/06_primary/06_genelevel_%s.csv", ct))
  r <- d[1]; df_t <- uniroot(function(df) 2 * pt(-abs(r$t), df) - r$P.Value, c(0.5, 1e6))$root
  s <- d[gene %in% genes]; q <- qt(0.975, df_t); se <- s$logFC / s$t
  s[, `:=`(lo = logFC - q * se, hi = logFC + q * se)]
  list(s = s, n = c(d$n_patients_test[1], d$n_patients_ref[1]), missing = setdiff(genes, s$gene))
}
P1g <- c("AEBP1", "COL11A1", "COL5A1", "COL6A2", "LOX", "POSTN", "SNAI2", "THBS2", "TIMP3", "VCAN")
P2g <- c("RAD51", "ERCC1", "ERCC4", "CCNE1", "MYC", "ATP7B", "ATP7A", "ABCB1", "ABCA1", "GSTP1", "NFE2L2", "BCL2", "BIRC5", "ALDH1A1")
gene_plot <- function(x, ttl) {
  ggplot(x$s, aes(logFC, reorder(gene, logFC))) + geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = mean(x$s$logFC), linetype = 2, linewidth = 0.3) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = "#2a78d6", linewidth = 0.6) +
    geom_point(colour = "#2a78d6", size = 1.6) +
    labs(x = "log2 fold change, resistant minus sensitive (95% CI)", y = NULL,
         title = ttl, subtitle = paste0(x$n[1], " v ", x$n[2], " patients; dashed = set mean",
                                        if (length(x$missing)) paste0("
not tested (low expression): ", paste(x$missing, collapse = ", ")) else "")) +
    theme(axis.text.y = element_text(face = "italic"))
}
save_panel(gene_plot(gene_ci("fibroblast", P1g), "P1 genes in CAFs"), "4C", HALF, 75)
save_panel(gene_plot(gene_ci("malignant", P2g), "P2 genes in malignant cells"), "4D", HALF, 75)

# ---- 4E: per-patient set scores (CC7 export) ----------------------------------------------
ss <- fread("results/cc7_exports/per_patient_set_scores.csv")
ss[, facet := fifelse(analysis_id == "P1", "P1: collagen set, CAFs", "P2: intrinsic set, malignant cells")]
p4e <- ggplot(ss, aes(pfi_group, set_score, colour = pfi_group)) +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, linewidth = 0.3, colour = "black") +
  geom_point(position = position_jitter(width = 0.08, seed = 1), size = 1.6) +
  geom_text_repel(aes(label = patient_id), size = 1.9, colour = "grey30", seed = 1, max.overlaps = 20) +
  facet_wrap(~ facet) + scale_colour_manual(values = COL_GRP, guide = "none") +
  labs(x = NULL, y = "Set score (mean gene z-score)", title = "Per-patient set scores, treatment-naive (display only)")
save_panel(p4e, "4E", FULL, 75)

# ---- 5A, 5B: composition (stage 07) ---------------------------------------------------------
types16 <- c("malignant", "CAF-1", "CAF-2", "CAF-3", "Mesothelial", "Endothelial", "Macrophages", "T-cells", "B-cells",
             "Plasma-cells", "NK", "Mast-cells", "DC-1", "DC-2", "pDC", "ILC")
pr7 <- fread("results/07_composition/07_proportions_by_sample.csv")
pl <- melt(pr7, id.vars = c("patient_id", "treatment_phase", "pfi_group"), measure.vars = types16, variable.name = "celltype", value.name = "prop")
pl[, patient_id := factor(patient_id, levels = pt_lv)]
pl[, treatment_phase := factor(treatment_phase, levels = c("treatment-naive", "post-NACT"))]
pal16 <- c("#D55E00", "#08306B", "#2171B5", "#6BAED6", "#C7E9C0", "#CC79A7", "#009E73", "#999999", "#E69F00",
           "#F0E442", "#8C6D31", "#BD9E39", "#7B4173", "#A55194", "#CE6DBD", "#393B79")
p5a <- ggplot(pl, aes(patient_id, prop, fill = factor(celltype, levels = types16))) + geom_col(width = 0.85) +
  facet_grid(treatment_phase ~ pfi_group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(pal16, types16), name = NULL) + scale_y_continuous(labels = percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Share of cells", title = "Per-patient composition, all 51,786 author-labelled cells") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
save_panel(p5a, "5A", FULL, 100)
prim7 <- fread("results/07_composition/07_propeller_primary.csv")
tn <- pl[treatment_phase == "treatment-naive"]
tcaf <- fread("results/07_composition/07_total_caf_descriptive.csv")[patient_id != "group_median"]
tn <- rbind(tn, tcaf[, .(patient_id, treatment_phase = "treatment-naive", pfi_group, celltype = "Total CAF", prop = total_caf_prop)], fill = TRUE)
lv5 <- c(types16, "Total CAF")
fl <- rbind(prim7[, .(celltype, lab = paste0("FDR ", formatC(FDR, format = "f", digits = 2)))],
            data.table(celltype = "Total CAF", lab = "descriptive, no test"))
tn[, celltype := factor(celltype, levels = lv5)]; fl[, celltype := factor(celltype, levels = lv5)]
p5b <- ggplot(tn, aes(pfi_group, prop, colour = pfi_group)) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.25, colour = "black") +
  geom_point(position = position_jitter(width = 0.1, seed = 1), size = 1) +
  geom_text(data = fl, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.3, size = 2) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 6) + scale_colour_manual(values = COL_GRP, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = NULL, y = "Share of cells (treatment-naive)",
       title = "propeller, resistant v sensitive (BH across 16 types); bars = group medians")
save_panel(p5b, "5B", FULL, 110)

# ---- 6B, 6C, 6D: TCGA-OV (stage 08) ---------------------------------------------------------
sc8 <- fread("results/08_tcga/08_scores.csv")
pt8 <- fread("results/08_tcga/08_primary_tests.csv"); se8 <- fread("results/08_tcga/08_estimate_sensitivity.csv")
cc_ok <- sc8[, !is.na(age) & !is.na(stage_iv) & !is.na(suboptimal)]
dp <- sc8[cc_ok & !is.na(resistant)]
ds <- sc8[cc_ok & !is.na(pfi) & !is.na(pfi_time) & pfi_time > 0]
stopifnot(nrow(dp) == pt8[outcome == "platinum", n][1], nrow(ds) == pt8[outcome == "pfs", n][1])
set_lab <- c(cheon2014_collagen = "Collagen set (Cheon et al., 2014)", resistance_up_intrinsic = "Intrinsic set")
d6b <- melt(dp, id.vars = c("patient", "platinum_status"), measure.vars = c("z_cheon2014_collagen", "z_resistance_up_intrinsic"),
            variable.name = "gene_set", value.name = "z")
d6b[, gene_set := set_lab[sub("^z_", "", gene_set)]]
or_lab <- pt8[outcome == "platinum", .(gene_set = set_lab[gene_set],
               lab = sprintf("OR %.2f (%.2f-%.2f), Holm p = %.2f", estimate, ci_low, ci_high, p_holm))]
p6b <- ggplot(d6b, aes(platinum_status, z, colour = platinum_status)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey40") +
  geom_point(position = position_jitter(width = 0.15, seed = 1), size = 0.6, alpha = 0.6) +
  geom_text(data = or_lab, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.3, size = 2.2) +
  facet_wrap(~ gene_set) + scale_colour_manual(values = c(Resistant = "#D55E00", Sensitive = "#0072B2"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "Platinum status (TCGA 2011)", y = "GSVA score (SD units)",
       title = sprintf("TCGA-OV: scores by platinum status (n = %d; OR adjusted for age, stage, residual disease)", nrow(dp)))
save_panel(p6b, "6B", FULL, 75)
km <- rbindlist(lapply(names(set_lab), function(s) {
  v <- ds[[paste0("z_", s)]]; g <- factor(ifelse(v > median(v), "Above median", "At or below median"), levels = c("At or below median", "Above median"))
  k <- survfit(Surv(pfi_time / 30.4375, pfi) ~ g, data = data.frame(pfi_time = ds$pfi_time, pfi = ds$pfi, g = g))
  sk <- summary(k, censored = TRUE)
  st <- sub("^g=", "", as.character(sk$strata))
  rbind(data.table(gene_set = set_lab[s], group = levels(g), time = 0, surv = 1, n.censor = 0L),
        data.table(gene_set = set_lab[s], group = st, time = sk$time, surv = sk$surv, n.censor = sk$n.censor))
}))
hr_lab <- pt8[outcome == "pfs", .(gene_set = set_lab[gene_set], lab = sprintf("Cox HR per SD %.2f (%.2f-%.2f), Holm p = %.2f", estimate, ci_low, ci_high, p_holm))]
p6c <- ggplot(km, aes(time, surv, colour = group)) + geom_step(linewidth = 0.5) +
  geom_point(data = km[n.censor > 0], shape = 3, size = 0.6) +
  geom_text(data = hr_lab, aes(x = Inf, y = 1, label = lab), inherit.aes = FALSE, hjust = 1.02, vjust = 1, size = 2.2) +
  facet_wrap(~ gene_set) + scale_colour_manual(values = c(`At or below median` = "#0072B2", `Above median` = "#D55E00"), name = NULL) +
  scale_y_continuous(limits = c(0, 1), labels = percent) +
  labs(x = "Months", y = "Progression-free", title = sprintf("TCGA-OV PFS by median score, display only (n = %d)", nrow(ds))) +
  theme(legend.position = "bottom")
save_panel(p6c, "6C", FULL, 75)
fo <- rbind(pt8[, .(gene_set, outcome, estimate, ci_low, ci_high, model = "Primary")],
            se8[, .(gene_set, outcome, estimate, ci_low, ci_high, model = "+ ESTIMATE stromal score")])
fo[, row := paste0(set_lab[gene_set], "\n", fifelse(outcome == "platinum", "Platinum resistance (OR)", "Progression (HR)"))]
fo[, model := factor(model, levels = c("Primary", "+ ESTIMATE stromal score"))]
p6d <- ggplot(fo, aes(estimate, row, colour = model)) + geom_vline(xintercept = 1, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, position = position_dodge(width = 0.5), linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.5), size = 1.8) +
  scale_x_log10() + scale_colour_manual(values = c(Primary = "#4B3F9E", `+ ESTIMATE stromal score` = "#E69F00"), name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = "Odds or hazard ratio per SD of score (95% CI, log scale)", y = NULL,
       title = "TCGA-OV: no set is associated with either outcome (Holm across four tests)") + theme(legend.position = "bottom")
save_panel(p6d, "6D", FULL, 80)

# ---- S2: cell flow ---------------------------------------------------------------------------
cf <- fread("results/diagnostics/cellcount_by_author_celltype.csv")[toupper(author_subtype) != "ALL" & toupper(author_group) != "TOTAL"]
stopifnot(sum(cf$raw_GEO) == 51786L, sum(cf$analysed) == 42126L)
cf[, author_type := fifelse(author_group == "EOC", "malignant (EOC clusters)", author_subtype)]
cf2 <- cf[, .(raw_GEO = sum(raw_GEO), analysed = sum(analysed)), by = author_type]
cf2 <- melt(cf2, id.vars = "author_type", variable.name = "set", value.name = "cells")
cf2[, set := factor(set, levels = c("raw_GEO", "analysed"), labels = c("GEO (51,786)", "Analysed object (42,126)"))]
pS2 <- ggplot(cf2, aes(cells, reorder(author_type, cells), fill = set)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = c("grey70", "#4B3F9E"), name = NULL) + scale_x_continuous(labels = comma) +
  labs(x = "Cells", y = NULL, title = sprintf("Cell flow: %s to %s cells", comma(sum(cf$raw_GEO)), comma(sum(cf$analysed))),
       subtitle = "No malignant or CAF cells lost") + theme(legend.position = "bottom")
save_panel(pS2, "S2", HALF, 100)

# ---- S3: cells per sample against the 20-cell minimum -------------------------------------
pf <- fread("results/diagnostics/pseudobulk_feasibility.csv")[grepl("^fibroblast|^malignant", celltype)]
pf[, ct := fifelse(grepl("^fibroblast", celltype), "CAF", "Malignant")]
pf[, patient_id := factor(patient_id, levels = pt_lv)]
pf[, treatment_phase := factor(treatment_phase, levels = c("treatment-naive", "post-NACT"))]
pS3 <- ggplot(pf, aes(patient_id, pmax(n_cells, 1), fill = under_20)) + geom_col(width = 0.75) +
  geom_hline(yintercept = 20, linetype = 2, linewidth = 0.3) + facet_grid(ct ~ treatment_phase) +
  scale_y_log10(labels = comma) + scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D55E00"), labels = c("20 or more", "under 20"), name = NULL) +
  labs(x = NULL, y = "Cells (log scale)", title = "Cells per sample against the 20-cell minimum") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
save_panel(pS3, "S3", FULL, 90)

# ---- S4: baseline site imbalance -----------------------------------------------------------
st <- merge(flags[timepoint == "TN", .(patient_id, site)], lab[, .(patient_id = as.character(patient_id), pfi_group)], by = "patient_id")
st[, base := fifelse(site == "Peritoneum", "Peritoneum", "Other")]
pS4 <- ggplot(st[, .N, by = .(pfi_group, base)], aes(pfi_group, N, fill = base)) + geom_col(width = 0.6) +
  geom_text(aes(label = N), position = position_stack(vjust = 0.5), size = 2.5, colour = "white") +
  scale_fill_manual(values = c(Peritoneum = "#CC79A7", Other = "grey55"), name = "Baseline site") +
  labs(x = NULL, y = "Patients", title = "Baseline site differs by PFI group")
save_panel(pS4, "S4", HALF, 70)

# ---- S5: genome-wide gene-level tests ----------------------------------------------------
gl <- rbindlist(lapply(c("malignant", "fibroblast", "macrophage", "Tcell"), function(ct)
  fread(sprintf("results/06_primary/06_genelevel_%s.csv", ct), select = c("gene", "logFC", "P.Value", "adj.P.Val"))[, celltype := ct]))
pS5 <- ggplot(gl, aes(logFC, -log10(P.Value))) + geom_point(size = 0.2, colour = "grey60") +
  geom_point(data = gl[adj.P.Val < 0.05], colour = "#D55E00", size = 1.2) +
  geom_text_repel(data = gl[adj.P.Val < 0.05], aes(label = gene), size = 2.2, fontface = "italic") +
  facet_wrap(~ celltype, nrow = 1) +
  labs(x = "log2 fold change, resistant minus sensitive", y = "-log10 p",
       title = sprintf("Gene level: %d of %s tests at FDR < 0.05 (exploratory)", gl[, sum(adj.P.Val < 0.05)], comma(nrow(gl))))
save_panel(pS5, "S5", FULL, 70)

# ---- S6: why three P2 genes were not tested (analysed input object) ----------------------
suppressPackageStartupMessages({ library(SingleCellExperiment); library(edgeR) })
source("R/adapters.R")
sce <- readRDS("data/sce_clustered.rds")
cd <- as.data.frame(colData(sce))
ix <- which(cd$celltype == "malignant" & cd$treatment_phase == "treatment-naive")
pb <- pseudobulk_counts(sce, ix); rm(sce); invisible(gc())
keep_s <- pb$meta$n_cells >= 20
y <- DGEList(pb$counts[, keep_s]); g <- factor(lab$pfi_group[match(pb$meta$patient_id[keep_s], lab$patient_id)])
pass <- filterByExpr(y, group = g)
cpm6 <- cpm(y)[intersect(P2g, rownames(y)), , drop = FALSE]
d6 <- as.data.table(as.table(cpm6)); setnames(d6, c("gene", "pb", "cpm"))
d6[, passes := pass[gene]]
pS6 <- ggplot(d6, aes(reorder(gene, cpm, median), cpm + 0.01, colour = passes)) +
  geom_point(position = position_jitter(width = 0.15, seed = 1), size = 1) +
  scale_y_log10() + coord_flip() +
  scale_colour_manual(values = c(`TRUE` = "grey40", `FALSE` = "#D55E00"), labels = c(`TRUE` = "passes filterByExpr", `FALSE` = "fails: not tested"), name = NULL) +
  labs(x = NULL, y = "CPM (log), treatment-naive malignant pseudobulks",
       title = "Three P2 genes too lowly expressed", subtitle = "ATP7A, ABCB1 and ALDH1A1 fail filterByExpr") +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom")
save_panel(pS6, "S6", HALF, 85)

writeLines(capture.output(sessionInfo()), file.path(OUT, "cc8_sessionInfo.txt"))
message("done")
