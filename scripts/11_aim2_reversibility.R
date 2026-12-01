# =============================================================================
# scripts/11_aim2_reversibility.R  -  Aim 1 -> Aim 2 funnel: do the MASLD CpGs recover after surgery?
#
#   candidates -> replicated -> with a disease gap before surgery
#              -> reversible / partial / persistent / undetermined
#
#   Per CpG, on the beta scale, with the 22 genotype-confirmed biopsy pairs and
#   the 17 lean HEPADIP controls:
#       gap = mean(controls) - mean(before);  shift = mean(after - before)
#       recovered fraction = shift / gap, with a bootstrap interval (pairs and controls)
#   The main readout is the set level: one score per biopsy over all passed CpGs
#   with a gap, and one paired test. 
#   Summary per design (aim2_summary) and the main CpGs with their class (aim2_cpgs_main).
# =============================================================================

source("config.R")
t0 <- step_start("11", "Aim 2: reversibility after bariatric surgery")
for (f in c("aim1_hits.rds", "aim1_stats.rds", "aim1_results.rds", "samples_final.rds", "cell_fractions.rds",
            "qc_repl_liver.rds")) {
  assert_file(file.path(DIRS$interim, f), "steps 04, 07-10")
}
aim1 <- readRDS(file.path(DIRS$interim, "aim1_hits.rds"))
res1 <- readRDS(file.path(DIRS$interim, "aim1_results.rds"))
main <- PARAMS$aim1_main
cpgs <- readRDS(file.path(DIRS$interim, "aim1_stats.rds"))$cpgs
final <- readRDS(file.path(DIRS$interim, "samples_final.rds"))
fractions <- readRDS(file.path(DIRS$interim, "cell_fractions.rds"))
beta <- readRDS(file.path(DIRS$interim, "qc_repl_liver.rds"))$beta[cpgs, , drop = FALSE]
hits <- aim1$hits; designs <- aim1$designs
usable <- final[final$exclude_reason == "", ]

# ---- Pairs and controls ---------------------------------------------------------------------
pairs <- usable[usable$use_paired, ]
ids <- sort(intersect(pairs$pair_id[pairs$pair_role == "before"], pairs$pair_id[pairs$pair_role == "after"]))
gsm_of <- function(role) pairs$gsm[pairs$pair_role == role][match(ids, pairs$pair_id[pairs$pair_role == role])]
pre_gsm <- gsm_of("before"); post_gsm <- gsm_of("after")
ctrl_gsm <- usable$gsm[usable$cohort == "replication" & usable$use_cross_sectional & usable$status == "Control"]
assert_that(all(c(pre_gsm, post_gsm, ctrl_gsm) %in% colnames(beta)), "Paired or control samples missing from qc_repl_liver.rds.")
assert_that(!length(intersect(ctrl_gsm, c(pre_gsm, post_gsm))), "A control is also part of a biopsy pair.")
message(sprintf("%d biopsy pairs, %d lean HEPADIP controls.", length(ids), length(ctrl_gsm)))
record_number("11", "pairs_used", length(ids), "genotype-confirmed biopsy pairs used for reversibility")
record_number("11", "controls_used", length(ctrl_gsm), "lean HEPADIP controls defining the healthy level")
B <- function(rows, cols) beta[rows, cols, drop = FALSE]

# ---- Reversibility of every candidate, once per CpG -----------------------------------------------
hit_cpgs <- if (is.null(hits)) character(0) else sort(unique(hits$cpg))
message(sprintf("Reversibility of %d distinct candidate CpGs (%d bootstrap replicates) ...", length(hit_cpgs), PARAMS$rev_boot))
rev <- reversibility(B(hit_cpgs, pre_gsm), B(hit_cpgs, post_gsm), B(hit_cpgs, ctrl_gsm),
                     B = PARAMS$rev_boot, conf = PARAMS$rev_conf)

# ---- Funnel per design, exposure and model -----------------------------------------------------------
stage_levels <- c("discovery candidates", "replicated / consistent", "with disease gap",
                  "reversible", "partial", "persistent", "undetermined")
funnel <- list(); comparison <- list(); per_cpg <- list(); set_level <- list()
for (i in seq_len(nrow(designs))) {
  dn <- designs$design[i]; ex <- designs$exposure[i]; mo <- designs$model[i]; id <- paste(dn, ex, mo, sep = ":")
  h <- if (is.null(hits)) data.frame(cpg = character(0), coef = numeric(0), passed = logical(0))
       else hits[hits$design == dn & hits$exposure == ex & hits$model == mo, ]
  r <- rev[match(h$cpg, rev$cpg), ]
  cls <- classify_reversibility(r, sign(h$coef), PARAMS$rev_min_gap, PARAMS$rev_full)
  if (nrow(h)) {
    per_cpg[[id]] <- data.frame(model = mo, design = dn, exposure = ex, cpg = h$cpg, assoc_coef = h$coef,
                                passed = h$passed, r[, -1], class = cls)
  }
  with_gap <- h$passed & cls != "no gap"
  n_class <- table(factor(cls[h$passed], stage_levels[4:7]))
  counts <- c(designs$candidates[i], sum(h$passed), sum(with_gap), n_class)
  funnel[[id]] <- data.frame(model = mo, design = dn, exposure = ex, stage = factor(stage_levels, stage_levels),
                             n = as.vector(counts))
  g <- h$cpg[with_gap]
  sl <- set_reversibility(B(g, pre_gsm), B(g, post_gsm), B(g, ctrl_gsm), sign(h$coef[with_gap]),
                          PARAMS$rev_boot, PARAMS$rev_conf)
  set_level[[id]] <- cbind(model = mo, design = dn, exposure = ex, sl)
  comparison[[id]] <- data.frame(
    designs[i, c("model", "design", "exposure", "label", "lambda_selection", "candidates", "passed")],
    with_gap = sum(with_gap), reversible = counts[[4]], partial = counts[[5]], persistent = counts[[6]],
    undetermined = counts[[7]],
    median_recovered_fraction_cpg = if (any(with_gap)) round(median(r$frac[with_gap]), 2) else NA,
    set_recovered_fraction = round(sl$frac, 2), set_recovered_lo = round(sl$frac_lo, 2),
    set_recovered_hi = round(sl$frac_hi, 2), set_change_p = signif(sl$change_p, 2))
}
funnel <- bind_rows_df(funnel)
comparison <- bind_rows_df(comparison)
set_level <- signif_df(bind_rows_df(set_level), 3)
per_cpg <- signif_df(bind_rows_df(per_cpg), 4)
write.csv(funnel, file.path(DIRS$tables, "funnel.csv"), row.names = FALSE)
write.csv(comparison, file.path(DIRS$tables, "design_comparison.csv"), row.names = FALSE)
write.csv(set_level, file.path(DIRS$tables, "reversibility_set_level.csv"), row.names = FALSE)
if (nrow(per_cpg)) write.csv(per_cpg, file.path(DIRS$tables, "reversibility.csv"), row.names = FALSE)

print(comparison[, c("model", "design", "exposure", "candidates", "passed", "with_gap", "persistent",
                     "set_recovered_fraction", "set_recovered_lo", "set_recovered_hi", "set_change_p")], row.names = FALSE)
for (i in seq_len(nrow(comparison))) {
  cm <- comparison[i, ]
  record_number("11", sprintf("funnel_%s_%s_%s", cm$design, cm$exposure, cm$model),
                sprintf("%s candidates -> %d passed -> %d with gap -> %d reversible, %d partial, %d persistent, %d undetermined; set recovered fraction %s [%s, %s]",
                        cm$candidates, cm$passed, cm$with_gap, cm$reversible, cm$partial, cm$persistent,
                        cm$undetermined, cm$set_recovered_fraction, cm$set_recovered_lo, cm$set_recovered_hi),
                cm$label)
  if (cm$passed == 0) {
    log_decision("11", sprintf("design %s (%s, %s): the funnel is empty after replication", cm$design, cm$exposure, cm$model),
                 "no CpG passed the replication / consistency check; this combination gives Aims 2-3 nothing")
  }
}

# ---- Cell composition level -------------------------------------------------------------------------
# Fraction ~ exposure + age + sex (+ BMI) in HEPADIP non-operated and GSE61256,
# replicated when p < 0.05 with the same sign in both; then the paired shift.
# The EpiSCORE fractions of the model: hepatocytes and immune cells.
frac_types <- c("Hep", "Immune")
comp <- list()
for (ex in PARAMS$aim1_exposures) for (adj in c("with_bmi", "no_bmi")) for (sn in names(AIM1_SETS)) {
  ph <- analysis_samples(final, fractions, AIM1_SETS[[sn]], ex, c("age", "sex", "bmi", frac_types))
  for (ft in frac_types) {
    co <- summary(lm(reformulate(c("x", "age", "sex", if (adj == "with_bmi") "bmi"), ft), data = ph))$coefficients["x", ]
    comp[[paste(ex, adj, sn, ft)]] <- data.frame(exposure = ex, adjustment = adj, set = sn, fraction = ft,
                                                 n = nrow(ph), coef = co[[1]], se = co[[2]], p = co[[4]])
  }
}
comp <- bind_rows_df(comp)
fmat <- t(as.matrix(fractions[match(c(pre_gsm, post_gsm, ctrl_gsm), fractions$gsm), frac_types]))
colnames(fmat) <- c(pre_gsm, post_gsm, ctrl_gsm)
rv_f <- reversibility(fmat[, pre_gsm, drop = FALSE], fmat[, post_gsm, drop = FALSE], fmat[, ctrl_gsm, drop = FALSE],
                      B = PARAMS$rev_boot, conf = PARAMS$rev_conf)
rv_f$cpg <- NULL
comp_funnel <- list()
for (ex in PARAMS$aim1_exposures) for (adj in c("with_bmi", "no_bmi")) {
  sel <- function(sn) { x <- comp[comp$exposure == ex & comp$adjustment == adj & comp$set == sn, ]; x[match(frac_types, x$fraction), ] }
  cd <- sel("repl_nonop"); cr <- sel("disc_all"); rv <- rv_f
  replicated <- cd$p < 0.05 & cr$p < 0.05 & sign(cd$coef) == sign(cr$coef)
  # Gaps in the fractions are a few percentage points, so shift / gap is too
  # unstable to classify; fractions are judged by the paired shift instead.
  cls <- ifelse(!replicated, "not replicated",
         ifelse(rv$shift_p < 0.05 & sign(rv$shift) == sign(rv$gap), "recovers",
         ifelse(rv$shift_p < 0.05, "moves away from controls", "no detectable change")))
  comp_funnel[[paste(ex, adj)]] <- data.frame(
    exposure = ex, adjustment = adj, fraction = frac_types,
    coef_hepadip_nonop = cd$coef, p_hepadip_nonop = cd$p, coef_gse61256 = cr$coef, p_gse61256 = cr$p,
    replicated = replicated, rv, post_minus_ctrl = rv$post_mean - rv$ctrl_mean, class = cls)
}
comp_funnel <- signif_df(bind_rows_df(comp_funnel), 3)
write.csv(comp, file.path(DIRS$tables, "composition_association.csv"), row.names = FALSE)
write.csv(comp_funnel, file.path(DIRS$tables, "composition_funnel.csv"), row.names = FALSE)
print(comp_funnel[, c("exposure", "adjustment", "fraction", "replicated", "gap", "shift", "shift_p", "post_minus_ctrl",
                      "class")], row.names = FALSE)
for (i in which(comp_funnel$replicated)) {
  cf <- comp_funnel[i, ]
  record_number("11", sprintf("composition_%s_%s_%s", cf$fraction, cf$exposure, cf$adjustment),
                sprintf("replicated; shift after surgery %.3f (p = %.2g), after minus controls %.3f; %s",
                        cf$shift, cf$shift_p, cf$post_minus_ctrl, cf$class),
                "cell fraction associated with the exposure in both cohorts, and its recovery after surgery")
}

# ---- Candidates for Aim 3 ----------------------------------------------------------------------------
# A ranked list, not a filter (meQTL instruments cut it further in Aim 3):
# persistent CpGs first, then undetermined ones with recovery below rev_full.
cand <- data.frame()
if (nrow(per_cpg)) {
  cand <- per_cpg[per_cpg$passed & (per_cpg$class == "persistent" |
                                     (per_cpg$class == "undetermined" & per_cpg$frac < PARAMS$rev_full)), ]
  cand <- cand[order(cand$model != PARAMS$aim1_main$model, cand$design != PARAMS$aim1_main$design,
                     cand$model, cand$design, cand$exposure, cand$class != "persistent", cand$frac_hi), ]
  cand$rank <- ave(seq_len(nrow(cand)), cand$model, cand$design, cand$exposure, FUN = seq_along)
}
write.csv(cand, file.path(DIRS$tables, "aim3_candidates.csv"), row.names = FALSE)

# ---- Aim 2 summary and the main CpGs ------------------------------------------------------------------
# Neither design used the 22 operated people to select CpGs, so the recovered
# fractions are free of regression to the mean.
cmp <- comparison
cmp$role <- design_role(cmp$design, cmp$model, main)
cmp$funnel <- sprintf("%d -> %d -> %d -> %d", cmp$candidates, cmp$passed, cmp$with_gap, cmp$persistent)
cmp$set_recovery <- ifelse(is.na(cmp$set_recovered_fraction), "",
                           sprintf("%.2f [%.2f; %.2f]", cmp$set_recovered_fraction, cmp$set_recovered_lo, cmp$set_recovered_hi))
aim2_summary <- cmp[order(match(cmp$role, ROLE_ORDER), cmp$exposure, cmp$design),
                    c("role", "model", "design", "exposure", "candidates", "passed", "with_gap", "reversible", "partial",
                      "persistent", "undetermined", "funnel", "median_recovered_fraction_cpg", "set_recovery",
                      "set_change_p")]
rownames(aim2_summary) <- NULL
write.csv(aim2_summary, file.path(DIRS$tables, "aim2_summary.csv"), row.names = FALSE)
md <- aim2_summary[, c("role", "model", "design", "exposure", "funnel", "set_recovery", "set_change_p")]
md$funnel <- gsub("->", "→", md$funnel)
names(md) <- c("Role", "Model", "Design", "Exposure", "Candidates → replicated → gap → persistent",
               "Set-level recovery [95% CI]", "Paired p")
write_md_table(md, file.path(DIRS$tables, "aim2_summary.md"))
print(aim2_summary[, c("role", "design", "exposure", "funnel", "set_recovery", "set_change_p")], row.names = FALSE)

# The CpGs of the Aim 1 result (step 10) with their reversibility.
m2 <- per_cpg[per_cpg$model == main$model & per_cpg$design == main$design & per_cpg$passed,
              c("exposure", "cpg", "ctrl_mean", "pre_mean", "post_mean", "gap", "shift", "shift_lo", "shift_hi", "shift_p",
                "frac", "frac_lo", "frac_hi", "class")]
m1 <- res1$main_cpgs[, c("exposure", "cpg", "gene", "direction", "assoc_coef", "eqtm_replicated_gene")]
cpgs_main <- merge(m1, m2, by = c("exposure", "cpg"), sort = FALSE)
cpgs_main <- cpgs_main[order(cpgs_main$exposure, cpgs_main$class != "persistent", cpgs_main$frac_hi), ]
rownames(cpgs_main) <- NULL
write.csv(cpgs_main, file.path(DIRS$tables, "aim2_cpgs_main.csv"), row.names = FALSE)
for (ex in unique(cpgs_main$exposure)) {
  m <- cpgs_main[cpgs_main$exposure == ex, ]
  record_number("11", paste0("main_cpgs_persistent_", ex), sum(m$class == "persistent"),
                sprintf("persistent CpGs of the main result; %d of them with a methylation-expression link in both cohorts",
                        sum(m$class == "persistent" & m$eqtm_replicated_gene != "")))
}
saveRDS(list(per_cpg = per_cpg, comparison = comparison, funnel = funnel, set_level = set_level,
             composition = comp_funnel, composition_association = comp,
             samples = list(pre = pre_gsm, post = post_gsm, ctrl = ctrl_gsm)),
        file.path(DIRS$interim, "aim2_results.rds"))
saveRDS(list(candidates = cand, set_level = set_level, composition = comp_funnel),
        file.path(DIRS$interim, "aim3_candidates.rds"))
step_end("11", t0)
