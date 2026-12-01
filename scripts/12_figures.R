# =============================================================================
# scripts/12_figures.R  -  figures of the Aim 1 funnel and of the model without BMI
#
#   fig_funnel          CpGs left at each stage, per design and model
#   fig_concordance     effects of the main design in the two cohorts
#   fig_nobmi_evidence  a ladder, b effect kept with SVs or BMI, c BMI and age
#                       sensitivity, d promoter control (checks E2-E7 of step 10)
#   fig_composition     hepatocyte and immune fractions by group, before and after surgery
#   fig_set_score       one score per biopsy over the main CpGs
#   fig_set_level       recovered fraction of the gap per design (forest plot)
#   fig_eqtm            methylation-expression links of the main CpGs
#   figure_guide.md     which statement each figure supports
# =============================================================================

source("config.R")
t0 <- step_start("12", "figures of the Aim 1 funnel and of the model without BMI")
for (f in c("aim1_hits.rds", "aim2_results.rds", "aim1_results.rds", "samples_final.rds", "cell_fractions.rds")) {
  assert_file(file.path(DIRS$interim, f), "steps 07-11")
}
aim1 <- readRDS(file.path(DIRS$interim, "aim1_hits.rds"))
fr <- readRDS(file.path(DIRS$interim, "aim2_results.rds"))
res <- readRDS(file.path(DIRS$interim, "aim1_results.rds"))
final <- readRDS(file.path(DIRS$interim, "samples_final.rds"))
fractions <- readRDS(file.path(DIRS$interim, "cell_fractions.rds"))
main <- PARAMS$aim1_main
d_main <- AIM1_DESIGNS[[main$design]]
exposures <- PARAMS$aim1_exposures
models <- names(PARAMS$aim1_models)
usable <- final[final$exclude_reason == "", ]
set_names <- c(disc_all = "GSE61256", repl_nonop = "HEPADIP, non-operated")
ex_names <- c(masld = "MASLD (0/1)", nas = "NAS (per point)")
ex_cols <- c(masld = "#d1495b", nas = "#1b6ca8")
col_main <- "#d1495b"; col_ref <- "#1b6ca8"

main_cpg <- fr$per_cpg[fr$per_cpg$model == main$model & fr$per_cpg$design == main$design & fr$per_cpg$passed, ]
main_hits <- aim1$hits[aim1$hits$model == main$model & aim1$hits$design == main$design, ]
beta <- res$beta_main

# GSE61256 by diagnosis, HEPADIP controls and biopsy pairs, for group_panel() (R/fn_aim1.R).
disc_cs <- usable[usable$cohort == "discovery" & usable$use_cross_sectional & usable$status %in% GROUP_LEVELS, ]
pre_gsm <- fr$samples$pre; post_gsm <- fr$samples$post; ctrl_gsm <- fr$samples$ctrl
panel <- function(value_of, ylab, title) {
  group_panel(value_of(disc_cs$gsm), disc_cs$status, value_of(ctrl_gsm), value_of(pre_gsm), value_of(post_gsm), ylab, title)
}

# ---- 1. Funnel ------------------------------------------------------------------------------------------------
stages <- c("discovery candidates", "replicated / consistent", "with disease gap", "persistent")
dcols <- setNames(c("#d1495b", "#00798c", "#1b6ca8", "#edae49")[seq_along(AIM1_DESIGNS)], names(AIM1_DESIGNS))
save_png(file.path(DIRS$figures, "fig_funnel.png"), {
  op <- par(mfrow = c(length(models), length(exposures)), mar = c(8, 4.5, 2.5, 1))
  for (mo in models) for (ex in exposures) {
    f <- fr$funnel[fr$funnel$exposure == ex & fr$funnel$model == mo & fr$funnel$stage %in% stages, ]
    ymax <- max(1, log10(f$n + 1), na.rm = TRUE)
    plot(NA, xlim = c(0.8, length(stages) + 0.2), ylim = c(0, ymax * 1.12), xaxt = "n", xlab = "",
         ylab = "log10(CpGs + 1)", cex.main = 0.9,
         main = sprintf("%s, model %s (%s)", ex_names[ex], mo, if (mo == main$model) "working" else "pre-specified"))
    axis(1, at = seq_along(stages), labels = stages, las = 2, cex.axis = 0.7)
    for (d in names(AIM1_DESIGNS)) {
      fd <- f[f$design == d, ]
      n <- fd$n[match(stages, as.character(fd$stage))]
      lines(seq_along(stages), log10(n + 1), col = dcols[d], lwd = if (d == main$design) 3 else 1.5)
      points(seq_along(stages), log10(n + 1), col = dcols[d], pch = 19)
      if (d == main$design) text(seq_along(stages), log10(n + 1), n, pos = 3, cex = 0.75, col = dcols[d])
    }
    legend("topright", legend = ifelse(names(AIM1_DESIGNS) == main$design, paste(names(AIM1_DESIGNS), "(main)"),
                                       names(AIM1_DESIGNS)),
           col = dcols, lwd = 2, bty = "n", cex = 0.7)
  }
  par(op)
}, width = 2200, height = 750 * length(models))

# ---- 2. Concordance of the main design ---------------------------------------------------------------------------
if (nrow(main_hits)) {
  save_png(file.path(DIRS$figures, "fig_concordance.png"), {
    op <- par(mfrow = c(1, length(exposures)), mar = c(4.5, 4.5, 3.5, 1))
    for (ex in exposures) {
      h <- main_hits[main_hits$exposure == ex, ]
      if (!nrow(h)) { plot.new(); title(paste(ex, ": no candidates")); next }
      lim <- range(c(h$coef, h$rep_coef), na.rm = TRUE)
      plot(h$coef, h$rep_coef, pch = 19, cex = 0.6, col = ifelse(h$passed, col_main, "grey70"), xlim = lim, ylim = lim,
           xlab = sprintf("effect in %s (discovery), M-value per unit exposure", set_names[d_main$discovery]),
           ylab = sprintf("effect in %s (replication), M-value", set_names[d_main$replication]),
           main = sprintf("%s: %d candidates, %d replicated (red)\nsame sign %.0f%% (chance 50%%)", ex_names[ex],
                          nrow(h), sum(h$passed), 100 * mean(sign(h$coef) == sign(h$rep_coef), na.rm = TRUE)),
           cex.main = 0.85)
      abline(h = 0, v = 0, col = "grey50"); abline(0, 1, lty = 2, col = "grey50")
    }
    par(op)
  }, width = 2200, height = 1100)
}

# ---- 3. Why the model without BMI works ----------------------------------------------------------------------------
lad <- res$ladder
rung_lab <- c(age_sex = "age, sex", no_bmi = "+ cells\n(no_bmi)", plus_bmi = "+ cells\n+ BMI",
              primary = "+ cells + BMI\n+ SVs (primary)", no_bmi_sv = "+ cells\n+ SVs")
rungs <- intersect(names(rung_lab), lad$rung)
save_png(file.path(DIRS$figures, "fig_nobmi_evidence.png"), {
  op <- par(mfrow = c(2, 2), mar = c(6, 5, 4, 1))
  # a. model ladder
  m <- t(sapply(exposures, function(ex) {
    l <- lad[lad$exposure == ex, ]
    l$t_agreement[match(rungs, l$rung)]
  }))
  dimnames(m) <- list(exposures, rung_lab[rungs])
  barplot(m, beside = TRUE, col = ex_cols[exposures], ylim = range(c(0, m, 0.6), na.rm = TRUE), las = 1,
          cex.names = 0.7, ylab = "agreement of t-statistics\nGSE61256 vs HEPADIP non-operated",
          main = "a. Cell fractions reduce, BMI or SVs remove the association shared by the cohorts", cex.main = 0.85)
  abline(h = 0)
  legend("topright", legend = ex_names[exposures], fill = ex_cols[exposures], bty = "n", cex = 0.75)
  # b. effect kept at the main CpGs
  rt <- res$retain
  if (!is.null(rt) && nrow(rt)) {
    added <- factor(rep(c("+ SVs", "+ BMI"), each = nrow(rt)), c("+ SVs", "+ BMI"))
    exg <- factor(rep(rt$exposure, 2), exposures)
    v <- pmin(pmax(100 * c(rt$ratio_sv, rt$ratio_bmi), -50), 200)
    boxplot(v ~ exg + added, col = rep(ex_cols[exposures], 2), las = 1, xlab = "", cex.axis = 0.7,
            names = rep(ex_names[exposures], 2), ylab = "% of the no_bmi effect kept\n(clipped to -50..200)",
            main = "b. Effect kept at the main CpGs when SVs or BMI are added", cex.main = 0.85)
    k <- length(exposures)
    mtext(levels(added), side = 1, line = 2.5, at = (seq_along(levels(added)) - 1) * k + (k + 1) / 2, cex = 0.75)
    abline(h = c(0, 100), lty = 2, col = "grey40")
  } else { plot.new(); title("b. no CpGs") }
  # c. BMI and age association among people without MASLD
  sh <- sapply(exposures, function(ex) {
    c_ <- main_cpg$cpg[main_cpg$exposure == ex]
    100 * c(BMI = mean(res$p_bmi[c_] < 0.05, na.rm = TRUE), age = mean(res$p_age[c_] < 0.05, na.rm = TRUE))
  })
  mm <- cbind(sh, 100 * c(BMI = mean(res$p_bmi < 0.05, na.rm = TRUE), age = mean(res$p_age < 0.05, na.rm = TRUE)))
  colnames(mm) <- c(paste(ex_names[exposures], "CpGs"), "all CpGs")
  b <- barplot(mm, beside = TRUE, col = c("#edae49", "#00798c"), las = 1, ylab = "% of CpGs with p < 0.05",
               cex.names = 0.75, ylim = c(0, 100),
               main = sprintf("c. BMI and age association in %d HEPADIP people without MASLD", res$n_ref), cex.main = 0.85)
  text(b, mm, sprintf("%.0f", mm), pos = 3, cex = 0.7)
  legend("topright", legend = c("BMI", "age"), fill = c("#edae49", "#00798c"), bty = "n", cex = 0.75)
  abline(h = 5, lty = 2, col = "grey40")
  # d. promoter control of the methylation-expression links
  e <- res$eqtm
  e <- if (nrow(e)) e[e$cohort == "replication" & !is.na(e$p) & e$p < 0.05, ] else e
  if (nrow(e)) {
    shn <- 100 * c(promoter = mean(e$coef[e$promoter] < 0), `gene body` = mean(e$coef[!e$promoter] < 0))
    b <- barplot(shn, col = c(col_main, col_ref), ylim = c(0, 110), las = 1, ylab = "% negative links",
                 main = "d. Methylation vs expression (HEPADIP, p < 0.05):\npromoter methylation with lower expression expected",
                 cex.main = 0.85)
    text(b, shn, sprintf("n = %d", c(sum(e$promoter), sum(!e$promoter))), pos = 3, cex = 0.75)
    abline(h = 50, lty = 2, col = "grey40")
  } else { plot.new(); title("d. no methylation-expression links") }
  par(op)
}, width = 2200, height = 1800)

# ---- 4. Cell composition --------------------------------------------------------------------------------------------
save_png(file.path(DIRS$figures, "fig_composition.png"), {
  op <- par(mfrow = c(1, 2), mar = c(7, 4.5, 3.5, 1))
  for (col in c("Hep", "Immune")) {
    panel(function(gsm) fractions[[col]][match(gsm, fractions$gsm)],
          ylab = sprintf("%s fraction (EpiSCORE)", c(Hep = "hepatocyte", Immune = "immune (Kupffer + lymphocytes)")[col]),
          title = c(Hep = "Hepatocytes: fewer with MASLD; back to the control level after surgery",
                    Immune = "Immune cells: more with MASLD; back to the control level after surgery")[col])
  }
  par(op)
}, width = 2400, height = 1200)

# ---- 5. Set score per biopsy ----------------------------------------------------------------------------------------
scores <- list()
save_png(file.path(DIRS$figures, "fig_set_score.png"), {
  op <- par(mfrow = c(1, length(exposures)), mar = c(7, 4.5, 3.5, 1))
  for (ex in exposures) {
    m <- main_cpg[main_cpg$exposure == ex & main_cpg$class != "no gap", ]
    if (nrow(m) < 3) { plot.new(); title(paste(ex, ": fewer than three CpGs with a gap")); next }
    s <- sign(m$assoc_coef)
    ctrl_b <- beta$replication[m$cpg, ctrl_gsm, drop = FALSE]
    sd_disc <- set_scores(beta$discovery[m$cpg, disc_cs$gsm, drop = FALSE], ctrl_b, s)
    sd_ctrl <- set_scores(ctrl_b, ctrl_b, s)
    sd_pre <- set_scores(beta$replication[m$cpg, pre_gsm, drop = FALSE], ctrl_b, s)
    sd_post <- set_scores(beta$replication[m$cpg, post_gsm, drop = FALSE], ctrl_b, s)
    scores[[ex]] <- rbind(
      data.frame(exposure = ex, cohort = "discovery", gsm = disc_cs$gsm, group = as.character(disc_cs$status), score = sd_disc),
      data.frame(exposure = ex, cohort = "replication", gsm = ctrl_gsm, group = "Control", score = sd_ctrl),
      data.frame(exposure = ex, cohort = "replication", gsm = pre_gsm, group = "before surgery", score = sd_pre),
      data.frame(exposure = ex, cohort = "replication", gsm = post_gsm, group = "after surgery", score = sd_post))
    p_pair <- stats::t.test(sd_post, sd_pre, paired = TRUE)$p.value
    group_panel(sd_disc, disc_cs$status, sd_ctrl, sd_pre, sd_post, ylab = "set score (control SD units, controls = 0)",
                title = sprintf("%s: %d CpGs; after vs before surgery p = %.2g\n(GSE61256 for orientation: the CpGs had to replicate there)",
                                ex_names[ex], nrow(m), p_pair))
  }
  par(op)
}, width = 2400, height = 1200)
scores <- do.call(rbind, scores)
if (!is.null(scores)) write.csv(scores, file.path(DIRS$tables, "set_scores_main.csv"), row.names = FALSE)

# ---- 6. Set-level recovery per design ---------------------------------------------------------------------------------
sl <- fr$comparison[!is.na(fr$comparison$set_recovered_fraction), ]
if (nrow(sl)) {
  sl <- sl[order(sl$model != main$model, sl$exposure, sl$design != main$design, sl$design), ]
  save_png(file.path(DIRS$figures, "fig_set_level.png"), {
    op <- par(mar = c(4.5, 17, 3, 1))
    y <- rev(seq_len(nrow(sl)))
    lo <- pmax(sl$set_recovered_lo, -1.5); hi <- pmin(sl$set_recovered_hi, 2)
    cl <- ifelse(sl$design == main$design & sl$model == main$model, col_main, "black")
    plot(pmin(pmax(sl$set_recovered_fraction, -1.5), 2), y, xlim = c(-1.5, 2), pch = 19, yaxt = "n", ylab = "", col = cl,
         xlab = "recovered fraction of the disease gap (score over the CpG set), 95% interval",
         main = "Recovery after bariatric surgery (red: main result)", cex.main = 0.85)
    segments(lo, y, hi, y, col = cl)
    abline(v = c(0, 1), lty = 2, col = "grey40")
    axis(2, at = y, labels = sprintf("%s | %s | %s (%d CpGs)", sl$model, sl$design, sl$exposure, sl$with_gap),
         las = 1, cex.axis = 0.65)
    par(op)
  }, width = 2000, height = 300 + 45 * nrow(sl))
}

# ---- 7. Methylation-expression links ------------------------------------------------------------------------------------
e <- res$eqtm; w <- res$eqtm_wide
if (nrow(e) && nrow(w)) {
  save_png(file.path(DIRS$figures, "fig_eqtm.png"), {
    op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1))
    a <- e[e$cohort == "replication", ]
    plot(a$coef, -log10(a$p), pch = 19, cex = 0.7, col = ifelse(a$promoter, col_main, col_ref),
         xlab = "expression change per unit M-value (HEPADIP)", ylab = "-log10 p",
         main = "Methylation-expression links of the main CpGs\n(red: promoter CpG)", cex.main = 0.85)
    abline(v = 0, col = "grey50"); abline(h = -log10(0.05), lty = 2, col = "grey50")
    plot(w$coef.replication, w$coef.discovery, pch = 19, cex = 0.7, col = ifelse(w$replicated, col_main, "grey60"),
         xlab = "effect in HEPADIP", ylab = "effect in GSE61256",
         main = sprintf("Agreement between cohorts (red: replicated, %d of %d)", sum(w$replicated), nrow(w)),
         cex.main = 0.85)
    abline(h = 0, v = 0, col = "grey50")
    par(op)
  }, width = 2200, height = 1000)
}

# ---- Figure guide ---------------------------------------------------------------------------------------------------------
guide <- c(
  "# Figures and the statements they support",
  "",
  "| Figure | Step | Statement |",
  "|---|---|---|",
  "| aim1_qq_primary.png, aim1_qq_no_bmi.png | 09 | The pre-specified model shows no signal; the model without BMI shows a signal with moderate inflation |",
  sprintf("| fig_funnel.png | 12 | CpGs left at each stage, per design and model; design %s with model %s is the main result |",
          main$design, main$model),
  "| fig_concordance.png | 12 | CpGs selected in HEPADIP (non-operated) replicate in GSE61256 with the same sign |",
  "| fig_nobmi_evidence.png | 12 | a: BMI and SVs remove the association shared by the cohorts; b: at the main CpGs most of the effect stays when they are added; c: part of the CpGs are obesity-sensitive and most age-sensitive in people without MASLD; d: promoter methylation goes with lower expression |",
  "| fig_composition.png | 12 | MASLD: fewer hepatocytes, more immune cells; after surgery the composition returns to the control level |",
  "| fig_set_score.png | 12 | The main CpG set does not return to the control level after surgery |",
  "| fig_set_level.png | 12 | Recovered fraction of the set per design with 95% interval: no recovery toward the control level |",
  "| fig_eqtm.png | 12 | Methylation of the main CpGs goes with expression of their genes in both cohorts |",
  "",
  "Tables: aim1_summary and aim1_nobmi_evidence (step 10: replication and the checks E1-E7 behind fig_nobmi_evidence); aim2_summary and aim2_cpgs_main (step 11: reversibility).")
writeLines(guide, file.path(DIRS$figures, "figure_guide.md"), useBytes = TRUE)

step_end("12", t0)
