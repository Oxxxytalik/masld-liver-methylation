# =============================================================================
# scripts/09_aim1_designs.R  -  Aim 1: which liver CpGs go with MASLD
#
#   1. One limma fit per analysis set, exposure and model (M-values):
#        primary  ~ exposure + age + sex + BMI + Hep + Immune + SVs   pre-specified, null
#        no_bmi   ~ exposure + age + sex + Hep + Immune               working model (step 11)
#      plus the model ladder (config.R, aim1_ladder), which adds one adjustment
#      at a time.
#   2. Two-stage selection in two designs (config.R, AIM1_DESIGNS). The main
#      design is C: HEPADIP without the 22 operated people discovers (p < 1e-4),
#      and GSE61256 replicates (one-sided FDR < 0.05 within the candidates).
#   3. Collinearity of exposure and BMI, and the agreement of the two cohorts
#      on each rung of the ladder. Both are read by step 11.
# =============================================================================

source("config.R")
t0 <- step_start("09", "Aim 1: association with MASLD, designs and model ladder")
require_packages(c("limma", "sva"), "step 09")
for (f in c("qc_disc_liver.rds", "qc_repl_liver.rds", "samples_final.rds", "cell_fractions.rds")) {
  assert_file(file.path(DIRS$interim, f), "steps 04, 07 and 08")
}
final <- readRDS(file.path(DIRS$interim, "samples_final.rds"))
fractions <- readRDS(file.path(DIRS$interim, "cell_fractions.rds"))
key <- function(set, ex, mo) paste(set, ex, mo, sep = ":")

# Both cohorts on the CpGs that passed QC in both, so the designs can combine them.
beta <- list(discovery = readRDS(file.path(DIRS$interim, "qc_disc_liver.rds"))$beta,
             replication = readRDS(file.path(DIRS$interim, "qc_repl_liver.rds"))$beta)
cpgs <- sort(intersect(rownames(beta$discovery), rownames(beta$replication)))
M <- lapply(beta, function(b) beta_to_m(b[cpgs, , drop = FALSE]))
rm(beta); invisible(gc(verbose = FALSE))
message(sprintf("%d CpGs passed quality control in both cohorts.", length(cpgs)))
record_number("09", "cpgs_tested", length(cpgs), "CpGs tested in every design (passed QC in both cohorts)")

# ---- 1. Fits ----------------------------------------------------------------------------------
specs <- c(lapply(PARAMS$aim1_models, c, role = "funnel"), lapply(PARAMS$aim1_ladder, c, role = "ladder"))
fits <- list(); fit_info <- list()
for (mo in names(specs)) for (ex in PARAMS$aim1_exposures) for (sn in names(AIM1_SETS)) {
  sp <- specs[[mo]]; set <- AIM1_SETS[[sn]]; id <- key(sn, ex, mo)
  ph <- analysis_samples(final, fractions, set, ex, sp$covariates)
  assert_that(all(ph$gsm %in% colnames(M[[set$cohort]])), "Samples of set ", sn, " missing from the methylation data.")
  fit <- fit_ewas(M[[set$cohort]][, ph$gsm, drop = FALSE], ph, sp$covariates, isTRUE(sp$sva),
                  PARAMS$aim1_sv_max, PARAMS$n_var_sva)
  fits[[id]] <- fit$stats
  fit_info[[id]] <- data.frame(
    model = mo, role = sp$role, set = sn, exposure = ex, cohort = set$cohort, subset = set$subset,
    n = fit$n, dropped = attr(ph, "dropped"),
    groups = if (ex == "masld") sprintf("%d MASLD / %d non-MASLD", sum(ph$x == 1), sum(ph$x == 0))
             else sprintf("NAS 0-%g, median %g", max(ph$x), median(ph$x)),
    n_sv = fit$n_sv, df_residual = fit$df_residual, lambda = round(fit$lambda, 3),
    hits_fdr = sum(p.adjust(fit$stats$p, "BH") < PARAMS$fdr), hits_ewas = sum(fit$stats$p < PARAMS$ewas_p))
  message(sprintf("[%s] n = %d, SVs %d, lambda %.2f", id, fit$n, fit$n_sv, fit$lambda))
}
fit_info <- bind_rows_df(fit_info)
write.csv(fit_info, file.path(DIRS$tables, "aim1_fits.csv"), row.names = FALSE)
info_of <- function(sn, ex, mo) fit_info[fit_info$set == sn & fit_info$exposure == ex & fit_info$model == mo, ]
for (i in which(fit_info$role == "funnel" & fit_info$lambda > 1.2)) {
  log_decision("09", sprintf("fit %s:%s:%s has genomic inflation %.2f", fit_info$set[i], fit_info$exposure[i],
                             fit_info$model[i], fit_info$lambda[i]),
               "lambda above 1.2: residual confounding or a broad true signal; replication in the other cohort decides")
}

# ---- 2. Designs -------------------------------------------------------------------------------
hits <- list(); designs <- list(); meta_stats <- list()
for (mo in names(PARAMS$aim1_models)) for (ex in PARAMS$aim1_exposures) for (dn in names(AIM1_DESIGNS)) {
  d <- AIM1_DESIGNS[[dn]]; id <- key(dn, ex, mo)
  sets <- if (d$type == "meta") d$sets else c(d$discovery, d$replication)
  if (d$type == "replication") {
    h <- select_replication(fits[[key(d$discovery, ex, mo)]], fits[[key(d$replication, ex, mo)]], PARAMS)
    lambda_sel <- info_of(d$discovery, ex, mo)$lambda
    n_fdr <- info_of(d$discovery, ex, mo)$hits_fdr
    chance <- nrow(h) * PARAMS$aim1_rep_p / 2      # same-sign p < 0.05 expected by chance
    check <- sprintf("discovery p < %g; replication FDR < %g (one-sided) within the candidates",
                     PARAMS$aim1_disc_p, PARAMS$aim1_rep_fdr)
  } else {
    s <- select_meta(fits[[key(d$sets[1], ex, mo)]], fits[[key(d$sets[2], ex, mo)]], PARAMS)
    h <- s$hits; meta_stats[[id]] <- s$meta
    lambda_sel <- genomic_lambda(s$meta$p)
    n_fdr <- nrow(h)
    chance <- NA_real_
    check <- sprintf("meta FDR < %g; same sign in both cohorts, heterogeneity p > %g", PARAMS$fdr, PARAMS$aim1_het_p)
  }
  h$coef_disc_cohort <- fits[[key(sets[grepl("^disc", sets)][1], ex, mo)]][h$cpg, "coef"]
  h$coef_repl_cohort <- fits[[key(sets[grepl("^repl", sets)][1], ex, mo)]][h$cpg, "coef"]
  if (nrow(h)) hits[[id]] <- cbind(model = mo, design = dn, exposure = ex, h, stringsAsFactors = FALSE)
  designs[[id]] <- data.frame(
    model = mo, design = dn, exposure = ex, label = d$label, type = d$type, sets = paste(sets, collapse = " + "),
    n_samples = paste(sapply(sets, function(sn) info_of(sn, ex, mo)$n), collapse = " + "),
    lambda_selection = round(lambda_sel, 3), hits_fdr = n_fdr, candidates = nrow(h),
    replicated_nominal = if (d$type == "meta") NA else sum(h$replicated_nominal),
    nominal_expected_by_chance = round(chance, 1), passed = sum(h$passed), check = check)
}
designs <- bind_rows_df(designs)
hits <- if (length(hits)) bind_rows_df(hits) else NULL
write.csv(designs, file.path(DIRS$tables, "aim1_designs.csv"), row.names = FALSE)
print(designs[, c("model", "design", "exposure", "n_samples", "lambda_selection", "candidates",
                  "replicated_nominal", "nominal_expected_by_chance", "passed")], row.names = FALSE)
for (i in seq_len(nrow(designs))) {
  record_number("09", sprintf("design_%s_%s_%s", designs$design[i], designs$exposure[i], designs$model[i]),
                sprintf("%s candidates, %d passed (%s)", designs$candidates[i], designs$passed[i], designs$check[i]),
                designs$label[i])
}

# ---- 3. Why BMI matters: collinearity and model ladder ---------------------------------------------
# In GSE61256 almost every obese person is a patient and every lean person a control.
colli <- list()
for (ex in PARAMS$aim1_exposures) for (sn in names(AIM1_SETS)) {
  ph <- analysis_samples(final, fractions, AIM1_SETS[[sn]], ex, c("age", "sex", "bmi"))
  ct <- cor.test(ph$x, ph$bmi)
  colli[[paste(ex, sn)]] <- data.frame(exposure = ex, set = sn, n = nrow(ph), pearson_r = round(unname(ct$estimate), 3),
                                       p = signif(ct$p.value, 2),
                                       spearman_rho = round(cor(ph$x, ph$bmi, method = "spearman"), 3))
}
colli <- bind_rows_df(colli)
write.csv(colli, file.path(DIRS$tables, "aim1_collinearity.csv"), row.names = FALSE)
for (i in which(colli$set %in% c("disc_all", "repl_nonop") & colli$exposure == "nas")) {
  record_number("09", sprintf("r_nas_bmi_%s", colli$set[i]), colli$pearson_r[i],
                sprintf("Pearson correlation of NAS with BMI, %s (n = %d)", colli$set[i], colli$n[i]))
}

# Agreement of the two independent sets of design C (GSE61256, HEPADIP non-operated)
# as adjustments are added; the side rung adds SVs without BMI.
rungs <- c(age_sex = "age, sex", no_bmi = "+ hepatocyte and immune fractions (no_bmi)", plus_bmi = "+ BMI",
           primary = "+ BMI + surrogate variables (primary)", no_bmi_sv = "no_bmi + surrogate variables (side rung)")
ladder <- list()
for (ex in PARAMS$aim1_exposures) for (r in names(rungs)) {
  a <- fits[[key("disc_all", ex, r)]]; b <- fits[[key("repl_nonop", ex, r)]]
  if (is.null(a) || is.null(b)) next
  ia <- info_of("disc_all", ex, r); ib <- info_of("repl_nonop", ex, r)
  ladder[[paste(ex, r)]] <- data.frame(
    exposure = ex, rung = r, adjustment = rungs[[r]],
    lambda_gse61256 = ia$lambda, lambda_hepadip_nonop = ib$lambda,
    fdr_hits_gse61256 = ia$hits_fdr, fdr_hits_hepadip_nonop = ib$hits_fdr,
    t_agreement = t_agreement(a, b))
}
ladder <- bind_rows_df(ladder)
write.csv(ladder, file.path(DIRS$tables, "aim1_model_ladder.csv"), row.names = FALSE)
message("\nModel ladder (t_agreement: correlation of t-statistics, GSE61256 vs HEPADIP non-operated):")
print(ladder[, c("exposure", "rung", "lambda_gse61256", "lambda_hepadip_nonop", "t_agreement")], row.names = FALSE)

# ---- QQ plots of the funnel models --------------------------------------------------------------
for (mo in names(PARAMS$aim1_models)) {
  save_png(file.path(DIRS$figures, sprintf("aim1_qq_%s.png", mo)), {
    op <- par(mfrow = c(length(PARAMS$aim1_exposures), length(AIM1_SETS)), mar = c(4, 4, 3, 1))
    for (ex in PARAMS$aim1_exposures) for (sn in names(AIM1_SETS)) {
      i <- info_of(sn, ex, mo)
      qq_plot(fits[[key(sn, ex, mo)]]$p, sprintf("%s\nn = %d, lambda = %.2f", key(sn, ex, mo), i$n, i$lambda))
    }
    par(op)
  }, width = 2400, height = 1300)
}

# ---- Save ---------------------------------------------------------------------------------------
# Funnel fits genome-wide; ladder fits only at the candidate CpGs (read by step 11).
cand <- if (is.null(hits)) character(0) else unique(hits$cpg)
role <- setNames(fit_info$role, key(fit_info$set, fit_info$exposure, fit_info$model))[names(fits)]
saveRDS(list(fits = fits[role == "funnel"], ladder_fits = lapply(fits[role == "ladder"], function(s) s[cand, , drop = FALSE]),
             meta = meta_stats, fit_info = fit_info, cpgs = cpgs),
        file.path(DIRS$interim, "aim1_stats.rds"))
saveRDS(list(hits = hits, designs = designs), file.path(DIRS$interim, "aim1_hits.rds"))
step_end("09", t0)
