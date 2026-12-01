# =============================================================================
# scripts/08_deconvolution.R
#
# Purpose
#   Estimate cell-type proportions for every methylation sample and check
#   that the estimates behave as cell-type proportions should. The fractions
#   are the covariates Aim 1 uses to separate a change in tissue composition
#   from a change within cells (see R/fn_deconvolution.R for the rationale
#   and the two references).
#
# Checks (positive and negative controls)
#   1. Coverage: how many reference marker genes / CpGs survive our probe
#      filtering. A reference that is mostly filtered out cannot be trusted.
#   2. Wrong tissue: adipose and muscle samples run through the LIVER
#      reference must get a low hepatocyte fraction.
#   3. Expression: in people with both data types, each fraction must rise
#      with the expression of a gene specific to that cell type
#      (hepatocytes ~ ALB and a 17-gene hepatocyte panel, immune cells ~ PTPRC,
#      fibroblasts ~ COL1A1).
#   4. Agreement of the two references where they overlap in meaning
#      (hepatocytes ~ epithelial, Kupffer + lymphocytes ~ immune).
#   5. Biology: fractions by diagnosis and with NAS, and their change after
#      bariatric surgery. Inflammation should raise immune fractions; weight
#      loss should lower them. Reported, not used as a pass/fail criterion.
#
# Which fractions enter the models of Aim 1 is decided there, from the tables
# written here, and recorded in docs/decision_log.csv before the models run.
#
# Input   data/intermediate/qc_<dataset>.rds        (step 04)
#         data/intermediate/samples_final.rds       (step 07)
#         data/intermediate/expr_liver.rds          (step 05)
# Output  data/intermediate/cell_fractions.rds      data frame, one row per methylation sample
#         results/tables/cell_fractions.csv
#         results/tables/deconv_coverage.csv        reference coverage per dataset
#         results/tables/deconv_validation.csv      fraction vs marker-gene expression
#         results/tables/deconv_by_status.csv       median fraction per diagnosis and cohort
#         results/tables/deconv_nas.csv             correlation of each fraction with NAS
#         results/tables/deconv_surgery_change.csv  paired change after surgery
#         results/tables/deconv_correlations.csv    correlations among all fractions
#         results/figures/deconv_by_status.png
# =============================================================================

source("config.R")
t0 <- step_start("08", "cell-type deconvolution")

for (f in c("samples_final.rds", "expr_liver.rds")) assert_file(file.path(DIRS$interim, f), "steps 05 and 07")
final <- readRDS(file.path(DIRS$interim, "samples_final.rds"))
expr <- readRDS(file.path(DIRS$interim, "expr_liver.rds"))

episcore <- load_episcore()
epidish <- load_epidish()
liver_types <- setdiff(colnames(episcore$reference), "weight")     # Chol, EC, Hep, Kup, Lym
generic_types <- colnames(epidish$reference)                       # Epi, Fib, IC

# ---- Estimate fractions for every dataset ------------------------------------------------
fractions <- list()
coverage <- list()
for (key in names(METH)) {
  qc_file <- file.path(DIRS$interim, paste0("qc_", key, ".rds"))
  assert_file(qc_file, "scripts/04_qc_methylation.R")
  beta <- readRDS(qc_file)$beta
  message(sprintf("[%s] %d samples", key, ncol(beta)))
  es <- episcore_liver_fractions(beta, episcore, PARAMS$episcore_weight_min, PARAMS$deconv_maxit)
  ed <- epidish_generic_fractions(beta, epidish, PARAMS$deconv_maxit)
  fractions[[key]] <- data.frame(gsm = colnames(beta), dataset = key, tissue = METH[[key]]$tissue,
                                 es$fractions[colnames(beta), liver_types, drop = FALSE],
                                 ed$fractions[colnames(beta), generic_types, drop = FALSE],
                                 stringsAsFactors = FALSE, row.names = NULL)
  coverage[[key]] <- data.frame(dataset = key,
                                episcore_reference_genes = es$n_reference_genes,
                                episcore_genes_available = es$n_genes_available,
                                episcore_genes_used = es$n_genes_used,
                                epidish_reference_cpgs = ed$n_reference_probes,
                                epidish_cpgs_used = ed$n_probes_used, stringsAsFactors = FALSE)
  rm(beta); gc(verbose = FALSE)
}
fractions <- do.call(rbind, fractions)
rownames(fractions) <- NULL
fractions$Immune <- fractions$Kup + fractions$Lym    # all immune cells of the liver reference
coverage <- do.call(rbind, coverage)

# ---- 1. Coverage ---------------------------------------------------------------------------
write.csv(coverage, file.path(DIRS$tables, "deconv_coverage.csv"), row.names = FALSE)
print(coverage, row.names = FALSE)
record_number("08", "episcore_genes_used_disc_liver",
              sprintf("%d of %d", coverage$episcore_genes_used[coverage$dataset == "disc_liver"],
                      coverage$episcore_reference_genes[1]),
              "informative marker genes of the EpiSCORE liver reference covered by the filtered data")

# ---- 2. Wrong-tissue control ------------------------------------------------------------------
hep_by_tissue <- tapply(fractions$Hep, fractions$tissue, median)
message("Median hepatocyte fraction by tissue (liver reference):")
print(round(hep_by_tissue, 3))
for (ti in names(hep_by_tissue)) {
  record_number("08", paste0("median_hepatocyte_fraction_", ti), round(hep_by_tissue[[ti]], 3),
                "median estimated hepatocyte fraction; must be low outside liver")
}

# ---- 3. Fractions against marker-gene expression ------------------------------------------------
# Only usable liver samples with a linked expression sample; each cohort
# separately, because the cohorts were hybridized separately.
# Hepatocytes are checked against ALB and against a panel of hepatocyte genes
# (config.R, hepatocyte_panel): ALB is near its ceiling in liver.
panel_entrez <- stats::na.omit(expr$genes$entrez[match(PARAMS$hepatocyte_panel, expr$genes$symbol)])
panel_name <- sprintf("hepatocyte panel (%d genes)", length(PARAMS$hepatocyte_panel))
checks <- data.frame(
  reference   = c("EpiSCORE", "EpiSCORE", "EpiSCORE", "EpiSCORE", "EpiSCORE", "EpiDISH", "EpiDISH", "EpiDISH", "EpiDISH"),
  fraction    = c("Hep", "Hep", "Lym", "Kup", "Immune", "Epi", "Epi", "IC", "Fib"),
  gene_symbol = c("ALB", panel_name, "PTPRC", "PTPRC", "PTPRC", "ALB", panel_name, "PTPRC", "COL1A1"),
  stringsAsFactors = FALSE)
checks$entrez <- ifelse(checks$gene_symbol == panel_name, paste(panel_entrez, collapse = ";"),
                        unname(PARAMS$marker_genes[checks$gene_symbol]))
usable <- final[final$exclude_reason == "" & !is.na(final$expr_gsm), ]
validation <- do.call(rbind, lapply(unique(usable$cohort), function(co) {
  link <- data.frame(meth_gsm = usable$gsm[usable$cohort == co], expr_gsm = usable$expr_gsm[usable$cohort == co],
                     stringsAsFactors = FALSE)
  cbind(cohort = co, validate_fractions(fractions, expr$E, link, checks))
}))
# A check passes when the correlation is positive and unlikely to be chance.
validation$passed <- !is.na(validation$rho) & validation$rho > 0 & validation$p < 0.05
write.csv(validation, file.path(DIRS$tables, "deconv_validation.csv"), row.names = FALSE)
message("\nFractions against marker-gene expression (Spearman):")
shown <- validation[, c("cohort", "reference", "fraction", "gene_symbol", "n_genes", "n", "rho", "p", "passed")]
shown$rho <- round(shown$rho, 2)
shown$p <- signif(shown$p, 2)
print(shown, row.names = FALSE)
for (i in seq_len(nrow(validation))) {
  record_number("08", sprintf("validation_%s_%s_%s", validation$fraction[i],
                              gsub("[^A-Za-z0-9]+", "_", validation$gene_symbol[i]), validation$cohort[i]),
                sprintf("rho = %.2f, p = %.2g, n = %d", validation$rho[i], validation$p[i], validation$n[i]),
                "Spearman correlation of an estimated fraction with marker-gene expression in the same people")
}
# A fraction is supported in a cohort when at least one of its checks passes.
supported <- tapply(validation$passed, paste(validation$fraction, validation$cohort), any)
failed <- unique(sub(" .*$", "", names(supported)[!supported]))
if (length(failed)) {
  log_decision("08", paste0("fractions not supported by marker-gene expression in at least one cohort: ",
                            paste(failed, collapse = ", ")),
               "no significant positive correlation with the marker gene; interpret these fractions with caution and see deconv_validation.csv")
}

# ---- 4. Agreement between references and among fractions -------------------------------------------
liver_fr <- merge(fractions, final[final$exclude_reason == "", c("gsm", "cohort", "status", "nas", "surgery",
                                                                 "use_cross_sectional", "use_paired",
                                                                 "pair_id", "pair_role")], by = "gsm")
all_types <- c(liver_types, generic_types)
correlations <- round(cor(liver_fr[, all_types], method = "spearman"), 2)
write.csv(correlations, file.path(DIRS$tables, "deconv_correlations.csv"))
message(sprintf("\nAgreement of the references: Hep ~ Epi rho = %.2f; Kup + Lym ~ IC rho = %.2f",
                correlations["Hep", "Epi"], cor(liver_fr$Immune, liver_fr$IC, method = "spearman")))

# ---- 5. Biology: diagnosis, NAS, surgery -------------------------------------------------------------
cs <- liver_fr[liver_fr$use_cross_sectional, ]
by_status <- aggregate(cs[, all_types], by = list(cohort = cs$cohort, status = cs$status), FUN = median)
by_status$n <- as.vector(table(cs$cohort, cs$status)[cbind(by_status$cohort, as.character(by_status$status))])
by_status[, all_types] <- round(by_status[, all_types], 3)
write.csv(by_status, file.path(DIRS$tables, "deconv_by_status.csv"), row.names = FALSE)
message("\nMedian fraction by diagnosis (cross-sectional set):")
print(by_status, row.names = FALSE)

nas_rows <- cs[!is.na(cs$nas), ]
nas_cor <- do.call(rbind, lapply(split(nas_rows, nas_rows$cohort), function(d) {
  do.call(rbind, lapply(all_types, function(ct) {
    test <- suppressWarnings(cor.test(d[[ct]], d$nas, method = "spearman", exact = FALSE))
    data.frame(cohort = d$cohort[1], fraction = ct, n = nrow(d), rho = unname(test$estimate), p = test$p.value)
  }))
}))
write.csv(nas_cor, file.path(DIRS$tables, "deconv_nas.csv"), row.names = FALSE)

paired <- liver_fr[liver_fr$use_paired, ]
if (nrow(paired)) {
  pre <- paired[paired$pair_role == "before", ]
  post <- paired[paired$pair_role == "after", ]
  post <- post[match(pre$pair_id, post$pair_id), ]
  surgery_change <- do.call(rbind, lapply(all_types, function(ct) {
    diff <- post[[ct]] - pre[[ct]]
    data.frame(fraction = ct, n_pairs = sum(!is.na(diff)), median_before = median(pre[[ct]]),
               median_after = median(post[[ct]]), median_change = median(diff, na.rm = TRUE),
               p_wilcoxon = suppressWarnings(wilcox.test(diff, exact = FALSE)$p.value))   # paired, non-parametric
  }))
  write.csv(surgery_change, file.path(DIRS$tables, "deconv_surgery_change.csv"), row.names = FALSE)
  message("\nChange of fractions after bariatric surgery (paired):")
  print(surgery_change, row.names = FALSE, digits = 3)
}

save_png(file.path(DIRS$figures, "deconv_by_status.png"), width = 2400, height = 1400, {
  op <- par(mfrow = c(2, 3), mar = c(7, 4, 3, 1)); on.exit(par(op))
  cs$group <- droplevels(interaction(cs$cohort, cs$status, sep = "\n", lex.order = TRUE))
  for (ct in c("Hep", "Chol", "EC", "Kup", "Lym", "Fib")) {
    boxplot(cs[[ct]] ~ cs$group, las = 2, col = "#cfe0f5", border = "#2a78d6", outline = TRUE,
            xlab = "", ylab = "estimated fraction", main = ct, cex.axis = 0.7)
  }
})

# ---- Save ---------------------------------------------------------------------------------------
write.csv(fractions, file.path(DIRS$tables, "cell_fractions.csv"), row.names = FALSE)
saveRDS(fractions, file.path(DIRS$interim, "cell_fractions.rds"))

step_end("08", t0)
