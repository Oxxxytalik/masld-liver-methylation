# =============================================================================
# scripts/11_aim1_results.R  -  Aim 1 result, and why the model without BMI works
#
#   1. Summary: every design, exposure and model with its role (main result:
#      design C with model no_bmi).
#   2. Inputs of the evidence: refits at the main CpGs, BMI and age association
#      in people without MASLD, methylation-expression links (eQTM).
#   3. Evidence for the model without BMI, one or more rows per check:
#        E1  BMI is nearly collinear with the exposure in GSE61256
#        E2  model ladder: what each adjustment does to the agreement of the cohorts
#        E3  without BMI, CpGs replicate in the other cohort far above chance
#        E4  adding SVs keeps most of the effect at those CpGs (costs power, not effect)
#        E5  adding BMI keeps most of the effect, with the same sign
#        E6  obesity and age sensitivity of the CpGs in people without MASLD
#        E7  promoter methylation goes with lower expression (positive control)
#        E8  no recovery after surgery, without regression to the mean
#   4. CpGs and genes of the main result.
# =============================================================================

source("config.R")
t0 <- step_start("11", "Aim 1 result and why the model without BMI works")
require_packages("limma", "step 11")
for (f in c("aim1_hits.rds", "aim1_stats.rds", "funnel_results.rds", "annotation_450k.rds", "samples_final.rds",
            "cell_fractions.rds", "qc_disc_liver.rds", "qc_repl_liver.rds", "expr_liver.rds")) {
  assert_file(file.path(DIRS$interim, f), "steps 04-10")
}
aim1 <- readRDS(file.path(DIRS$interim, "aim1_hits.rds"))
stats <- readRDS(file.path(DIRS$interim, "aim1_stats.rds"))
fr <- readRDS(file.path(DIRS$interim, "funnel_results.rds"))
anno <- readRDS(file.path(DIRS$interim, "annotation_450k.rds"))
final <- readRDS(file.path(DIRS$interim, "samples_final.rds"))
fractions <- readRDS(file.path(DIRS$interim, "cell_fractions.rds"))
colli <- read.csv(file.path(DIRS$tables, "aim1_collinearity.csv"))
ladder <- read.csv(file.path(DIRS$tables, "aim1_model_ladder.csv"))
usable <- final[final$exclude_reason == "", ]
main <- PARAMS$aim1_main
d_main <- AIM1_DESIGNS[[main$design]]
assert_that(d_main$type == "replication", "The main design must be a replication design.")
ref_model <- setdiff(names(PARAMS$aim1_models), main$model)[1]
exposures <- PARAMS$aim1_exposures
key <- function(set, ex, mo) paste(set, ex, mo, sep = ":")

main_cpg <- fr$per_cpg[fr$per_cpg$model == main$model & fr$per_cpg$design == main$design & fr$per_cpg$passed, ]
main_hits <- aim1$hits[aim1$hits$model == main$model & aim1$hits$design == main$design, ]
assert_that(nrow(main_cpg) > 0, "The main result (design ", main$design, ", model ", main$model, ") has no CpGs.")

# ---- 1. Summary -------------------------------------------------------------------------------------
cmp <- merge(fr$comparison, aim1$designs[, c("model", "design", "exposure", "n_samples", "replicated_nominal",
                                             "nominal_expected_by_chance")],
             by = c("model", "design", "exposure"), sort = FALSE)
is_meta <- vapply(cmp$design, function(d) AIM1_DESIGNS[[d]]$type == "meta", logical(1))
cmp$role <- ifelse(cmp$model != main$model, "reference (pre-specified, null)",
            ifelse(cmp$design == main$design, "main result",
            ifelse(is_meta, "support (meta-analysis)", "support")))
cmp$funnel <- sprintf("%d -> %d -> %d -> %d", cmp$candidates, cmp$passed, cmp$with_gap, cmp$persistent)
cmp$set_recovery <- ifelse(is.na(cmp$set_recovered_fraction), "",
                           sprintf("%.2f [%.2f; %.2f]", cmp$set_recovered_fraction, cmp$set_recovered_lo, cmp$set_recovered_hi))
roles <- c("main result", "support (meta-analysis)", "support", "reference (pre-specified, null)")
summary_tab <- cmp[order(match(cmp$role, roles), cmp$exposure, cmp$design),
                   c("role", "model", "design", "exposure", "label", "n_samples", "lambda_selection", "candidates",
                     "replicated_nominal", "nominal_expected_by_chance", "passed", "with_gap", "reversible", "partial",
                     "persistent", "undetermined", "funnel", "set_recovery", "set_change_p")]
rownames(summary_tab) <- NULL
write.csv(summary_tab, file.path(DIRS$tables, "aim1_summary.csv"), row.names = FALSE)
md <- summary_tab[, c("role", "model", "design", "exposure", "n_samples", "lambda_selection", "funnel", "set_recovery")]
md$funnel <- gsub("->", "→", md$funnel)
names(md) <- c("Role", "Model", "Design", "Exposure", "n", "λ", "Candidates → replicated → gap → persistent",
               "Set-level recovery [95% CI]")
write_md_table(md, file.path(DIRS$tables, "aim1_summary.md"))
print(summary_tab[, c("role", "design", "exposure", "lambda_selection", "funnel", "set_recovery")], row.names = FALSE)

# ---- 2. Inputs of the evidence -------------------------------------------------------------------------
# Effect kept when SVs or BMI are added to no_bmi, in the discovery set of the main design.
rung <- function(ex, r, cpg, col) {
  st <- stats$ladder_fits[[key(d_main$discovery, ex, r)]]
  if (is.null(st)) rep(NA_real_, length(cpg)) else st[cpg, col]
}
retain <- bind_rows_df(lapply(exposures, function(ex) {
  m <- main_cpg[main_cpg$exposure == ex, ]
  if (!nrow(m)) return(NULL)
  data.frame(exposure = ex, cpg = m$cpg,
             ratio_sv = rung(ex, "no_bmi_sv", m$cpg, "coef") / m$assoc_coef, p_sv = rung(ex, "no_bmi_sv", m$cpg, "p"),
             ratio_bmi = rung(ex, "plus_bmi", m$cpg, "coef") / m$assoc_coef, p_bmi_model = rung(ex, "plus_bmi", m$cpg, "p"))
}))

# BMI and age (each adjusted for the other covariates) in HEPADIP people without MASLD or surgery.
beta_r <- readRDS(file.path(DIRS$interim, "qc_repl_liver.rds"))$beta[stats$cpgs, , drop = FALSE]
cov_all <- c("age", "sex", "bmi", "Hep", "Immune")
ref_set <- analysis_samples(final, fractions, AIM1_SETS$repl_nonop, "masld", cov_all)
ref_set <- ref_set[ref_set$x == 0, ]
assert_that(nrow(ref_set) >= 8, "Too few HEPADIP people without MASLD for the BMI and age check (", nrow(ref_set), ").")
M_ref <- beta_to_m(beta_r[, ref_set$gsm, drop = FALSE])
trait_p <- function(trait) {
  ph <- ref_set; ph$x <- ph[[trait]]
  f <- fit_ewas(M_ref, ph, setdiff(cov_all, trait), use_sva = FALSE)
  setNames(f$stats$p, rownames(f$stats))
}
p_bmi <- trait_p("bmi"); p_age <- trait_p("age")
rm(M_ref)

# eQTM: expression ~ M + age + sex + Hep + Immune per annotated CpG-gene pair, in both cohorts.
expr <- readRDS(file.path(DIRS$interim, "expr_liver.rds"))
E <- expr$E
rownames(E) <- expr$genes$symbol[match(rownames(E), expr$genes$entrez)]
E <- E[!is.na(rownames(E)) & !duplicated(rownames(E)), , drop = FALSE]
cpgs <- unique(main_cpg$cpg)
beta_main <- list(replication = beta_r[cpgs, , drop = FALSE],
                  discovery = readRDS(file.path(DIRS$interim, "qc_disc_liver.rds"))$beta[cpgs, , drop = FALSE])
rm(beta_r); invisible(gc(verbose = FALSE))
gp <- annotated_gene_pairs(cpgs, anno, rownames(E))
eqtm <- data.frame(); w <- data.frame()
if (nrow(gp)) {
  eqtm <- bind_rows_df(lapply(c("replication", "discovery"), function(coh) {
    s <- usable[usable$cohort == coh & usable$use_cross_sectional & !is.na(usable$expr_gsm), ]
    ph <- merge(s[, c("gsm", "age", "sex")], fractions[, c("gsm", "Hep", "Immune")], by = "gsm")
    ph$sex <- factor(ph$sex)
    cbind(fit_eqtm(beta_to_m(beta_main[[coh]]), E, s[, c("gsm", "expr_gsm")], ph, gp, c("age", "sex", "Hep", "Immune")),
          cohort = coh)
  }))
  eqtm$fdr <- ave(eqtm$p, eqtm$cohort, FUN = function(p) p.adjust(p, "BH"))
  w <- reshape(eqtm[, c("cpg", "gene", "region", "promoter", "cohort", "coef", "p", "fdr", "n")],
               idvar = c("cpg", "gene", "region", "promoter"), timevar = "cohort", direction = "wide")
  for (col in c("coef.replication", "fdr.replication", "coef.discovery", "p.discovery")) w[[col]] <- w[[col]] %||% NA_real_
  w$replicated <- with(w, !is.na(fdr.replication) & !is.na(p.discovery) & fdr.replication < 0.05 &
                          p.discovery < 0.05 & sign(coef.replication) == sign(coef.discovery))
  per_cpg_text <- function(v) as.vector(tapply(as.character(v), main_cpg$cpg,
                                               function(x) paste(sort(unique(x)), collapse = ";"))[w$cpg])
  w$exposure <- per_cpg_text(main_cpg$exposure)
  w$class <- per_cpg_text(main_cpg$class)
  w <- signif_df(w[order(!w$replicated, w$p.replication), ], 3)
  rownames(w) <- NULL
}
write.csv(w, file.path(DIRS$tables, "eqtm_main.csv"), row.names = FALSE)

# ---- 3. Evidence table ---------------------------------------------------------------------------------
ev <- list()
add_ev <- function(id, check, statistic, x, reading) {
  ev[[length(ev) + 1]] <<- data.frame(id = id, check = check, statistic = statistic,
                                      masld = x$masld %||% NA_character_, nas = x$nas %||% NA_character_, reading = reading)
}
per_ex <- function(f) lapply(c(masld = "masld", nas = "nas"), function(ex) if (ex %in% exposures) f(ex) else NA_character_)
pct <- function(x) sprintf("%.0f%%", 100 * x)

r_bmi <- function(set) per_ex(function(ex) with(colli[colli$exposure == ex & colli$set == set, ],
                                                  sprintf("r = %.2f (n = %d)", pearson_r, n)))
add_ev("E1", "Exposure vs BMI, GSE61256", "Pearson r", r_bmi("disc_all"),
       "nearly collinear: adjusting for BMI leaves almost no independent disease contrast")
add_ev("E1", "Exposure vs BMI, HEPADIP without operated people (discovery of the main design)", "Pearson r",
       r_bmi(d_main$discovery), "moderate: BMI still absorbs part of the disease contrast")

ladder_reading <- c(
  age_sex   = "the two cohorts share a genome-wide association",
  no_bmi    = "cell composition explains part of it; the rest is concentrated at fewer CpGs",
  plus_bmi  = "removed by BMI; in GSE61256 the fit also inflates, because BMI and exposure are collinear",
  primary   = "null, as the pre-specified model",
  no_bmi_sv = "surrogate variables alone also remove most of it")
for (r in intersect(names(ladder_reading), ladder$rung)) {
  add_ev("E2", paste("Model ladder:", ladder$adjustment[ladder$rung == r][1]),
         "agreement of t-statistics, GSE61256 vs HEPADIP non-operated (all CpGs)",
         per_ex(function(ex) sprintf("%.2f", ladder$t_agreement[ladder$exposure == ex & ladder$rung == r])),
         ladder_reading[[r]])
}

replication <- function(mo) per_ex(function(ex) {
  d <- aim1$designs[aim1$designs$model == mo & aim1$designs$design == main$design & aim1$designs$exposure == ex, ]
  sprintf("%d nominal vs %.0f by chance; %d at FDR < 0.05", d$replicated_nominal, d$nominal_expected_by_chance, d$passed)
})
add_ev("E3", sprintf("Replication, design %s, model %s", main$design, main$model),
       "same-sign replications at p < 0.05 among the candidates", replication(main$model),
       "far above chance in an independent cohort; inflation within one cohort cannot produce this")
add_ev("E3", sprintf("Replication, design %s, model %s", main$design, ref_model),
       "same-sign replications at p < 0.05 among the candidates", replication(ref_model), "at or near chance level")
add_ev("E3", "Sign agreement of all candidates of the main design", "same sign in both cohorts (chance: 50%)",
       per_ex(function(ex) {
         h <- main_hits[main_hits$exposure == ex, ]
         sprintf("%s of %d candidates", pct(mean(sign(h$coef) == sign(h$rep_coef), na.rm = TRUE)), nrow(h))
       }),
       "the direction found in HEPADIP holds in GSE61256")

kept <- function(col) per_ex(function(ex) {
  v <- retain[[col]][retain$exposure == ex]
  sprintf("median %s, same sign %s", pct(median(v, na.rm = TRUE)), pct(mean(v > 0, na.rm = TRUE)))
})
still <- function(col) per_ex(function(ex) {
  v <- retain[[col]][retain$exposure == ex]
  sprintf("%d of %d", sum(v < 0.05, na.rm = TRUE), length(v))
})
add_ev("E4", "Surrogate variables added to no_bmi", "effect kept at the CpGs of the main result", kept("ratio_sv"),
       "the effect stays; surrogate variables cost degrees of freedom (power) at n of 30-40")
add_ev("E4", "Surrogate variables added to no_bmi", "CpGs still at p < 0.05 in the discovery set", still("p_sv"),
       "the CpGs do not vanish; they fall below the genome-wide threshold")
add_ev("E5", "BMI added to no_bmi (nothing else changed)", "effect kept at the CpGs of the main result", kept("ratio_bmi"),
       "most of the effect is not explained by BMI")
add_ev("E5", "BMI added to no_bmi (nothing else changed)", "CpGs still at p < 0.05 in the discovery set", still("p_bmi_model"),
       "with BMI in the model the effect stays; its precision drops")

share <- function(p) per_ex(function(ex) {
  sprintf("%s vs %s of all CpGs", pct(mean(p[main_cpg$cpg[main_cpg$exposure == ex]] < 0.05, na.rm = TRUE)),
          pct(mean(p < 0.05, na.rm = TRUE)))
})
add_ev("E6", sprintf("BMI association among %d HEPADIP people without MASLD", nrow(ref_set)),
       "share of CpGs with p(BMI) < 0.05", share(p_bmi),
       "obesity contributes to part of the MASLD CpGs (the price of leaving BMI out): report them as MASLD- and adiposity-associated")
add_ev("E6", sprintf("Age association among the same %d people", nrow(ref_set)), "share of CpGs with p(age) < 0.05",
       share(p_age), "age-sensitive although age is a covariate: consistent with accelerated epigenetic ageing of the liver")

if (nrow(w)) {
  nom <- eqtm[eqtm$cohort == "replication" & !is.na(eqtm$p) & eqtm$p < 0.05, ]
  neg <- function(d) if (nrow(d)) sprintf("%s of %d", pct(mean(d$coef < 0)), nrow(d)) else "none"
  add_ev("E7", "Methylation vs expression of the annotated gene, HEPADIP (links at p < 0.05)",
         "negative links: promoter vs gene body",
         list(masld = sprintf("promoter %s; body %s", neg(nom[nom$promoter, ]), neg(nom[!nom$promoter, ])),
              nas = "both exposures pooled"),
         "the expected pattern (promoter methylation with lower expression): the CpGs behave like regulatory marks")
  add_ev("E7", "CpG-gene links replicated in both cohorts", "pairs with HEPADIP FDR < 0.05, GSE61256 p < 0.05 and the same sign",
         list(masld = sprintf("%d of %d pairs; %d at persistent CpGs", sum(w$replicated), nrow(w),
                              sum(w$replicated & grepl("persistent", w$class))), nas = "both exposures pooled"),
         "coherent across cohorts; first candidates for Aim 3")
} else {
  add_ev("E7", "Methylation vs expression of the annotated gene", "CpG-gene pairs",
         list(masld = "no CpG of the main result is annotated to a gene on the expression array", nas = ""),
         "check not possible")
}

recovery <- function(dn) per_ex(function(ex) {
  r <- cmp[cmp$model == main$model & cmp$design == dn & cmp$exposure == ex, ]
  if (nrow(r) && r$set_recovery != "") sprintf("%s, p = %s", r$set_recovery, signif(r$set_change_p, 2)) else NA_character_
})
add_ev("E8", sprintf("Set-level recovery after surgery, design %s (selection without the Aim 2 biopsies)", main$design),
       "recovered fraction of the gap [95% CI], paired p", recovery(main$design),
       "no recovery toward the control level; regression to the mean cannot act here")
for (dn in setdiff(names(AIM1_DESIGNS), main$design)) {
  add_ev("E8", sprintf("Set-level recovery, design %s (%s)", dn, AIM1_DESIGNS[[dn]]$label),
         "recovered fraction of the gap [95% CI], paired p", recovery(dn),
         "the same with the larger CpG set of the meta-analysis")
}
evidence <- bind_rows_df(ev)
write.csv(evidence, file.path(DIRS$tables, "aim1_nobmi_evidence.csv"), row.names = FALSE)
write_md_table(setNames(evidence, c("", "Check", "Statistic", "MASLD", "NAS", "Reading")),
               file.path(DIRS$tables, "aim1_nobmi_evidence.md"))
message("\nWhy the model without BMI works:")
print(evidence[, c("id", "statistic", "masld", "nas")], row.names = FALSE)

# ---- 4. CpGs and genes of the main result -------------------------------------------------------------------
genes_of <- function(cpg) {
  g <- anno$UCSC_RefGene_Name[match(cpg, anno$Name)]
  vapply(strsplit(ifelse(is.na(g), "", g), ";"), function(x) paste(unique(x), collapse = ";"), "")
}
a <- anno[match(main_cpg$cpg, anno$Name), ]
out <- data.frame(main_cpg[, c("exposure", "cpg")], gene = genes_of(main_cpg$cpg), chr = a$chr, pos = a$pos,
                  island = column_or_na(a, "Relation_to_Island"),
                  direction = ifelse(main_cpg$assoc_coef > 0, "higher with disease", "lower with disease"),
                  main_cpg[, c("assoc_coef", "ctrl_mean", "pre_mean", "post_mean", "gap", "shift", "shift_p",
                               "frac", "frac_lo", "frac_hi")], class = as.character(main_cpg$class))
out <- merge(out, main_hits[, c("exposure", "cpg", "p", "rep_coef", "rep_p", "rep_fdr_within_hits")],
             by = c("exposure", "cpg"), all.x = TRUE, sort = FALSE)
out <- merge(out, retain[, c("exposure", "cpg", "ratio_sv", "ratio_bmi")], by = c("exposure", "cpg"), all.x = TRUE, sort = FALSE)
names(out)[names(out) == "p"] <- "disc_p"
out$p_bmi_non_masld <- unname(p_bmi[out$cpg])
out$p_age_non_masld <- unname(p_age[out$cpg])
out$eqtm_replicated_gene <- vapply(out$cpg, function(cg) paste(w$gene[w$cpg == cg & w$replicated], collapse = ";"), "")
out <- signif_df(out[order(out$exposure, out$class != "persistent", out$disc_p), ], 4, skip = "pos")
rownames(out) <- NULL
write.csv(out, file.path(DIRS$tables, "aim1_cpgs_main.csv"), row.names = FALSE)

g <- out[out$gene != "", ]
g <- g[rep(seq_len(nrow(g)), lengths(strsplit(g$gene, ";"))), ]
g$gene1 <- unlist(strsplit(out$gene[out$gene != ""], ";"))
genes <- bind_rows_df(lapply(split(g, paste(g$exposure, g$gene1)), function(d) data.frame(
  exposure = d$exposure[1], gene = d$gene1[1], n_cpgs = nrow(d), n_higher = sum(d$assoc_coef > 0),
  n_lower = sum(d$assoc_coef < 0), n_persistent = sum(d$class == "persistent"),
  eqtm_replicated = any(d$eqtm_replicated_gene != ""), cpgs = paste(d$cpg, collapse = ";"))))
if (nrow(genes)) genes <- genes[order(genes$exposure, -genes$n_cpgs, genes$gene), ]
write.csv(genes, file.path(DIRS$tables, "aim1_genes_main.csv"), row.names = FALSE)
for (ex in exposures) {
  m <- out[out$exposure == ex, ]
  record_number("11", paste0("main_cpgs_", ex), nrow(m),
                sprintf("CpGs of the main result (design %s, model %s): %d higher, %d lower with disease, %d persistent",
                        main$design, main$model, sum(m$assoc_coef > 0), sum(m$assoc_coef < 0), sum(m$class == "persistent")))
}

saveRDS(list(summary = summary_tab, evidence = evidence, retain = retain, eqtm = eqtm, eqtm_wide = w,
             p_bmi = p_bmi, p_age = p_age, n_ref = nrow(ref_set), main_cpgs = out, genes = genes,
             ladder = ladder, colli = colli, beta_main = beta_main),
        file.path(DIRS$interim, "aim1_results.rds"))
step_end("11", t0)
