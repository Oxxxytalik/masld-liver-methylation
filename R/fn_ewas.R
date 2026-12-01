# =============================================================================
# R/fn_ewas.R
#
# Purpose
#   Functions of Aim 1 (association of liver methylation with MASLD) and of
#   the reversibility funnel that links Aim 1 to Aim 2:
#     - building the analysis sets and the exposure of each design
#     - limma models on M-values, with optional surrogate variables
#     - genomic inflation, fixed-effect meta-analysis, replication calls
#     - reversibility of each CpG after bariatric surgery, with a bootstrap
#       confidence interval, and its classification
#
# Conventions
#   - Methylation matrices have CpGs in rows and GSM identifiers in columns.
#   - Models are fitted on M-values (log2 ratio), which have a roughly
#     constant variance; effects for interpretation (gap, shift) are on the
#     beta scale, which reads as a proportion of methylated copies.
#   - Functions take everything they need as arguments; parameters come from
#     PARAMS only through the calling script.
# =============================================================================

# ---- Analysis sets and exposures ---------------------------------------------------

#' Exposure value of each sample for one of the two Aim 1 contrasts.
#'
#' "nas"   NAFLD activity score as recorded (0-8); NA where not graded
#' "masld" 1 for NAFLD or NASH, 0 for lean controls and healthy obese, NA for
#'         every other diagnosis (PBC, PSC, Unknown): these belong to neither group
#'
#' @param status diagnosis labels (STATUS_LEVELS)
#' @param nas    NAFLD activity score
#' @param exposure "nas" or "masld"
exposure_values <- function(status, nas, exposure) {
  status <- as.character(status)
  switch(exposure,
         nas = as.numeric(nas),
         masld = ifelse(status %in% c("NAFLD", "NASH"), 1,
                        ifelse(status %in% c("Control", "HealthyObese"), 0, NA_real_)),
         stop("Unknown exposure '", exposure, "'; use 'nas' or 'masld'.", call. = FALSE))
}

#' Samples of one analysis set, with exposure and covariates, complete cases only.
#'
#' @param final     the sample table of step 07
#' @param fractions the cell fractions of step 08
#' @param set       list(cohort, subset); subset is "all" or "non_operated"
#'                  (people without a biopsy pair, i.e. not part of Aim 2)
#' @param exposure  "nas" or "masld"
#' @param covariates covariate columns (from `final` or `fractions`)
#' @return data frame with columns gsm, x (exposure) and the covariates; attribute
#'   "dropped" counts samples lost for a missing exposure or covariate
analysis_samples <- function(final, fractions, set, exposure, covariates) {
  s <- final[final$exclude_reason == "" & final$use_cross_sectional & final$cohort == set$cohort, ]
  if (set$subset == "non_operated") s <- s[is.na(s$pair_id), ]
  if (!set$subset %in% c("all", "non_operated")) {
    stop("Unknown subset '", set$subset, "'.", call. = FALSE)
  }
  s$x <- exposure_values(s$status, s$nas, exposure)
  frac_cols <- intersect(covariates, names(fractions))
  if (length(frac_cols)) {
    s <- merge(s, fractions[, c("gsm", frac_cols)], by = "gsm", all.x = TRUE, sort = FALSE)
  }
  assert_columns(s, covariates, "analysis set")
  keep <- stats::complete.cases(s[, c("x", covariates), drop = FALSE])
  out <- s[keep, c("gsm", "status", "x", covariates), drop = FALSE]
  if ("sex" %in% covariates) out$sex <- factor(out$sex)
  out <- out[order(out$gsm), ]
  rownames(out) <- out$gsm
  attr(out, "dropped") <- sum(!keep)
  out
}

# ---- Models ------------------------------------------------------------------------

#' Genomic inflation factor from p-values: median chi-square over its null median.
genomic_lambda <- function(p) {
  p <- p[is.finite(p)]
  stats::median(stats::qchisq(p, df = 1, lower.tail = FALSE)) / stats::qchisq(0.5, df = 1)
}

#' Epigenome-wide association with limma on M-values.
#'
#' Model: M ~ x + covariates [+ surrogate variables]. Surrogate variables are
#' estimated on the `n_var` most variable CpGs with the exposure and the
#' covariates protected; their number is estimated (method "be") and capped at
#' `sv_max`, because every surrogate variable costs a degree of freedom in
#' sets of 30-60 samples.
#'
#' @param M      M-value matrix (CpGs x samples), columns in the order of `pheno$gsm`
#' @param pheno  data frame from analysis_samples()
#' @param covariates covariate columns of `pheno`
#' @param use_sva, sv_max, n_var surrogate-variable settings
#' @return list(stats = data frame coef, se, p per CpG (rows named by CpG),
#'   n, n_sv, df_residual, lambda)
fit_ewas <- function(M, pheno, covariates, use_sva = TRUE, sv_max = 3, n_var = 50000) {
  require_packages("limma", "the association models of Aim 1")
  assert_that(identical(colnames(M), pheno$gsm), "fit_ewas: columns of M must equal pheno$gsm, in order.")
  assert_that(length(unique(pheno$x)) > 1, "fit_ewas: the exposure does not vary in this set.")
  form <- stats::as.formula(paste("~ x", if (length(covariates)) paste("+", paste(covariates, collapse = " + "))))
  mod <- stats::model.matrix(form, data = pheno)
  assert_that(qr(mod)$rank == ncol(mod),
              "fit_ewas: the design matrix is not of full rank (a covariate is constant or collinear).")
  n_sv <- 0
  if (use_sva && sv_max > 0) {
    require_packages("sva", "surrogate variable analysis")
    complete <- M[stats::complete.cases(M), , drop = FALSE]
    v <- matrixStats::rowVars(complete)
    top <- complete[order(v, decreasing = TRUE)[seq_len(min(n_var, nrow(complete)))], , drop = FALSE]
    mod0 <- mod[, colnames(mod) != "x", drop = FALSE]
    n_est <- tryCatch(sva::num.sv(top, mod, method = "be"), error = function(e) 0)
    n_sv <- min(n_est, sv_max, max(0, nrow(pheno) - ncol(mod) - 5))
    if (n_sv > 0) {
      invisible(utils::capture.output(res <- sva::sva(top, mod, mod0, n.sv = n_sv)))  # sva prints progress
      svs <- as.matrix(res$sv)
      colnames(svs) <- paste0("SV", seq_len(ncol(svs)))
      mod <- cbind(mod, svs)
    }
  }
  fit <- limma::eBayes(limma::lmFit(M, mod))
  coef <- fit$coefficients[, "x"]
  se <- fit$stdev.unscaled[, "x"] * sqrt(fit$s2.post)
  p <- fit$p.value[, "x"]
  stats <- data.frame(coef = coef, se = se, p = p, row.names = rownames(M))
  list(stats = stats, n = nrow(pheno), n_sv = n_sv, df_residual = stats::median(fit$df.residual),
       lambda = genomic_lambda(p))
}

#' Standard error that reproduces a study's p-value on the normal scale.
#'
#' limma p-values come from a moderated t distribution. With 15-40 residual
#' degrees of freedom, treating coef / se as a z-score overstates the
#' evidence of the smaller study in a meta-analysis. The effective standard
#' error |coef| / z(p) gives the same p-value under a normal distribution.
#' Falls back to `se` where p is 1 (z = 0).
p_matched_se <- function(coef, se, p) {
  z <- stats::qnorm(p / 2, lower.tail = FALSE)
  ifelse(is.finite(z) & z > 0, abs(coef) / z, se)
}

#' Fixed-effect inverse-variance meta-analysis of two studies, CpG by CpG.
#' Pass standard errors from p_matched_se() when the inputs are limma fits.
#'
#' @return data frame coef, se, p, q (Cochran's Q), p_het, same_sign
ivw_meta <- function(b1, se1, b2, se2) {
  w1 <- 1 / se1^2; w2 <- 1 / se2^2
  coef <- (w1 * b1 + w2 * b2) / (w1 + w2)
  se <- 1 / sqrt(w1 + w2)
  q <- w1 * (b1 - coef)^2 + w2 * (b2 - coef)^2
  data.frame(coef = coef, se = se, p = 2 * stats::pnorm(-abs(coef / se)),
             q = q, p_het = stats::pchisq(q, df = 1, lower.tail = FALSE),
             same_sign = sign(b1) == sign(b2))
}

#' Discovery candidates and their replication (two-stage selection).
#'
#' Stage 1 selects candidates in the discovery set: p < `disc_p`, or, when
#' `disc_p` is NULL, genome-wide FDR < `fdr`. Stage 2 tests only the
#' candidates in the replication set: one-sided p in the discovery direction,
#' Benjamini-Hochberg within the candidates, replicated at FDR < `rep_fdr`.
#' False positives of the lenient first stage are removed by the independent
#' second stage. Nominal replication (p < `rep_p`, same sign) is reported too.
#'
#' @param disc, repl stats (coef, se, p) with rows named by CpG
#' @return data frame of candidates: cpg, disc_coef, disc_p, disc_fdr,
#'   rep_coef, rep_p, rep_p_one_sided, rep_fdr_within_hits, replicated_nominal, replicated
call_replication <- function(disc, repl, fdr = 0.05, rep_p = 0.05, disc_p = NULL, rep_fdr = 0.05) {
  disc_fdr <- stats::p.adjust(disc$p, "BH")
  hit <- if (is.null(disc_p)) which(disc_fdr < fdr) else which(disc$p < disc_p)
  out <- data.frame(cpg = rownames(disc)[hit], disc_coef = disc$coef[hit], disc_p = disc$p[hit],
                    disc_fdr = disc_fdr[hit], stringsAsFactors = FALSE)
  r <- repl[out$cpg, , drop = FALSE]
  same <- sign(r$coef) == sign(out$disc_coef)
  out$rep_coef <- r$coef
  out$rep_p <- r$p
  out$rep_p_one_sided <- ifelse(same, r$p / 2, 1 - r$p / 2)
  out$rep_fdr_within_hits <- stats::p.adjust(out$rep_p_one_sided, "BH")
  out$replicated_nominal <- !is.na(r$p) & r$p < rep_p & same
  out$replicated <- !is.na(out$rep_fdr_within_hits) & out$rep_fdr_within_hits < rep_fdr
  out[order(out$disc_p), ]
}

# ---- Reversibility after surgery -------------------------------------------------------

#' Recovered fraction of the disease gap after surgery, CpG by CpG, with a
#' bootstrap confidence interval.
#'
#'   gap   = mean(lean controls) - mean(before surgery)       how far patients are from controls
#'   shift = mean(after - before) over the biopsy pairs        how far they moved
#'   recovered fraction = shift / gap                          1 = back to controls, 0 = no change
#'
#' The interval resamples pairs and controls jointly (B times), so the
#' dependence between the shift and the gap, which share the before-surgery
#' samples, is kept. Percentile interval.
#'
#' @param pre, post beta matrices (CpGs x pairs), columns matched by pair
#' @param ctrl      beta matrix of lean controls (same CpGs)
#' @param B         bootstrap replicates
#' @param conf      confidence level
#' @param chunk     CpGs processed at a time (memory)
#' @return data frame per CpG: ctrl_mean, pre_mean, post_mean, gap, shift,
#'   shift_lo, shift_hi, shift_p, frac, frac_lo, frac_hi
reversibility <- function(pre, post, ctrl, B = 2000, conf = 0.95, chunk = 2000) {
  assert_that(identical(rownames(pre), rownames(post)) && identical(rownames(pre), rownames(ctrl)),
              "reversibility: pre, post and ctrl must have the same CpGs in the same order.")
  assert_that(ncol(pre) == ncol(post) && ncol(pre) >= 3, "reversibility: at least three matched pairs are needed.")
  n_p <- ncol(pre); n_c <- ncol(ctrl)
  d <- post - pre
  ctrl_mean <- rowMeans(ctrl, na.rm = TRUE)
  pre_mean <- rowMeans(pre, na.rm = TRUE)
  shift <- rowMeans(d, na.rm = TRUE)
  shift_se <- matrixStats::rowSds(d, na.rm = TRUE) / sqrt(n_p)
  tq <- stats::qt(1 - (1 - conf) / 2, df = n_p - 1)
  gap <- ctrl_mean - pre_mean
  # Resampling weights: column b holds how often each pair (control) is drawn, divided by n.
  W_p <- vapply(seq_len(B), function(b) tabulate(sample.int(n_p, n_p, TRUE), n_p) / n_p, numeric(n_p))
  W_c <- vapply(seq_len(B), function(b) tabulate(sample.int(n_c, n_c, TRUE), n_c) / n_c, numeric(n_c))
  a <- (1 - conf) / 2
  frac_lo <- frac_hi <- rep(NA_real_, nrow(pre))
  for (start in (seq_len(ceiling(nrow(pre) / chunk)) - 1) * chunk + 1) {
    i <- start:min(nrow(pre), start + chunk - 1)
    dd <- d[i, , drop = FALSE]; pp <- pre[i, , drop = FALSE]; cc <- ctrl[i, , drop = FALSE]
    dd[is.na(dd)] <- 0; pp[is.na(pp)] <- 0; cc[is.na(cc)] <- 0   # rare; treated as no information
    boot <- (dd %*% W_p) / ((cc %*% W_c) - (pp %*% W_p))
    q <- matrixStats::rowQuantiles(boot, probs = c(a, 1 - a), na.rm = TRUE)
    frac_lo[i] <- q[, 1]; frac_hi[i] <- q[, 2]
  }
  data.frame(cpg = rownames(pre), ctrl_mean = ctrl_mean, pre_mean = pre_mean,
             post_mean = rowMeans(post, na.rm = TRUE), gap = gap, shift = shift,
             shift_lo = shift - tq * shift_se, shift_hi = shift + tq * shift_se,
             shift_p = 2 * stats::pt(-abs(shift / shift_se), df = n_p - 1),
             frac = shift / gap, frac_lo = frac_lo, frac_hi = frac_hi,
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Reversibility of a whole set of CpGs, through one score per biopsy.
#'
#' Each CpG is oriented so that disease raises it (sign of the Aim 1
#' association) and scaled by the standard deviation among controls; the score
#' of a biopsy is the mean over CpGs. Controls average 0 by construction.
#'   recovered fraction = (score before - score after) / (score before - score of controls)
#' One paired test instead of one per CpG, so the 22 pairs are used at full power.
#' Interval: bootstrap of pairs and controls, as in reversibility().
#'
#' @param pre, post, ctrl beta matrices (CpGs x samples), pairs matched by column
#' @param assoc_sign      sign of the Aim 1 association of each CpG
#' @return one-row data frame: n_cpg, scores, paired change and its p-value,
#'   recovered fraction with interval
set_reversibility <- function(pre, post, ctrl, assoc_sign, B = 2000, conf = 0.95) {
  na_row <- data.frame(n_cpg = nrow(pre), score_ctrl = NA_real_, score_pre = NA_real_, score_post = NA_real_,
                       change = NA_real_, change_p = NA_real_, frac = NA_real_, frac_lo = NA_real_, frac_hi = NA_real_)
  if (nrow(pre) < 1 || ncol(pre) < 3) return(na_row)
  mu <- rowMeans(ctrl, na.rm = TRUE)
  sdv <- pmax(matrixStats::rowSds(ctrl, na.rm = TRUE), 1e-3)
  score <- function(x) colMeans(assoc_sign * (x - mu) / sdv, na.rm = TRUE)
  s_pre <- score(pre); s_post <- score(post); s_ctrl <- score(ctrl)
  frac_of <- function(a, b, c) (mean(a) - mean(b)) / (mean(a) - mean(c))
  n_p <- length(s_pre); n_c <- length(s_ctrl)
  boot <- replicate(B, {
    i <- sample.int(n_p, n_p, TRUE); j <- sample.int(n_c, n_c, TRUE)
    frac_of(s_pre[i], s_post[i], s_ctrl[j])
  })
  a <- (1 - conf) / 2
  q <- stats::quantile(boot, c(a, 1 - a), na.rm = TRUE, names = FALSE)
  data.frame(n_cpg = nrow(pre), score_ctrl = mean(s_ctrl), score_pre = mean(s_pre), score_post = mean(s_post),
             change = mean(s_post - s_pre), change_p = stats::t.test(s_post, s_pre, paired = TRUE)$p.value,
             frac = frac_of(s_pre, s_post, s_ctrl), frac_lo = q[1], frac_hi = q[2])
}

#' Classify each CpG by how much of the disease gap closes after surgery.
#'
#'   no gap        |gap| below `min_gap`, or the patients differ from controls in
#'                 the direction opposite to the association found in Aim 1:
#'                 there is nothing to recover
#'   reversible    interval above 0 and point estimate >= `full`
#'   partial       interval above 0, point estimate below `full`
#'   persistent    interval includes 0 and lies entirely below `full`: no
#'                 detectable recovery and at most a minor one is compatible
#'                 with the data. These are the candidates for Aim 3.
#'   undetermined  everything else (too imprecise to tell)
#'
#' @param rev        output of reversibility()
#' @param assoc_sign sign of the association with MASLD in Aim 1 (per CpG):
#'                   +1 when methylation is higher with disease
#' @param min_gap    smallest gap worth recovering, beta scale
#' @param full       recovered fraction that counts as substantial recovery
classify_reversibility <- function(rev, assoc_sign, min_gap = 0.01, full = 0.5) {
  # Disease raises methylation (sign +1) -> patients above controls -> gap = ctrl - pre < 0.
  gap_ok <- abs(rev$gap) >= min_gap & sign(-rev$gap) == sign(assoc_sign)
  cls <- ifelse(!gap_ok, "no gap",
         ifelse(rev$frac_lo > 0 & rev$frac >= full, "reversible",
         ifelse(rev$frac_lo > 0, "partial",
         ifelse(rev$frac_hi < full, "persistent", "undetermined"))))
  cls[is.na(cls)] <- "undetermined"
  factor(cls, levels = c("no gap", "reversible", "partial", "persistent", "undetermined"))
}

# ---- Scores and methylation-expression links (steps 10-12) -----------------------------------

#' Set score of every sample: mean over CpGs of the disease-oriented beta,
#' scaled by the controls (the same score as in set_reversibility()).
#'
#' @param beta       beta matrix (CpGs x samples) to score
#' @param ctrl       beta matrix of the reference controls (same CpGs)
#' @param assoc_sign sign of the Aim 1 association of each CpG
#' @return named numeric vector, one score per column of `beta`; controls average 0
set_scores <- function(beta, ctrl, assoc_sign) {
  assert_that(identical(rownames(beta), rownames(ctrl)), "set_scores: beta and ctrl must have the same CpGs.")
  mu <- rowMeans(ctrl, na.rm = TRUE)
  sdv <- pmax(matrixStats::rowSds(ctrl, na.rm = TRUE), 1e-3)
  colMeans(assoc_sign * (beta - mu) / sdv, na.rm = TRUE)
}

#' CpG-gene pairs by array annotation: each CpG with every gene it is annotated
#' to (UCSC RefGene), kept when the gene is on the expression array.
#'
#' Annotation-based pairing needs no separate gene-position table. The region
#' (TSS1500, TSS200, 5'UTR, 1stExon = promoter; Body, 3'UTR = gene body) is
#' kept: promoter methylation is expected to go with lower expression, which
#' serves as a positive control of the analysis.
#'
#' @param cpgs  CpG identifiers
#' @param anno  450K annotation (Name, UCSC_RefGene_Name, UCSC_RefGene_Group)
#' @param genes gene symbols present on the expression array
#' @return data frame cpg, gene, region, promoter
annotated_gene_pairs <- function(cpgs, anno, genes) {
  if (!"UCSC_RefGene_Group" %in% names(anno)) anno$UCSC_RefGene_Group <- NA_character_
  a <- anno[match(cpgs, anno$Name), c("Name", "UCSC_RefGene_Name", "UCSC_RefGene_Group")]
  a <- a[!is.na(a$UCSC_RefGene_Name) & a$UCSC_RefGene_Name != "", , drop = FALSE]
  empty <- data.frame(cpg = character(0), gene = character(0), region = character(0), promoter = logical(0))
  if (!nrow(a)) return(empty)
  out <- do.call(rbind, lapply(seq_len(nrow(a)), function(i) {
    g <- strsplit(a$UCSC_RefGene_Name[i], ";")[[1]]
    r <- if (is.na(a$UCSC_RefGene_Group[i])) character(0) else strsplit(a$UCSC_RefGene_Group[i], ";")[[1]]
    r <- if (length(r) == length(g)) r else rep(NA_character_, length(g))
    d <- data.frame(cpg = a$Name[i], gene = g, region = r, stringsAsFactors = FALSE)
    # One row per gene: a promoter annotation of any transcript counts as promoter.
    d <- do.call(rbind, lapply(split(d, d$gene), function(x) {
      reg <- unique(x$region)
      prom <- any(reg %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"))
      data.frame(cpg = x$cpg[1], gene = x$gene[1], region = paste(sort(reg), collapse = ";"),
                 promoter = prom, stringsAsFactors = FALSE)
    }))
    d
  }))
  out <- out[out$gene %in% genes, , drop = FALSE]
  if (!nrow(out)) return(empty)
  rownames(out) <- NULL
  out
}

#' Methylation-expression association for CpG-gene pairs in one cohort.
#'
#' Per pair: expression ~ M-value + covariates (linear model). Cell
#' composition is a covariate because it changes both methylation and
#' expression and would otherwise create associations of its own.
#'
#' @param M      M-values (CpGs x samples), columns named by methylation GSM
#' @param E      expression (genes x arrays), rows named by gene symbol
#' @param link   data frame gsm (methylation) and expr_gsm (expression array)
#' @param pheno  data frame gsm plus covariates
#' @param pairs  output of annotated_gene_pairs()
#' @param covariates covariate columns of `pheno`
#' @return pairs with coef (expression change per unit M), se, p, n
fit_eqtm <- function(M, E, link, pheno, pairs, covariates) {
  link <- link[link$gsm %in% colnames(M) & link$expr_gsm %in% colnames(E) & link$gsm %in% pheno$gsm, ]
  ph <- pheno[match(link$gsm, pheno$gsm), c("gsm", covariates), drop = FALSE]
  keep <- stats::complete.cases(ph)
  link <- link[keep, ]; ph <- ph[keep, , drop = FALSE]
  res <- lapply(seq_len(nrow(pairs)), function(i) {
    d <- data.frame(y = E[pairs$gene[i], link$expr_gsm], m = M[pairs$cpg[i], link$gsm], ph[, covariates, drop = FALSE])
    f <- tryCatch(stats::lm(stats::reformulate(c("m", covariates), "y"), data = d), error = function(e) NULL)
    if (is.null(f)) return(c(NA, NA, NA))
    co <- summary(f)$coefficients
    if (!"m" %in% rownames(co)) return(c(NA, NA, NA))
    co["m", c(1, 2, 4)]
  })
  res <- do.call(rbind, res)
  cbind(pairs, coef = res[, 1], se = res[, 2], p = res[, 3], n = nrow(link))
}
