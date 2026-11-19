# =============================================================================
# R/fn_methylation.R
#
# Purpose
#   Functions for Illumina 450K methylation data that was deposited as signal
#   intensities (no IDAT files): reading the tables, matching their columns to
#   GEO samples, sample and probe quality control, sex prediction,
#   normalization, the genetic fingerprint of a sample, and the Horvath clock.
#
# Format of the deposited signal tables (the same in all series used here)
#   probe ID | <label>.Signal_A | <label>.Signal_B | <label>.Detection Pval | ...
#   Signal_A is the unmethylated channel (U), Signal_B the methylated one (M).
#   beta = M / (M + U + 100) reproduces the beta values shown by GEO to the
#   fourth decimal, which is what makes value-based column matching possible.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
})

# ---- Reading -----------------------------------------------------------------------

#' Read a signal-intensity table into three probe x sample matrices.
#'
#' @param path gzipped table from GEO
#' @return list(M, U, P, labels): methylated and unmethylated intensities,
#'   detection p-values (NULL if the file has none) and the column labels
#'   used by the authors
read_signal_file <- function(path) {
  message("  reading ", basename(path), " ...")
  dt <- fread(path, showProgress = FALSE, check.names = FALSE, fill = TRUE)
  ids <- as.character(dt[[1]])
  cn <- names(dt)
  col_u <- grep("\\.Signal_A$", cn, value = TRUE)
  col_m <- grep("\\.Signal_B$", cn, value = TRUE)
  col_p <- grep("\\.Detection[ .]Pval$", cn, value = TRUE)   # written with a space or a dot
  lab_u <- sub("\\.Signal_A$", "", col_u)
  lab_m <- sub("\\.Signal_B$", "", col_m)
  lab_p <- sub("\\.Detection[ .]Pval$", "", col_p)
  assert_that(length(col_u) > 0, "No '.Signal_A' columns found in ", basename(path),
              ". The file does not have the expected format.")
  assert_that(identical(lab_u, lab_m), "Signal_A and Signal_B columns do not describe the same samples in ",
              basename(path))
  assert_that(!anyDuplicated(lab_u), "Duplicated sample labels in ", basename(path), ": ",
              paste(unique(lab_u[duplicated(lab_u)]), collapse = ", "))
  to_matrix <- function(cols, labels) {
    m <- as.matrix(dt[, ..cols])
    storage.mode(m) <- "double"
    dimnames(m) <- list(ids, labels)
    m
  }
  U <- to_matrix(col_u, lab_u)
  M <- to_matrix(col_m, lab_m)
  P <- if (length(col_p)) to_matrix(col_p, lab_p)[, lab_u, drop = FALSE] else NULL
  rm(dt); gc(verbose = FALSE)
  message(sprintf("  %d probes x %d columns; detection p-values: %s",
                  nrow(M), ncol(M), if (is.null(P)) "absent" else "present"))
  list(M = M, U = U, P = P, labels = lab_u)
}

#' Beta value from intensities, with Illumina's offset of 100.
#' The offset keeps beta stable when both intensities are close to zero.
signal_beta <- function(M, U, offset = 100) M / (M + U + offset)

#' M-value (logit of beta), the scale used for statistical testing.
#' Beta is bounded away from 0 and 1 first, so the logarithm stays finite.
beta_to_m <- function(beta, eps = 1e-3) {
  beta <- pmin(pmax(beta, eps), 1 - eps)
  log2(beta / (1 - beta))
}

#' Match the columns of a signal table to GEO samples by value.
#'
#' For every GEO sample, the beta values GEO displays (first rows of the
#' series matrix) are compared with beta computed from each column of the
#' signal table. A column is accepted only if it agrees within `tol` on every
#' probe compared AND no other column does. Column labels are not trusted.
#'
#' @param raw result of read_signal_file()
#' @param head result of series_matrix_head()
#' @return data frame, one row per GEO sample: gsm, geo_title, file_label,
#'   max_dev (largest absolute difference), n_within_tol, unique_match
match_columns_by_value <- function(raw, head, tol = 2e-3) {
  probes <- intersect(rownames(head$values), rownames(raw$M))
  assert_that(length(probes) >= 5, "Too few probes shared by the series matrix and the signal table (",
              length(probes), ") to match columns.")
  beta_file <- signal_beta(raw$M[probes, , drop = FALSE], raw$U[probes, , drop = FALSE])
  beta_geo <- head$values[probes, , drop = FALSE]
  rows <- lapply(colnames(beta_geo), function(g) {
    dev <- colMaxs(abs(beta_file - beta_geo[, g]), na.rm = TRUE)
    best <- which.min(dev)
    data.frame(gsm = g, geo_title = unname(head$title[g]),
               file_label = colnames(beta_file)[best], max_dev = dev[best],
               n_within_tol = sum(dev < tol), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$unique_match <- out$n_within_tol == 1 & out$max_dev < tol
  rownames(out) <- NULL
  out
}

# ---- Probe annotation ---------------------------------------------------------------

#' Annotation of the 450K array (hg19): chromosome, position, probe design
#' type, overlapping SNPs and gene context.
#'
#' minfi::getAnnotation() looks the annotation object up on the search path,
#' so the annotation package has to be attached, not only loaded.
load_450k_annotation <- function() {
  require_packages(c("minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19"), "450K probe annotation")
  pkg <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  a <- as.data.frame(minfi::getAnnotation(get(pkg, envir = as.environment(paste0("package:", pkg)))))
  keep <- intersect(c("Name", "chr", "pos", "strand", "Type", "Probe_rs", "Probe_maf",
                      "CpG_rs", "CpG_maf", "SBE_rs", "SBE_maf", "Relation_to_Island",
                      "UCSC_RefGene_Name", "UCSC_RefGene_Group"), names(a))
  a <- a[, keep]
  rownames(a) <- a$Name
  a
}

# ---- Sample quality control -----------------------------------------------------------

#' Per-sample quality metrics from raw intensities.
#'
#' Two failure modes are flagged:
#'   fail_detp      too many probes indistinguishable from background
#'                  (detection p-value above `detp_cut`), a sign of a failed
#'                  hybridization or degraded DNA
#'   low_intensity  overall signal far below the other samples of the dataset
#'
#' @param n_mad how many median absolute deviations below the dataset median
#'   counts as "far below"
sample_qc <- function(raw, detp_cut = 0.01, fail_frac = 0.05, n_mad = 3) {
  med_m <- colMedians(log2(raw$M + 1))
  med_u <- colMedians(log2(raw$U + 1))
  frac_fail <- if (!is.null(raw$P)) colMeans(raw$P > detp_cut, na.rm = TRUE) else rep(NA_real_, ncol(raw$M))
  intensity <- (med_m + med_u) / 2
  data.frame(file_label = colnames(raw$M),
             median_log2_M = med_m, median_log2_U = med_u,
             frac_failed_probes = frac_fail,
             fail_detp = !is.na(frac_fail) & frac_fail > fail_frac,
             low_intensity = intensity < median(intensity) - n_mad * mad(intensity),
             stringsAsFactors = FALSE)
}

#' Predict sex from signal intensity on the sex chromosomes.
#'
#' Total intensity (M + U) reflects DNA copy number. Women have no Y
#' chromosome, so their chrY probes show background signal only and the
#' difference median(chrY) - median(chrX) is strongly negative. Same rule and
#' cutoff as minfi::getSex().
#'
#' A mismatch with the recorded sex means the sample is not who the
#' annotation says it is (a swap), so its phenotype cannot be trusted.
predict_sex <- function(raw, anno, cutoff = -2) {
  x <- intersect(rownames(raw$M), anno$Name[anno$chr == "chrX"])
  y <- intersect(rownames(raw$M), anno$Name[anno$chr == "chrY"])
  if (length(y) < 50) {
    warning("Only ", length(y), " chrY probes in the file; sex prediction is unreliable.", call. = FALSE)
  }
  copy_number <- function(ids) log2(raw$M[ids, , drop = FALSE] + raw$U[ids, , drop = FALSE] + 1)
  x_med <- colMedians(copy_number(x))
  y_med <- colMedians(copy_number(y))
  data.frame(file_label = colnames(raw$M), x_median = x_med, y_median = y_med,
             y_minus_x = y_med - x_med,
             predicted_sex = ifelse(y_med - x_med < cutoff, "female", "male"),
             stringsAsFactors = FALSE)
}

# ---- Normalization -------------------------------------------------------------------

#' Quantile normalization: every column gets the same distribution (the mean
#' of the sorted columns), preserving the rank of each value within its column.
quantile_normalize <- function(x) {
  ranks <- apply(x, 2, rank, ties.method = "first")
  reference <- rowMeans(apply(x, 2, sort))
  out <- apply(ranks, 2, function(r) reference[r])
  dimnames(out) <- dimnames(x)
  out
}

#' Normalize intensities between samples and return beta values.
#'
#' The 450K array has two probe designs (type I and II) with different
#' dynamic ranges. Both methods therefore normalize the methylated and the
#' unmethylated channel separately within each design type.
#'
#'   "dasen"            wateRmelon::dasen(): background adjustment between
#'                      type I and II, then quantile normalization. The method
#'                      of the thesis.
#'   "quantile_by_type" the quantile step only. A stand-in for tests on
#'                      machines without wateRmelon; never used for results.
#'
#' The method is never switched silently: if wateRmelon is missing, "dasen"
#' stops with an error.
#'
#' @param type probe design type ("I" or "II") for every row of M
normalize_methylation <- function(M, U, type, method = c("dasen", "quantile_by_type")) {
  method <- match.arg(method)
  stopifnot(identical(rownames(M), rownames(U)), length(type) == nrow(M))
  if (method == "dasen") {
    require_packages("wateRmelon", "dasen normalization")
    return(wateRmelon::dasen(mns = M, uns = U, onetwo = type))
  }
  Mn <- M; Un <- U
  for (t in c("I", "II")) {
    i <- which(type == t)
    if (length(i) < 10) next
    Mn[i, ] <- quantile_normalize(M[i, , drop = FALSE])
    Un[i, ] <- quantile_normalize(U[i, , drop = FALSE])
  }
  signal_beta(Mn, Un)
}

# ---- Probe filtering ------------------------------------------------------------------

#' Remove probes whose signal cannot be interpreted as methylation.
#'
#' Applied in this order, and counted separately so the thesis can report
#' each number:
#'   1. not a CpG probe of the 450K annotation (includes the 65 "rs" SNP probes)
#'   2. failed detection in more than `fail_frac` of samples
#'   3. common SNP (MAF >= `maf_cut`) at the CpG or at the single-base
#'      extension site: the measured signal then follows genotype
#'   4. sex chromosomes: methylation differs between men and women by X
#'      inactivation, which would dominate any comparison of mixed-sex groups
#'   5. cross-reactive probes that hybridize to more than one genomic location
#'      (Chen et al. 2013), through DMRcate::rmSNPandCH()
#'
#' @return list(beta = filtered matrix, log = named vector of counts)
filter_probes <- function(beta, P, anno, detp_cut = 0.01, fail_frac = 0.05, maf_cut = 0.05,
                          cross_reactive = TRUE) {
  counts <- c(start = nrow(beta))
  keep <- rownames(beta) %in% anno$Name & !startsWith(rownames(beta), "rs")
  counts["not_cpg_or_not_annotated"] <- sum(!keep)

  if (!is.null(P)) {
    failed <- rowMeans(P[rownames(beta), , drop = FALSE] > detp_cut, na.rm = TRUE) > fail_frac
    counts["failed_detection"] <- sum(keep & failed)
    keep <- keep & !failed
  }

  a <- anno[match(rownames(beta), anno$Name), , drop = FALSE]
  snp <- (!is.na(a$CpG_maf) & a$CpG_maf >= maf_cut) | (!is.na(a$SBE_maf) & a$SBE_maf >= maf_cut)
  counts["snp_at_cpg_or_extension"] <- sum(keep & snp)
  keep <- keep & !snp

  sex_chr <- a$chr %in% c("chrX", "chrY")
  counts["sex_chromosomes"] <- sum(keep & sex_chr)
  keep <- keep & !sex_chr

  out <- beta[keep, , drop = FALSE]

  if (cross_reactive) {
    require_packages("DMRcate", "the list of cross-reactive probes")
    before <- nrow(out)
    out <- tryCatch(
      DMRcate::rmSNPandCH(out, dist = 2, mafcut = maf_cut, rmcrosshyb = TRUE, rmXY = TRUE),
      error = function(e) {
        stop("DMRcate::rmSNPandCH() failed: ", conditionMessage(e),
             "\nIt downloads its probe lists on first use and needs a network connection. ",
             "To run without this filter, set PARAMS$remove_cross_reactive to FALSE in ",
             "config.R and record the change in docs/decision_log.csv.", call. = FALSE)
      })
    counts["cross_reactive_or_near_snp"] <- before - nrow(out)
  }
  counts["kept"] <- nrow(out)
  list(beta = out, log = counts)
}

# ---- Genetic fingerprint ---------------------------------------------------------------

#' Beta values of the 65 SNP ("rs") control probes of the 450K array.
#'
#' These probes measure genotype, not methylation: beta is close to 0, 0.5 or
#' 1 for the three genotypes. The 65 values act as a fingerprint that is the
#' same in every tissue and at every time point of one person. They are taken
#' from raw intensities, because genotype does not depend on normalization.
#'
#' @return matrix (rs probes x samples), or NULL if the file has no rs probes
snp_probe_betas <- function(raw) {
  ids <- grep("^rs", rownames(raw$M), value = TRUE)
  if (!length(ids)) return(NULL)
  signal_beta(raw$M[ids, , drop = FALSE], raw$U[ids, , drop = FALSE])
}

#' Pairwise similarity of fingerprints.
#'
#' Each probe is centred on its mean across samples before correlating. Without
#' centring, any two people would correlate simply because some alleles are
#' common in everyone. After centring, unrelated people are near 0 and two
#' samples of one person are near 1.
identity_similarity <- function(snp_beta) {
  z <- snp_beta - rowMeans(snp_beta, na.rm = TRUE)
  z[is.na(z)] <- 0
  cor(z)
}

#' Group samples into genetic individuals.
#'
#' Samples are linked when their similarity exceeds `threshold`; an individual
#' is a connected component of that graph, so three samples of one person end
#' up together even if one of the three pairwise values is slightly lower.
#'
#' A fixed threshold is used on purpose. The similarity distribution is
#' bimodal (different people below about 0.6, same person above about 0.98).
#' A threshold derived from the data, such as a quantile of "all other pairs",
#' breaks down when undeclared duplicates sit among those pairs.
#'
#' @return integer individual number for every column of `sim`, named by sample
genetic_individuals <- function(sim, threshold = 0.9) {
  n <- ncol(sim)
  id <- rep(NA_integer_, n)
  linked <- sim > threshold
  diag(linked) <- TRUE
  linked[is.na(linked)] <- FALSE
  k <- 0L
  for (i in seq_len(n)) {
    if (!is.na(id[i])) next
    k <- k + 1L
    queue <- i
    while (length(queue)) {              # breadth-first walk through linked samples
      j <- queue[1]; queue <- queue[-1]
      if (!is.na(id[j])) next
      id[j] <- k
      queue <- c(queue, which(linked[j, ] & is.na(id)))
    }
  }
  setNames(id, colnames(sim))
}

#' Similarity values of declared pairs (samples the annotation says come from
#' one person). Pairs with a member missing from `sim` are dropped.
#' @param pairs two-column character matrix of sample identifiers
pair_similarity <- function(sim, pairs) {
  pairs <- pairs[pairs[, 1] %in% colnames(sim) & pairs[, 2] %in% colnames(sim), , drop = FALSE]
  data.frame(a = pairs[, 1], b = pairs[, 2],
             r = if (nrow(pairs)) sim[cbind(pairs[, 1], pairs[, 2])] else numeric(0),
             stringsAsFactors = FALSE)
}

# ---- Epigenetic clock --------------------------------------------------------------------

#' DNA methylation age (Horvath 2013, 353 CpGs) through wateRmelon::agep().
#'
#' Used as a positive control: if processing is sound, predicted age must
#' track chronological age. Returns NA for all samples when wateRmelon is not
#' installed, so the control is reported as missing instead of failing the run.
#'
#' Implementation note: agep() expects the object `ageCoefs` on the search
#' path, which data("age_coefficients") only provides when wateRmelon is
#' attached. Attaching wateRmelon pulls in heavy dependencies, so the
#' coefficients are placed in the global environment for the duration of the
#' call and removed afterwards.
horvath_age <- function(beta) {
  na <- setNames(rep(NA_real_, ncol(beta)), colnames(beta))
  if (!requireNamespace("wateRmelon", quietly = TRUE)) return(na)
  had <- exists("ageCoefs", envir = .GlobalEnv, inherits = FALSE)
  if (!had) {
    tryCatch(utils::data("age_coefficients", package = "wateRmelon", envir = .GlobalEnv),
             error = function(e) NULL, warning = function(w) NULL)
  }
  if (!exists("ageCoefs", envir = .GlobalEnv, inherits = FALSE)) {
    warning("wateRmelon has no dataset 'age_coefficients'; the clock was skipped.", call. = FALSE)
    return(na)
  }
  res <- tryCatch(suppressWarnings(wateRmelon::agep(beta)),
                  error = function(e) { warning("agep() failed: ", conditionMessage(e), call. = FALSE); NULL })
  if (!had) rm("ageCoefs", envir = .GlobalEnv)
  if (is.null(res)) return(na)
  if (is.data.frame(res) || is.matrix(res)) {   # newer versions return a table, older ones a vector
    col <- grep("horvath|^age$", colnames(res), ignore.case = TRUE, value = TRUE)[1]
    age <- as.numeric(res[, if (is.na(col)) 1 else col])
  } else {
    age <- as.numeric(res)
  }
  setNames(age, colnames(beta))
}
