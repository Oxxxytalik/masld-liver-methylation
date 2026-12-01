# =============================================================================
# R/fn_deconvolution.R
#
# Purpose
#   Estimate the proportions of cell types in a bulk tissue sample from its
#   DNA methylation profile (reference-based deconvolution), and check the
#   estimates against gene expression measured in the same people.
#
# Why it is needed
#   A liver biopsy is a mixture of hepatocytes, cholangiocytes, endothelial
#   cells, Kupffer cells, lymphocytes and stellate cells, each with its own
#   methylation profile. Disease changes the mixture (more immune cells with
#   inflammation, more fibrogenic cells with fibrosis), so a CpG can differ
#   between patients and controls only because the mixture differs. Estimated
#   proportions let Aim 1 separate that from change within cells.
#
# Two references
#   EpiSCORE liver reference (Zhu et al. 2022): five liver cell types, built
#     from a single-cell RNA-seq atlas. Works at gene level: methylation is
#     averaged over each marker gene's promoter. It has no stellate cells or
#     fibroblasts.
#   EpiDISH generic reference (Zheng et al. 2018): epithelial cells,
#     fibroblasts and immune cells, at CpG level. Coarser, but it has a
#     fibroblast component and was applied to NAFLD liver before
#     (Johnson et al. 2021). Used as a cross-check.
#
# Both use robust partial correlations (RPC): the sample profile is regressed
# on the reference profiles with a robust linear model, negative coefficients
# are set to zero and the rest are scaled to sum to one.
#
# Design note
#   The package functions and reference matrices are collected by
#   load_episcore() / load_epidish() and passed in as `tools`. The estimating
#   functions themselves therefore do not depend on how the packages are
#   installed, which keeps them testable.
# =============================================================================

#' Collect the EpiSCORE functions and the liver reference.
#'
#' The package is attached (not only loaded), because its function
#' constAvBetaTSS() calls data() without a package name and would not find
#' the probe annotation otherwise.
load_episcore <- function() {
  require_packages("EpiSCORE", "liver cell-type deconvolution")
  suppressPackageStartupMessages(library("EpiSCORE", character.only = TRUE))
  env <- new.env()
  utils::data("LiverRef", package = "EpiSCORE", envir = env)
  assert_that(exists("mrefLiver.m", envir = env),
              "EpiSCORE has no object 'mrefLiver.m' in dataset 'LiverRef'. The package version ",
              "may have changed; see its documentation.")
  list(gene_level = get("constAvBetaTSS", envir = asNamespace("EpiSCORE")),
       estimate   = get("wRPC", envir = asNamespace("EpiSCORE")),
       reference  = env$mrefLiver.m)
}

#' Collect the EpiDISH function and the generic epithelial/fibroblast/immune
#' reference.
load_epidish <- function() {
  require_packages("EpiDISH", "generic cell-type deconvolution")
  env <- new.env()
  utils::data("centEpiFibIC.m", package = "EpiDISH", envir = env)
  assert_that(exists("centEpiFibIC.m", envir = env),
              "EpiDISH has no dataset 'centEpiFibIC.m'. The package version may have changed.")
  list(estimate  = get("epidish", envir = asNamespace("EpiDISH")),
       reference = env$centEpiFibIC.m)
}

#' Liver cell-type fractions with the EpiSCORE reference.
#'
#' Steps
#'   1. Average beta over the promoter of every gene (200 bp upstream of the
#'      transcription start site, or first-exon probes if there are none).
#'   2. Regress each sample's gene-level profile on the reference profiles of
#'      the marker genes, weighting genes by how informative they are and
#'      using only genes with weight above `weight_min`.
#'
#' Probes removed by quality control are simply absent from the promoter
#' averages. The number of reference genes that could still be used is
#' returned and must be reported.
#'
#' @param beta matrix, CpG probes x samples (450K probe identifiers)
#' @param tools result of load_episcore()
#' @return list(fractions = samples x cell types (rows sum to 1),
#'              n_reference_genes, n_genes_available, n_genes_used)
episcore_liver_fractions <- function(beta, tools, weight_min = 0.4, maxit = 200) {
  # constAvBetaTSS() prints progress with print(); the output is captured to
  # keep the log readable.
  utils::capture.output(gene_beta <- suppressWarnings(tools$gene_level(beta, type = "450k")))
  ref <- tools$reference
  available <- intersect(rownames(ref), rownames(gene_beta))
  available <- available[stats::complete.cases(gene_beta[available, , drop = FALSE])]
  used <- available[ref[available, "weight"] > weight_min]
  assert_that(length(used) >= 30,
              "Only ", length(used), " informative reference genes are covered by the data; ",
              "liver cell fractions cannot be estimated reliably.")
  est <- tools$estimate(gene_beta[available, , drop = FALSE], ref, useW = TRUE,
                        wth = weight_min, maxit = maxit)
  list(fractions = est$estF,
       n_reference_genes = nrow(ref), n_genes_available = length(available),
       n_genes_used = length(used))
}

#' Epithelial, fibroblast and immune-cell fractions with the generic EpiDISH
#' reference.
#'
#' @param beta matrix, CpG probes x samples
#' @param tools result of load_epidish()
#' @return list(fractions = samples x 3, n_reference_probes, n_probes_used)
epidish_generic_fractions <- function(beta, tools, maxit = 200) {
  ref <- tools$reference
  used <- intersect(rownames(ref), rownames(beta))
  assert_that(length(used) >= 100,
              "Only ", length(used), " of ", nrow(ref), " reference CpGs are present in the data.")
  est <- tools$estimate(beta.m = beta, ref.m = ref, method = "RPC", maxit = maxit)
  list(fractions = est$estF, n_reference_probes = nrow(ref), n_probes_used = length(used))
}

#' Check estimated fractions against marker-gene expression in the same people.
#'
#' A fraction that means what its name says must rise with the expression of
#' a gene specific to that cell type. Spearman correlation is used because
#' the relation is monotonic but not necessarily linear.
#'
#' @param fractions data frame with column `gsm` and one column per fraction
#' @param expr matrix genes (Entrez) x expression samples
#' @param link data frame with columns meth_gsm, expr_gsm (same person)
#' @param checks data frame with columns fraction, gene_symbol, entrez:
#'   which fraction is expected to follow which gene. `entrez` may list several
#'   genes separated by ";" (a panel): their expression is z-scored per gene
#'   and averaged, so no single gene dominates
#' @return `checks` with n_genes (genes found), n, rho and p added; rows whose
#'   fraction or genes are missing are returned with NA
validate_fractions <- function(fractions, expr, link, checks) {
  link <- link[link$meth_gsm %in% fractions$gsm & link$expr_gsm %in% colnames(expr), , drop = FALSE]
  res <- lapply(seq_len(nrow(checks)), function(i) {
    fr <- checks$fraction[i]
    g <- intersect(strsplit(checks$entrez[i], ";")[[1]], rownames(expr))
    if (!fr %in% names(fractions) || !length(g) || nrow(link) < 10) {
      return(data.frame(n_genes = length(g), n = nrow(link), rho = NA_real_, p = NA_real_))
    }
    x <- fractions[[fr]][match(link$meth_gsm, fractions$gsm)]
    e <- expr[g, link$expr_gsm, drop = FALSE]
    y <- if (length(g) == 1) e[1, ] else colMeans(t(scale(t(e))), na.rm = TRUE)
    ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
    data.frame(n_genes = length(g), n = sum(stats::complete.cases(x, y)), rho = unname(ct$estimate), p = ct$p.value)
  })
  cbind(checks, do.call(rbind, res))
}
