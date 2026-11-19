# =============================================================================
# R/fn_expression.R
#
# Purpose
#   Small helpers for gene expression matrices: collapsing probe sets to
#   genes and predicting sex from two sex-specific genes.
# =============================================================================

#' Collapse a probe-set matrix to one row per gene.
#'
#' When several probe sets map to one gene, the one with the highest mean
#' expression is kept. It is usually the best-measured one, and keeping a real
#' probe set (instead of averaging) preserves the measured values.
#'
#' @param E matrix, probe sets x samples (log2 scale)
#' @param gene gene identifier for every row of E; NA or "" rows are dropped
#' @return matrix, genes x samples, row names are gene identifiers
collapse_to_gene <- function(E, gene) {
  ok <- !is.na(gene) & gene != ""
  E <- E[ok, , drop = FALSE]
  gene <- gene[ok]
  o <- order(-rowMeans(E))
  E <- E[o, , drop = FALSE]
  gene <- gene[o]
  first <- !duplicated(gene)
  out <- E[first, , drop = FALSE]
  rownames(out) <- gene[first]
  out
}

#' Predict sex from the expression of sex-chromosome genes.
#'
#' Genes on the Y chromosome (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY) are expressed
#' only in men; XIST only in women. The score is the mean expression of the
#' Y genes, minus XIST when XIST is in the matrix (on the Human Gene 1.1 ST
#' core annotation it usually is not, so the score then rests on the Y genes).
#'
#' The score is bimodal. The two groups are found by splitting the sorted
#' scores where the within-group sum of squares is smallest (exact two-means
#' clustering in one dimension), so no fixed threshold is needed. A sample in
#' the middle band between the two group centres (closer to the midpoint than
#' `ambiguous` x the distance between the centres) is called "ambiguous": it
#' may be a mixture of two people's RNA and fails the sex check.
#'
#' @param E          matrix, genes x samples (log2), row names Entrez identifiers
#' @param xist       Entrez identifier of XIST
#' @param y_genes    Entrez identifiers of Y-chromosome genes
#' @param ambiguous  half-width of the middle band, as a fraction of the gap
#'                   between the two group centres
#' @param min_gap    the two groups must be at least this far apart (log2 units);
#'                   otherwise the data do not contain both sexes clearly and
#'                   NA is returned for every sample
#' @return "female", "male" or "ambiguous" per sample; NA if no sex gene is in
#'         the matrix or the score is not bimodal
sex_from_expression <- function(E, xist = "7503",
                                y_genes = c("6192", "8653", "8284", "7404", "9086"),
                                ambiguous = 0.25, min_gap = 2) {
  y <- intersect(y_genes, rownames(E))
  if (!length(y) || ncol(E) < 4) return(rep(NA_character_, ncol(E)))
  score <- colMeans(E[y, , drop = FALSE])
  if (xist %in% rownames(E)) score <- score - E[xist, ]

  sorted <- sort(score)
  n <- length(sorted)
  within_ss <- vapply(seq_len(n - 1), function(k) {
    sum((sorted[1:k] - mean(sorted[1:k]))^2) + sum((sorted[(k + 1):n] - mean(sorted[(k + 1):n]))^2)
  }, numeric(1))
  k <- which.min(within_ss)
  low <- mean(sorted[1:k])
  high <- mean(sorted[(k + 1):n])
  if (high - low < min_gap) {
    warning("Sex score is not bimodal (group centres ", round(low, 2), " and ", round(high, 2),
            "); expression sex not predicted.")
    return(rep(NA_character_, ncol(E)))
  }
  mid <- (low + high) / 2
  unname(ifelse(abs(score - mid) < ambiguous * (high - low), "ambiguous",
                ifelse(score > mid, "male", "female")))
}
