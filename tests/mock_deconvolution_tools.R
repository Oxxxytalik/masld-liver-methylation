# =============================================================================
# tests/mock_deconvolution_tools.R
#
# Purpose
#   Stand-ins for the two deconvolution packages, used ONLY by the smoke test.
#   Synthetic data have invented probe names, so the real EpiSCORE and EpiDISH
#   references cannot be applied to them. These stand-ins have the same
#   interface as R/fn_deconvolution.R expects, read the references written by
#   tests/make_synthetic_data.R and estimate fractions by non-negative least
#   squares. They let step 08 run end to end and be checked against the
#   planted fractions.
#
#   tests/run_smoke_test.R appends this file to its temporary copy of
#   R/fn_deconvolution.R, which replaces load_episcore() and load_epidish()
#   there. The repository's own files are never changed.
# =============================================================================

#' Non-negative least squares by dropping negative coefficients, then scaling
#' the fractions of each sample to sum to 1.
mock_fractions <- function(data, reference) {
  est <- t(apply(data, 2, function(y) {
    active <- colnames(reference)
    coef <- setNames(numeric(ncol(reference)), colnames(reference))
    repeat {
      fit <- stats::lm.fit(reference[, active, drop = FALSE], y)$coefficients
      if (all(fit >= 0) || length(active) == 1) break
      active <- active[fit >= 0]
    }
    coef[active] <- pmax(fit, 0)
    coef / sum(coef)
  }))
  list(estF = est)
}

mock_markers <- function() {
  f <- file.path(DIRS$interim, "synthetic_cell_markers.rds")
  assert_file(f, "tests/make_synthetic_data.R")
  readRDS(f)
}

load_episcore <- function() {
  m <- mock_markers()
  list(
    # Average the probes of every marker gene (the real function averages
    # promoter probes).
    gene_level = function(beta, type = "450k") {
      present <- intersect(names(m$gene_of_probe), rownames(beta))
      gene <- m$gene_of_probe[present]
      rowsum(beta[present, , drop = FALSE], gene) / as.vector(table(gene))   # both sort genes by name
    },
    estimate = function(data, ref.m, useW = TRUE, wth = 0.4, maxit = 200) {
      genes <- intersect(rownames(ref.m), rownames(data))
      genes <- genes[ref.m[genes, "weight"] > wth]
      mock_fractions(data[genes, , drop = FALSE], ref.m[genes, colnames(ref.m) != "weight", drop = FALSE])
    },
    reference = m$liver_reference)
}

load_epidish <- function() {
  m <- mock_markers()
  list(
    estimate = function(beta.m, ref.m, method = "RPC", maxit = 200) {
      probes <- intersect(rownames(ref.m), rownames(beta.m))
      mock_fractions(beta.m[probes, , drop = FALSE], ref.m[probes, , drop = FALSE])
    },
    reference = m$generic_reference)
}
