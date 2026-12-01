# =============================================================================
# R/fn_aim1.R
#
# Helpers of the Aim 1 steps 09-12: selection of a design, small table
# utilities and the plots shared by several figures.
# =============================================================================

# ---- Tables ---------------------------------------------------------------------

#' One data frame from a list of data frames (NULL entries skipped).
bind_rows_df <- function(x) {
  x <- Filter(Negate(is.null), x)
  if (!length(x)) return(data.frame())
  out <- as.data.frame(data.table::rbindlist(x, fill = TRUE))
  rownames(out) <- NULL
  out
}

#' Numeric columns rounded to `digits` significant digits (columns in `skip` kept).
signif_df <- function(df, digits = 3, skip = character(0)) {
  num <- vapply(df, is.numeric, logical(1)) & !names(df) %in% skip
  df[num] <- lapply(df[num], signif, digits)
  df
}

#' Write a data frame as a markdown table (NA shown as empty).
write_md_table <- function(df, path) {
  cells <- vapply(df, function(v) ifelse(is.na(v), "", as.character(v)), character(nrow(df)))
  cells <- matrix(cells, nrow = nrow(df))
  row <- function(v) paste("|", paste(v, collapse = " | "), "|")
  writeLines(c(row(names(df)), row(rep("---", ncol(df))), apply(cells, 1, row)), path, useBytes = TRUE)
}

#' Role of each design row: main result, support (meta-analysis) or reference (pre-specified model).
design_role <- function(design, model, main) {
  is_meta <- vapply(design, function(d) AIM1_DESIGNS[[d]]$type == "meta", logical(1))
  ifelse(model != main$model, "reference (pre-specified, null)",
  ifelse(design == main$design, "main result", ifelse(is_meta, "support (meta-analysis)", "support")))
}
ROLE_ORDER <- c("main result", "support (meta-analysis)", "support", "reference (pre-specified, null)")

# ---- Selection of a design ---------------------------------------------------------

#' Two-stage selection of a replication design.
#'
#' Candidates: discovery p < aim1_disc_p. Replicated: one-sided BH FDR <
#' aim1_rep_fdr within the candidates in the other cohort (same direction).
#' `replicated_nominal` (p < aim1_rep_p, same sign) is compared with chance.
#'
#' @param disc,repl genome-wide fits (data frames coef, se, p; rows = CpGs)
#' @param P         PARAMS
#' @return one row per candidate
select_replication <- function(disc, repl, P) {
  r <- call_replication(disc, repl, P$fdr, P$aim1_rep_p, P$aim1_disc_p, P$aim1_rep_fdr)
  data.frame(cpg = r$cpg, coef = r$disc_coef, p = r$disc_p, fdr = r$disc_fdr, rep_coef = r$rep_coef,
             rep_p = r$rep_p, rep_fdr_within_hits = r$rep_fdr_within_hits,
             replicated_nominal = r$replicated_nominal, p_het = rep(NA_real_, nrow(r)),
             passed = r$replicated, stringsAsFactors = FALSE)
}

#' Selection of a meta-analysis design.
#'
#' Fixed-effect meta-analysis of two fits (standard errors matched to the
#' p-values, see p_matched_se()). A meta-analysis has no independent second
#' stage, so a hit needs meta FDR < fdr, the same sign in both cohorts and no
#' heterogeneity (Cochran's Q p > aim1_het_p).
#'
#' @return list(hits = one row per meta FDR hit, meta = genome-wide meta statistics)
select_meta <- function(a, b, P) {
  mt <- ivw_meta(a$coef, p_matched_se(a$coef, a$se, a$p), b$coef, p_matched_se(b$coef, b$se, b$p))
  rownames(mt) <- rownames(a)
  fdr <- stats::p.adjust(mt$p, "BH")
  i <- which(fdr < P$fdr)
  i <- i[order(mt$p[i])]
  na <- rep(NA_real_, length(i))
  hits <- data.frame(cpg = rownames(mt)[i], coef = mt$coef[i], p = mt$p[i], fdr = fdr[i], rep_coef = na,
                     rep_p = na, rep_fdr_within_hits = na, replicated_nominal = rep(NA, length(i)),
                     p_het = mt$p_het[i], passed = mt$same_sign[i] & mt$p_het[i] > P$aim1_het_p,
                     stringsAsFactors = FALSE)
  list(hits = hits, meta = mt[, c("coef", "se", "p", "p_het")])
}

#' Agreement of two genome-wide fits: correlation of their t-statistics.
t_agreement <- function(a, b) {
  round(stats::cor(a$coef / a$se, b$coef / b$se, use = "pairwise.complete.obs"), 3)
}

# ---- Plots ------------------------------------------------------------------------------

#' QQ plot of p-values (the 5,000 smallest plus 5,000 spread over the rest).
qq_plot <- function(p, title) {
  p <- sort(p)
  keep <- unique(c(seq_len(min(5000, length(p))), round(seq(1, length(p), length.out = 5000))))
  plot(-log10(stats::ppoints(length(p)))[keep], -log10(p)[keep], pch = 20, cex = 0.4,
       xlab = "expected -log10 p", ylab = "observed -log10 p", main = title, cex.main = 0.8)
  graphics::abline(0, 1, col = "red")
}

GROUP_LEVELS <- c("Control", "HealthyObese", "NAFLD", "NASH")
GROUP_LABELS <- c(Control = "lean control", HealthyObese = "healthy obese", NAFLD = "NAFLD", NASH = "NASH")
GROUP_COLS <- c(Control = "#4c9a2a", HealthyObese = "#8fb8d8", NAFLD = "#edae49", NASH = "#d1495b")

#' One value per sample, in three blocks: GSE61256 by diagnosis (box plots),
#' HEPADIP lean controls, and the HEPADIP biopsies before and after surgery
#' joined per person. Dotted line: median of the HEPADIP controls.
#'
#' @param disc   values of the GSE61256 samples; `groups` their diagnoses
#' @param ctrl   values of the HEPADIP lean controls
#' @param pre,post values before and after surgery, in pair order
group_panel <- function(disc, groups, ctrl, pre, post, ylab, title) {
  k <- length(GROUP_LEVELS)
  xs <- c(seq_len(k), k + 1.5, k + 2.7, k + 3.7)
  yl <- range(c(disc, ctrl, pre, post), na.rm = TRUE)
  yl <- yl + c(-0.05, 0.05) * diff(yl)
  plot(NA, xlim = c(0.4, max(xs) + 0.6), ylim = yl, xaxt = "n", xlab = "", ylab = ylab, main = title, cex.main = 0.85)
  box_at <- function(v, x, col) {
    if (!length(v)) return(invisible())
    graphics::boxplot(v, at = x, add = TRUE, outline = FALSE, boxwex = 0.6, col = grDevices::adjustcolor(col, 0.35),
                      border = "grey30", yaxt = "n")
    graphics::points(jitter(rep(x, length(v)), amount = 0.12), v, pch = 19, cex = 0.5, col = col)
  }
  for (i in seq_len(k)) box_at(disc[groups == GROUP_LEVELS[i]], xs[i], GROUP_COLS[i])
  box_at(ctrl, xs[k + 1], GROUP_COLS[1])
  graphics::segments(xs[k + 2], pre, xs[k + 3], post, col = grDevices::adjustcolor("grey30", 0.5))
  graphics::points(rep(xs[k + 2], length(pre)), pre, pch = 19, cex = 0.6, col = "#d1495b")
  graphics::points(rep(xs[k + 3], length(post)), post, pch = 19, cex = 0.6, col = "#1b6ca8")
  graphics::abline(h = stats::median(ctrl, na.rm = TRUE), lty = 3, col = GROUP_COLS[1])
  graphics::abline(v = k + 0.75, col = "grey70")
  graphics::axis(1, at = xs, labels = c(GROUP_LABELS, "lean control", "before", "after"), las = 2, cex.axis = 0.7)
  graphics::mtext(c("GSE61256", "HEPADIP"), side = 3, line = 0.1, at = c((k + 1) / 2, xs[k + 2]), cex = 0.6, col = "grey30")
}
