# =============================================================================
# scripts/07_controls_and_final_samples.R
#
# Purpose
#   1. Positive controls: checks that MUST pass if processing is sound.
#      Without them, "no association found" later could not be told apart
#      from "the pipeline is broken".
#   2. The final liver sample table: which samples enter which analysis.
#      After this step the sample set is frozen; later steps only read it.
#
# Positive controls
#   A. Epigenetic clock. Horvath DNA methylation age must correlate with
#      chronological age in every dataset. In the discovery cohort it is also
#      compared with the DNA methylation age reported by the authors, which
#      tests our processing against theirs on the same samples.
#   B. Tissue. Liver, adipose and muscle samples of the discovery cohort must
#      separate in a principal-component analysis of methylation. A "liver"
#      sample that sits closer to adipose tissue than to liver is not usable
#      as liver and is removed.
#   C. Identity. Within one cohort a person has a single biopsy (pairs before
#      and after surgery aside). Liver samples that share a genotype but differ
#      in sex, diagnosis or age (by more than identity_age_tol years) are
#      mislabelled or mixed up: their annotation cannot be trusted and all of
#      them are removed.
#
# Final sample table (liver, both cohorts), one row per GEO sample
#   person               genetic individual (step 06), not the annotated subject
#   status, nas, ...     phenotype; in the replication cohort NAS and fibrosis
#                        come from the linked expression sample
#   expr_gsm             expression sample of the same person and time point
#   pair_id, pair_role   biopsy pair before/after surgery (replication)
#   exclude_reason       why a sample is unusable (QC, tissue or identity), "" if usable
#   use_cross_sectional  enters comparisons between people (Aim 1): usable,
#                        not taken after surgery, one sample per person
#   use_paired           enters the before/after comparison (Aim 2): both
#                        members of the pair usable
#
# Input   data/intermediate/qc_<dataset>.rds     (step 04)
#         data/intermediate/identity.rds         (step 06)
#         data/intermediate/metadata.rds         (step 02)
#         data/intermediate/expr_liver.rds       (step 05)
# Output  data/intermediate/samples_final.rds
#         results/tables/samples_final.csv
#         results/tables/samples_final_counts.csv   group sizes per cohort
#         results/tables/control_clock.csv
#         results/tables/control_tissue_offcluster.csv
#         results/tables/control_identity_conflicts.csv
#         results/figures/control_clock.png, control_tissue_pca.png
# =============================================================================

source("config.R")
t0 <- step_start("07", "positive controls and final sample table")

for (f in c("metadata.rds", "identity.rds", "expr_liver.rds")) {
  assert_file(file.path(DIRS$interim, f), "an earlier step (02, 05 or 06)")
}
metadata <- readRDS(file.path(DIRS$interim, "metadata.rds"))
identity <- readRDS(file.path(DIRS$interim, "identity.rds"))
expr <- readRDS(file.path(DIRS$interim, "expr_liver.rds"))
qc <- lapply(setNames(names(METH), names(METH)), function(key) {
  f <- file.path(DIRS$interim, paste0("qc_", key, ".rds"))
  assert_file(f, "scripts/04_qc_methylation.R")
  readRDS(f)
})

# ---- A. Epigenetic clock --------------------------------------------------------------
clock <- do.call(rbind, lapply(qc, function(q) {
  s <- q$samples
  data.frame(dataset = q$dataset, gsm = s$gsm, age = to_number(s$age), dnam_age = to_number(s$dnam_age),
             dnam_age_authors = if ("dnam_age_authors" %in% names(s)) to_number(s$dnam_age_authors) else NA_real_,
             stringsAsFactors = FALSE)
}))
clock_ok <- clock[!is.na(clock$age) & !is.na(clock$dnam_age), ]
if (nrow(clock_ok)) {
  clock_summary <- do.call(rbind, lapply(split(clock_ok, clock_ok$dataset), function(d) {
    data.frame(dataset = d$dataset[1], n = nrow(d),
               r_age = cor(d$age, d$dnam_age),                        # correlation with chronological age
               median_abs_error_years = median(abs(d$age - d$dnam_age)),
               r_authors = if (all(is.na(d$dnam_age_authors))) NA_real_ else
                 cor(d$dnam_age, d$dnam_age_authors, use = "complete.obs"),   # agreement with the authors' values
               stringsAsFactors = FALSE)
  }))
  write.csv(clock_summary, file.path(DIRS$tables, "control_clock.csv"), row.names = FALSE)
  print(clock_summary, row.names = FALSE, digits = 3)
  for (i in seq_len(nrow(clock_summary))) {
    record_number("07", paste0("clock_r_age_", clock_summary$dataset[i]), round(clock_summary$r_age[i], 3),
                  sprintf("Horvath age vs chronological age, n = %d, median absolute error %.1f years",
                          clock_summary$n[i], clock_summary$median_abs_error_years[i]))
  }
  palette_ds <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#6250d6"), names(METH))
  save_png(file.path(DIRS$figures, "control_clock.png"), {
    plot(clock_ok$age, clock_ok$dnam_age, pch = 19, col = adjustcolor(palette_ds[clock_ok$dataset], 0.7),
         xlab = "chronological age (years)", ylab = "DNA methylation age, Horvath (years)",
         main = "Epigenetic clock on the processed data")
    abline(0, 1, lty = 2, col = "grey50")
    legend("topleft", names(palette_ds), pch = 19, col = palette_ds, bty = "n")
  })
} else {
  log_decision("07", "epigenetic clock control not available",
               "no DNA methylation age was computed in step 04 (wateRmelon not installed)")
}

# ---- B. Tissue separation ----------------------------------------------------------------
tissue_keys <- c("disc_liver", "disc_adipose", "disc_muscle")
shared <- Reduce(intersect, lapply(qc[tissue_keys], function(q) rownames(q$beta)))
B <- do.call(cbind, lapply(qc[tissue_keys], function(q) q$beta[shared, , drop = FALSE]))
tissue <- unlist(lapply(qc[tissue_keys], function(q) rep(q$tissue, ncol(q$beta))), use.names = FALSE)
top <- order(matrixStats::rowVars(B), decreasing = TRUE)[seq_len(min(PARAMS$tissue_pca_n_cpg, nrow(B)))]
pca <- prcomp(t(B[top, ]), rank. = PARAMS$tissue_pca_n_pc)
X <- pca$x
var_explained <- round(100 * pca$sdev[1:2]^2 / sum(pca$sdev^2), 1)

# Leave-one-out nearest-centroid classification: each sample is assigned to
# the tissue whose centre (computed without that sample) is closest.
predicted <- vapply(seq_len(nrow(X)), function(i) {
  centres <- sapply(split(seq_len(nrow(X))[-i], tissue[-i]), function(j) colMeans(X[j, , drop = FALSE]))
  names(which.min(colSums((centres - X[i, ])^2)))
}, character(1))
accuracy <- mean(predicted == tissue)

# For every sample: is it closer to the liver centre (ratio near 0) or to the
# adipose centre (ratio near 1)? A liver sample above PARAMS$liver_ratio_max
# is closer to adipose tissue than to liver.
centre_liver <- colMeans(X[tissue == "liver", , drop = FALSE])
centre_adipose <- colMeans(X[tissue == "adipose", , drop = FALSE])
d_liver <- sqrt(colSums((t(X) - centre_liver)^2))
d_adipose <- sqrt(colSums((t(X) - centre_adipose)^2))
ratio <- d_liver / (d_liver + d_adipose)   # the decision uses the exact value, the table a rounded one
tissue_check <- data.frame(gsm = colnames(B), tissue = tissue, predicted_tissue = predicted,
                           PC1 = round(X[, 1], 1), PC2 = round(X[, 2], 1),
                           liver_distance_ratio = round(ratio, 3), stringsAsFactors = FALSE)
too_adipose <- tissue == "liver" & ratio > PARAMS$liver_ratio_max
off_cluster <- tissue_check[tissue_check$tissue != tissue_check$predicted_tissue | too_adipose, ]
write.csv(off_cluster[order(-off_cluster$liver_distance_ratio), ],
          file.path(DIRS$tables, "control_tissue_offcluster.csv"), row.names = FALSE)
not_liver <- tissue_check$gsm[too_adipose]
message(sprintf("Tissue control: leave-one-out accuracy %.1f%%; liver samples closer to adipose than to liver: %d.",
                100 * accuracy, length(not_liver)))
record_number("07", "tissue_classification_accuracy", round(accuracy, 3),
              sprintf("leave-one-out nearest-centroid accuracy on %d principal components", PARAMS$tissue_pca_n_pc))
record_number("07", "liver_samples_not_liver_like", length(not_liver),
              "discovery liver samples removed because their methylation profile is closer to adipose tissue")
if (length(not_liver)) {
  log_decision("07", sprintf("disc_liver: removed %s", paste(not_liver, collapse = ", ")),
               sprintf("methylation profile closer to adipose tissue than to liver (distance ratio > %.2f)",
                       PARAMS$liver_ratio_max))
}
tissue_colours <- c(liver = "#2a78d6", adipose = "#eb6834", muscle = "#1baf7a")
save_png(file.path(DIRS$figures, "control_tissue_pca.png"), {
  plot(X[, 1], X[, 2], pch = ifelse(colnames(B) %in% not_liver, 4, 19),
       col = adjustcolor(tissue_colours[tissue], 0.8),
       xlab = paste0("PC1 (", var_explained[1], "%)"), ylab = paste0("PC2 (", var_explained[2], "%)"),
       main = "Discovery cohort: tissues by methylation")
  legend("topright", c(names(tissue_colours), "removed liver sample"),
         pch = c(19, 19, 19, 4), col = c(tissue_colours, "#2a78d6"), bty = "n")
})
rm(B); invisible(gc(verbose = FALSE))

# ---- C. Final liver sample table ------------------------------------------------------------
id <- identity$samples
liver <- id[id$dataset %in% c("disc_liver", "repl_liver") & !is.na(id$gsm), ]

final <- data.frame(gsm = liver$gsm, cohort = liver$cohort, dataset = liver$dataset,
                    person = liver$person, stringsAsFactors = FALSE)

# Phenotype. The two cohorts provide different fields; missing ones stay NA.
dm <- metadata$disc_meth[match(final$gsm, metadata$disc_meth$gsm), ]
rm_ <- metadata$repl_meth[match(final$gsm, metadata$repl_meth$gsm), ]
is_disc <- final$cohort == "discovery"
pick <- function(disc_value, repl_value) ifelse(is_disc, disc_value, repl_value)
final$status  <- pick(dm$status, rm_$status)
final$sex     <- pick(dm$sex, rm_$sex)
final$age     <- pick(dm$age, rm_$age)
final$bmi     <- pick(dm$bmi, rm_$bmi)
final$surgery <- pick("none", rm_$surgery)             # no surgery in the discovery cohort
final$nas      <- pick(dm$nas, NA_real_)
final$fibrosis <- pick(dm$fibrosis, NA_real_)
final$extraction <- pick(dm$extraction, NA_character_)

# Link to expression. A link is kept only if the expression sample itself
# passed its sex check in step 05.
link <- rbind(
  data.frame(meth_gsm = metadata$disc_link$meth_gsm, expr_gsm = metadata$disc_link$expr_gsm,
             nas = NA_real_, fibrosis = NA_real_, status_expr = NA_character_, stringsAsFactors = FALSE),
  metadata$repl_link[, c("meth_gsm", "expr_gsm", "nas", "fibrosis", "status_expr")])
link <- link[link$expr_gsm %in% colnames(expr$E), ]
l <- link[match(final$gsm, link$meth_gsm), ]
final$expr_gsm <- l$expr_gsm

# Replication cohort: histology scores exist only in the expression series,
# and a methylation sample annotated "Unknown" takes the diagnosis of its
# linked expression sample.
final$nas[!is_disc] <- l$nas[!is_disc]
final$fibrosis[!is_disc] <- l$fibrosis[!is_disc]
final$status_source <- "methylation series"
from_expr <- !is_disc & final$status == "Unknown" & !is.na(l$status_expr) & l$status_expr != "Unknown"
final$status[from_expr] <- l$status_expr[from_expr]
final$status_source[from_expr] <- "expression series"

# Epigenetic age (step 04), for completeness of the table.
dnam_age <- unlist(lapply(qc[c("disc_liver", "repl_liver")], function(q) setNames(q$samples$dnam_age, q$samples$gsm)))
names(dnam_age) <- sub("^[^.]*\\.", "", names(dnam_age))
final$dnam_age <- unname(dnam_age[final$gsm])

# Biopsy pairs (step 06).
pairs <- identity$replication_pairs
final$pair_id <- NA_character_
final$pair_role <- NA_character_
if (nrow(pairs)) {
  i_pre <- match(pairs$meth_pre, final$gsm); i_post <- match(pairs$meth_post, final$gsm)
  final$pair_id[i_pre] <- pairs$pair_id;  final$pair_role[i_pre] <- "before"
  final$pair_id[i_post] <- pairs$pair_id; final$pair_role[i_post] <- "after"
}

# Identity conflicts (control C): liver samples of one genetic individual in one
# cohort, outside a biopsy pair, must agree in sex, diagnosis and age.
single <- is.na(final$pair_id)
groups <- split(which(single), paste(final$cohort[single], final$person[single]))
conflict <- do.call(rbind, lapply(groups[lengths(groups) > 1], function(i) {
  d <- final[i, ]
  n_distinct <- function(x) length(unique(stats::na.omit(x)))
  age_span <- if (all(is.na(d$age))) 0 else diff(range(d$age, na.rm = TRUE))
  if (n_distinct(d$sex) <= 1 && n_distinct(d$status) <= 1 && age_span <= PARAMS$identity_age_tol) return(NULL)
  data.frame(person = d$person[1], cohort = d$cohort[1], gsm = paste(d$gsm, collapse = "; "),
             sex = paste(d$sex, collapse = "; "), age = paste(d$age, collapse = "; "),
             bmi = paste(d$bmi, collapse = "; "), status = paste(d$status, collapse = "; "),
             stringsAsFactors = FALSE)
}))
conflict_gsm <- if (is.null(conflict)) character(0) else unlist(strsplit(conflict$gsm, "; "))
write.csv(if (is.null(conflict)) data.frame() else conflict,
          file.path(DIRS$tables, "control_identity_conflicts.csv"), row.names = FALSE)
record_number("07", "identity_conflicts", length(conflict_gsm),
              "liver samples that share a genotype with another sample of the same cohort but not its annotation")
if (length(conflict_gsm)) {
  log_decision("07", sprintf("identity conflicts: %s", paste(conflict$gsm, collapse = " | ")),
               sprintf("same genotype, different sex, diagnosis or age (> %g years) in one cohort; annotation cannot be trusted",
                       PARAMS$identity_age_tol))
}

# Exclusions at sample level: quality control (step 04), tissue and identity (above).
final$exclude_reason <- ifelse(liver$excluded_qc, liver$exclude_reason,
                        ifelse(final$gsm %in% not_liver, "not liver-like",
                        ifelse(final$gsm %in% conflict_gsm, "identity conflict", "")))

# Cross-sectional set: usable, not taken after surgery, one sample per person.
# If a person has several candidates, the discovery sample is kept, then a
# pair member, so that the same biopsy serves both analyses where possible.
candidate <- final$exclude_reason == "" & final$surgery != "after"
priority <- order(!candidate, final$cohort != "discovery", is.na(final$pair_id), final$gsm)
first_of_person <- !duplicated(final$person[priority])
final$use_cross_sectional <- FALSE
final$use_cross_sectional[priority[first_of_person]] <- TRUE
final$use_cross_sectional <- final$use_cross_sectional & candidate
n_dup <- sum(candidate & !final$use_cross_sectional)
if (n_dup) {
  log_decision("07", sprintf("%d liver sample(s) left out of the cross-sectional set", n_dup),
               "a second usable sample of a person already represented; people must enter between-person comparisons once")
}

# Paired set: both members of a pair usable.
pair_ok <- tapply(final$exclude_reason == "", final$pair_id, all)
final$use_paired <- !is.na(final$pair_id) & pair_ok[final$pair_id] %in% TRUE

final$status <- factor(final$status, levels = STATUS_LEVELS)
final <- final[order(final$cohort, final$status, final$gsm), ]
write.csv(final, file.path(DIRS$tables, "samples_final.csv"), row.names = FALSE)
saveRDS(final, file.path(DIRS$interim, "samples_final.rds"))

# ---- Summary --------------------------------------------------------------------------------
cs <- final[final$use_cross_sectional, ]
counts <- as.data.frame(table(cohort = cs$cohort, status = cs$status), responseName = "n")
counts <- counts[counts$n > 0, ]
medians <- aggregate(cbind(age, bmi) ~ cohort + status, data = cs, FUN = median)
counts <- merge(counts, medians, by = c("cohort", "status"), all.x = TRUE)
names(counts)[names(counts) %in% c("age", "bmi")] <- c("median_age", "median_bmi")
write.csv(counts, file.path(DIRS$tables, "samples_final_counts.csv"), row.names = FALSE)
message("\nCross-sectional set (one liver sample per person, not after surgery):")
print(counts, row.names = FALSE)

n_pairs <- length(unique(final$pair_id[final$use_paired]))
pre <- final[final$use_paired & final$pair_role == "before", ]
post <- final[final$use_paired & final$pair_role == "after", ]
bmi_change <- mean(post$bmi[match(pre$pair_id, post$pair_id)] - pre$bmi, na.rm = TRUE)
message(sprintf("\nPaired set: %d biopsy pairs before/after surgery; mean BMI change %.1f kg/m^2.", n_pairs, bmi_change))

for (co in unique(final$cohort)) {
  record_number("07", paste0("cross_sectional_n_", co), sum(cs$cohort == co),
                "liver samples in the cross-sectional set (one per person)")
  record_number("07", paste0("cross_sectional_with_expression_", co), sum(cs$cohort == co & !is.na(cs$expr_gsm)),
                "of these, with a linked expression sample")
}
record_number("07", "paired_n", n_pairs, "biopsy pairs before/after bariatric surgery in the paired set")
record_number("07", "paired_mean_bmi_change", round(bmi_change, 1), "mean BMI change after surgery in the paired set")
record_number("07", "liver_samples_excluded", sum(final$exclude_reason != ""),
              "liver samples unusable after quality control and the tissue check, both cohorts")

step_end("07", t0)
