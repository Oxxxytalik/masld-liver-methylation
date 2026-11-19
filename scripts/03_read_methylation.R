# =============================================================================
# scripts/03_read_methylation.R
#   Read the signal-intensity tables and attach GEO sample identifiers to
#   their columns.
#
# Why matching is done by value
#   The tables label columns with the authors' own names ("Sample3", "7"),
#   not with GSM identifiers, and nothing in GEO maps one to the other. For
#   every GEO sample, the beta values GEO displays are therefore compared with
#   beta computed from each column (see match_columns_by_value()). A column is
#   assigned to a sample only if it reproduces that sample's values and no
#   other column does. This is a check, not an assumption: a column that
#   matches no GEO sample (for example a technical replicate) is kept apart
#   and excluded in step 04.
# =============================================================================

source("config.R")
t0 <- step_start("03", "read methylation intensities and identify columns")

summary_rows <- list()
for (key in names(METH)) {
  d <- METH[[key]]
  out_file <- file.path(DIRS$interim, paste0("raw_", key, ".rds"))
  message("\n[", key, "] ", d$accession, " (", d$tissue, ")")

  signal_file <- file.path(DIRS$raw, d$file)
  assert_file(signal_file, "scripts/01_download.R")
  raw <- read_signal_file(signal_file)
  head <- series_matrix_head(d$accession, cache_dir = DIRS$meta,
                             local_file = file.path(DIRS$raw, paste0(d$accession, "_series_matrix.txt.gz")))
  matches <- match_columns_by_value(raw, head, tol = PARAMS$match_tol)

  # One row per column of the file: which GSM it is, if any.
  accepted <- matches[matches$unique_match, ]
  assert_that(!anyDuplicated(accepted$file_label),
              key, ": one column was assigned to two GEO samples. Lower PARAMS$match_tol.")
  columns <- data.frame(file_label = colnames(raw$M), stringsAsFactors = FALSE)
  columns$gsm <- accepted$gsm[match(columns$file_label, accepted$file_label)]
  columns$matched <- !is.na(columns$gsm)
  columns$max_dev <- accepted$max_dev[match(columns$file_label, accepted$file_label)]
  write.csv(columns, file.path(DIRS$tables, paste0("read_columns_", key, ".csv")), row.names = FALSE)

  n_geo <- length(head$gsm)
  n_matched <- sum(columns$matched)
  message(sprintf("  GEO samples: %d | columns in file: %d | uniquely matched: %d",
                  n_geo, ncol(raw$M), n_matched))
  if (n_matched < n_geo) {
    log_decision("03", sprintf("%s: %d GEO sample(s) have no matching column and are not analysed",
                               key, n_geo - n_matched),
                 "no column of the signal table reproduces the beta values GEO shows for them")
  }
  if (any(!columns$matched)) {
    log_decision("03", sprintf("%s: column(s) without a GEO sample set aside: %s", key,
                               paste(columns$file_label[!columns$matched], collapse = ", ")),
                 "they reproduce no GEO sample (technical replicate or unpublished sample)")
  }

  raw$columns <- columns
  raw$dataset <- key
  raw$accession <- d$accession
  raw$cohort <- d$cohort
  raw$tissue <- d$tissue
  saveRDS(raw, out_file)

  summary_rows[[key]] <- data.frame(dataset = key, accession = d$accession, probes = nrow(raw$M),
                                    columns = ncol(raw$M), geo_samples = n_geo, matched = n_matched,
                                    detection_p = !is.null(raw$P), stringsAsFactors = FALSE)
  rm(raw); gc(verbose = FALSE)
}

read_summary <- do.call(rbind, summary_rows)
write.csv(read_summary, file.path(DIRS$tables, "read_summary.csv"), row.names = FALSE)
print(read_summary, row.names = FALSE)
record_number("03", "methylation_samples_read", sum(read_summary$matched),
              "methylation samples identified by value against GEO, all datasets")

step_end("03", t0)
