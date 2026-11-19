# =============================================================================
#   Download every input file from GEO and record what was downloaded.
#   About 1.5 GB; 10-30 minutes depending on the connection.
# =============================================================================

source("config.R")
t0 <- step_start("01", "download data from GEO")

# ---- Sample annotation ---------------------------------------------------------
# Small text files with the phenotype of every sample (age, sex, BMI,
# diagnosis, ...). Cached so that later steps always read the same annotation.
message("\nSample annotation:")
for (acc in META_SERIES) {
  a <- geo_sample_annotation(acc, cache_dir = DIRS$meta)
  message(sprintf("  %s: %d samples", acc, nrow(a)))
}

# ---- Methylation ---------------------------------------------------------------
# Signal-intensity tables, plus the first rows of each series matrix. The
# latter are needed in step 03 to find out which column of a signal table is
# which GEO sample; only the beginning of the (large) series matrix is read.
message("\nMethylation signal tables:")
downloaded <- character(0)
for (key in names(METH)) {
  d <- METH[[key]]
  dest <- file.path(DIRS$raw, d$file)
  download_if_missing(geo_suppl_url(d$accession, d$file), dest, min_bytes = 1e6)
  downloaded <- c(downloaded, dest)
  h <- series_matrix_head(d$accession, cache_dir = DIRS$meta)
  message(sprintf("  %s: series matrix lists %d samples", d$accession, length(h$gsm)))
}

# ---- Expression ----------------------------------------------------------------
# Raw CEL files of both cohorts, one archive per series. Raw files (not the
# authors' processed values) are used so that both cohorts can be normalized
# together in step 05.
message("\nExpression CEL files:")
for (key in names(EXPR)) {
  acc <- EXPR[[key]]$accession
  tar_file <- file.path(DIRS$raw, paste0(acc, "_RAW.tar"))
  download_if_missing(geo_suppl_url(acc, paste0(acc, "_RAW.tar")), tar_file, min_bytes = 1e6)
  downloaded <- c(downloaded, tar_file)
  cel_dir <- file.path(DIRS$raw, paste0("cel_", acc))
  if (!length(list.files(cel_dir, pattern = "(?i)\\.cel(\\.gz)?$"))) {
    dir.create(cel_dir, showWarnings = FALSE, recursive = TRUE)
    utils::untar(tar_file, exdir = cel_dir)
  }
  message(sprintf("  %s: %d CEL files", acc, length(list.files(cel_dir, pattern = "(?i)\\.cel(\\.gz)?$"))))
}

# ---- Manifest ------------------------------------------------------------------
# Records exactly which files this analysis is based on. Annotation text files
# are included: GEO records can be edited by their submitters.
annotation_files <- list.files(DIRS$meta, pattern = "_samples\\.txt$", full.names = TRUE)
manifest <- update_manifest(c(downloaded, annotation_files),
                            manifest = file.path(PROJECT_DIR, "data", "manifest.csv"),
                            root = file.path(PROJECT_DIR, "data"))
total_gb <- sum(manifest$bytes) / 1e9
record_number("01", "downloaded_gb", round(total_gb, 2), "size of the downloaded input files")
message(sprintf("\n%d files recorded in data/manifest.csv, %.2f GB in total.", nrow(manifest), total_gb))

step_end("01", t0)
