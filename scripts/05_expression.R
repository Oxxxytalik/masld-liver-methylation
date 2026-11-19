# =============================================================================
#   Process liver gene expression of both cohorts together.
#
# What is done
#   1. Read the raw CEL files of both series (Affymetrix Human Gene 1.1 ST).
#   2. Normalize all arrays in one run with RMA (background correction,
#      quantile normalization, summarization of probes to transcript
#      clusters). One joint run puts both cohorts on the same scale; series
#      remains a batch factor to adjust for in later models.
#   3. Collapse transcript clusters to genes (Entrez identifiers).
#   4. Sex check from sex-chromosome genes (Y genes, and XIST if annotated).
#      Samples whose predicted sex disagrees with the recorded sex, or is
#      ambiguous, are removed: their annotation, and so their link to a
#      methylation sample, cannot be trusted.
# =============================================================================

source("config.R")
t0 <- step_start("05", "liver gene expression of both cohorts")

out_file <- file.path(DIRS$interim, "expr_liver.rds")
assert_file(file.path(DIRS$interim, "metadata.rds"), "scripts/02_metadata.R")
metadata <- readRDS(file.path(DIRS$interim, "metadata.rds"))

if (file.exists(out_file)) {
  message("expr_liver.rds exists; step skipped. Delete the file to recompute.")
} else {
  require_packages(c("oligo", "pd.hugene.1.1.st.v1", "hugene11sttranscriptcluster.db",
                     "AnnotationDbi", "Biobase"), "RMA normalization of the expression arrays")

  # ---- 1. Read CEL files of both cohorts ---------------------------------------------
  accessions <- vapply(EXPR, function(x) x$accession, character(1))
  cel_files <- unlist(lapply(accessions, function(acc) {
    list.files(file.path(DIRS$raw, paste0("cel_", acc)), pattern = "(?i)\\.cel(\\.gz)?$", full.names = TRUE)
  }))
  assert_that(length(cel_files) > 0, "No CEL files found under data/raw/cel_*. Run scripts/01_download.R.")
  gsm <- regmatches(basename(cel_files), regexpr("GSM\\d+", basename(cel_files)))   # file names start with the GSM
  assert_that(length(gsm) == length(cel_files) && !anyDuplicated(gsm),
              "CEL file names do not each carry one unique GSM identifier.")
  message("  CEL files: ", length(cel_files))

  # ---- 2. Joint RMA --------------------------------------------------------------------
  # target = "core" summarizes at transcript-cluster (gene) level.
  cel <- oligo::read.celfiles(cel_files)
  E <- Biobase::exprs(oligo::rma(cel, target = "core"))
  colnames(E) <- gsm
  rm(cel); gc(verbose = FALSE)

  # ---- 3. Transcript clusters -> genes ---------------------------------------------------
  map <- suppressMessages(AnnotationDbi::select(
    hugene11sttranscriptcluster.db::hugene11sttranscriptcluster.db,
    keys = rownames(E), columns = c("ENTREZID", "SYMBOL"), keytype = "PROBEID"))
  map <- map[!duplicated(map$PROBEID), ]     # a cluster mapped to several genes keeps its first gene
  E_gene <- collapse_to_gene(E, map$ENTREZID[match(rownames(E), map$PROBEID)])
  genes <- unique(map[!is.na(map$ENTREZID), c("ENTREZID", "SYMBOL")])
  genes <- genes[match(rownames(E_gene), genes$ENTREZID), ]
  names(genes) <- c("entrez", "symbol")

  # ---- 4. Sample table and sex check -------------------------------------------------------
  samples <- rbind(
    data.frame(gsm = metadata$disc_expr$gsm, cohort = "discovery", series = EXPR$disc_liver$accession,
               batch = EXPR$disc_liver$accession, sex = metadata$disc_expr$sex, stringsAsFactors = FALSE),
    data.frame(gsm = metadata$repl_expr$gsm, cohort = "replication", series = EXPR$repl_liver$accession,
               batch = metadata$repl_expr$batch, sex = metadata$repl_expr$sex, stringsAsFactors = FALSE))
  samples <- samples[match(colnames(E_gene), samples$gsm), ]
  assert_that(!anyNA(samples$gsm), "Some CEL files have no entry in the sample annotation.")
  samples$predicted_sex <- sex_from_expression(E_gene)
  samples$sex_mismatch <- !is.na(samples$sex) & !is.na(samples$predicted_sex) &
    samples$sex != samples$predicted_sex
  write.csv(samples, file.path(DIRS$tables, "qc_expr_liver_samples.csv"), row.names = FALSE)

  if (any(samples$sex_mismatch)) {
    log_decision("05", paste0("expression: removed ", paste(samples$gsm[samples$sex_mismatch], collapse = ", ")),
                 "sex predicted from sex-chromosome genes disagrees with the recorded sex or is ambiguous")
  }
  keep <- !samples$sex_mismatch
  saveRDS(list(E = E_gene[, keep, drop = FALSE], samples = samples[keep, ], genes = genes,
               platform = "Affymetrix Human Gene 1.1 ST, RMA (core), both cohorts jointly"), out_file)
  message(sprintf("  %d genes x %d samples; removed for sex mismatch: %d",
                  nrow(E_gene), sum(keep), sum(!keep)))
}

expr <- readRDS(out_file)
record_number("05", "expr_liver_samples", ncol(expr$E), "liver expression samples after the sex check, both cohorts")
record_number("05", "expr_liver_genes", nrow(expr$E), "genes (Entrez) after collapsing transcript clusters")
print(table(expr$samples$cohort))

step_end("05", t0)
