# =============================================================================
# scripts/04_qc_methylation.R

#   Quality control and normalization of methylation data. The same code and
#   the same thresholds are applied to all four datasets, which is what makes
#   the two cohorts comparable.
#
# Per Dataset:
#   1. Sample quality: share of probes failing detection, overall intensity.
#   2. Sex check: sex predicted from X/Y signal against recorded sex. A
#      mismatch means the sample's annotation belongs to someone else.
#   3. Exclusion of samples failing 1 or 2, and of columns without a GEO
#      sample (step 03). Every exclusion is logged with its reason.
#   4. Normalization (dasen) of the remaining samples.
#   5. Horvath epigenetic age, computed before probe filtering because the
#      clock needs all of its 353 CpGs. Evaluated in step 07.
#   6. Probe filtering: failed detection, SNPs, sex chromosomes,
#      cross-reactive probes.
# =============================================================================

source("config.R")
t0 <- step_start("04", "methylation quality control and normalization")

# Probe annotation is loaded once and cached: building it takes a minute.
annotation_file <- file.path(DIRS$interim, "annotation_450k.rds")
if (!file.exists(annotation_file)) saveRDS(load_450k_annotation(), annotation_file)
anno <- readRDS(annotation_file)

assert_file(file.path(DIRS$interim, "metadata.rds"), "scripts/02_metadata.R")
metadata <- readRDS(file.path(DIRS$interim, "metadata.rds"))

qc_rows <- list()
for (key in names(METH)) {
  message("\n[", key, "]")
  raw_file <- file.path(DIRS$interim, paste0("raw_", key, ".rds"))
  assert_file(raw_file, "scripts/03_read_methylation.R")
  raw <- readRDS(raw_file)

  # ---- 1-2. Sample metrics and sex ------------------------------------------------
  s <- raw$columns
  s <- merge(s, sample_qc(raw, PARAMS$detp_cut, PARAMS$sample_fail, PARAMS$intensity_mad),
             by = "file_label", sort = FALSE)
  s <- merge(s, predict_sex(raw, anno, PARAMS$sex_cutoff), by = "file_label", sort = FALSE)
  pheno <- if (raw$cohort == "discovery") metadata$disc_meth else metadata$repl_meth
  s <- merge(s, pheno[, setdiff(names(pheno), c("dataset", "tissue"))], by = "gsm", all.x = TRUE, sort = FALSE)
  s <- s[match(colnames(raw$M), s$file_label), ]          # back to the column order of the file
  s$dataset <- key
  s$sex_mismatch <- !is.na(s$sex) & s$sex != s$predicted_sex

  # ---- 3. Exclusions ---------------------------------------------------------------
  # One reason per sample; the first that applies, in order of severity.
  s$exclude_reason <- ifelse(!s$matched, "no matching GEO sample",
                      ifelse(s$fail_detp, "failed detection",
                      ifelse(s$low_intensity, "low signal intensity",
                      ifelse(s$sex_mismatch, "sex mismatch", ""))))
  s$exclude <- s$exclude_reason != ""
  for (reason in setdiff(unique(s$exclude_reason[s$matched]), "")) {
    hit <- s$matched & s$exclude_reason == reason
    log_decision("04", sprintf("%s: removed %s", key, paste(s$gsm[hit], collapse = ", ")), reason)
  }
  write.csv(s, file.path(DIRS$tables, paste0("qc_samples_", key, ".csv")), row.names = FALSE)

  save_png(file.path(DIRS$figures, paste0("qc_sex_", key, ".png")), {
    plot(s$x_median, s$y_median, pch = 19,
         col = ifelse(s$sex_mismatch, "#d03b3b", "#2a78d6"),
         xlab = "median log2 intensity, chrX", ylab = "median log2 intensity, chrY",
         main = paste0(key, ": sex from X/Y signal"))
    legend("bottomleft", c("agrees with recorded sex", "mismatch"), pch = 19,
           col = c("#2a78d6", "#d03b3b"), bty = "n")
  })

  keep <- s$file_label[!s$exclude]
  gsm <- s$gsm[!s$exclude]

  # ---- 4. Normalization -------------------------------------------------------------
  # Only CpG probes of the annotation are normalized; the 65 rs probes are
  # genotype probes and are handled separately in step 06.
  probes <- intersect(rownames(raw$M), anno$Name)
  beta <- normalize_methylation(raw$M[probes, keep, drop = FALSE], raw$U[probes, keep, drop = FALSE],
                                type = anno[probes, "Type"], method = PARAMS$norm_method)
  colnames(beta) <- gsm

  # ---- 5. Epigenetic age --------------------------------------------------------------
  s$dnam_age <- NA_real_
  s$dnam_age[match(gsm, s$gsm)] <- horvath_age(beta)[gsm]

  # ---- 6. Probe filtering -------------------------------------------------------------
  P <- raw$P
  if (!is.null(P)) { P <- P[, keep, drop = FALSE]; colnames(P) <- gsm }
  filtered <- filter_probes(beta, P, anno, PARAMS$detp_cut, PARAMS$probe_fail, PARAMS$maf_cut,
                            cross_reactive = PARAMS$remove_cross_reactive)
  message("  probe filtering:")
  print(filtered$log)
  write.csv(data.frame(filter = names(filtered$log), probes = unname(filtered$log)),
            file.path(DIRS$tables, paste0("qc_probe_filters_", key, ".csv")), row.names = FALSE)

  save_png(file.path(DIRS$figures, paste0("qc_density_", key, ".png")), {
    i <- sample(nrow(filtered$beta), min(20000, nrow(filtered$beta)))
    dens <- apply(filtered$beta[i, , drop = FALSE], 2, function(v) density(v, from = 0, to = 1, na.rm = TRUE)$y)
    matplot(seq(0, 1, length.out = nrow(dens)), dens, type = "l", lty = 1,
            col = adjustcolor("#2a78d6", 0.4), xlab = "beta", ylab = "density",
            main = paste0(key, ": beta distributions after normalization"))
  })

  samples <- s[!s$exclude, ]
  rownames(samples) <- samples$gsm
  samples <- samples[colnames(filtered$beta), ]
  saveRDS(list(beta = filtered$beta, samples = samples, filter_log = filtered$log,
               norm_method = PARAMS$norm_method, dataset = key, cohort = raw$cohort, tissue = raw$tissue),
          file.path(DIRS$interim, paste0("qc_", key, ".rds")))

  qc_rows[[key]] <- data.frame(dataset = key, samples_in = sum(s$matched),
                               removed = sum(s$exclude & s$matched),
                               removed_sex_mismatch = sum(s$matched & s$exclude_reason == "sex mismatch"),
                               samples_out = ncol(filtered$beta), probes_out = nrow(filtered$beta),
                               normalization = PARAMS$norm_method, stringsAsFactors = FALSE)
  rm(raw, beta, filtered, P); gc(verbose = FALSE)
}

qc_summary <- do.call(rbind, qc_rows)
write.csv(qc_summary, file.path(DIRS$tables, "qc_summary.csv"), row.names = FALSE)
print(qc_summary, row.names = FALSE)
for (i in seq_len(nrow(qc_summary))) {
  record_number("04", paste0("samples_after_qc_", qc_summary$dataset[i]),
                sprintf("%d of %d", qc_summary$samples_out[i], qc_summary$samples_in[i]),
                "methylation samples passing quality control")
  record_number("04", paste0("probes_after_qc_", qc_summary$dataset[i]), qc_summary$probes_out[i],
                "CpG probes after filtering")
}

step_end("04", t0)
