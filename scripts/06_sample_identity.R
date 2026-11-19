# =============================================================================
#   Establish who each sample comes from, using genotype instead of
#   annotation. The 65 SNP probes of the array give every sample a genetic
#   fingerprint that is identical across tissues and time points of one
#   person (see snp_probe_betas() and identity_similarity()).
#
#   A. Are samples that the annotation assigns to one person really one
#      person?  (tissues of one discovery subject; declared biopsy pairs of
#      the replication cohort)
#   B. Which replication samples form biopsy pairs before/after surgery?
#      Pairs are defined by genotype. This confirms the declared pairs and
#      recovers pairs the annotation does not link.
#   C. Does anyone appear in both cohorts? Adipose and muscle samples of the
#      discovery SuperSeries were taken from HEPADIP patients, so overlap is
#      expected there. What matters is the liver: a person with liver samples
#      in both cohorts would make the replication not independent.
#
# The fingerprint uses RAW intensities of ALL columns, including samples
# removed by quality control and columns without a GEO sample. Genotype does
# not depend on normalization, and a sample removed for a sex mismatch is
# exactly the kind of sample whose true identity is worth knowing.
#
# Input   data/intermediate/raw_<dataset>.rds          (step 03)
#         results/tables/qc_samples_<dataset>.csv      (step 04)
#         data/intermediate/metadata.rds               (step 02)
# Output  data/intermediate/identity.rds               list(similarity, samples, pairs, ...)
#         results/tables/identity_samples.csv          every column with its genetic individual
#         results/tables/identity_declared_pairs.csv   declared same-person pairs and their similarity
#         results/tables/identity_discovery_subjects.csv  subjects with several tissues: consistent or not
#         results/tables/identity_replication_pairs.csv   biopsy pairs before/after surgery by genotype
#         results/tables/identity_cross_cohort.csv     people present in both cohorts
#         results/figures/identity_similarity.png      distribution of pairwise similarity
# =============================================================================

source("config.R")
t0 <- step_start("06", "sample identity from genotype probes")

threshold <- PARAMS$identity_r
assert_file(file.path(DIRS$interim, "metadata.rds"), "scripts/02_metadata.R")
metadata <- readRDS(file.path(DIRS$interim, "metadata.rds"))

# ---- Fingerprints of all columns of all datasets ----------------------------------------
fingerprints <- list()
sample_info <- list()
for (key in names(METH)) {
  raw_file <- file.path(DIRS$interim, paste0("raw_", key, ".rds"))
  qc_file <- file.path(DIRS$tables, paste0("qc_samples_", key, ".csv"))
  assert_file(raw_file, "scripts/03_read_methylation.R")
  assert_file(qc_file, "scripts/04_qc_methylation.R")
  raw <- readRDS(raw_file)
  rs <- snp_probe_betas(raw)
  assert_that(!is.null(rs), key, ": the signal table contains no SNP (rs) probes; identity cannot be checked.")

  # Columns without a GEO sample get an identifier made of dataset and label.
  qc <- read.csv(qc_file, stringsAsFactors = FALSE)
  qc$id <- ifelse(is.na(qc$gsm), paste0(key, ":", qc$file_label), qc$gsm)
  colnames(rs) <- qc$id[match(colnames(rs), qc$file_label)]
  fingerprints[[key]] <- rs

  field <- function(name) if (name %in% names(qc)) as.character(qc[[name]]) else rep(NA_character_, nrow(qc))
  sample_info[[key]] <- data.frame(
    id = qc$id, gsm = qc$gsm, file_label = qc$file_label, dataset = key,
    cohort = METH[[key]]$cohort, tissue = METH[[key]]$tissue,
    excluded_qc = as.logical(qc$exclude), exclude_reason = field("exclude_reason"),
    predicted_sex = field("predicted_sex"), subject = field("subject"),
    status = field("status"), surgery = field("surgery"),
    age = to_number(field("age")), bmi = to_number(field("bmi")),
    stringsAsFactors = FALSE)
  rm(raw); gc(verbose = FALSE)
}
shared_probes <- Reduce(intersect, lapply(fingerprints, rownames))
G <- do.call(cbind, lapply(fingerprints, function(x) x[shared_probes, , drop = FALSE]))
info <- do.call(rbind, sample_info)
info <- info[match(colnames(G), info$id), ]
rownames(info) <- NULL
message(sprintf("Fingerprint: %d SNP probes, %d columns (including samples removed by QC).",
                length(shared_probes), ncol(G)))

# ---- Similarity and genetic individuals ---------------------------------------------------
sim <- identity_similarity(G)
info$individual <- unname(genetic_individuals(sim, threshold))
info$person <- sprintf("P%04d", info$individual)          # stable label used from here on
info$samples_of_person <- as.integer(table(info$individual)[as.character(info$individual)])

# How well separated are "same person" and "different person"? Values between
# 0.6 and the threshold would indicate relatives, contamination or mixtures.
off_diagonal <- sim[upper.tri(sim)]
n_grey <- sum(off_diagonal > 0.6 & off_diagonal <= threshold)
message(sprintf("Pairs above the threshold (%.2f): %d; pairs in the grey zone 0.6-%.2f: %d; highest value below the threshold: %.2f",
                threshold, sum(off_diagonal > threshold), threshold, n_grey,
                max(off_diagonal[off_diagonal <= threshold])))
record_number("06", "identity_grey_zone_pairs", n_grey,
              sprintf("sample pairs with similarity between 0.6 and %.2f (ambiguous identity)", threshold))

# ---- A. Declared same-person pairs --------------------------------------------------------
# Discovery: all pairs of samples that share a subject identifier.
dm <- metadata$disc_meth[metadata$disc_meth$gsm %in% colnames(sim), ]
by_subject <- split(dm$gsm, dm$subject)
by_subject <- by_subject[lengths(by_subject) > 1]
pairs_disc <- if (length(by_subject)) do.call(rbind, lapply(by_subject, function(g) t(combn(g, 2)))) else matrix(character(0), 0, 2)
# Replication: biopsy pairs declared in the expression series (step 02).
rp <- metadata$repl_pairs[metadata$repl_pairs$meth_both, ]
pairs_repl <- cbind(rp$meth_pre, rp$meth_post)

declared <- rbind(
  cbind(pair_type = rep("discovery: tissues of one subject", nrow(pairs_disc)), pair_similarity(sim, pairs_disc)),
  cbind(pair_type = rep("replication: biopsies before/after surgery", nrow(pairs_repl)), pair_similarity(sim, pairs_repl)))
declared$same_person <- declared$r > threshold
write.csv(declared, file.path(DIRS$tables, "identity_declared_pairs.csv"), row.names = FALSE)
for (type in unique(declared$pair_type)) {
  d <- declared[declared$pair_type == type, ]
  message(sprintf("  %s: %d of %d declared pairs confirmed", type, sum(d$same_person), nrow(d)))
  record_number("06", paste0("declared_pairs_confirmed_", sub(":.*$", "", type)),
                sprintf("%d/%d", sum(d$same_person), nrow(d)), type)
}

# Discovery subjects whose tissues are not one genetic individual: the subject
# identifier of at least one of their samples is wrong.
ds <- info[info$cohort == "discovery" & !is.na(info$subject), ]
subject_check <- do.call(rbind, lapply(split(ds, ds$subject), function(d) {
  if (nrow(d) < 2) return(NULL)
  data.frame(subject = d$subject[1], samples = paste0(d$tissue, ":", d$id, collapse = "; "),
             n_samples = nrow(d), n_individuals = length(unique(d$individual)), stringsAsFactors = FALSE)
}))
if (is.null(subject_check)) subject_check <- data.frame(subject = character(0), samples = character(0),
                                                        n_samples = integer(0), n_individuals = integer(0))
subject_check$consistent <- subject_check$n_individuals == 1
write.csv(subject_check, file.path(DIRS$tables, "identity_discovery_subjects.csv"), row.names = FALSE)
if (any(!subject_check$consistent)) {
  log_decision("06", sprintf("discovery: %d of %d multi-tissue subjects are genetically inconsistent",
                             sum(!subject_check$consistent), nrow(subject_check)),
               "their tissues carry different genotypes; from here on, people are defined by genotype, not by subject identifier")
}

# ---- B. Biopsy pairs before/after surgery, by genotype ---------------------------------------
# A pair is a genetic individual of the replication cohort with at least one
# usable sample not taken after surgery and at least one taken after surgery.
# "none" counts as a pre-surgery sample: some patients' first biopsy is not
# annotated as "before" although a later one is annotated as "after".
repl <- info[info$dataset == "repl_liver" & !info$excluded_qc, ]
declared_key <- paste(pairs_repl[, 1], pairs_repl[, 2])
repl_pairs <- do.call(rbind, lapply(split(repl, repl$individual), function(d) {
  pre <- d[d$surgery %in% c("before", "none"), ]
  post <- d[d$surgery %in% "after", ]
  if (!nrow(pre) || !nrow(post)) return(NULL)
  pre <- pre[order(pre$surgery != "before"), ][1, ]      # prefer a sample annotated "before"
  post <- post[1, ]
  data.frame(person = d$person[1], meth_pre = pre$id, meth_post = post$id,
             bmi_pre = pre$bmi, bmi_post = post$bmi, n_samples_of_person = nrow(d),
             source = if (paste(pre$id, post$id) %in% declared_key) "declared and genotype" else "genotype only",
             stringsAsFactors = FALSE)
}))
if (is.null(repl_pairs)) repl_pairs <- data.frame()
if (nrow(repl_pairs)) repl_pairs$pair_id <- sprintf("PAIR%02d", seq_len(nrow(repl_pairs)))

# Declared pairs that genotype contradicts are not used.
repl_declared <- declared[declared$pair_type == "replication: biopsies before/after surgery", ]
rejected <- repl_declared[!repl_declared$same_person, c("a", "b", "r")]
names(rejected) <- c("meth_pre", "meth_post", "similarity")
if (nrow(rejected)) {
  log_decision("06", sprintf("replication: %d declared biopsy pair(s) rejected", nrow(rejected)),
               "the two samples carry different genotypes")
}
write.csv(repl_pairs, file.path(DIRS$tables, "identity_replication_pairs.csv"), row.names = FALSE)
n_genotype_only <- if (nrow(repl_pairs)) sum(repl_pairs$source == "genotype only") else 0
message(sprintf("Replication: %d biopsy pairs by genotype (%d not linked by the annotation); %d declared pair(s) rejected.",
                nrow(repl_pairs), n_genotype_only, nrow(rejected)))
record_number("06", "repl_pairs_genotype", nrow(repl_pairs), "biopsy pairs before/after surgery confirmed by genotype")
record_number("06", "repl_pairs_genotype_only", n_genotype_only, "of these, pairs the annotation did not link")
record_number("06", "repl_pairs_rejected", nrow(rejected), "declared pairs contradicted by genotype")

# ---- C. People present in both cohorts --------------------------------------------------------
usable <- info[!info$excluded_qc, ]
both <- do.call(rbind, lapply(split(usable, usable$individual), function(d) {
  if (length(unique(d$cohort)) < 2) return(NULL)
  data.frame(person = d$person[1],
             discovery_samples = paste0(d$tissue[d$cohort == "discovery"], ":", d$id[d$cohort == "discovery"], collapse = "; "),
             replication_samples = paste(d$id[d$cohort == "replication"], collapse = "; "),
             liver_in_both = any(d$cohort == "discovery" & d$tissue == "liver") &&
               any(d$cohort == "replication" & d$tissue == "liver"),
             stringsAsFactors = FALSE)
}))
if (is.null(both)) both <- data.frame(person = character(0), discovery_samples = character(0),
                                      replication_samples = character(0), liver_in_both = logical(0))
write.csv(both, file.path(DIRS$tables, "identity_cross_cohort.csv"), row.names = FALSE)
message(sprintf("People present in both cohorts: %d; with liver samples in both: %d.",
                nrow(both), sum(both$liver_in_both)))
record_number("06", "people_in_both_cohorts", nrow(both), "genetic individuals with samples in discovery and replication series")
record_number("06", "people_with_liver_in_both_cohorts", sum(both$liver_in_both),
              "of these, with liver samples in both (these would break independence of the replication)")
log_decision("06", sprintf("%d people are present in both cohorts, %d of them with liver in both",
                           nrow(both), sum(both$liver_in_both)),
             "adipose and muscle of the discovery SuperSeries come from HEPADIP patients; step 07 keeps only one liver sample per person across cohorts")

# ---- Save -----------------------------------------------------------------------------------
write.csv(info[order(info$individual, info$dataset), ], file.path(DIRS$tables, "identity_samples.csv"), row.names = FALSE)
saveRDS(list(similarity = sim, samples = info, threshold = threshold,
             declared_pairs = declared, replication_pairs = repl_pairs,
             replication_pairs_rejected = rejected, cross_cohort = both),
        file.path(DIRS$interim, "identity.rds"))

save_png(file.path(DIRS$figures, "identity_similarity.png"), {
  hist(off_diagonal, breaks = 100, col = "grey80", border = NA,
       xlab = "similarity of SNP-probe fingerprints (r)", main = "All pairs of samples")
  if (nrow(declared)) rug(declared$r, col = "#2a78d6", lwd = 2)
  abline(v = threshold, col = "#d03b3b", lty = 2)
  legend("top", c("pairs declared as one person", "threshold for 'same person'"),
         col = c("#2a78d6", "#d03b3b"), lty = c(1, 2), lwd = c(2, 1), bty = "n")
})

step_end("06", t0)
