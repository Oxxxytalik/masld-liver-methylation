# =============================================================================
# tests/run_smoke_test.R
#
# Purpose
#   End-to-end test of steps 02-08 on synthetic data with planted properties
#   (see tests/make_synthetic_data.R). The test passes when every step runs
#   and finds exactly what was planted: the mislabelled samples, the biopsy
#   pairs, the people present in both cohorts, the cell fractions.
#
#   It needs only CRAN packages (data.table, matrixStats) and about a minute.
#
# Usage (from the repository root)
#   Rscript tests/run_smoke_test.R            work in a temporary folder, delete it afterwards
#   Rscript tests/run_smoke_test.R <folder>   work in <folder> and keep it for inspection
#
# How the temporary project differs from the repository
#   The test copies config.R, R/ and scripts/ into the work folder and changes
#   three things there (never in the repository):
#     1. PARAMS$norm_method "dasen" -> "quantile_by_type" (no wateRmelon needed)
#     2. PARAMS$remove_cross_reactive TRUE -> FALSE       (no DMRcate needed;
#        synthetic probe names are not in its lists anyway)
#     3. the loaders of EpiSCORE and EpiDISH are replaced by the stand-ins in
#        tests/mock_deconvolution_tools.R
#   Not covered, because they need the real data or these packages: download
#   (step 01), dasen, the cross-reactive probe list, RMA (step 05 is given a
#   ready expression matrix), the Horvath clock and the real references of
#   step 08.
# =============================================================================

assert_root <- file.exists("config.R") && dir.exists("scripts")
if (!assert_root) stop("Run from the repository root: Rscript tests/run_smoke_test.R")

args <- commandArgs(trailingOnly = TRUE)
keep <- length(args) >= 1
work <- if (keep) args[1] else tempfile("masld_smoke_")
if (dir.exists(work) && length(list.files(work))) stop("The work folder must be empty or absent: ", work)
dir.create(work, showWarnings = FALSE, recursive = TRUE)
work <- normalizePath(work, winslash = "/")
rscript <- file.path(R.home("bin"), "Rscript")

# ---- Build the temporary project -----------------------------------------------------
invisible(file.copy(c("config.R", "R", "scripts"), work, recursive = TRUE))

patch <- function(file, pattern, replacement) {
  lines <- readLines(file)
  hit <- grep(pattern, lines)
  if (length(hit) != 1) stop("Expected exactly one line matching '", pattern, "' in ", file,
                             "; the smoke test must be updated together with that file.")
  lines[hit] <- sub(pattern, replacement, lines[hit])
  writeLines(lines, file)
}
config <- file.path(work, "config.R")
patch(config, 'norm_method = "dasen"', 'norm_method = "quantile_by_type"')
patch(config, "remove_cross_reactive = TRUE", "remove_cross_reactive = FALSE")
cat(readLines("tests/mock_deconvolution_tools.R"), sep = "\n",
    file = file.path(work, "R", "fn_deconvolution.R"), append = TRUE)

run <- function(script, ...) {
  out <- suppressWarnings(system2(rscript, c(script, ...), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    cat(out, sep = "\n")
    stop(script, " failed (output above). Work folder: ", work, call. = FALSE)
  }
  invisible(out)
}

generator <- normalizePath("tests/make_synthetic_data.R")
run(generator, work)

old_wd <- setwd(work)
on.exit({ setwd(old_wd); if (!keep) unlink(work, recursive = TRUE) })
steps <- sort(list.files("scripts", pattern = "^0[2-8]_.*\\.R$", full.names = TRUE))
for (s in steps) {
  message("running ", s)
  run(s)
}

# ---- Compare results with what was planted ----------------------------------------------
truth <- readRDS("synthetic_truth.rds")
table_of <- function(name) read.csv(file.path("results", "tables", name), stringsAsFactors = FALSE)
failures <- character(0)
check <- function(condition, what) {
  ok <- isTRUE(condition)
  cat(if (ok) "PASS  " else "FAIL  ", what, "\n", sep = "")
  if (!ok) failures <<- c(failures, what)
}

# Step 02: links declared by the annotation
meta <- readRDS("data/intermediate/metadata.rds")
check(nrow(meta$disc_link) == length(truth$disc_liver$with_expression),
      "02 discovery: every liver with an expression sample is linked by subject identifier")
linkable <- setdiff(meta$repl_meth$gsm, truth$repl_liver$without_array)
check(setequal(meta$repl_link$meth_gsm, setdiff(linkable, truth$repl_liver$link_dropped_for_sex)),
      "02 replication: all biopsies with an array are linked by age and BMI, except the two with discordant sex")
check(sum(meta$repl_pairs$meth_both) == 6, "02 replication: six biopsy pairs declared with methylation at both time points")

# Step 03: columns matched to GEO samples by value
cols <- table_of("read_columns_disc_liver.csv")
check(sum(cols$matched) == truth$disc_liver$n_geo && identical(cols$file_label[!cols$matched], truth$disc_liver$unmatched_label),
      "03 discovery liver: all GEO samples matched; the column that is not in GEO set aside")
check(sum(table_of("read_columns_repl_liver.csv")$matched) == truth$repl_liver$n_geo,
      "03 replication liver: all GEO samples matched")

# Step 04: sample exclusions
qc <- table_of("qc_samples_disc_liver.csv")
reason <- setNames(qc$exclude_reason, qc$gsm)
check(identical(unname(reason[truth$disc_liver$sex_mismatch]), "sex mismatch"), "04 discovery liver: wrong recorded sex detected")
check(identical(unname(reason[truth$disc_liver$failed_detection]), "failed detection"), "04 discovery liver: failed hybridization detected")
check(identical(unname(reason[truth$disc_liver$low_intensity]), "low signal intensity"), "04 discovery liver: low intensity detected")
check(sum(qc$exclude & qc$matched) == 3, "04 discovery liver: no other sample removed")
qc_r <- table_of("qc_samples_repl_liver.csv")
check(identical(qc_r$gsm[qc_r$exclude], truth$repl_liver$sex_mismatch), "04 replication liver: only the sample with wrong recorded sex removed")
filters <- table_of("qc_probe_filters_disc_liver.csv")
count <- setNames(filters$probes, filters$filter)
check(count[["snp_at_cpg_or_extension"]] == 154 && count[["sex_chromosomes"]] == 380,
      "04 probe filters: SNP-affected and sex-chromosome probes removed")
beta <- readRDS("data/intermediate/qc_disc_liver.rds")$beta
check(!any(grepl("^rs", rownames(beta))) && all(beta >= 0 & beta <= 1, na.rm = TRUE),
      "04 normalized data: no genotype probes, beta within [0, 1]")

# Step 06: identity from genotype
identity <- readRDS("data/intermediate/identity.rds")
subjects <- table_of("identity_discovery_subjects.csv")
check(identical(subjects$subject[!subjects$consistent], truth$inconsistent_subject),
      "06 discovery: the one subject whose tissues come from two people is flagged")
pairs <- identity$replication_pairs
expected <- do.call(rbind, truth$repl_liver$pairs_true)
check(nrow(pairs) == nrow(expected) &&
        setequal(paste(pairs$meth_pre, pairs$meth_post), paste(expected[, "pre"], expected[, "post"])),
      "06 replication: exactly the six true biopsy pairs found by genotype")
undeclared <- truth$repl_liver$pairs_true[[truth$repl_liver$pair_not_declared]]
check(identical(pairs$source[pairs$meth_pre == undeclared[["pre"]]], "genotype only"),
      "06 replication: the pair the annotation does not declare is found")
false_pair <- truth$repl_liver$pair_declared_but_false
check(nrow(identity$replication_pairs_rejected) == 1 &&
        identity$replication_pairs_rejected$meth_post == false_pair[["post"]],
      "06 replication: the declared pair of two different people is rejected")
check(nrow(identity$cross_cohort) == truth$people_in_both_cohorts && sum(identity$cross_cohort$liver_in_both) == 1,
      "06 both cohorts: seven shared people, one of them with liver in both")

# Step 07: controls and final sample table
final <- readRDS("data/intermediate/samples_final.rds")
row <- function(gsm) final[match(gsm, final$gsm), ]
check(identical(row(truth$disc_liver$not_liver)$exclude_reason, "not liver-like"),
      "07 tissue control: the liver sample with an adipose profile is removed")
check(sum(final$exclude_reason == "not liver-like") == 1, "07 tissue control: no other liver sample removed")
both <- truth$liver_in_both_cohorts
check(row(both[["discovery"]])$use_cross_sectional && !row(both[["replication"]])$use_cross_sectional,
      "07 a person with liver in both cohorts enters the cross-sectional set once (discovery sample)")
cs <- final[final$use_cross_sectional, ]
check(!anyDuplicated(cs$person) && all(cs$surgery != "after") && all(cs$exclude_reason == ""),
      "07 cross-sectional set: one usable sample per person, none after surgery")
check(sum(cs$cohort == "discovery") == 52 && sum(cs$cohort == "replication") == 28,
      "07 cross-sectional set: 52 discovery and 28 replication samples")
check(length(unique(final$pair_id[final$use_paired])) == 6 && sum(final$use_paired) == 12,
      "07 paired set: six pairs, twelve samples")
post_true <- vapply(truth$repl_liver$pairs_true, `[[`, "", "post")
with_array <- setdiff(post_true, truth$repl_liver$without_array)
check(all(row(with_array)$status_source == "expression series") && all(row(with_array)$status != "Unknown"),
      "07 samples without a diagnosis in the methylation series take it from the linked expression sample")

# Step 08: cell fractions
fractions <- readRDS("data/intermediate/cell_fractions.rds")
planted <- truth$fractions[fractions$gsm, ]
liver <- fractions$tissue == "liver"
for (ct in c("Hep", "Lym", "Epi", "IC")) {
  r <- cor(fractions[[ct]][liver], planted[liver, ct])
  check(r > 0.8, sprintf("08 estimated %s fraction follows the planted one in liver (r = %.2f)", ct, r))
}
check(median(fractions$Hep[liver]) > 0.3 && max(tapply(fractions$Hep, fractions$tissue, median)[c("adipose", "muscle")]) < 0.1,
      "08 wrong-tissue control: hepatocyte fraction high in liver, near zero in adipose and muscle")
validation <- table_of("deconv_validation.csv")
check(all(validation$passed[validation$fraction %in% c("Hep", "Immune", "Epi", "IC")]),
      "08 fractions correlate with marker-gene expression in both cohorts")
coverage <- table_of("deconv_coverage.csv")
check(all(coverage$episcore_genes_available == 98) && all(coverage$episcore_genes_used == 88),
      "08 coverage: marker genes lost to probe filtering and to the weight filter are counted")

# Bookkeeping
decisions <- table_of("../logs/run_decisions.csv")
check(all(c("02", "03", "04", "06", "07") %in% sprintf("%02d", as.integer(decisions$step))),
      "run_decisions.csv holds the data-driven decisions of the steps")
check(file.exists("results/tables/key_numbers.csv"), "key_numbers.csv written")

cat("\n")
if (length(failures)) {
  if (!keep) message("Re-run with a folder argument to keep the outputs for inspection.")
  stop(length(failures), " check(s) failed.", call. = FALSE)
}
cat("Smoke test passed: steps 02-08 ran on synthetic data and found everything that was planted.\n")
