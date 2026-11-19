# =============================================================================
# tests/test_functions.R
#
# Purpose
#   Unit tests of the shared functions in R/, each on a small example whose
#   correct answer is known by construction. Base R only (no testthat), so the
#   tests run on any machine that can run the pipeline.
#
# Usage (from the repository root)
#   Rscript tests/test_functions.R
#
#   The script stops with an error if any test fails. It writes only to a
#   temporary folder; results/ is not touched.
# =============================================================================

source("config.R")
tmp <- tempfile("masld_unit_")
dir.create(tmp)
# Bookkeeping files are redirected, so tests never write into results/.
RUN_DECISIONS <- file.path(tmp, "run_decisions.csv")
KEY_NUMBERS <- file.path(tmp, "key_numbers.csv")
set.seed(1)

failures <- character(0)
test <- function(what, condition) {
  ok <- isTRUE(tryCatch(condition, error = function(e) { message("  error: ", conditionMessage(e)); FALSE }))
  cat(if (ok) "PASS  " else "FAIL  ", what, "\n", sep = "")
  if (!ok) failures <<- c(failures, what)
}
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")   # TRUE when expr stops with an error

# ---- A small synthetic array ------------------------------------------------------------
n_cpg <- 400
probe <- c(sprintf("cg%04d", 1:n_cpg), sprintf("rs%02d", 1:20))
anno <- data.frame(Name = probe[1:n_cpg],
                   chr = c(rep("chr1", 300), rep("chrX", 40), rep("chrY", 60)),
                   Type = rep(c("I", "II"), length.out = n_cpg),
                   CpG_maf = c(rep(0.3, 10), rep(NA, n_cpg - 10)),
                   SBE_maf = c(rep(NA, 10), rep(0.01, 5), rep(0.2, 5), rep(NA, n_cpg - 20)),
                   stringsAsFactors = FALSE)
rownames(anno) <- anno$Name
is_x <- c(anno$chr == "chrX", rep(FALSE, 20)); is_y <- c(anno$chr == "chrY", rep(FALSE, 20))

person_genotype <- replicate(6, sample(c(0.05, 0.5, 0.95), 20, replace = TRUE))
make_sample <- function(person, sex) {
  beta <- c(runif(n_cpg, 0.05, 0.95), pmin(pmax(person_genotype[, person] + rnorm(20, 0, 0.02), 0.01), 0.99))
  total <- exp(rnorm(length(probe), 8.5, 0.2))
  if (sex == "female") total[is_y] <- total[is_y] / 16 else total[is_x] <- total[is_x] / 1.3
  list(M = round(beta * total, 2), U = round((1 - beta) * total, 2), P = rep(0, length(probe)))
}
# Eight samples of six people: persons 1 and 2 were sampled twice.
person <- c(1, 2, 3, 4, 5, 6, 1, 2)
sex <- c("female", "male", "female", "male", "female", "male")[person]
samples <- Map(make_sample, person, sex)
labels <- paste0("Sample", c(3, 4, 7, 9, 12, 15, 20, 21))

write_table <- function(file, labels, samples, sep, p_name) {
  cols <- list()
  for (k in seq_along(labels)) {
    cols[[paste0(labels[k], ".Signal_A")]] <- samples[[k]]$U
    cols[[paste0(labels[k], ".Signal_B")]] <- samples[[k]]$M
    cols[[paste0(labels[k], p_name)]] <- samples[[k]]$P
  }
  fwrite(cbind(TargetID = probe, as.data.frame(cols, check.names = FALSE)), file, sep = sep)
}

# ---- Reading signal tables ------------------------------------------------------------------
f1 <- file.path(tmp, "signals.csv.gz"); write_table(f1, labels, samples, ",", ".Detection.Pval")
f2 <- file.path(tmp, "signals.txt.gz"); write_table(f2, labels, samples, "\t", ".Detection Pval")
raw <- read_signal_file(f1)
test("read_signal_file: labels, dimensions and detection p-values (comma-separated, 'Detection.Pval')",
     identical(colnames(raw$M), labels) && nrow(raw$M) == length(probe) && !is.null(raw$P))
test("read_signal_file: Signal_B is the methylated channel, Signal_A the unmethylated one",
     all.equal(unname(raw$M[, 1]), samples[[1]]$M) && all.equal(unname(raw$U[, 1]), samples[[1]]$U))
test("read_signal_file: tab-separated layout with 'Detection Pval' gives the same result",
     isTRUE(all.equal(read_signal_file(f2), raw)))
f3 <- file.path(tmp, "duplicated.txt")
writeLines(c("ID\tA.Signal_A\tA.Signal_B\tA.Signal_A\tA.Signal_B", "cg1\t1\t2\t3\t4"), f3)
test("read_signal_file: duplicated sample labels stop the run", fails(read_signal_file(f3)))
test("signal_beta: Illumina offset of 100", signal_beta(300, 100) == 0.6)
test("beta_to_m: symmetric around 0.5 and finite at the bounds",
     beta_to_m(0.5) == 0 && abs(beta_to_m(0.8) + beta_to_m(0.2)) < 1e-12 && is.finite(beta_to_m(0)))

# ---- Matching columns to GEO samples by value ---------------------------------------------------
gsm <- sprintf("GSM%d", 1:7)
shuffle <- c(5, 2, 7, 1, 4, 3, 6)                     # GEO sample k is column shuffle[k]; column 8 is not in GEO
geo_beta <- sapply(shuffle, function(k) round(samples[[k]]$M / (samples[[k]]$M + samples[[k]]$U + 100), 4))
head <- list(gsm = gsm, title = setNames(paste("title", 1:7), gsm),
             values = matrix(geo_beta[1:30, ], 30, dimnames = list(probe[1:30], gsm)))
m <- match_columns_by_value(raw, head, tol = 2e-3)
test("match_columns_by_value: recovers a shuffled assignment", all(m$unique_match) && identical(m$file_label, labels[shuffle]))
twin <- raw; twin$M <- cbind(raw$M, Copy = raw$M[, 1]); twin$U <- cbind(raw$U, Copy = raw$U[, 1])
m2 <- match_columns_by_value(twin, head, tol = 2e-3)
test("match_columns_by_value: a GEO sample reproduced by two columns is not accepted",
     !m2$unique_match[shuffle == 1] && all(m2$unique_match[shuffle != 1]))
other <- head; other$values <- other$values + 0.05
test("match_columns_by_value: values that fit no column are not accepted",
     !any(match_columns_by_value(raw, other, tol = 2e-3)$unique_match))

# ---- Series matrix and GEO annotation -----------------------------------------------------------
sm <- file.path(tmp, "GSE1_series_matrix.txt.gz")
con <- gzfile(sm, "w")
writeLines(c('!Series_title\t"x"', paste0("!Sample_title\t", paste0('"t', 1:7, '"', collapse = "\t")),
             paste0("!Sample_geo_accession\t", paste0('"', gsm, '"', collapse = "\t")),
             "!series_matrix_table_begin", paste0('"ID_REF"\t', paste0('"', gsm, '"', collapse = "\t")),
             vapply(1:50, function(i) paste0('"', probe[i], '"\t', paste(geo_beta[i, ], collapse = "\t")), ""),
             "!series_matrix_table_end"), con)
close(con)
h <- series_matrix_head("GSE1", cache_dir = tmp, local_file = sm, n_rows = 30)
test("series_matrix_head: sample identifiers, titles and the first 30 rows",
     identical(h$gsm, gsm) && h$title[["GSM3"]] == "t3" && all(dim(h$values) == c(30, 7)) &&
       isTRUE(all.equal(unname(h$values[, 2]), geo_beta[1:30, 2])))
test("series_matrix_head: the result is cached", file.exists(file.path(tmp, "GSE1_matrix_head.rds")))

geo_text <- c("^SAMPLE = GSM1", "!Sample_title = liver 1", "!Sample_characteristics_ch1 = Sex: female",
              "!Sample_characteristics_ch1 = BMI: 31.5", "!Sample_characteristics_ch1 = note: a: b",
              "^SAMPLE = GSM2", "!Sample_title = liver 2", "!Sample_characteristics_ch1 = Sex: male")
a <- parse_geo_sample_annotation(geo_text, "GSE1")
test("parse_geo_sample_annotation: one row per sample, keys lower-cased, missing fields NA, text after the first colon kept",
     nrow(a) == 2 && identical(a$sex, c("female", "male")) && identical(a$bmi, c("31.5", NA)) && a$note[1] == "a: b")
test("parse_geo_sample_annotation: an empty reply stops the run", fails(parse_geo_sample_annotation("<html>", "GSE1")))
test("harmonise_status: spellings of both cohorts map to one vocabulary",
     identical(harmonise_status(c("NORMAL", "Healthy Obese", "Healthy obese", "Steatosis", "Nash", "unknown", NA)),
               c("Control", "HealthyObese", "HealthyObese", "NAFLD", "NASH", "Unknown", "Unknown")))
test("harmonise_status: an unknown spelling is reported, not passed silently",
     tryCatch({ harmonise_status("cirrhosis"); FALSE }, warning = function(w) TRUE))
test("to_number: text 'NA' becomes NA without a warning", identical(to_number(c("1.5", "NA")), c(1.5, NA)))

# ---- Sample quality control and sex ----------------------------------------------------------------
bad <- raw
bad$P[sample(nrow(bad$P), 0.1 * nrow(bad$P)), 3] <- 0.5          # 10% of probes fail in sample 3
bad$M[, 5] <- bad$M[, 5] / 8; bad$U[, 5] <- bad$U[, 5] / 8       # sample 5 is dim
q <- sample_qc(bad, detp_cut = 0.01, fail_frac = 0.05, n_mad = 3)
test("sample_qc: flags the sample with failed detection only", identical(which(q$fail_detp), 3L))
test("sample_qc: flags the dim sample only", identical(which(q$low_intensity), 5L))
s <- predict_sex(raw, anno, cutoff = -2)
test("predict_sex: sex recovered from X/Y intensity", identical(s$predicted_sex, sex))

# ---- Normalization and probe filtering ----------------------------------------------------------------
x <- matrix(rexp(300), 100, 3)
qn <- quantile_normalize(x)
test("quantile_normalize: identical distributions, ranks preserved",
     isTRUE(all.equal(sort(qn[, 1]), sort(qn[, 3]))) && all(apply(qn, 2, order) == apply(x, 2, order)))
cpg <- probe[1:n_cpg]
beta <- normalize_methylation(raw$M[cpg, ], raw$U[cpg, ], anno[cpg, "Type"], method = "quantile_by_type")
test("normalize_methylation: beta matrix of the same shape within [0, 1]",
     identical(dimnames(beta), dimnames(raw$M[cpg, ])) && all(beta >= 0 & beta <= 1))
if (!requireNamespace("wateRmelon", quietly = TRUE)) {
  test("normalize_methylation: 'dasen' stops when wateRmelon is missing (no silent fallback)",
       fails(normalize_methylation(raw$M[cpg, ], raw$U[cpg, ], anno[cpg, "Type"], method = "dasen")))
}
# Five rs probes are added to the matrix to test that probes outside the annotation are dropped.
with_rs <- c(cpg, probe[401:405])
P <- raw$P[with_rs, ]; P[30:32, 1:2] <- 0.5                              # three probes fail in 2 of 8 samples
fp <- filter_probes(rbind(beta, signal_beta(raw$M[probe[401:405], ], raw$U[probe[401:405], ])), P, anno,
                    detp_cut = 0.01, fail_frac = 0.05, maf_cut = 0.05, cross_reactive = FALSE)
test("filter_probes: each filter removes exactly the planted probes",
     fp$log[["not_cpg_or_not_annotated"]] == 5 && fp$log[["failed_detection"]] == 3 &&
       fp$log[["snp_at_cpg_or_extension"]] == 15 && fp$log[["sex_chromosomes"]] == 100 &&
       fp$log[["kept"]] == n_cpg - 3 - 15 - 100 && nrow(fp$beta) == fp$log[["kept"]])

# ---- Genetic identity ------------------------------------------------------------------------------------
rs <- snp_probe_betas(raw)
sim <- identity_similarity(rs)
ind <- genetic_individuals(sim, threshold = 0.9)
test("snp_probe_betas: the rs probes only", nrow(rs) == 20 && all(startsWith(rownames(rs), "rs")))
test("genetic_individuals: two samples of one person share an individual, different people do not",
     ind[[1]] == ind[[7]] && ind[[2]] == ind[[8]] && length(unique(ind)) == 6)
chain <- matrix(0, 3, 3, dimnames = list(letters[1:3], letters[1:3])); diag(chain) <- 1
chain["a", "b"] <- chain["b", "a"] <- chain["b", "c"] <- chain["c", "b"] <- 0.95
test("genetic_individuals: a-b and b-c linked puts a, b and c together", length(unique(genetic_individuals(chain))) == 1)
ps <- pair_similarity(sim, rbind(c(labels[1], labels[7]), c(labels[1], labels[2]), c(labels[1], "absent")))
test("pair_similarity: values of the declared pairs; pairs with an unknown sample dropped",
     nrow(ps) == 2 && ps$r[1] > 0.9 && ps$r[2] < 0.6)

# ---- Expression helpers --------------------------------------------------------------------------------------
E <- rbind(p1 = c(5, 5), p2 = c(9, 8), p3 = c(2, 2), p4 = c(7, 7))
g <- collapse_to_gene(E, c("10", "10", NA, "20"))
test("collapse_to_gene: the highest-expressed probe set represents a gene; unmapped rows dropped",
     setequal(rownames(g), c("10", "20")) && identical(unname(g["10", ]), c(9, 8)))
true_sex <- rep(c("female", "male"), each = 6)
y_level <- ifelse(true_sex == "male", 7.2, 3.0)
Ey <- rbind(`6192` = y_level + rnorm(12, 0, 0.2), `8653` = y_level + rnorm(12, 0, 0.2))
test("sex_from_expression: Y-chromosome genes alone separate the sexes (XIST not annotated)",
     identical(sex_from_expression(Ey), true_sex))
Ex <- rbind(Ey, `7503` = ifelse(true_sex == "female", 10, 3))
test("sex_from_expression: XIST is used when present", identical(sex_from_expression(Ex), true_sex))
Eamb <- cbind(Ey, mixed = c(5.1, 5.1))
test("sex_from_expression: a sample between the two groups is 'ambiguous' (possible RNA mixture)",
     identical(sex_from_expression(Eamb)[13], "ambiguous") && identical(sex_from_expression(Eamb)[1:12], true_sex))
one_sex <- Ey[, true_sex == "female"]
test("sex_from_expression: NA with a warning when only one sex is present",
     tryCatch({ sex_from_expression(one_sex); FALSE }, warning = function(w) TRUE) &&
       all(is.na(suppressWarnings(sex_from_expression(one_sex)))))
test("sex_from_expression: NA when no sex gene is in the matrix", all(is.na(sex_from_expression(E))))

# ---- Deconvolution wrappers (with stand-in tools) --------------------------------------------------------------
n_gene <- 40
reference <- cbind(A = rep(c(0.1, 0.9), each = 20), B = rep(c(0.9, 0.1), each = 20), weight = c(rep(1, 35), rep(0.1, 5)))
rownames(reference) <- sprintf("G%02d", 1:n_gene)
true_a <- c(0.2, 0.5, 0.8)
gene_beta <- sapply(true_a, function(f) reference[, "A"] * f + reference[, "B"] * (1 - f))
dimnames(gene_beta) <- list(rownames(reference), paste0("s", 1:3))
tools <- list(
  gene_level = function(beta, type) beta,                      # data are already at gene level here
  estimate = function(data, ref.m, useW, wth, maxit) {
    ref <- ref.m[rownames(data), c("A", "B")]
    est <- t(apply(data, 2, function(y) { b <- stats::lm.fit(ref, y)$coefficients; b / sum(b) }))
    list(estF = est)
  },
  reference = reference)
res <- episcore_liver_fractions(gene_beta[1:38, ], tools, weight_min = 0.4)
test("episcore_liver_fractions: fractions recovered; reference coverage counted",
     isTRUE(all.equal(unname(res$fractions[, "A"]), true_a)) && res$n_reference_genes == 40 &&
       res$n_genes_available == 38 && res$n_genes_used == 35)
test("episcore_liver_fractions: stops when too few informative genes are covered",
     fails(episcore_liver_fractions(gene_beta[1:20, ], tools, weight_min = 0.4)))
tools_generic <- list(estimate = function(beta.m, ref.m, method, maxit) list(estF = matrix(1, ncol(beta.m), 1)),
                      reference = matrix(0.5, 200, 1, dimnames = list(sprintf("cg%04d", 1:200), "Epi")))
test("epidish_generic_fractions: counts the reference CpGs present in the data",
     epidish_generic_fractions(beta, tools_generic)$n_probes_used == 200)
test("epidish_generic_fractions: stops when the reference is mostly absent",
     fails(epidish_generic_fractions(beta[1:50, ], tools_generic)))

fr <- data.frame(gsm = paste0("m", 1:12), Hep = seq(0.2, 0.75, length.out = 12))
ex <- rbind(`213` = seq(5, 9, length.out = 12) + rep(c(0.1, -0.1), 6)); colnames(ex) <- paste0("e", 1:12)
checks <- data.frame(fraction = c("Hep", "Absent"), gene_symbol = c("ALB", "ALB"), entrez = c("213", "213"),
                     stringsAsFactors = FALSE)
v <- validate_fractions(fr, ex, data.frame(meth_gsm = fr$gsm, expr_gsm = colnames(ex)), checks)
test("validate_fractions: correlation for the linked samples; NA for a fraction that does not exist",
     v$n[1] == 12 && v$rho[1] > 0.9 && is.na(v$rho[2]))

# ---- Bookkeeping ------------------------------------------------------------------------------------------------
record_number("99", "n", 1, "first"); record_number("99", "n", 2, "second"); record_number("98", "n", 5)
kn <- read.csv(KEY_NUMBERS, stringsAsFactors = FALSE)
test("record_number: one row per step and key; a rerun overwrites", nrow(kn) == 2 && kn$value[kn$step == 99] == 2)
suppressMessages({ log_decision("99", "a", "b"); log_decision("98", "c", "d, with a comma") })
invisible(suppressMessages(step_start("99", "rerun")))
rd <- read.csv(RUN_DECISIONS, stringsAsFactors = FALSE)
test("step_start: clears the decisions of that step only", nrow(rd) == 1 && rd$step == 98 && rd$reason == "d, with a comma")

input <- file.path(tmp, "input.txt"); writeLines("original", input)
manifest <- file.path(tmp, "manifest.csv")
update_manifest(input, manifest, root = tmp)
test("update_manifest: an unchanged file passes", !fails(update_manifest(input, manifest, root = tmp)))
writeLines("changed", input)
test("update_manifest: a changed input file stops the run", fails(update_manifest(input, manifest, root = tmp)))
test("assert_file: a missing input names the step that creates it",
     grepl("scripts/01", tryCatch(assert_file(file.path(tmp, "absent"), "scripts/01_download.R"),
                                  error = function(e) conditionMessage(e))))

unlink(tmp, recursive = TRUE)
cat("\n")
if (length(failures)) stop(length(failures), " test(s) failed.", call. = FALSE)
cat("All unit tests passed.\n")
