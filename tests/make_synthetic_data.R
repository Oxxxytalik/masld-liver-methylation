# =============================================================================
# tests/make_synthetic_data.R
#
# Purpose
#   Write a small synthetic copy of every input the pipeline expects, in the
#   real GEO file formats, with known ("planted") properties. Running the
#   pipeline on it shows whether each step finds what was planted. This is how
#   the code is tested without the 6 GB of real data and without the
#   Bioconductor packages for 450K arrays.
#
#   The data are random numbers shaped like the real files. They say nothing
#   about biology and must never be mixed with real results; the smoke test
#   therefore always works in a temporary folder.
#
# Usage
#   Rscript tests/make_synthetic_data.R <target folder>
#   Called by tests/run_smoke_test.R; rarely run by hand.
#
# What is written into <target folder>
#   data/raw/<signal tables>.gz                 one per methylation series
#   data/raw/<GSE>_series_matrix.txt.gz         beta values as GEO shows them
#   data/raw/meta/<GSE>_samples.txt             GEO sample annotation
#   data/intermediate/annotation_450k.rds       probe annotation (stand-in)
#   data/intermediate/expr_liver.rds            expression (stand-in for step 05)
#   data/intermediate/synthetic_cell_markers.rds  marker probes of the planted cell types
#   synthetic_truth.rds                         everything that was planted
#
# What is planted (and must be found)
#   Discovery liver
#     - one column that is not a GEO sample                    -> set aside in step 03
#     - one sample whose recorded sex is wrong                 -> removed in step 04
#     - one sample with failed detection                       -> removed in step 04
#     - one sample with low signal intensity                   -> removed in step 04
#     - one "liver" sample with an adipose methylation profile -> removed in step 07
#   Discovery, several tissues
#     - one subject whose adipose sample comes from another person -> flagged in step 06
#     - adipose and muscle samples of replication-cohort patients  -> found in step 06
#     - one person with a liver sample in both cohorts             -> used once in step 07
#   Replication liver
#     - biopsy pairs before/after surgery: declared and true, true but not
#       declared, declared but from two different people        -> step 06
#     - one sample whose recorded sex is wrong                  -> removed in step 04
#     - one expression sample with the wrong recorded sex       -> link dropped in step 02
#   Both cohorts
#     - cell-type fractions that drive marker probes and marker-gene expression
#       -> recovered in step 08
#     - a direct effect of the NAFLD activity score on 100 CpGs -> for Aim 1 tests
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript tests/make_synthetic_data.R <target folder>")
target <- args[1]
suppressPackageStartupMessages(library(data.table))
set.seed(11)

raw_dir <- file.path(target, "data", "raw")
meta_dir <- file.path(raw_dir, "meta")
interim_dir <- file.path(target, "data", "intermediate")
for (d in c(meta_dir, interim_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

clamp <- function(x) pmin(pmax(x, 0.01), 0.99)

# ---- Probes and their annotation ------------------------------------------------------
n_auto <- 6000; n_x <- 300; n_y <- 80; n_rs <- 65
probe <- c(sprintf("cg%08d", seq_len(n_auto + n_x + n_y)), sprintf("rs%07d", seq_len(n_rs)))
chr <- c(sample(paste0("chr", 1:22), n_auto, replace = TRUE), rep("chrX", n_x), rep("chrY", n_y),
         rep("chr1", n_rs))
is_rs <- startsWith(probe, "rs")

# Roles of the autosomal probes (by position in `probe`).
idx_snp    <- 1:150        # CpGs with a common SNP: follow genotype, must be filtered out
idx_nas    <- 151:250      # methylation rises with the NAFLD activity score (within cells)
idx_tissue <- 300:1800     # differ between liver, adipose and muscle
idx_liver_markers   <- 2001:2200   # marker probes of five liver cell types
idx_generic_markers <- 2201:2350   # marker probes of three generic cell types

annotation <- data.frame(
  Name = probe, chr = chr, pos = sample(1e5:5e7, length(probe)),
  Type = sample(c("I", "II"), length(probe), replace = TRUE, prob = c(0.3, 0.7)),
  CpG_maf = NA_real_, SBE_maf = NA_real_, UCSC_RefGene_Name = "", Relation_to_Island = "OpenSea",
  stringsAsFactors = FALSE)
annotation <- annotation[!is_rs, ]              # like the real annotation, it lists CpG probes only
rownames(annotation) <- annotation$Name
annotation$CpG_maf[idx_snp] <- 0.2

# ---- Cell types ---------------------------------------------------------------------------
# Liver reference: 5 cell types x 20 marker genes x 2 probes per gene. A marker
# gene is unmethylated in its own cell type and methylated in the others.
liver_types <- c("Chol", "EC", "Hep", "Kup", "Lym")
generic_types <- c("Epi", "Fib", "IC")
marker_gene <- sprintf("G%03d", rep(seq_len(100), each = 2))      # gene of each liver marker probe
gene_type <- rep(liver_types, each = 20)                         # cell type of each marker gene
liver_reference <- matrix(0.85, nrow = 100, ncol = 5, dimnames = list(sprintf("G%03d", 1:100), liver_types))
liver_reference[cbind(seq_len(100), match(gene_type, liver_types))] <- 0.15
# Weight = how informative a marker gene is. The last two genes of every cell
# type get a low weight, so the weight filter has something to remove.
weight <- rep(c(rep(1, 18), 0.2, 0.2), times = 5)
liver_reference <- cbind(liver_reference, weight = weight)
# Two marker genes sit on SNP-affected probes and disappear in probe filtering,
# so the coverage of the reference is below 100%, as with real data.
annotation$CpG_maf[idx_liver_markers[1:4]] <- 0.2
saveRDS(annotation, file.path(interim_dir, "annotation_450k.rds"))

generic_reference <- matrix(0.85, nrow = 150, ncol = 3,
                            dimnames = list(probe[idx_generic_markers], generic_types))
generic_reference[cbind(seq_len(150), rep(1:3, each = 50))] <- 0.15

saveRDS(list(liver_reference = liver_reference,
             gene_of_probe = setNames(marker_gene, probe[idx_liver_markers]),
             generic_reference = generic_reference),
        file.path(interim_dir, "synthetic_cell_markers.rds"))

#' Cell fractions of one sample. Liver: fewer hepatocytes and more lymphocytes
#' with a higher activity score. Other tissues: almost no hepatocytes.
draw_fractions <- function(tissue, nas) {
  if (is.na(nas)) nas <- 3
  f <- switch(tissue,
              liver   = c(Chol = 0.08, EC = 0.14, Hep = 0.62 - 0.035 * nas, Kup = 0.10, Lym = 0.06 + 0.035 * nas),
              adipose = c(Chol = 0.03, EC = 0.50, Hep = 0.02, Kup = 0.15, Lym = 0.30),
              muscle  = c(Chol = 0.08, EC = 0.60, Hep = 0.02, Kup = 0.10, Lym = 0.20))
  f <- pmax(f + rnorm(5, 0, 0.03), 0.005)
  f / sum(f)
}

# ---- Genotypes ----------------------------------------------------------------------------
# Every person has a genotype at the 65 rs probes and at the SNP-affected CpGs.
genotype_rs <- list(); genotype_cpg <- list()
genotype_of <- function(person) {
  if (is.null(genotype_rs[[person]])) {
    genotype_rs[[person]] <<- sample(c(0.05, 0.5, 0.95), n_rs, replace = TRUE)
    genotype_cpg[[person]] <<- sample(c(0.1, 0.5, 0.9), length(idx_snp), replace = TRUE)
  }
  list(rs = genotype_rs[[person]], cpg = genotype_cpg[[person]])
}

# ---- One methylation sample ------------------------------------------------------------------
base_beta <- rbeta(length(probe), 0.6, 0.6)
truth_fractions <- list()

#' Simulate intensities of one sample.
#' @param person   whose DNA it really is (genotype)
#' @param sex      true sex of that person
#' @param tissue   true tissue
#' @param nas      NAFLD activity score (NA for other tissues or diagnoses)
#' @param failed   plant a failed hybridization (many probes at background)
#' @param dim      plant low overall intensity
sim_sample <- function(person, sex, tissue = "liver", nas = 0, failed = FALSE, dim = FALSE) {
  b <- clamp(base_beta + rnorm(length(probe), 0, 0.025))
  if (tissue != "liver") b[idx_tissue] <- clamp(b[idx_tissue] + if (tissue == "adipose") 0.25 else -0.25)
  if (!is.na(nas)) b[idx_nas] <- clamp(b[idx_nas] + 0.025 * nas)
  f <- draw_fractions(tissue, nas)
  # Marker probes: mixture of the cell-type profiles, weighted by the fractions.
  b[idx_liver_markers] <- clamp(as.vector(liver_reference[marker_gene, liver_types] %*% f[liver_types]) +
                                  rnorm(length(idx_liver_markers), 0, 0.02))
  g <- c(Epi = f[["Hep"]] + f[["Chol"]], Fib = f[["EC"]], IC = f[["Kup"]] + f[["Lym"]])
  b[idx_generic_markers] <- clamp(as.vector(generic_reference %*% g[generic_types]) +
                                    rnorm(length(idx_generic_markers), 0, 0.02))
  geno <- genotype_of(person)
  b[idx_snp] <- clamp(geno$cpg + rnorm(length(idx_snp), 0, 0.02))
  b[is_rs] <- clamp(geno$rs + rnorm(n_rs, 0, 0.02))

  total <- exp(rnorm(length(probe), 8.5, 0.25)) * runif(1, 0.8, 1.25)
  if (dim) total <- total / 6
  # Copy number: women have no Y chromosome (background signal only).
  if (sex == "female") total[chr == "chrY"] <- total[chr == "chrY"] / 16
  else total[chr == "chrX"] <- total[chr == "chrX"] / 1.3
  p <- ifelse(runif(length(probe)) < 0.001, 0.5, 0)
  if (failed) p[sample(length(probe), 0.2 * length(probe))] <- 0.5
  list(U = round((1 - b) * total, 3), M = round(b * total, 3), P = p, fractions = c(f, g))
}

# ---- Writers for the three GEO file types -------------------------------------------------------
#' Signal table. `style` reproduces the two layouts found in the real series.
write_signal_table <- function(file, labels, samples, style) {
  cols <- list()
  for (k in seq_along(labels)) {
    cols[[paste0(labels[k], ".Signal_A")]] <- samples[[k]]$U
    cols[[paste0(labels[k], ".Signal_B")]] <- samples[[k]]$M
    cols[[paste0(labels[k], if (style == "discovery") ".Detection.Pval" else ".Detection Pval")]] <- samples[[k]]$P
  }
  df <- as.data.frame(cols, check.names = FALSE)
  if (style == "discovery") fwrite(cbind(TargetID = probe, df), file, sep = ",", quote = TRUE)
  else fwrite(cbind(`ID_REF` = probe, df), file, sep = "\t", quote = FALSE)
}

#' Series matrix with the first 40 probes: beta as GEO computes it.
write_series_matrix <- function(acc, gsm, titles, samples) {
  con <- gzfile(file.path(raw_dir, paste0(acc, "_series_matrix.txt.gz")), "w")
  on.exit(close(con))
  quoted <- function(v) paste0('"', v, '"', collapse = "\t")
  writeLines(c(paste0("!Sample_title\t", quoted(titles)),
               paste0("!Sample_geo_accession\t", quoted(gsm)),
               "!series_matrix_table_begin", paste0('"ID_REF"\t', quoted(gsm))), con)
  beta <- sapply(samples, function(s) round(s$M / (s$M + s$U + 100), 4))
  for (i in 1:40) writeLines(paste0('"', probe[i], '"\t', paste(beta[i, ], collapse = "\t")), con)
  writeLines("!series_matrix_table_end", con)
}

#' Sample annotation in the GEO text format.
write_annotation <- function(acc, gsm, titles, characteristics) {
  lines <- unlist(lapply(seq_along(gsm), function(i) {
    c(paste0("^SAMPLE = ", gsm[i]), paste0("!Sample_title = ", titles[i]),
      paste0("!Sample_geo_accession = ", gsm[i]), "!Sample_platform_id = GPL0",
      vapply(names(characteristics), function(k) {
        paste0("!Sample_characteristics_ch1 = ", k, ": ", characteristics[[k]][i])
      }, character(1)))
  }))
  writeLines(lines, file.path(meta_dir, paste0(acc, "_samples.txt")))
}

gsm_counter <- 1000000
new_gsm <- function(n) {
  g <- sprintf("GSM%d", gsm_counter + seq_len(n))
  gsm_counter <<- gsm_counter + n
  g
}
flip <- function(sex) ifelse(sex == "female", "male", "female")

# =============================================================================
# Discovery cohort
# =============================================================================
n_disc <- 56
disc <- data.frame(
  subject = sprintf("S%03d", seq_len(n_disc)),
  sex = sample(c("female", "male"), n_disc, replace = TRUE),
  age = sample(25:75, n_disc, replace = TRUE),
  bmi = round(runif(n_disc, 20, 55), 1),
  status = sample(rep(c("Control", "HealthyObese", "NAFLD", "NASH", "PBC", "PSC"), c(18, 10, 10, 8, 5, 5))),
  stringsAsFactors = FALSE)
disc$nas <- unname(vapply(disc$status, function(s) {
  switch(s, Control = 0, HealthyObese = sample(0:1, 1), NAFLD = sample(2:4, 1), NASH = sample(5:7, 1), NA_real_)
}, numeric(1)))
disc$person <- disc$subject

# Replication people are needed here already: some of their adipose and muscle
# samples were deposited in the discovery SuperSeries.
n_repl <- 30
repl <- data.frame(
  person = sprintf("H%03d", seq_len(n_repl)),
  sex = sample(c("female", "male"), n_repl, replace = TRUE),
  age = 20 + 2 * sample(seq_len(n_repl)),              # all ages differ by at least 2 years
  bmi = round(runif(n_repl, 22, 55), 1),
  group = rep(c("NORMAL", "Healthy Obese", "NAFLD", "NASH"), c(8, 8, 7, 7)),
  stringsAsFactors = FALSE)
repl$nas <- unname(c(NORMAL = 0, `Healthy Obese` = 1, NAFLD = 3, NASH = 6)[repl$group])

# Planted: discovery subject S020 and replication patient H005 are one person.
disc$person[20] <- "H005"
disc$sex[20] <- repl$sex[5]

# -- Liver --
liver_plant <- c(sex_wrong = 10, failed = 11, adipose_like = 12, dim = 13)
liver_samples <- lapply(seq_len(n_disc), function(i) {
  sim_sample(disc$person[i], disc$sex[i],
             tissue = if (i == liver_plant[["adipose_like"]]) "adipose" else "liver",
             nas = disc$nas[i], failed = i == liver_plant[["failed"]], dim = i == liver_plant[["dim"]])
})
liver_gsm <- new_gsm(n_disc)
recorded_sex <- disc$sex
recorded_sex[liver_plant[["sex_wrong"]]] <- flip(recorded_sex[liver_plant[["sex_wrong"]]])
# The real file numbers its columns with gaps and holds columns that are not
# in GEO; one such column is added here.
liver_labels <- paste0("Sample", sort(sample(1:137, n_disc)))
extra <- sim_sample("X900", "female", "liver", 0)
write_signal_table(file.path(raw_dir, "GSE61258_datSignalAndBFinalLiver.csv.gz"),
                   c(liver_labels, "Sample900"), c(liver_samples, list(extra)), "discovery")
liver_titles <- paste("genomic DNA from human liver of subject", disc$subject)
write_series_matrix("GSE61258", liver_gsm, liver_titles, liver_samples)
write_annotation("GSE61258", liver_gsm, liver_titles, list(
  subjectid = disc$subject, Sex = recorded_sex, age = disc$age, bmi = disc$bmi,
  diseasestatus = disc$status, nafldactivityscore = ifelse(is.na(disc$nas), "NA", disc$nas),
  fibrosis = sample(0:3, n_disc, replace = TRUE), dna.extraction.method = sample(c("AllPrep", "QIAamp"), n_disc, TRUE),
  dnamage = disc$age + round(rnorm(n_disc, 0, 3), 1)))
for (i in seq_len(n_disc)) truth_fractions[[liver_gsm[i]]] <- liver_samples[[i]]$fractions

# -- Adipose and muscle --
# Subjects S001-S008 also gave other tissues. Subjects S101-S106 are
# replication-cohort patients H015-H020 under discovery identifiers.
other_tissue <- function(tissue, acc, file, subjects, persons, sexes) {
  samples <- lapply(seq_along(subjects), function(i) sim_sample(persons[i], sexes[i], tissue, NA))
  gsm <- new_gsm(length(subjects))
  write_signal_table(file.path(raw_dir, file), paste0("Sample", seq_along(subjects)), samples, "discovery")
  titles <- paste("genomic DNA from human", tissue, "of subject", subjects)
  write_series_matrix(acc, gsm, titles, samples)
  write_annotation(acc, gsm, titles, list(subjectid = subjects, Sex = sexes,
                                          age = sample(25:75, length(subjects), TRUE),
                                          bmi = round(runif(length(subjects), 25, 50), 1)))
  for (i in seq_along(gsm)) truth_fractions[[gsm[i]]] <<- samples[[i]]$fractions
  data.frame(gsm = gsm, subject = subjects, person = persons, stringsAsFactors = FALSE)
}
adipose_subjects <- c(sprintf("S%03d", 1:6), sprintf("S%03d", 101:106))
adipose_persons  <- c(sprintf("S%03d", 1:6), sprintf("H%03d", 15:20))
adipose_sexes    <- c(disc$sex[1:6], repl$sex[15:20])
adipose_persons[2] <- "X999"       # planted: the adipose sample of S002 is someone else's
adipose <- other_tissue("adipose", "GSE61257", "GSE61257_datSignalAndBAdipose.csv.gz",
                        adipose_subjects, adipose_persons, adipose_sexes)
muscle_subjects <- c(sprintf("S%03d", 3:8), sprintf("S%03d", 101:104), "S201", "S202")
muscle_persons  <- c(sprintf("S%03d", 3:8), sprintf("H%03d", 15:18), "S201", "S202")
muscle_sexes    <- c(disc$sex[3:8], repl$sex[15:18], "female", "male")
muscle <- other_tissue("muscle", "GSE61259", "GSE61259_datSignalAndBMuscle.csv.gz",
                       muscle_subjects, muscle_persons, muscle_sexes)

# -- Liver expression: subjects S001-S050 --
disc_expr_i <- 1:50
disc_expr_gsm <- new_gsm(length(disc_expr_i))
write_annotation("GSE61260", disc_expr_gsm, paste("liver expression of subject", disc$subject[disc_expr_i]), list(
  subjectid = disc$subject[disc_expr_i], Sex = disc$sex[disc_expr_i], age = disc$age[disc_expr_i],
  bmi = disc$bmi[disc_expr_i], diseasestatus = disc$status[disc_expr_i]))

# =============================================================================
# Replication cohort
# =============================================================================
# Patients 21-27 had a second biopsy after bariatric surgery.
#   H021-H024  declared in the annotation and true
#   H025       true, but the second biopsy has no expression sample, so the
#              annotation cannot declare the pair
#   H026       declared, but the second methylation sample is another person's
#   H027       first biopsy annotated without "before surgery"
operated <- 21:27
repl$surgery <- "NA"
repl$surgery[21:26] <- "1"
post <- repl[operated, ]
post$surgery <- "2"
post$group <- "unknown"            # the methylation series gives no diagnosis after surgery
post$bmi <- post$bmi - 12
post$nas <- 0
post$true_person <- post$person
post$true_person[post$person == "H026"] <- "X998"
repl$true_person <- repl$person
rm_all <- rbind(repl, post)        # all replication methylation samples
rm_all$timepoint <- rep(c("first", "second"), c(n_repl, nrow(post)))

repl_plant_sex_wrong <- 14
repl_samples <- lapply(seq_len(nrow(rm_all)), function(i) {
  sim_sample(rm_all$true_person[i], rm_all$sex[i], "liver", rm_all$nas[i])
})
repl_gsm <- new_gsm(nrow(rm_all))
recorded_sex <- rm_all$sex
recorded_sex[repl_plant_sex_wrong] <- flip(recorded_sex[repl_plant_sex_wrong])
repl_labels <- as.character(sample(1:99, nrow(rm_all)))
write_signal_table(file.path(raw_dir, "GSE48325_signal_intensities.txt.gz"), repl_labels, repl_samples, "replication")
repl_titles <- paste("genomic DNA from liver sample", repl_labels)
write_series_matrix("GSE48325", repl_gsm, repl_titles, repl_samples)
write_annotation("GSE48325", repl_gsm, repl_titles, list(
  group = rm_all$group, age = rm_all$age,
  `sex (1 - male, 2 - female)` = ifelse(recorded_sex == "male", 1, 2),
  `bariatric surgery (1 - before surgery, 2 - after)` = rm_all$surgery,
  bmi = rm_all$bmi, tissue = "liver"))
for (i in seq_along(repl_gsm)) truth_fractions[[repl_gsm[i]]] <- repl_samples[[i]]$fractions

# -- Expression: the same biopsies, except three without an array --
no_array <- c(which(rm_all$person == "H003")[1], which(rm_all$person == "H012")[1],
              which(rm_all$person == "H025" & rm_all$timepoint == "second"))
re <- rm_all[-no_array, ]
re$meth_gsm <- repl_gsm[-no_array]
re$array <- sprintf("A%d-%02d", ifelse(seq_len(nrow(re)) <= 20, 1359, 1361), seq_len(nrow(re)))
re$partner <- "NA"
for (p in setdiff(post$person, "H025")) {
  first <- which(re$person == p & re$timepoint == "first")
  second <- which(re$person == p & re$timepoint == "second")
  re$partner[first] <- paste0(re$array[second], ".CEL")
  re$partner[second] <- paste0(re$array[first], ".CEL")
}
expr_group <- c(NORMAL = "Control", `Healthy Obese` = "Healthy obese", NAFLD = "Steatosis", NASH = "Nash",
                unknown = "Healthy obese")[re$group]      # after surgery the expression series gives a diagnosis
expr_sex <- re$sex
expr_plant_sex_wrong <- which(re$person == "H008")
expr_sex[expr_plant_sex_wrong] <- flip(expr_sex[expr_plant_sex_wrong])
repl_expr_gsm <- new_gsm(nrow(re))
write_annotation("GSE48452", repl_expr_gsm, paste0("liver, ", re$array), list(
  `tissue type` = "liver biopsy", group = expr_group, other_id = re$partner,
  `bariatric surgery` = c(`NA` = "NA", `1` = "before surgery", `2` = "after surgery")[re$surgery],
  Sex = expr_sex, age = re$age,
  bmi = re$bmi + sample(c(0, 0.2, -0.2), nrow(re), replace = TRUE),   # rounded differently in the two series
  nas = re$nas, fibrosis = 0))

# =============================================================================
# Expression matrix (stand-in for the output of step 05)
# =============================================================================
# Marker genes follow the planted cell fractions; XIST and RPS4Y1 follow sex.
expr_gsm <- c(disc_expr_gsm, repl_expr_gsm)
expr_meth <- c(liver_gsm[disc_expr_i], re$meth_gsm)             # methylation sample of the same biopsy
expr_sex_true <- c(disc$sex[disc_expr_i], re$sex)
fr <- do.call(rbind, truth_fractions[expr_meth])
background <- as.character(100000 + 1:300)
E <- matrix(rnorm(length(background) * length(expr_gsm), 7, 1), nrow = length(background),
            dimnames = list(background, expr_gsm))
noise <- function() rnorm(length(expr_gsm), 0, 0.25)
E <- rbind(E,
           `213`  = 6 + 8 * fr[, "Hep"] + noise(),                 # ALB
           `5788` = 5 + 10 * fr[, "IC"] + noise(),                 # PTPRC
           `1277` = 5 + 10 * fr[, "Fib"] + noise(),                # COL1A1
           `7503` = ifelse(expr_sex_true == "female", 10, 3),      # XIST
           `6192` = ifelse(expr_sex_true == "male", 10, 3))        # RPS4Y1
samples <- data.frame(
  gsm = expr_gsm, cohort = rep(c("discovery", "replication"), c(length(disc_expr_gsm), length(repl_expr_gsm))),
  series = rep(c("GSE61260", "GSE48452"), c(length(disc_expr_gsm), length(repl_expr_gsm))),
  batch = c(rep("GSE61260", length(disc_expr_gsm)), sub("-.*$", "", re$array)),
  sex = c(disc$sex[disc_expr_i], expr_sex), predicted_sex = expr_sex_true, stringsAsFactors = FALSE)
samples$sex_mismatch <- samples$sex != samples$predicted_sex
genes <- data.frame(entrez = rownames(E),
                    symbol = c(paste0("GENE", seq_along(background)), "ALB", "PTPRC", "COL1A1", "XIST", "RPS4Y1"),
                    stringsAsFactors = FALSE)
# Step 05 removes arrays that fail the sex check; the stand-in does the same.
keep <- !samples$sex_mismatch
saveRDS(list(E = E[, keep], samples = samples[keep, ], genes = genes, platform = "synthetic"),
        file.path(interim_dir, "expr_liver.rds"))

# =============================================================================
# The planted truth, for tests/run_smoke_test.R
# =============================================================================
pair_of <- function(p) c(pre = repl_gsm[which(rm_all$person == p & rm_all$timepoint == "first")],
                         post = repl_gsm[which(rm_all$person == p & rm_all$timepoint == "second")])
truth <- list(
  disc_liver = list(
    n_geo = n_disc,
    unmatched_label = "Sample900",
    sex_mismatch = liver_gsm[liver_plant[["sex_wrong"]]],
    failed_detection = liver_gsm[liver_plant[["failed"]]],
    low_intensity = liver_gsm[liver_plant[["dim"]]],
    not_liver = liver_gsm[liver_plant[["adipose_like"]]],
    with_expression = liver_gsm[disc_expr_i]),
  repl_liver = list(
    n_geo = nrow(rm_all),
    sex_mismatch = repl_gsm[repl_plant_sex_wrong],
    link_dropped_for_sex = c(repl_gsm[which(rm_all$person == "H008")[1]], repl_gsm[repl_plant_sex_wrong]),
    without_array = repl_gsm[no_array],
    pairs_true = lapply(setNames(nm = c("H021", "H022", "H023", "H024", "H025", "H027")), pair_of),
    pair_not_declared = "H025",
    pair_declared_but_false = pair_of("H026")),
  inconsistent_subject = "S002",
  liver_in_both_cohorts = c(discovery = liver_gsm[20], replication = repl_gsm[5]),
  people_in_both_cohorts = 7,          # H015-H020 through adipose/muscle, H005 through liver
  fractions = do.call(rbind, truth_fractions),
  nas_probes = probe[idx_nas])
saveRDS(truth, file.path(target, "synthetic_truth.rds"))

message(sprintf("Synthetic inputs written to %s: %d probes; liver %d + %d, adipose %d, muscle %d, expression %d samples.",
                target, length(probe), n_disc, nrow(rm_all), nrow(adipose), nrow(muscle), sum(keep)))
