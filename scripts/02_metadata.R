# =============================================================================
#   Build one clean sample table per series from the GEO annotation, with
#   harmonised names and units, and work out which samples belong to the same
#   person according to the annotation.
#
#   Discovery cohort (GSE61256): every sample carries a subject identifier,
#     which links tissues and links methylation to expression.
#   Replication cohort (HEPADIP): the methylation series (GSE48325) and the
#     expression series (GSE48452) share NO identifier. Samples are linked by
#     a phenotype fingerprint: same diagnosis group, age within 1 year and BMI
#     within 0.5 kg/m^2, and only if that match is unique in both directions.
#     Sex is not used for linking; it is kept as an independent check.
#     Pairs of biopsies before and after surgery are declared only in the
#     expression series (field "other_id") and carried over through the link.
# =============================================================================

source("config.R")
t0 <- step_start("02", "sample annotation and declared links between samples")

annotation <- function(acc) {
  assert_file(file.path(DIRS$meta, paste0(acc, "_samples.txt")), "scripts/01_download.R")
  geo_sample_annotation(acc, cache_dir = DIRS$meta)
}

# ---- Discovery cohort -----------------------------------------------------------
# The three methylation series (liver, adipose, muscle) use the same fields.
disc_meth <- do.call(rbind, lapply(c("disc_liver", "disc_adipose", "disc_muscle"), function(key) {
  a <- annotation(METH[[key]]$accession)
  data.frame(
    gsm     = a$gsm,
    dataset = key,
    tissue  = METH[[key]]$tissue,
    subject = column_or_na(a, "subjectid"),
    sex     = tolower(column_or_na(a, "sex")),
    age     = to_number(column_or_na(a, "age")),
    bmi     = to_number(column_or_na(a, "bmi")),
    status  = harmonise_status(column_or_na(a, "diseasestatus")),
    nas     = to_number(column_or_na(a, "nafldactivityscore")),   # NAFLD activity score, 0-8
    fibrosis     = to_number(column_or_na(a, "fibrosis")),
    steatosis    = to_number(column_or_na(a, "liversteatosis")),
    inflammation = to_number(column_or_na(a, "liverinflammation")),
    extraction   = column_or_na(a, "dna.extraction.method"),      # DNA extraction kit: a possible batch
    dnam_age_authors = to_number(column_or_na(a, "dnamage")),     # the authors' own epigenetic age
    stringsAsFactors = FALSE)
}))
assert_that(!all(is.na(disc_meth$subject)),
            "The discovery methylation series have no 'subjectid' field; the GEO annotation has changed.")

a <- annotation(EXPR$disc_liver$accession)
disc_expr <- data.frame(
  gsm = a$gsm, subject = column_or_na(a, "subjectid"),
  sex = tolower(column_or_na(a, "sex")), age = to_number(column_or_na(a, "age")),
  bmi = to_number(column_or_na(a, "bmi")),
  status = harmonise_status(column_or_na(a, "diseasestatus")),
  stringsAsFactors = FALSE)
assert_that(!all(is.na(disc_expr$subject)),
            "The discovery expression series has no 'subjectid' field; the GEO annotation has changed.")

# Liver methylation <-> expression through the subject identifier.
liver <- disc_meth[disc_meth$tissue == "liver", ]
disc_link <- merge(liver[, c("gsm", "subject")], disc_expr[, c("gsm", "subject")],
                   by = "subject", suffixes = c("_meth", "_expr"))
names(disc_link) <- c("subject", "meth_gsm", "expr_gsm")
assert_that(!anyDuplicated(disc_link$meth_gsm) && !anyDuplicated(disc_link$expr_gsm),
            "A discovery subject has more than one liver methylation or expression sample; ",
            "the one-to-one link assumed here does not hold.")

message(sprintf("Discovery: %d methylation samples (liver %d, adipose %d, muscle %d), %d expression samples, %d livers with both.",
                nrow(disc_meth), sum(disc_meth$tissue == "liver"), sum(disc_meth$tissue == "adipose"),
                sum(disc_meth$tissue == "muscle"), nrow(disc_expr), nrow(disc_link)))
record_number("02", "disc_liver_meth_samples", sum(disc_meth$tissue == "liver"), "discovery liver methylation samples in GEO")
record_number("02", "disc_liver_meth_expr_linked", nrow(disc_link), "discovery livers with methylation and expression (subject identifier)")

# ---- Replication cohort -----------------------------------------------------------
# The two series code the same information differently (numbers in one, words
# in the other); both are mapped to none / before / after.
harmonise_surgery <- function(x) {
  key <- tolower(trimws(x))
  out <- ifelse(key %in% c("1", "before surgery"), "before",
         ifelse(key %in% c("2", "after surgery"), "after",
         ifelse(key %in% c("na", "") | is.na(key), "none", NA)))
  assert_that(!anyNA(out), "Unrecognised value in the bariatric-surgery field: ",
              paste(unique(x[is.na(out)]), collapse = ", "))
  out
}

a <- annotation(METH$repl_liver$accession)
repl_meth <- data.frame(
  gsm = a$gsm, dataset = "repl_liver", tissue = "liver",
  status  = harmonise_status(column_or_na(a, "group")),
  age     = to_number(column_or_na(a, "age")),
  sex     = unname(c("1" = "male", "2" = "female")[column_or_na(a, "sex (1 - male, 2 - female)")]),
  surgery = harmonise_surgery(column_or_na(a, "bariatric surgery (1 - before surgery, 2 - after)")),
  bmi     = to_number(column_or_na(a, "bmi")),
  stringsAsFactors = FALSE)
assert_that(!all(is.na(repl_meth$sex)),
            "Sex could not be read from the replication methylation series; the GEO field name has changed.")

a <- annotation(EXPR$repl_liver$accession)
array_id <- regmatches(a$title, regexpr("A\\d+-\\d+", a$title))   # e.g. "A1359-15": hybridization batch and array
assert_that(length(array_id) == nrow(a), "Array identifiers could not be read from all titles of ",
            EXPR$repl_liver$accession)
partner_raw <- column_or_na(a, "other_id")                        # array of the same patient's other biopsy
repl_expr <- data.frame(
  gsm = a$gsm, array_id = array_id, batch = sub("-.*$", "", array_id),
  status  = harmonise_status(column_or_na(a, "group")),
  age     = to_number(column_or_na(a, "age")),
  sex     = tolower(column_or_na(a, "sex")),
  surgery = harmonise_surgery(column_or_na(a, "bariatric surgery")),
  bmi     = to_number(column_or_na(a, "bmi")),
  nas     = to_number(column_or_na(a, "nas")),
  fibrosis = to_number(column_or_na(a, "fibrosis")),
  partner = ifelse(grepl("A\\d+-\\d+", partner_raw), sub(".*?(A\\d+-\\d+).*", "\\1", partner_raw), NA_character_),
  stringsAsFactors = FALSE)

# -- Link methylation to expression by phenotype fingerprint --
# All (methylation, expression) combinations that agree on group, age and BMI.
# A methylation sample with unknown group may match any group.
grid <- expand.grid(m = seq_len(nrow(repl_meth)), e = seq_len(nrow(repl_expr)))
same_group <- repl_meth$status[grid$m] == repl_expr$status[grid$e] | repl_meth$status[grid$m] == "Unknown"
close_age  <- abs(repl_meth$age[grid$m] - repl_expr$age[grid$e]) <= PARAMS$age_tol
close_bmi  <- abs(repl_meth$bmi[grid$m] - repl_expr$bmi[grid$e]) <= PARAMS$bmi_tol
cand <- grid[which(same_group & close_age & close_bmi), ]   # which() drops comparisons with missing values

# Keep only unambiguous matches: one candidate per methylation sample, and no
# expression sample claimed by two methylation samples.
cand <- cand[!cand$m %in% cand$m[duplicated(cand$m)], ]
cand <- cand[!cand$e %in% cand$e[duplicated(cand$e)], ]

repl_link <- data.frame(
  meth_gsm = repl_meth$gsm[cand$m], expr_gsm = repl_expr$gsm[cand$e],
  array_id = repl_expr$array_id[cand$e], batch = repl_expr$batch[cand$e],
  sex_meth = repl_meth$sex[cand$m], sex_expr = repl_expr$sex[cand$e],
  nas = repl_expr$nas[cand$e], fibrosis = repl_expr$fibrosis[cand$e],
  status_expr = repl_expr$status[cand$e],
  stringsAsFactors = FALSE)

# Independent check: sex was not used for linking, so a wrong link has a 50%
# chance to show up as a sex mismatch. Mismatching links are dropped.
sex_agrees <- !is.na(repl_link$sex_meth) & !is.na(repl_link$sex_expr) & repl_link$sex_meth == repl_link$sex_expr
message(sprintf("Replication: %d methylation samples, %d expression samples, %d unique links; sex agrees in %d of %d.",
                nrow(repl_meth), nrow(repl_expr), nrow(repl_link), sum(sex_agrees), nrow(repl_link)))
record_number("02", "repl_links_candidate", nrow(repl_link), "replication methylation-expression links by group, age and BMI")
record_number("02", "repl_links_sex_concordant", sprintf("%d/%d", sum(sex_agrees), nrow(repl_link)),
              "links whose recorded sex agrees (sex not used for linking)")
if (any(!sex_agrees)) {
  log_decision("02", sprintf("replication: %d methylation-expression link(s) dropped", sum(!sex_agrees)),
               "recorded sex differs between the linked samples, so the link is probably wrong")
}
repl_link <- repl_link[sex_agrees, ]

# -- Declared biopsy pairs before/after surgery --
# Each member of a pair names the other in "other_id". Sorting the two array
# identifiers makes both directions collapse to one row.
has_partner <- !is.na(repl_expr$partner)
edges <- unique(data.frame(a = pmin(repl_expr$array_id, repl_expr$partner)[has_partner],
                           b = pmax(repl_expr$array_id, repl_expr$partner)[has_partner],
                           stringsAsFactors = FALSE))
surgery_of <- setNames(repl_expr$surgery, repl_expr$array_id)
expr_of    <- setNames(repl_expr$gsm, repl_expr$array_id)
meth_of    <- setNames(repl_link$meth_gsm, repl_link$array_id)
b_is_after <- surgery_of[edges$b] %in% "after"
repl_pairs <- data.frame(
  array_pre  = ifelse(b_is_after, edges$a, edges$b),
  array_post = ifelse(b_is_after, edges$b, edges$a),
  stringsAsFactors = FALSE)
repl_pairs$expr_pre  <- unname(expr_of[repl_pairs$array_pre])
repl_pairs$expr_post <- unname(expr_of[repl_pairs$array_post])
repl_pairs$meth_pre  <- unname(meth_of[repl_pairs$array_pre])
repl_pairs$meth_post <- unname(meth_of[repl_pairs$array_post])
repl_pairs$meth_both <- !is.na(repl_pairs$meth_pre) & !is.na(repl_pairs$meth_post)
message(sprintf("Replication: %d declared biopsy pairs, %d with methylation at both time points.",
                nrow(repl_pairs), sum(repl_pairs$meth_both)))
record_number("02", "repl_pairs_declared", nrow(repl_pairs), "biopsy pairs before/after surgery declared in the expression series")
record_number("02", "repl_pairs_declared_with_methylation", sum(repl_pairs$meth_both),
              "declared pairs with methylation at both time points (confirmed by genotype in step 06)")

# ---- Save ---------------------------------------------------------------------------
metadata <- list(disc_meth = disc_meth, disc_expr = disc_expr, disc_link = disc_link,
                 repl_meth = repl_meth, repl_expr = repl_expr, repl_link = repl_link,
                 repl_pairs = repl_pairs)
saveRDS(metadata, file.path(DIRS$interim, "metadata.rds"))
for (n in names(metadata)) {
  write.csv(metadata[[n]], file.path(DIRS$tables, paste0("meta_", n, ".csv")), row.names = FALSE)
}

# Group sizes as annotated, before any quality control.
message("\nDiscovery liver, diagnosis as annotated:")
print(table(liver$status))
message("Replication liver, diagnosis by surgery status as annotated:")
print(table(repl_meth$status, repl_meth$surgery))

step_end("02", t0)
