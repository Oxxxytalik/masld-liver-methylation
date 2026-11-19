# =============================================================================
# run_all.R
#
# Purpose
#   Run the pipeline steps in order. Every step is started in a fresh R
#   process, so steps cannot depend on objects left in memory by an earlier
#   one: each reads its inputs from data/intermediate/ and can therefore also
#   be run on its own (Rscript scripts/04_qc_methylation.R).
#
# Usage (from the repository root)
#   Rscript run_all.R            all steps
#   Rscript run_all.R 04         from step 04 to the end
#   Rscript run_all.R 04 06      steps 04 to 06
#
#   scripts/00_install.R is not part of the run; execute it once per machine.
#
# The console output of every step is also written to
# results/logs/run_<step>.log. The run stops at the first step that fails.
# =============================================================================

source("config.R")

STEPS <- c(
  "01" = "scripts/01_download.R",                    # GEO files and their checksums
  "02" = "scripts/02_metadata.R",                    # sample annotation, declared links
  "03" = "scripts/03_read_methylation.R",            # intensities, columns matched to GEO samples
  "04" = "scripts/04_qc_methylation.R",              # sample and probe quality control, normalization
  "05" = "scripts/05_expression.R",                  # liver expression of both cohorts
  "06" = "scripts/06_sample_identity.R",             # who is who, from genotype probes
  "07" = "scripts/07_controls_and_final_samples.R",  # positive controls, final sample table
  "08" = "scripts/08_deconvolution.R"                # cell-type fractions
)

args <- commandArgs(trailingOnly = TRUE)
from <- if (length(args) >= 1) args[1] else names(STEPS)[1]
to   <- if (length(args) >= 2) args[2] else names(STEPS)[length(STEPS)]
assert_that(all(c(from, to) %in% names(STEPS)),
            "Unknown step. Steps are: ", paste(names(STEPS), collapse = ", "))
todo <- names(STEPS)[seq(match(from, names(STEPS)), match(to, names(STEPS)))]

rscript <- file.path(R.home("bin"), "Rscript")
timing <- data.frame(step = character(0), script = character(0), minutes = numeric(0))
for (id in todo) {
  log_file <- file.path(DIRS$logs, paste0("run_", id, ".log"))
  t0 <- Sys.time()
  out <- suppressWarnings(system2(rscript, STEPS[[id]], stdout = TRUE, stderr = TRUE))
  writeLines(out, log_file)
  cat(out, sep = "\n")
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop("Step ", id, " (", STEPS[[id]], ") failed. See ", log_file, call. = FALSE)
  }
  timing[nrow(timing) + 1, ] <- list(id, STEPS[[id]], round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

write.csv(timing, file.path(DIRS$logs, "run_timing.csv"), row.names = FALSE)
message("\nAll requested steps finished.")
print(timing, row.names = FALSE)
