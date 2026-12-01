# =============================================================================
# config.R
#
# Purpose
#   Single place for every path, dataset accession and analysis parameter.
#   Every script starts with `source("config.R")`, so nothing is hard-coded
#   anywhere else. Changing a value here is the only supported way to change
#   the behaviour of the pipeline.
#
# Usage
#   Run R with the repository root as the working directory, then
#   `source("config.R")`. The file defines objects, creates the local output
#   folders and loads the shared functions from R/. It downloads nothing and
#   runs no analysis.
#
# Rule
#   Parameters are fixed BEFORE the corresponding analysis is run. A later
#   change must be recorded in docs/decision_log.csv with its reason.
# =============================================================================

# ---- 1. Paths ----------------------------------------------------------------
# All paths are built from the repository root, so the code runs unchanged on
# any machine. No absolute paths are allowed in the scripts.

PROJECT_DIR <- normalizePath(".", winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(PROJECT_DIR, "config.R"))) {
  stop("The working directory must be the repository root (the folder that ",
       "contains config.R). Current directory: ", PROJECT_DIR)
}

DIRS <- list(
  raw     = file.path(PROJECT_DIR, "data", "raw"),           # files downloaded from GEO, never edited
  meta    = file.path(PROJECT_DIR, "data", "raw", "meta"),   # cached GEO sample annotation (small text files)
  interim = file.path(PROJECT_DIR, "data", "intermediate"),  # processed objects (.rds) passed between steps
  tables  = file.path(PROJECT_DIR, "results", "tables"),     # result tables (.csv)
  figures = file.path(PROJECT_DIR, "results", "figures"),    # figures
  logs    = file.path(PROJECT_DIR, "results", "logs"),       # run logs, automatic decisions, session information
  docs    = file.path(PROJECT_DIR, "docs")                   # design decision log (tracked by git)
)
# data/ and results/ are ignored by git (see .gitignore) and created locally.
for (d in DIRS) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Two logs with different roles:
#   DECISION_LOG  design decisions written by a person, tracked by git
#   RUN_DECISIONS data-driven decisions written by the pipeline while it runs
#                 (for example, which samples were excluded and why); rebuilt
#                 on every run, therefore kept with the results, not in git
DECISION_LOG  <- file.path(DIRS$docs, "decision_log.csv")
RUN_DECISIONS <- file.path(DIRS$logs, "run_decisions.csv")
KEY_NUMBERS   <- file.path(DIRS$tables, "key_numbers.csv")   # numbers quoted in the thesis text

# ---- 2. Datasets ---------------------------------------------------------------
# Two cohorts, both from GEO. Raw IDAT files were not deposited for either
# cohort, so methylation is read from the deposited signal-intensity tables.
#
#   Discovery   : SuperSeries GSE61256 (lean controls, healthy obese, NAFLD,
#                 NASH, and PBC/PSC as a non-metabolic liver disease contrast)
#   Replication : HEPADIP (bariatric patients and controls; a subset has liver
#                 biopsies before and after surgery)
#
# The list names (disc_liver, repl_liver, ...) are the dataset keys used in
# file names throughout the pipeline, e.g. data/intermediate/qc_disc_liver.rds.

# DNA methylation, Illumina HumanMethylation450. `file` is the supplementary
# file that holds methylated/unmethylated intensities and detection p-values.
METH <- list(
  disc_liver = list(
    accession = "GSE61258", cohort = "discovery", tissue = "liver",
    file = "GSE61258_datSignalAndBFinalLiver.csv.gz"),
  disc_adipose = list(   # adipose tissue of HEPADIP patients, deposited in the GSE61256 SuperSeries
    accession = "GSE61257", cohort = "discovery", tissue = "adipose",
    file = "GSE61257_datSignalAndBAdipose.csv.gz"),
  disc_muscle = list(    # skeletal muscle of HEPADIP patients, same SuperSeries
    accession = "GSE61259", cohort = "discovery", tissue = "muscle",
    file = "GSE61259_datSignalAndBMuscle.csv.gz"),
  repl_liver = list(
    accession = "GSE48325", cohort = "replication", tissue = "liver",
    file = "GSE48325_signal_intensities.txt.gz")
)

# Gene expression, Affymetrix Human Gene 1.1 ST in both cohorts. Raw CEL files
# are available, which allows joint normalization of the two cohorts.
EXPR <- list(
  disc_liver = list(accession = "GSE61260", cohort = "discovery",   tissue = "liver"),
  repl_liver = list(accession = "GSE48452", cohort = "replication", tissue = "liver")
)

# Series whose sample annotation (phenotypes) is needed.
META_SERIES <- unique(c(
  vapply(METH, function(x) x$accession, character(1)),
  vapply(EXPR, function(x) x$accession, character(1))
))

# Diagnosis labels used everywhere after step 02. The two cohorts and the
# methylation and expression series spell the groups differently; step 02 maps
# all spellings to this vocabulary. "NAFLD" denotes steatosis without NASH.
STATUS_LEVELS <- c("Control", "HealthyObese", "NAFLD", "NASH", "PBC", "PSC", "Unknown")

# ---- 3. Parameters --------------------------------------------------------------
PARAMS <- list(

  # Reproducibility: one seed for every step that uses random numbers
  # (surrogate variable analysis, permutations, bootstrap, random subsets in plots).
  seed = 20261112,

  # -- Reading the signal tables --
  match_tol = 2e-3,    # columns of a signal table are matched to GEO samples by value:
                       # beta computed from the intensities must agree with the beta GEO
                       # displays for the same sample within this tolerance on every
                       # probe checked, and for exactly one column

  # -- Methylation quality control --
  detp_cut    = 0.01,  # a probe "fails" in a sample when its detection p-value exceeds 0.01
  sample_fail = 0.05,  # a sample is removed when more than 5% of its probes fail
  probe_fail  = 0.05,  # a probe is removed when it fails in more than 5% of samples
  intensity_mad = 3,   # a sample is removed when its median signal intensity lies more than
                       # 3 median absolute deviations below the median of its dataset
  maf_cut     = 0.05,  # probes with a SNP (minor allele frequency >= 5%) at the CpG or
                       # at the single-base extension site are removed: the genotype,
                       # not methylation, would drive the signal
  remove_cross_reactive = TRUE,  # remove probes that hybridize to several genomic locations
                                 # (list of Chen et al. 2013, taken from the DMRcate package)
  sex_cutoff  = -2,    # predicted female when median log2 intensity on chrY minus chrX is
                       # below -2 (the minfi convention); mismatches with recorded sex are removed
  norm_method = "dasen",  # between-sample normalization from the wateRmelon package.
                          # "quantile_by_type" is a simplified stand-in without background
                          # adjustment, meant only for tests on machines without wateRmelon.

  # -- Sample identity --
  identity_r = 0.9,    # two samples are the same person when the correlation of their 65
                       # SNP ("rs") probes exceeds 0.9; unrelated people stay below 0.6
  tissue_pca_n_cpg = 10000,  # most variable CpGs used for the tissue principal-component analysis
  tissue_pca_n_pc  = 5,      # principal components used to measure distances between tissues
  liver_ratio_max  = 0.5,    # a "liver" sample is removed when, in tissue principal-component
                             # space, it lies closer to the adipose centroid than to the liver one
                             # (distance ratio d_liver / (d_liver + d_adipose) above 0.5)
  identity_age_tol = 2,      # liver samples of one genotype in one cohort are the same person only
                             # when sex and diagnosis agree and ages differ by at most 2 years

  # -- Linking methylation and expression samples in the replication cohort --
  # The two HEPADIP series share no sample identifier. Samples are linked when
  # diagnosis group matches and age and BMI agree within these tolerances; sex
  # is deliberately left out and used afterwards as an independent check.
  age_tol = 1,     # years
  bmi_tol = 0.5,   # kg/m^2

  # -- Cell-type deconvolution --
  episcore_weight_min = 0.4,   # marker genes of the EpiSCORE liver reference with a weight
                               # (informativeness) above 0.4 enter the regression; package default
  deconv_maxit        = 200,   # maximum iterations of the robust regression
  # Marker genes used to check estimated fractions against expression measured
  # in the same people (Entrez gene identifiers).
  marker_genes = c(ALB = "213",      # albumin: hepatocytes
                   PTPRC = "5788",   # CD45: all immune cells
                   COL1A1 = "1277"), # collagen I: activated stellate cells / fibroblasts
  # Hepatocyte panel for step 08: ALB alone is near its ceiling in every liver
  # and barely varies with the hepatocyte share. These genes are expressed
  # almost only by hepatocytes (plasma proteins and hepatocyte enzymes); their
  # averaged z-scores follow the share of hepatocytes more closely. Symbols are
  # matched to the expression array in step 08.
  hepatocyte_panel = c("ALB", "APOA1", "APOA2", "APOC3", "APOH", "TF", "HP", "FGA", "FGB", "FGG",
                       "SERPINA1", "TTR", "AHSG", "RBP4", "CYP2E1", "CYP3A4", "ALDOB"),

  # -- Association testing (used from Aim 1 onwards) --
  fdr           = 0.05,     # Benjamini-Hochberg false discovery rate
  ewas_p        = 2.4e-7,   # epigenome-wide significance threshold for the 450K array
  n_var_sva     = 50000,    # most variable CpGs used to estimate surrogate variables
  eqtm_window   = 5e5,      # cis window: genes with a transcription start site within
                            # +/- 500 kb of the CpG

  # -- Aim 1: model (step 09) --
  aim1_exposures  = c("nas", "masld"),   # NAFLD activity score (pre-specified primary); NAFLD/NASH
                                         # vs lean controls + healthy obese
  # Two model specifications are carried through the funnel (decision log, 2026-11-23 to
  # 2026-12-01):
  #   primary  age, sex, BMI, EpiSCORE hepatocyte and immune fractions, up to 3 surrogate
  #            variables (SVs). Pre-specified; it finds nothing and is reported as the
  #            reference null result.
  #   no_bmi   the same without BMI and without SVs: the model of the Aim 1 result.
  # Step 11 sets out why no_bmi is the working model (evidence table).
  # Hep: EpiSCORE hepatocytes; Immune: Kupffer + lymphocytes (step 08).
  # Fibrosis is part of the disease, not adjusted for.
  aim1_models = list(
    primary = list(covariates = c("age", "sex", "bmi", "Hep", "Immune"), sva = TRUE),
    no_bmi  = list(covariates = c("age", "sex", "Hep", "Immune"), sva = FALSE)),
  # Model ladder (step 09; read in step 10): one adjustment added at a time, to show
  # where the association shared by the two cohorts disappears. Rungs that equal a
  # funnel model reuse its fit (no_bmi = age + sex + cells; primary = + BMI + SVs).
  aim1_ladder = list(
    age_sex    = list(covariates = c("age", "sex"), sva = FALSE),
    plus_bmi   = list(covariates = c("age", "sex", "bmi", "Hep", "Immune"), sva = FALSE),
    no_bmi_sv  = list(covariates = c("age", "sex", "Hep", "Immune"), sva = TRUE)),
  # Main result: design C (HEPADIP without operated people discovers, GSE61256 replicates),
  # model no_bmi, both exposures; design D (meta-analysis) supports it.
  aim1_main = list(design = "C", model = "no_bmi"),
  aim1_sv_max  = 3,       # at most 3: each costs a degree of freedom in sets of 30-60 samples
  aim1_disc_p  = 1e-4,    # two-stage selection: discovery candidates at p < 1e-4 ...
  aim1_rep_fdr = 0.05,    # ... replicated when FDR < 0.05 (one-sided, same direction) within them
  aim1_rep_p   = 0.05,    # nominal replication (p < 0.05, same sign), compared with chance
  aim1_het_p   = 0.05,    # meta-analysis: a hit is consistent when Cochran's Q p exceeds 0.05
                          # and both cohorts agree in sign

  # -- Aim 2: reversibility funnel (step 11) --
  rev_min_gap = 0.01,     # smallest difference between patients before surgery and lean
                          # controls (beta scale) that counts as a disease gap
  rev_full    = 0.5,      # recovered fraction that counts as substantial recovery
  rev_conf    = 0.95,     # confidence level of the recovered-fraction interval
  rev_boot    = 2000      # bootstrap replicates for that interval
)

# ---- 3b. Aim 1 designs ---------------------------------------------------------------
# Two designs (decision log, 2026-12-01): C is the main result, D supports it.
# Neither uses the 22 operated people to select CpGs, so their recovery after
# surgery is free of regression to the mean.
# An analysis SET is a group of samples fitted once; a DESIGN combines sets.
#   disc_all    every usable cross-sectional sample of GSE61256
#   repl_nonop  HEPADIP without the 22 people who have a biopsy pair (Aim 2)
AIM1_SETS <- list(
  disc_all    = list(cohort = "discovery",   subset = "all"),
  repl_nonop  = list(cohort = "replication", subset = "non_operated")
)
AIM1_DESIGNS <- list(
  C = list(type = "replication", discovery = "repl_nonop", replication = "disc_all",
           label = "HEPADIP without operated discovery, GSE61256 replication"),
  D = list(type = "meta", sets = c("disc_all", "repl_nonop"),
           label = "Meta-analysis GSE61256 + HEPADIP without operated")
)

set.seed(PARAMS$seed)

# ---- 4. Shared functions -------------------------------------------------------
# Loaded last, because the functions use the objects defined above.
for (f in c("fn_utils.R", "fn_methylation.R", "fn_expression.R", "fn_deconvolution.R", "fn_ewas.R",
            "fn_aim1.R")) {
  source(file.path(PROJECT_DIR, "R", f))
}
