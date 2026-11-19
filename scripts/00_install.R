# =============================================================================
#   Install the R packages the pipeline needs and record the versions that
#   were actually installed. Run once per machine, before any other script.
# =============================================================================

source("config.R")

if (getRversion() < "4.4.0") {
  stop("R ", getRversion(), " is installed; the pipeline needs R 4.4 or newer ",
       "(required by the EpiSCORE package used in step 08).", call. = FALSE)
}

# CRAN packages
cran <- c(
  "data.table",   # fast reading of the large signal-intensity tables
  "R.utils",      # lets data.table read .gz files directly
  "matrixStats",  # row/column statistics on large matrices
  "MASS",         # robust regression, used by the deconvolution packages
  "presto",       # imported by EpiSCORE
  "remotes"       # installs EpiSCORE from GitHub
)

# Bioconductor packages
bioc <- c(
  "minfi",                                         # 450K array infrastructure (probe annotation)
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",  # 450K probe annotation (hg19)
  "wateRmelon",                                    # dasen normalization, Horvath epigenetic clock
  "DMRcate",                                       # list of cross-reactive probes (Chen et al. 2013)
  "oligo",                                         # RMA normalization of Affymetrix Gene ST arrays
  "pd.hugene.1.1.st.v1",                           # platform design of the Human Gene 1.1 ST array
  "hugene11sttranscriptcluster.db",                # transcript cluster -> gene for that array
  "AnnotationDbi", "Biobase",                      # annotation queries, expression containers
  "org.Hs.eg.db",                                  # human gene identifiers (imported by EpiSCORE)
  "EpiDISH"                                        # generic epithelial/fibroblast/immune reference
)

# GitHub packages (on neither CRAN nor Bioconductor): package name = repository
github <- c(
  EpiSCORE = "aet21/EpiSCORE"   # liver cell-type reference (Zhu et al. 2022)
)

installed <- rownames(installed.packages())

missing_cran <- setdiff(cran, installed)
if (length(missing_cran)) install.packages(missing_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing_bioc <- setdiff(bioc, installed)
if (length(missing_bioc)) BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)

for (pkg in names(github)) {
  if (!pkg %in% installed) remotes::install_github(github[[pkg]], upgrade = "never")
}

# Check that every package can be loaded, and stop with a clear message if not:
# a missing package should fail here, not halfway through a later step.
all_pkgs <- c(cran, bioc, names(github))
ok <- vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)
if (!all(ok)) {
  stop("These packages could not be installed: ",
       paste(all_pkgs[!ok], collapse = ", "),
       ". See the messages above.", call. = FALSE)
}

# Record the exact versions, so results can be traced to the software used.
# For a GitHub package the commit is recorded as well, because its version
# number does not change with every commit.
github_commit <- function(pkg) {
  sha <- utils::packageDescription(pkg)$RemoteSha
  if (is.null(sha)) "" else paste0(" (commit ", substr(sha, 1, 7), ")")
}
versions <- data.frame(
  package = all_pkgs,
  version = vapply(all_pkgs, function(p) as.character(packageVersion(p)), character(1)),
  source  = vapply(all_pkgs, function(p) {
    if (p %in% cran) "CRAN" else if (p %in% bioc) "Bioconductor"
    else paste0("GitHub ", github[[p]], github_commit(p))
  }, character(1)),
  row.names = NULL
)
out_file <- file.path(DIRS$logs, "package_versions.csv")
write.csv(versions, out_file, row.names = FALSE)

message("All packages are installed. R ", getRversion(),
        ", Bioconductor ", as.character(BiocManager::version()), ".")
message("Versions written to ", out_file)
