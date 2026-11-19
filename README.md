# Liver DNA methylation in MASLD: consequence or cause?

MSc thesis project, Maastricht Centre for Systems Biology (MaCSBio), Maastricht University.
Thesis title: *Epigenetics of Metabolic Diseases*.

## Background

Metabolic dysfunction-associated steatotic liver disease (MASLD) affects about a
quarter of adults worldwide and can progress from steatosis to steatohepatitis
(MASH), fibrosis and cirrhosis. Known genetic risk loci such as *PNPLA3* explain
only a small part of the variation in disease risk and progression. DNA
methylation responds to diet, body weight and metabolic state, and many liver
methylation differences have been associated with MASLD. Whether these marks
drive the disease or merely reflect it remains largely unknown. The distinction
matters: consequential marks may serve as biomarkers of the disease state,
whereas causal marks may become candidates for therapy.

## Aims

1. **Identify and replicate** MASLD-associated CpGs in two independent liver
   cohorts while accounting for liver cell composition (in silico
   deconvolution).
2. **Classify** these CpGs by their response to surgery-induced weight loss
   (reversible, persistent or undetermined) and link them to gene expression.
3. **Test** the persistent marks for a causal role in MASLD and related
   metabolic traits using two-sample Mendelian randomization with genetic
   determinants of methylation.

The expected result is a classification of liver methylation marks into
biomarkers of the disease state and candidate causal marks, together with a
reproducible pipeline that can be applied to other metabolically active tissues.

## Data

All data are public and are **not** stored in this repository. They are
downloaded by the pipeline.

| Cohort | Accession | Content |
| --- | --- | --- |
| Discovery (SuperSeries GSE61256) | GSE61258 | Liver DNA methylation (Illumina 450K) |
| Discovery | GSE61260 | Liver gene expression (Affymetrix Human Gene 1.1 ST) |
| Discovery | GSE61257, GSE61259 | Adipose and muscle DNA methylation of a subset of HEPADIP patients |
| Replication (HEPADIP) | GSE48325 | Liver DNA methylation (Illumina 450K), including paired biopsies before and after bariatric surgery |
| Replication (HEPADIP) | GSE48452 | Liver gene expression (Affymetrix Human Gene 1.1 ST) |

External summary statistics for Aim 3 (blood methylation QTLs and GWAS of MASLD,
type 2 diabetes and body mass index) will be documented when that step is added.

## Repository structure

```
config.R   paths, dataset accessions and all analysis parameters
run_all.R  runs the steps in order
R/         shared functions, sourced by config.R
scripts/   numbered analysis steps
tests/     unit tests and an end-to-end test on synthetic data
docs/      decision log
```

Two further folders are created locally by the pipeline and are ignored by git:
`data/` (downloaded and intermediate data) and `results/` (tables, figures and
logs).

## Steps

Data preparation, up to the point where the analyses of the three aims start:

| Step | Script | What it does | Main output |
| --- | --- | --- | --- |
| 00 | `00_install.R` | Installs packages, records versions (once per machine) | `results/logs/package_versions.csv` |
| 01 | `01_download.R` | Downloads the GEO files (about 6 GB) and records their checksums | `data/raw/`, `data/manifest.csv` |
| 02 | `02_metadata.R` | Harmonises sample annotation; links methylation and expression samples; lists declared biopsy pairs | `data/intermediate/metadata.rds` |
| 03 | `03_read_methylation.R` | Reads signal intensities; matches table columns to GEO samples by value | `raw_<dataset>.rds` |
| 04 | `04_qc_methylation.R` | Sample and probe quality control, sex check, dasen normalization | `qc_<dataset>.rds` |
| 05 | `05_expression.R` | Joint RMA of the liver expression arrays of both cohorts; sex check | `expr_liver.rds` |
| 06 | `06_sample_identity.R` | Identifies individuals from the 65 genotype probes; verifies declared pairs; finds people present in both cohorts | `identity.rds` |
| 07 | `07_controls_and_final_samples.R` | Positive controls (epigenetic clock, tissue separation); final liver sample table with the cross-sectional and the paired analysis sets | `samples_final.rds` |
| 08 | `08_deconvolution.R` | Cell-type fractions (EpiSCORE liver reference, EpiDISH generic reference) and their validation against marker-gene expression | `cell_fractions.rds` |

The analyses of Aims 1-3 are added as further steps.

## How to run

R 4.4 or newer. From the repository root:

```
Rscript scripts/00_install.R     # once per machine
Rscript run_all.R                # all steps
Rscript run_all.R 04             # from step 04 to the end
Rscript run_all.R 04 06          # steps 04 to 06
```

Every step reads its inputs from `data/intermediate/` and can also be run on its
own, for example `Rscript scripts/04_qc_methylation.R`. The header of each
script briefly describes the analyses used and the expected outputs.

## Tests

```
Rscript tests/test_functions.R   # unit tests of the shared functions
Rscript tests/run_smoke_test.R   # steps 02-08 on synthetic data, about one minute
```

The smoke test writes a small synthetic copy of all inputs in the real GEO file
formats, with planted properties (mislabelled samples, biopsy pairs, people
present in both cohorts, known cell fractions), runs the steps in a temporary
folder and checks that each step finds what was planted. Both tests need only
the CRAN packages `data.table`, `R.utils` and `matrixStats`. They do not cover
the parts that need the real data or the Bioconductor packages: download,
dasen normalization, the cross-reactive probe list, RMA, the epigenetic clock
and the real deconvolution references.

## Decisions and traceability

- Every analysis parameter is defined in `config.R` and fixed before the
  corresponding analysis is run.
- `docs/decision_log.csv` (tracked by git) holds design decisions and later
  changes, with their reasons.
- `results/logs/run_decisions.csv` is written by the pipeline: every
  data-driven decision of a run, such as which samples were excluded and why.
- `results/tables/key_numbers.csv` collects the numbers quoted in the thesis.
- `data/manifest.csv` holds the checksums of the downloaded files; a changed
  input file stops the run.

## Status

Data preparation (steps 00-08) is implemented. Aims 1-3 follow.
