# Liver DNA methylation in MASLD: consequence or cause?

MSc thesis project, Maastricht Centre for Systems Biology (MaCSBio), Maastricht University.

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
| Discovery | GSE61256 | Liver DNA methylation (Illumina 450K); adipose and muscle methylation of a subset of HEPADIP patients |
| Discovery | GSE61260 | Liver gene expression (Affymetrix Human Gene 1.1 ST) |
| Replication (HEPADIP) | GSE48325 | Liver DNA methylation (Illumina 450K), including paired biopsies before and after bariatric surgery |
| Replication (HEPADIP) | GSE48452 | Liver gene expression (Affymetrix Human Gene 1.1 ST) |

External summary statistics for Aim 3 (blood methylation QTLs and GWAS of MASLD,
type 2 diabetes and body mass index) will be documented when that step is added.

## Repository structure

```
R/        reusable functions, sourced by the scripts
scripts/  numbered analysis steps, run in order
tests/    checks of configuration and functions
docs/     decision log and supporting documentation
```

Two further folders are created locally by the pipeline and are ignored by git:
`data/` (downloaded and intermediate data) and `results/` (tables and figures).

## Status

Repository skeleton. Configuration, shared functions and the analysis steps are
added in subsequent commits.

## Requirements

R with Bioconductor. Exact package versions will be pinned with `renv` when the
configuration is added.
