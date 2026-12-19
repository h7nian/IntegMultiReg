#' Simulated Multi-Platform Example Data
#'
#' A small simulated data set illustrating the integrative multi-regression
#' (IMR) setting: three molecular platforms measured on overlapping but
#' partially missing sets of subjects, clinical covariates available for
#' everyone, and three outcome types (continuous, binary and right-censored)
#' driven by the same latent signal.
#'
#' The 300 subjects form four subgroups, 011 (120), 100, 101 and 111
#' (60 each). The rightmost bit represents the genomic platform.
#' @format Three [imr_data()] objects with the same genomic (20 features),
#'   proteomic (10) and metabolomic (8) platforms and age, sex and stage.
#'   Each contains one outcome table keyed by id. The binary and continuous
#'   tables contain y. The survival table contains time and status (1 for
#'   an event). The truth metadata give active feature indices per platform.
#' @examples
#' summary(simIMR_survival)
#' model_inputs(simIMR_binary, "truth")
#' @keywords datasets
"simIMR_binary"

#' @rdname simIMR_binary
"simIMR_continuous"

#' @rdname simIMR_binary
"simIMR_survival"

#' Reduced TCGA-KIRC Multi-Platform Survival Example
#'
#' A reduced real-data example derived from public UCSC Xena TCGA kidney renal
#' clear cell carcinoma (KIRC) data, not from controlled-access TCGA/GDC files.
#' The data set mirrors the multi-platform structure of Chekouo, Stingo, Doecke
#' and Do (2017): mRNA expression, miRNA expression and DNA methylation are
#' observed on overlapping but not identical sets of patients, with clinical
#' covariates and right-censored survival outcome.
#'
#' The full TCGA source files are not distributed with the package.  Instead,
#' this object stores a small screened feature panel suitable for examples and
#' vignette analyses.  Patient identifiers are package-internal labels
#' (`KIRC001`, `KIRC002`, ...) rather than TCGA barcodes; no barcode mapping is
#' distributed with the package.  Users should not attempt participant
#' re-identification or linkage to external resources.  The generating script is
#' provided in the source repository under `data-raw/make_kircIMR.R`.
#'
#' @format An [imr_data()] object for 522 subjects with three molecular
#'   platforms, age, sex, pathologic stage and histologic grade. The outcome
#'   table contains id, observed time in days and status (1 for death).
#'   The five availability groups include a singleton. The fitting threshold
#'   is applied by [imr()]. Use [model_inputs()] with `"feature_screening"`,
#'   `"paper_alignment"` or `"source"` to inspect the screening results,
#'   the comparison with the original study or the source URLs.
#'
#' @details The public UCSC Xena files cover
#' mRNA expression (`HiSeqV2`), miRNA expression (`miRNA_HiSeq_gene`), DNA
#' methylation (`HumanMethylation450`) and the KIRC clinical matrix.
#' The screening tables report `neg_log10_wald_p`, the negative base-10
#' logarithm of the two-sided Wald p-value from a univariable Cox model.
#' Methylation candidates are first selected by variance. The replication
#' script `make_kircIMR.R` reproduces this screening from the source files.
#' Missing molecular values in the retained panel are median-imputed within
#' feature.  The full Biometrics analysis used 776 mRNA, 91 miRNA and 729 DNA
#' methylation features; this package example retains 50, 30 and 50 features,
#' respectively, to keep examples lightweight.  The package does not distribute
#' controlled-access TCGA/GDC data or the full Biometrics/Wiley supplementary
#' data files.
#'
#' @references Chekouo T, Stingo FC, Doecke JD, Do K-A (2017). "A Bayesian
#' Integrative Approach for Multi-Platform Genomic Data: A Kidney Cancer Case
#' Study." \emph{Biometrics}, \strong{73}(2), 615--624.
#' \doi{10.1111/biom.12587}
#'
#' The Cancer Genome Atlas Research Network; National Cancer Institute Genomic
#' Data Commons; UCSC Xena.
#'
#' @examples
#' data("kircIMR", package = "IntegMultiReg")
#' summary(kircIMR)
#' model_inputs(kircIMR, "source")$urls
#' @keywords datasets
"kircIMR"
