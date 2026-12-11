#' Leave-one-sample-out cross-validation for SE prediction (superseded by cvPredict)
#'
#' \code{LoocvPredict} is kept for backward compatibility. New code should use
#' \code{\link{cvPredict}}, which performs the same leave-one-sample-out
#' cross-validation by default and also supports k-fold and user-defined
#' partitions (\code{k.fold}, \code{folds}) and a \code{seed} for reproducible
#' partitions. \code{LoocvPredict(...)} returns results identical to
#' \code{cvPredict(..., k.fold = NULL)}.
#'
#' Trains NMF-based spatial ecotype (SE) recovery models on all but one
#' sample and predicts SE labels for the held-out sample, for every sample.
#' Supports repeated cross-validation and parallel execution.
#'
#' @param scdata A gene expression matrix (genes x cells).
#' @param scmeta A data.frame containing metadata for each cell.
#' Row names of `scmeta` should match the column names in `scdata`.
#' @param Sample Character. Column name in `scmeta` specifying sample IDs.
#' If fewer than two unique samples are present, cells are randomly split
#' into training and test sets within each cell type.
#' @param CellType Character. Column name specifying cell type annotations in `scmeta`.
#' @param SE Character. Column name specifying spatial ecotype labels in `scmeta`.
#' @param repeats Integer. Number of cross-validation repeats.
#' @param ncores Integer. Total number of cores for parallel computation. They are
#' shared between repeats and the per-cell-type training/prediction steps
#' (no nested parallelism); results do not depend on `ncores`.
#' @param scale Boolean specifying whether to perform univariance normalization
#' for training and validation data (default: TRUE).
#' @param nfeature Integer specifying the top variable features for training the models (default: 300).
#' @param nfeature.per.se Integer specifying the maximal number of features to select for each SE (default: 50).
#' @param verbose Boolean specifying whether to print the log messages.
#' @param balance.sample,min.cells,downsample Training parameters passed to
#' \code{\link{NMFGenerateWList}} (defaults: TRUE, 20, 2500); see
#' \code{\link{cvPredict}}.
#'
#' @return The input `scmeta` data.frame with an added column `cvPred`
#' containing predicted SE labels for each cell.
#'
#' @details
#' For each repeat:
#' \itemize{
#'   \item If multiple samples are available, performs leave-one-sample-out CV
#'   \item Otherwise, performs random stratified splitting within cell types
#'   \item Trains NMF models using \code{NMFGenerateWList}
#'   \item Predicts SE labels using \code{RecoverSE}
#' }
#' Predictions across repeats are aggregated by majority vote per cell.
#'
#' For datasets with many samples, use \code{cvPredict} with \code{k.fold}
#' to train fewer models per repeat.
#'
#' @seealso \code{\link{cvPredict}}, \code{\link{ComputeMetrics}}
#' @importFrom parallel mclapply
#' @importFrom dplyr group_by mutate ungroup count arrange distinct
#' @importFrom rlang .data
#' @export
#'
LoocvPredict = function(scdata, scmeta,
                        Sample = "Sample",
                        CellType = "CellType",
                        SE = "SE",
                        repeats = 30,
                        ncores = 4,
                        scale = TRUE,
                        nfeature = 300,
                        nfeature.per.se = 50,
                        verbose = TRUE,
                        balance.sample = TRUE,
                        min.cells = 20,
                        downsample = 2500){
  cvPredict(scdata = scdata, scmeta = scmeta, Sample = Sample,
            CellType = CellType, SE = SE, k.fold = NULL, folds = NULL,
            seed = NULL, repeats = repeats, ncores = ncores, scale = scale,
            nfeature = nfeature, nfeature.per.se = nfeature.per.se,
            balance.sample = balance.sample, min.cells = min.cells,
            downsample = downsample, verbose = verbose)
}
