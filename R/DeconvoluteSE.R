#' Infer SE Abundances Using a Pretrained NMF Model
#'
#' This function estimates the abundances of SEs in bulk tumor gene expression data
#' (or Visium spots) using a provided basis matrix (`W`) from an NMF model.
#'
#' The model is not included in the package and must be supplied through `W`:
#' \itemize{
#'   \item For the nine pan-cancer SEs defined in our study, download the
#'   pre-trained model file `SE_deconvolution_model.rds` from the Spatial
#'   EcoTyper web platform (\url{https://spatialecotyper.stanford.edu/download.php})
#'   and load it with `W <- readRDS("SE_deconvolution_model.rds")`.
#'   \item For custom SEs, train a model with \code{\link{CreatePseudobulks}} and
#'   \code{\link{NMFGenerateW}}; see the tutorial
#'   \url{https://digitalcytometry.github.io/spatialecotyper/articles/TrainDeconvModel.html}.
#' }
#'
#' @param dat A numeric matrix of gene expression data, e.g. TPM matrix for bulk RNA-seq data, logCPM matrix for Visium data etc.
#' @param scale Logical. If `TRUE`, the input data is scaled before making predictions.
#' @param W Required. A numeric matrix (genes x SEs) representing the basis
#' matrix (`W`) of a pretrained NMF model, e.g. the matrix stored in the
#' downloaded `SE_deconvolution_model.rds` (see Description).
#' @param nsample.per.run Integer specifying the maximum number of samples to process per
#' prediction run to manage memory usage efficiently.
#' @param sum2one Logical. If `TRUE`, normalizes the predicted SE abundances so that
#' they sum to 1 for each sample.
#' @param ncores Integer specifying the number of CPU cores to use for parallel processing.
#'
#' @return A matrix of SE abundances in bulk tumors.
#'
#' @examples
#' \dontrun{
#' library(SpatialEcoTyper)
#' library(data.table)
#' bulkdata <- fread("https://spatialecotyper.stanford.edu/inc/inc.public.vignettes.php?file=SKCM_RNASeqV2.geneExp.tsv",
#'                   sep = "\t", header = TRUE, data.table = FALSE)
#' rownames(bulkdata) = bulkdata[, 1]
#' bulkdata = as.matrix(bulkdata[, -1])
#'
#' # Pre-trained model downloaded from https://spatialecotyper.stanford.edu/download.php
#' W <- readRDS("SE_deconvolution_model.rds")
#'
#' # Predict SE abundances in bulk tumors
#' se_abundances <- DeconvoluteSE(dat = bulkdata, W = W)
#' head(se_abundances[, 1:5])
#' }
#' # See also https://digitalcytometry.github.io/spatialecotyper/articles/Recovery_Bulk.html
#'
#' @export
#'
#' @importFrom parallel mclapply
#' @importFrom Seurat ScaleData
#'
DeconvoluteSE <- function(dat, scale = TRUE, W = NULL,
                          nsample.per.run = 500,
                          sum2one = TRUE, ncores = 8){
  if(is.null(W)){
    stop("`W` is required: provide the W matrix of a pretrained NMF model. ",
         "For the pan-cancer SEs, download 'SE_deconvolution_model.rds' from ",
         "https://spatialecotyper.stanford.edu/download.php and load it with ",
         "readRDS(); for custom SEs, see ?NMFGenerateW.", call. = FALSE)
  }
  dat = dat[rownames(dat) %in% gsub("_.*", "", rownames(W)), , drop = FALSE]

  if(all(dat>=0) & max(dat)>80){
    dat = log2(dat+1)
  }
  if(scale) dat = ScaleData(dat, verbose = FALSE)
  # if(min(dat)>=0){
  #   ngenes = colSums(dat<1e-16)
  #   cantpred = colnames(dat)[ngenes<3]
  #   if(length(cantpred)>0){
  #     warning(length(cantpred), " samples are omitted due to lack of model gene expression")
  #   }
  # }
  preds <- NMFpredict(W = W, dat, scale = FALSE,
                      ncell.per.run = nsample.per.run,
                      sum2one = sum2one, ncores = ncores)
  return(preds)
}
