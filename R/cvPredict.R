#' Cross-validated SE prediction (leave-one-sample-out or k-fold)
#'
#' Trains NMF-based spatial ecotype (SE) recovery models on part of the
#' single-cell data and predicts SE labels for the held-out cells, until every
#' cell has been predicted once per repeat. By default it performs
#' leave-one-sample-out cross-validation, exactly as \code{\link{LoocvPredict}}.
#' With many samples, k-fold cross-validation (\code{k.fold}) trains only
#' \code{k.fold} models per repeat instead of one per sample, which is much
#' faster.
#'
#' @param scdata A gene expression matrix (genes x cells).
#' @param scmeta A data.frame containing metadata for each cell.
#' Row names of `scmeta` should match the column names in `scdata`.
#' @param Sample Character. Column name in `scmeta` specifying sample IDs.
#' @param CellType Character. Column name specifying cell type annotations in `scmeta`.
#' @param SE Character. Column name specifying spatial ecotype labels in `scmeta`.
#' @param k.fold Integer or NULL (default). Number of cross-validation folds.
#' \itemize{
#'   \item \code{NULL}: leave-one-sample-out. With fewer than two samples, cells
#'   are randomly split in half within each cell type (as in \code{LoocvPredict}).
#'   \item An integer \eqn{\ge 2}: if there are at least \code{k.fold} samples,
#'   whole samples are randomly assigned to \code{k.fold} folds of near-equal
#'   numbers of samples, so cells of a sample are always held out together.
#'   Otherwise, cells are randomly assigned to \code{k.fold} folds stratified
#'   by cell type.
#' }
#' A new random partition is drawn in every repeat.
#' @param folds Optional user-defined partition: either the name of a column
#' in `scmeta`, or a vector with one fold label per cell (in the order of
#' `scmeta` rows). Cells sharing a label are held out together. Overrides
#' `k.fold`; the same partition is used in every repeat (repeats then differ
#' only in the random seeds used for training).
#' @param seed Integer or NULL (default). If given, the random number generator
#' is seeded with `seed` before drawing the per-repeat seeds, making the
#' partitions and models reproducible. If NULL, the current RNG state is used.
#' @param repeats Integer. Number of cross-validation repeats.
#' @param ncores Integer. Total number of cores for parallel computation. They are
#' shared between repeats and the per-cell-type training/prediction steps
#' (no nested parallelism); results do not depend on `ncores`.
#' @param scale Boolean specifying whether to perform univariance normalization
#' for training and validation data (default: TRUE).
#' @param nfeature Integer specifying the top variable features for training the models (default: 300).
#' @param nfeature.per.se Integer specifying the maximal number of features to select for each SE (default: 50).
#' @param balance.sample Boolean specifying whether to balance the number of
#' cells from the training samples before training the models (default: TRUE).
#' @param min.cells Integer specifying the minimal number of cells required for
#' each SE cell state, and for a sample to be used in per-sample gene ranking
#' and scaling (default: 20).
#' @param downsample Integer specifying the number of cells per cell type
#' (downsampling) for training the NMF models (default: 2500).
#' @param verbose Boolean specifying whether to print the log messages.
#'
#' @return The input `scmeta` data.frame with an added column `cvPred`
#' containing predicted SE labels for each cell.
#'
#' @details
#' For each repeat:
#' \itemize{
#'   \item Cells are partitioned into folds (see `k.fold` and `folds`)
#'   \item For each fold, NMF models are trained on the other folds using
#'   \code{NMFGenerateWList}
#'   \item SE labels of the held-out fold are predicted using \code{RecoverSE}
#' }
#' Predictions across repeats are aggregated by majority vote per cell.
#'
#' With `k.fold = NULL` and no `folds`, results are identical to
#' \code{LoocvPredict} with the same arguments and RNG state.
#'
#' `scale`, `nfeature`, `nfeature.per.se`, `balance.sample`, `min.cells` and
#' `downsample` are passed to \code{\link{NMFGenerateWList}} for training
#' (`scale` is also used by \code{RecoverSE} for prediction), with the same
#' defaults. The training `Sample`, `seed` and `ncores` of
#' \code{NMFGenerateWList} are set by the cross-validation: the sample IDs of
#' the training cells, the seed of each repeat, and the cores per worker.
#'
#' @examples
#' \dontrun{
#' ## leave-one-sample-out (same as LoocvPredict)
#' preds <- cvPredict(scdata, scmeta, Sample = "Sample", SE = "SE",
#'                    CellType = "CellType", repeats = 1)
#' ## 5-fold cross-validation over samples, reproducible
#' preds <- cvPredict(scdata, scmeta, k.fold = 5, seed = 1, repeats = 10)
#' ## user-defined partition, e.g. by patient or cohort
#' preds <- cvPredict(scdata, scmeta, folds = "Cohort", repeats = 10)
#' }
#'
#' @seealso \code{\link{LoocvPredict}}, \code{\link{ComputeMetrics}}
#' @importFrom parallel mclapply
#' @importFrom dplyr group_by mutate ungroup count arrange distinct
#' @importFrom rlang .data
#' @export
#'
cvPredict = function(scdata, scmeta,
                     Sample = "Sample",
                     CellType = "CellType",
                     SE = "SE",
                     k.fold = NULL,
                     folds = NULL,
                     seed = NULL,
                     repeats = 30,
                     ncores = 4,
                     scale = TRUE,
                     nfeature = 300,
                     nfeature.per.se = 50,
                     balance.sample = TRUE,
                     min.cells = 20,
                     downsample = 2500,
                     verbose = TRUE){
  ## ---- partition mode ----
  if(!is.null(folds)){
    if(is.character(folds) && length(folds) == 1 && nrow(scmeta) > 1){
      if(!folds %in% colnames(scmeta))
        stop("cvPredict: column '", folds, "' not found in scmeta.", call. = FALSE)
      folds = scmeta[[folds]]
    }
    if(length(folds) != nrow(scmeta))
      stop("cvPredict: `folds` must have one label per row of scmeta (",
           nrow(scmeta), "), not ", length(folds), ".", call. = FALSE)
    if(anyNA(folds)) stop("cvPredict: `folds` contains NA.", call. = FALSE)
    if(length(unique(folds)) < 2)
      stop("cvPredict: `folds` must contain at least two folds.", call. = FALSE)
    mode = "custom"
  }else if(is.null(k.fold)){
    mode = "loo"
  }else{
    if(length(k.fold) != 1 || is.na(k.fold) || k.fold < 2 || k.fold != round(k.fold))
      stop("cvPredict: `k.fold` must be an integer >= 2 or NULL.", call. = FALSE)
    k.fold = as.integer(k.fold)
    nsample = length(unique(scmeta[[Sample]]))
    if(nsample >= k.fold){
      mode = "sample"
    }else{
      mode = "cell"
      if(verbose) message("cvPredict: fewer samples (", nsample, ") than k.fold (",
                          k.fold, "); assigning cells to folds within cell types.")
    }
  }

  if(!is.null(seed)) set.seed(seed)
  seeds = sample(1:10000, repeats)
  ## Avoid nested parallelism: `ncores` is shared between the repeats (outer)
  ## and the per-cell-type training / prediction (inner). Every repeat seeds its
  ## own RNG and the inner steps seed theirs, so results do not depend on how
  ## the cores are split.
  outer_cores <- .n_workers(ncores, repeats)
  inner_cores <- max(1L, as.integer(ncores) %/% outer_cores)

  preds = parallel::mclapply(1:repeats, function(ii){
    set.seed(seeds[ii])

    ## `trainSample` is the column NMFGenerateWList uses for per-sample variable
    ## gene ranking, scaling and balancing. The leave-one-out path keeps the
    ## historical choice ("Split") so results match LoocvPredict exactly; the
    ## k-fold and custom paths use the real sample IDs, because fold labels
    ## would merge different samples into one.
    if(mode == "loo"){
      trainSample = "Split"
      if(length(unique(scmeta[[Sample]]))<2){
        ## Only the Split column is taken from the grouped pipeline (same random
        ## split as before): the pipeline returns a tibble without row names,
        ## which used to break matching cells to metadata downstream.
        scmeta$Split = (scmeta %>% dplyr::group_by(.data[[CellType]]) %>%
          mutate(Split = sample(c(rep("train", floor(n()/2)),
                                  rep("test", n() - floor(n()/2))))) %>%
          ungroup())$Split
      }else{
        scmeta$Split = scmeta[[Sample]]
      }
    }else{
      trainSample = Sample
      if(mode == "custom"){
        scmeta$Split = folds
      }else if(mode == "sample"){
        samples = unique(scmeta[[Sample]])
        fid = sample(rep_len(seq_len(k.fold), length(samples)))
        scmeta$Split = paste0("fold", fid[match(scmeta[[Sample]], samples)])
      }else{
        fid = integer(nrow(scmeta))
        for(idx in split(seq_len(nrow(scmeta)), scmeta[[CellType]])){
          fid[idx] = sample(rep_len(seq_len(k.fold), length(idx)))
        }
        scmeta$Split = paste0("fold", fid)
      }
    }

    ## The models are trained on the user's SE labels, so predictions must be
    ## returned under those labels (custom = TRUE). With custom = FALSE,
    ## RecoverSE() filters and renames them for the built-in pan-cancer model,
    ## which turned every prediction into "NonSE" (or renamed SE01 -> SE1 so
    ## that it never matched the true label).
    preds = lapply(unique(scmeta$Split), function(ss){
      if(verbose) message(Sys.time(), " Training on ", ss)
      trainMeta = scmeta[scmeta$Split!=ss, ]
      trainDat = scdata[, scmeta$Split!=ss]
      testMeta = scmeta[scmeta$Split==ss, ]
      testDat = scdata[, scmeta$Split==ss]
      if(verbose){
        Ws = NMFGenerateWList(trainDat, trainMeta,
                              CellType = CellType,
                              SE = SE, scale = scale,
                              Sample = trainSample,
                              seed = seeds[ii],
                              nfeature = nfeature,
                              nfeature.per.se = nfeature.per.se,
                              balance.sample = balance.sample,
                              min.cells = min.cells,
                              downsample = downsample,
                              ncores = inner_cores)
        preds = RecoverSE(dat = testDat,
                          celltypes = testMeta[, CellType],
                          Ws = Ws, min.score = 0, custom = TRUE,
                          scale = scale, ncores = inner_cores)
      }else{
        Ws = suppressMessages(NMFGenerateWList(trainDat, trainMeta,
                                               CellType = CellType,
                                               SE = SE, scale = scale,
                                               Sample = trainSample,
                                               seed = seeds[ii],
                                               nfeature = nfeature,
                                               nfeature.per.se = nfeature.per.se,
                                               balance.sample = balance.sample,
                                               min.cells = min.cells,
                                               downsample = downsample,
                                               ncores = inner_cores))
        preds = suppressMessages(RecoverSE(dat = testDat,
                                           celltypes = testMeta[, CellType],
                                           Ws = Ws, min.score = 0, custom = TRUE,
                                           scale = scale, ncores = inner_cores))
      }
      preds
    })
    preds = do.call(rbind, preds)
    preds
  }, mc.cores = outer_cores)
  bad <- vapply(preds, function(x) inherits(x, "try-error") || is.null(x), TRUE)
  if(any(bad)) stop("cvPredict: ", sum(bad), " repeat(s) failed: ",
                    as.character(preds[bad][[1]]), call. = FALSE)
  preds = do.call(rbind, preds)
  preds = preds %>% count(CID, SE) %>% arrange(desc(n)) %>%
    distinct(CID, .keep_all = TRUE)
  scmeta$cvPred = preds$SE[match(colnames(scdata), preds$CID)]
  return(scmeta)
}
