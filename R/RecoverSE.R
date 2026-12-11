#' Recovery of SEs Using Pretrained NMF Models
#'
#' This function can recover SEs from scRNA-seq data or single-cell spatial data
#' by assigning each single cell to an SE or NonSE.
#'
#' The models are not included in the package and must be supplied through `Ws`:
#' \itemize{
#'   \item For the nine pan-cancer SEs defined in our study, download the
#'   pre-trained model file `SE_recovery_model.rds` from the Spatial EcoTyper
#'   web platform (\url{https://spatialecotyper.stanford.edu/download.php}),
#'   load it with `Ws <- readRDS("SE_recovery_model.rds")`, and use
#'   `custom = FALSE`.
#'   \item For custom SEs, train the models with \code{\link{NMFGenerateWList}}
#'   and use `custom = TRUE`; see the tutorial
#'   \url{https://digitalcytometry.github.io/spatialecotyper/articles/TrainRecoveryModel.html}.
#' }
#'
#' @param dat A numeric (sparse) matrix of gene expression data, from single-cell spatial
#' transcriptomics or scRNA-seq data.
#' @param celltypes Character vector specifying the cell type annotations for
#' cells included in the gene expression `dat`. If you're using the pan-cancer model
#' (`SE_recovery_model.rds`), cell types should be one of B, CD4T, CD8T, NK,
#' Plasma, Macrophage, DC, Fibroblast and Endothelial (case sensitive); other
#' cell types are treated as non-SE compartments.
#' @param Ws Required. A list of cell-type-specific W matrices used to recover
#' SE-specific cell states. Each element in the list should be named by the
#' corresponding cell type and contain a W matrix. Use the downloaded pan-cancer
#' model (`readRDS("SE_recovery_model.rds")`, see Description) or models trained
#' with \code{\link{NMFGenerateWList}}.
#' @param custom A boolean indicating whether the models in `Ws` are customized
#' for new SEs (`TRUE`, e.g. trained with `NMFGenerateWList`) or are the
#' pan-cancer model of our study (`FALSE`, default). With `FALSE`, predictions
#' are filtered to the SE-specific cell states of the pan-cancer SEs.
#' @param scale Logical indicating whether to perform unit-variance normalization
#' (default: TRUE). Change it with caution.
#' @param ncell.per.run Integer specifying the maximum number of cells per NMF
#' prediction run to avoid memory issues.
#' @param min.score A numeric threshold (0-1) specifying the minimum prediction
#' score for SE classification; cells with lower scores are assigned to NonSE.
#' @param ncores Integer specifying the number of CPU cores to use for parallel processing (default: 8).
#'
#'
#' @return A data frame with five columns, including CID (cell id), CellType (cell type),
#' InitSE (raw prediction), SE (processed prediction), and PredScore (prediction probability for the assigned SE).
#' InitSE records the raw prediction where each cell is assigned to one of the 11 initial SEs discovered from MERSCOPE data.
#' Cells were assigned to "NonSE" if  1) they are initially assigned to SEs without SE-specific cell states,
#' 2) they are initially assigned to cell states that are not specific to any SEs or are not conserved across cancers or
#' 3) their prediction score is below the minimum probability threshold (min.score=0.6 was used).
#'
#' @examples
#' \dontrun{
#' # Pre-trained model downloaded from https://spatialecotyper.stanford.edu/download.php
#' Ws <- readRDS("SE_recovery_model.rds")
#' # scdata: genes x cells expression matrix; celltypes: one annotation per cell
#' preds <- RecoverSE(scdata, celltypes = celltypes, Ws = Ws, custom = FALSE)
#' }
#' # see https://digitalcytometry.github.io/spatialecotyper/articles/Recovery_scRNA.html
#' # see https://digitalcytometry.github.io/spatialecotyper/articles/Recovery_scST.html
#'
#' @export
#'
#' @importFrom parallel mclapply
#'

RecoverSE <- function(dat, celltypes, Ws,
                      custom = FALSE,
                      scale = TRUE,
                      ncell.per.run = 1000,
                      min.score = 0.6,
                      ncores = 8){
  ## deprecated: .return.raw.prediction = FALSE
  if(missing(Ws) || is.null(Ws) || length(Ws) == 0){
    stop("`Ws` is required: provide a list of pretrained NMF models. ",
         "For the pan-cancer SEs, download 'SE_recovery_model.rds' from ",
         "https://spatialecotyper.stanford.edu/download.php and load it with ",
         "readRDS(); for custom SEs, see ?NMFGenerateWList.", call. = FALSE)
  }
  if(!scale) warning("Data should be normalized to unit variance per gene before prediction, or set scale = TRUE to enable normalization.")
  if(is.null(colnames(dat))) stop("The gene expression matrix must have column names corresponding to cell barcodes.")
  if(is.null(celltypes)) stop("Cell type annotations are required. Please provide the 'celltypes' argument.")

  genes = unique(gsub("_.*", "", unlist(lapply(Ws, rownames))))
  dat = dat[rownames(dat) %in% genes, , drop = FALSE]

  ## SE recovery for scRNA-seq data
  if(ncol(dat)!=length(celltypes)){
    stop("The length of 'celltypes' does not match the number of columns in 'dat'.")
  }
  if(!is.null(names(celltypes))){
    celltypes = celltypes[names(celltypes) %in% colnames(dat)]
    dat = dat[, colnames(dat) %in% names(celltypes)]
    celltypes = celltypes[match(colnames(dat), names(celltypes))]
  }
  names(celltypes) = colnames(dat)
  cts <- unique(intersect(names(Ws), unique(celltypes)))
  ses = sort(unique(unlist(lapply(Ws, colnames))))
  if(length(cts)==0){
    stop("At least one of the following cell types must be present for SE recovery: ", paste0(names(Ws), collapse = ", "), ".")
  }
  if(.all_nonneg(dat) & max(dat)>80){
    message("Input data appear to be raw counts; applying automated log2(x + 1) transformation.")
    dat = log2(dat+1)   # dat only holds the model genes at this point
  }

  resDF <- lapply(cts, function(x){
    message(Sys.time(), " Recover ", x, " cell states...")
    if(sum(celltypes==x)<20) return(NULL)
    tmpdat <- dat[, celltypes==x, drop = FALSE]
    H <- NMFpredict(Ws[[x]], tmpdat, ncell.per.run = ncell.per.run,
                    scale = scale, ncores = ncores, sum2one = TRUE)
    H = H[, match(ses, colnames(H))]
    colnames(H) = ses
    return(H)
  })
  resDF <- do.call(rbind, resDF)

  idx <- !(colnames(dat) %in% rownames(resDF))
  if(sum(idx)>0){## add unpredicted cells
    tmp = matrix(0, nrow = sum(idx), ncol = ncol(resDF))
    rownames(tmp) = colnames(dat)[idx]
    colnames(tmp) = colnames(resDF)
    resDF = rbind(resDF, tmp)
  }
  resDF[is.na(resDF)] = 0

  ## first maximum per row, as apply(resDF, 1, which.max) / max (no NAs here)
  top <- max.col(resDF, ties.method = "first")
  assignRes = data.frame(CID = rownames(resDF),
                         CellType = celltypes[match(rownames(resDF), names(celltypes))],
                         InitSE = colnames(resDF)[top],
                         SE = colnames(resDF)[top],
                         PredScore = resDF[cbind(seq_len(nrow(resDF)), top)])
  assignRes$SE[assignRes$PredScore<min.score] <- "NonSE"
  assignRes$InitSE[assignRes$PredScore==0] <- "NonSE"
  assignRes$SE[assignRes$PredScore==0] <- "NonSE"
  assignRes = assignRes[match(colnames(dat), assignRes$CID), ]
  if(!custom){
    states = readRDS(file.path(system.file("extdata", package = "SpatialEcoTyper"),
                               "SE_CellStates.rds"))
    tmpstat = paste0(assignRes$SE, "_", assignRes$CellType)
    assignRes$SE[!tmpstat %in% states] = "NonSE"
    semap = c(SE01 = "SE1", SE02 = "SE2", SE03 = "SE3", SE04 = "SE4", SE05 = "SE5",
              SE06 = "NonSE", SE07 = "SE6", SE08 = "SE7", SE09 = "NonSE",
              SE10 = "SE8", SE11 = "SE9", NonSE = "NonSE")
    assignRes$SE = semap[assignRes$SE]
    assignRes$SE[is.na(assignRes$SE)] = "NonSE"
  }
  return(assignRes)
}
