#' Construct Spatial Metacells from Single-Cell Spatial Data
#'
#' This function computes spatial metacells from single-cell spatial transcriptomics.
#' Spatial metacells represent aggregated expression profiles for spatially proximal cells.
#' The function utilizes k-nearest neighbor (KNN) weighting to aggregate expression profiles from neighboring cells
#' and generate metacell expression profiles for each cell type.
#'
#' @param normdata A matrix or data frame representing normalized gene expression data,
#' where rows correspond to genes and columns correspond to cells.
#' @param metadata A data frame containing metadata associated with each cell.
#' Must include spatial coordinates (e.g., X and Y) as well as cell type
#' annotations. The row names of the \code{metadata} must match the column names of the \code{normdata}.
#' @param X Character string specifying the column name in \code{metadata} containing the X spatial coordinates.
#' @param Y Character string specifying the column name in \code{metadata} containing the Y spatial coordinates.
#' @param CellType Character string specifying the column name in \code{metadata} containing the cell type annotations.
#' @param spotCoord A data frame containing the spatial coordinates (\code{X} and \code{Y}) of each spatial neighborhood,
#' with neighborhood identifiers as row names. If NULL, a regular grid of spatial neighborhoods
#' is generated automatically, spaced `grid.size` apart.
#' @param k Integer specifying the number of nearest spatial neighbors for constructing metacells.
#' @param radius Numeric value specifying the radius (in units of spatial coordinates) within which neighboring cells are considered.
#' @param grid.size numeric, spacing between adjacent SN centers when `spotCoord` is auto-generated.
#' @param min.cells.per.region Integer specifying the minimum number of cells required in each spatial neighborhood to compute metacells.
#' @param ncores Integer specifying the number of CPU cores to use for parallel processing (default: 4).
#'
#' @return A matrix containing the spatial metacell expression profiles, with rows representing individual genes
#'         and columns representing metacells.
#'
#' @examples
#' library(data.table)
#' library(Seurat)
#' library(SpatialEcoTyper)
#' scdata <- fread("https://spatialecotyper.stanford.edu/inc/inc.public.vignettes.php?file=Melanoma1_subset_counts.tsv.gz",
#'                 sep = "\t",header = TRUE, data.table = FALSE)
#' rownames(scdata) <- scdata[, 1]
#' scdata <- as.matrix(scdata[, -1])
#' normdata = NormalizeData(scdata)
#' scmeta <- read.table("https://spatialecotyper.stanford.edu/inc/inc.public.vignettes.php?file=Melanoma1_subset_scmeta.tsv",
#'                       sep = "\t",header = TRUE, row.names = 1)
#'
#' # Construct spatial metacells around B cells
#' snmeta = scmeta[scmeta$CellType=="B", c("X", "Y")]
#' metacells <- GetSpatialMetacells(normdata = normdata,
#'                                  metadata = scmeta,
#'                                  X = "X", Y = "Y",
#'                                  CellType = "CellType",
#'                                  spotCoord = snmeta)
#' head(metacells[, 1:10])
#'
#' @importFrom parallel mclapply
#' @export
#'
GetSpatialMetacells <- function(normdata,
                                metadata,
                                X = "X", Y = "Y",
                                CellType = "CellType",
                                spotCoord = NULL,
                                k = 20, radius = 50,
                                grid.size = 50,
                                min.cells.per.region = 1,
                                ncores = 4){

  if(!all(c(X, Y, CellType) %in% colnames(metadata))){
    missing_cols = setdiff(c(X, Y, CellType), colnames(metadata))
    stop("Required metadata columns missing: ", paste0(missing_cols, collapse = ", "),
         ". Metadata must include X, Y, and CellType.")
  }
  metadata <- as.data.frame(metadata)
  metadata$CellType <- metadata[, CellType]
  metadata$X <- metadata[, X]
  metadata$Y <- metadata[, Y]
  if(!all(colnames(normdata) %in% rownames(metadata))){
    stop("All column names of `normdata` must have a matching row name in `metadata`.")
  }
  metadata <- metadata[match(colnames(normdata), rownames(metadata)), ]

  if(!(is.matrix(normdata) | is(normdata, "sparseMatrix"))){
    normdata <- as.matrix(normdata)
  }

  if(is.null(spotCoord)){
    spotCoord = metadata
    spotCoord$SpotID <- paste0("X", round(spotCoord[, X] / grid.size),
                              "_Y", round(spotCoord[, Y] / grid.size))
    spotCoord <- spotCoord %>% group_by(SpotID) %>%
      summarize(X = median(X), Y = median(Y)) %>% as.data.frame
    rownames(spotCoord) = spotCoord$SpotID
  }else{
    if(!all(c(X, Y) %in% colnames(spotCoord))){
      missing_cols = setdiff(c(X, Y), colnames(spotCoord))
      stop("Required spotCoord columns missing: ", paste0(missing_cols, collapse = ", "),
           ". `spotCoord` must include the columns named by `X` and `Y`.")
    }
    spotCoord$X <- spotCoord[, X]
    spotCoord$Y <- spotCoord[, Y]
  }

  celltypes = table(metadata$CellType)
  celltypes = names(celltypes)[celltypes>k]
  metacell_list <- mclapply(celltypes, function(ct){
    tmpmeta <- metadata[metadata$CellType==ct, ]
    tmpgcm <- normdata[, metadata$CellType==ct, drop = FALSE]
    weights <- GetKnnWeights(scmeta = tmpmeta, spotCoord,
                             k = k, radius = radius,
                             min.cells.per.region = min.cells.per.region)
    if(is.null(weights)) return(NULL)
    metacell <- tmpgcm %*% weights
    rownames(metacell) <- rownames(normdata)
    colnames(metacell) <- paste0(colnames(weights), "..", ct)
    return(metacell)
  }, mc.cores = .n_workers(ncores, length(celltypes)))
  names(metacell_list) = celltypes
  metacell_list = metacell_list[lengths(metacell_list)>0]
  ncols = unlist(lapply(metacell_list, ncol))
  metacell_list = metacell_list[ncols>2]
  exclude = setdiff(unique(metadata$CellType), names(metacell_list))
  if(length(exclude)>0) message("Excluding cell types due to insufficient spatial metacells: ",
                                paste0(exclude, collapse = ", "), ".")
  metacell <- do.call(cbind, metacell_list)
  return(metacell)
}

GetKnnWeights <- function(scmeta, spotmeta,
                          k = 20, radius = 50,
                          X = "X", Y = "Y",
                          min.cells.per.region = 1){
  locs <- as.data.frame(scmeta[, c(X, Y)])
  colnames(locs) <- c("X", "Y")
  spot_locs = as.data.frame(spotmeta[, c(X, Y)])
  colnames(spot_locs) <- c("X", "Y")
  if(nrow(spot_locs)<3) return(NULL)

  ## sparse distance matrix
  if(k>nrow(locs)) k <- nrow(locs)-1
  knn <- RANN::nn2(data = as.matrix(locs), query = as.matrix(spot_locs), k = k)
  ## weights[cell, spot] = distance + 1, then drop neighbours beyond `radius`
  weights <- .knn_to_sparse(knn$nn.idx, knn$nn.dists + 1, nrow = nrow(locs), ncol = nrow(spot_locs))
  rownames(weights) <- rownames(locs)
  colnames(weights) <- rownames(spot_locs)
  weights@x[weights@x>(radius+1)] <- 0
  weights <- drop0(weights)
  ## Unweight
  weights@x <- rep(1, length(weights@x))
  weights <- weights[, Matrix::colSums(weights)>=min.cells.per.region, drop = FALSE]
  if(ncol(weights)<5) return(NULL)
  ## Normalize weights
  weights <- Matrix::t(Matrix::t(weights) / Matrix::colSums(weights))
  return(weights)
}

## The streamed path keys everything by cell type name (no column-name
## parsing), so any non-empty name works.
.can_stream_celltypes <- function(celltypes){
  if(isFALSE(getOption("SpatialEcoTyper.stream.celltypes", TRUE))) return(FALSE)
  cts <- unique(as.character(celltypes))
  cts <- cts[!is.na(cts)]
  length(cts) > 0 && !any(cts == "")
}

## Split "<spot>..<celltype>" metacell column names (GetSpatialMetacells()).
## Spot IDs ("X<int>_Y<int>") contain no dots, so the spot is everything before
## the first "..", and the cell type everything after it; cell type names may
## contain dots. (Versions <= 1.0.6 took the text after the *last* run of dots,
## which truncated names such as "T.cell" to "cell".) Identical to the old
## parsing for names without dots.
.sn_spot <- function(x) sub("\\.\\..*$", "", x)
.sn_celltype <- function(x) sub("^.*?\\.\\.", "", x, perl = TRUE)

## KNN weight matrices (cells x neighborhoods) for every cell type, in the
## order and with the exclusions used by GetSpatialMetacells().
.metacell_weight_list <- function(metadata, spotCoord, k = 20, radius = 50,
                                  min.cells.per.region = 1, ncores = 1){
  celltypes = table(metadata$CellType)
  celltypes = names(celltypes)[celltypes>k]
  wlist <- mclapply(celltypes, function(ct){
    GetKnnWeights(scmeta = metadata[metadata$CellType==ct, ], spotCoord,
                  k = k, radius = radius,
                  min.cells.per.region = min.cells.per.region)
  }, mc.cores = .n_workers(ncores, length(celltypes)))
  names(wlist) = celltypes
  wlist = wlist[lengths(wlist)>0]
  wlist = wlist[unlist(lapply(wlist, ncol))>2]
  exclude = setdiff(unique(metadata$CellType), names(wlist))
  if(length(exclude)>0) message("Excluding cell types due to insufficient spatial metacells: ",
                                paste0(exclude, collapse = ", "), ".")
  wlist
}

## Fail early (before PCA) when the fused network cannot be stored.
.check_snf_feasible <- function(n, LW){
  if(as.numeric(n)^2 > .Machine$integer.max){
    stop(sprintf(paste0("%d spatial neighborhoods give a fused network with %.3g entries, more than a sparse ",
                        "matrix can store (2^31 - 1). Increase `grid.size` or analyze the tissue in parts."),
                 n, as.numeric(n)^2), call. = FALSE)
  }
  ## Most memory-frugal SNF plan, or the Seurat steps on the fused network
  ## (ranking, ScaleData, RunPCA: ~10 networks), whichever needs more.
  stream_ok <- !isFALSE(getOption("SpatialEcoTyper.snf.stream", "auto"))
  snf <- .snf_need(n, LW, w = 1, spill = TRUE, lean = TRUE, stream = stream_ok)
  .check_memory(max(snf, .snf_coef$post * 8 * as.numeric(n)^2), sprintf("Similarity network fusion of %d spatial neighborhoods x %d cell types", n, LW),
                advice = paste0("Memory grows with the square of the number of spatial neighborhoods. ",
                                "Increase `grid.size` (fewer, larger neighborhoods), restrict the analysis with ",
                                "`filter.region.by.celltypes`, analyze tissue regions separately, ",
                                "or run on a machine with more memory."))
}
