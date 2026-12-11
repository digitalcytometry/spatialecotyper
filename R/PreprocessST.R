#' Preprocess Spatial Transcriptomics Data
#'
#' This function preprocesses single-cell spatial transcriptomics data by filtering
#' out low-quality genes and cells based on specified thresholds. It ensures that
#' only genes expressed in a minimum number of cells and cells expressing a minimum
#' number of features are retained. Additionally, it reformats the metadata to include
#' spatial coordinates (X and Y).
#'
#' @param expdat A matrix or data frame representing the gene expression data,
#' where rows correspond to genes and columns correspond to cells.
#' @param metadata A data frame containing metadata associated with each cell.
#' Must include spatial coordinates (e.g., X and Y) as well as other cell-specific
#' annotations. The row names of the `metadata` must match the column names of the `expdat`.
#' @param min.cells An integer specifying the minimum number of cells in which a
#' gene must be expressed to be retained (default is 3).
#' @param min.features An integer specifying the minimum number of features (genes)
#' a cell must express to be retained (default is 5).
#' @param X A string specifying the column name in the metadata data frame that
#' represents the X spatial coordinate (default is "X").
#' @param Y A string specifying the column name in the metadata data frame that
#' represents the Y spatial coordinate (default is "Y").
#'
#' @return A list containing two elements:
#' \describe{
#'   \item{expdat}{A filtered (sparse) matrix of gene expression data}
#'   \item{metadata}{A filtered data frame of metadata, aligned with the filtered gene expression data, including reformatted spatial coordinates.}
#' }
#'
#' @examples
#' library(SpatialEcoTyper)
#' library(data.table)
#'
#' scdata <- fread("https://spatialecotyper.stanford.edu/inc/inc.public.vignettes.php?file=Melanoma1_subset_counts.tsv.gz",
#'                 sep = "\t",header = TRUE, data.table = FALSE)
#' rownames(scdata) <- scdata[, 1]
#' scdata <- as.matrix(scdata[, -1])
#' scmeta <- read.table("https://spatialecotyper.stanford.edu/inc/inc.public.vignettes.php?file=Melanoma1_subset_scmeta.tsv",
#'                      sep = "\t", header = TRUE, row.names = 1)
#' processed <- PreprocessST(expdat = scdata, scmeta, X = "X", Y = "Y",
#'                           min.cells = 3, min.features = 5)
#' head(processed$metadata)
#' head(processed$expdat)
#'
#' @export
#'
PreprocessST <- function(expdat, metadata,
                         min.cells = 3,
                         min.features = 5,
                         X = "X", Y = "Y"){
  metadata <- as.data.frame(metadata)
  metadata <- metadata[match(colnames(expdat), rownames(metadata)), ]
  ## Each count is computed once (it used to be computed twice); for a dense
  ## matrix it is accumulated over column blocks instead of forming the
  ## logical matrix expdat > 0. The counts and filters are unchanged.
  dense <- is.matrix(expdat) && !anyNA(expdat)
  rcnt <- if(dense) .count_positive(expdat, "rows") else rowSums(expdat>0)
  tmp <- sum(rcnt<min.cells)
  if(tmp>0) message(Sys.time(), " Remove ", tmp, " genes expressed in fewer than ", min.cells, " cells")
  expdat <- expdat[rcnt>=min.cells, , drop = FALSE]
  ccnt <- if(dense) .count_positive(expdat, "cols") else colSums(expdat>0)
  tmp <- sum(ccnt<min.features)
  if(tmp>0) message(Sys.time(), " Remove ", tmp, " cells with fewer than ", min.features, " features")
  expdat <- expdat[, ccnt>=min.features, drop = FALSE]

  if(ncol(expdat)>5000) expdat <- as(expdat, "sparseMatrix")
  metadata$X <- metadata[, X]
  metadata$Y <- metadata[, Y]
  metadata <- metadata[match(colnames(expdat), rownames(metadata)), ]
  return(list(expdat = expdat, metadata = metadata))
}


## Number of positive entries per row or per column of a numeric matrix
## without NAs (= rowSums(x > 0) / colSums(x > 0)), over column blocks of
## <= ~2^24 entries.
.count_positive <- function(x, margin = c("rows", "cols")){
  margin <- match.arg(margin)
  block <- max(1L, floor(2^24 / max(1L, nrow(x))))
  cb <- split(seq_len(ncol(x)), ceiling(seq_len(ncol(x)) / block))
  if(margin == "rows"){
    cnt <- numeric(nrow(x))
    for(b in cb) cnt <- cnt + rowSums(x[, b, drop = FALSE] > 0)
    return(cnt)
  }
  cnt <- numeric(ncol(x))
  for(b in cb) cnt[b] <- colSums(x[, b, drop = FALSE] > 0)
  cnt
}
