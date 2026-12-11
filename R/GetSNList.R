#' Construct Similarity Network
#'
#' This function generates a similarity network (SN) for a given embeddings.
#' Specifically, the function computes K-nearest neighbor (KNN) graphs based
#' on the provided embedding.
#'
#' @param emb A matrix contains the embedding, with rows correspond to principal
#' components (PCs) or features, and columns correspond to spatial neighborhoods.
#' @param k An integer specifying the number of nearest neighbors to consider when constructing the KNN graph.
#' Default is 50.
#'
#' @return A matrix for the similarity network (SN). The rows and columns represent spatial neighborhood,
#' and the values represent inverted distance.
#'
#' @details
#' The function computes a KNN graph using the input embedding and inverts the resulting
#' distances to similarity scores.
#'
#' @importFrom RANN nn2
#' @importFrom Matrix Matrix drop0
#' @importFrom parallel mclapply
#'

getSN <- function(emb, k = 50){
  tmpK = min(k, ncol(emb)-1)
  knn = RANN::nn2(data = t(emb), query = t(emb), k = tmpK)
  ## W[neighbor, query] = distance + 1, built directly in compressed form
  ## (the previous element-wise assignment into a sparse matrix was O(nnz^2)).
  W = .knn_to_sparse(knn$nn.idx, knn$nn.dists + 1, nrow = ncol(emb), ncol = ncol(emb))
  rownames(W) = colnames(emb)
  colnames(W) = colnames(emb)
  W = drop0(W)
  W@x = 1 / (W@x+1)
  return(W)
}

## Sparse matrix M with M[idx[q, r], q] = val[q, r] for every query q and
## neighbour rank r, skipping missing neighbours (index 0) and NA/Inf values.
## If a (row, column) pair occurs twice the last one wins, which matches the
## semantics of the element-wise assignment used previously.
.knn_to_sparse <- function(idx, val, nrow, ncol){
  q <- rep.int(seq_len(nrow(idx)), ncol(idx))
  i <- as.vector(idx)
  x <- as.vector(val)
  ok <- i > 0 & !(is.na(x) | is.infinite(x))
  i <- i[ok]; q <- q[ok]; x <- x[ok]
  key <- (as.numeric(q) - 1) * nrow + i
  if(anyDuplicated(key)){
    keep <- !duplicated(key, fromLast = TRUE)
    i <- i[keep]; q <- q[keep]; x <- x[keep]
  }
  Matrix::sparseMatrix(i = i, j = q, x = x, dims = c(nrow, ncol))
}


#' Construct Cell-Type-Specific Similarity Network
#'
#' This function generates a list of similarity networks (SNs) for a given list of embeddings.
#' The embeddings represent spatial neighborhoods, and the function computes K-nearest neighbor (KNN)
#' graphs based on the provided embeddings to create similarity matrices.
#'
#' @param emb_list A list of matrices where each matrix contains the embeddings for a single sample.
#' The rows correspond to different principal components (PCs) or features, and columns correspond to spatial regions or cells.
#' @param npcs An integer specifying the number of principal components or features to use from each embedding matrix.
#' Default is 20.
#' @param k An integer specifying the number of nearest neighbors to consider when constructing the KNN graph.
#' Default is 50.
#' @param min.cts.per.region An integer specifying the minimum number of distinct cell types that must be present
#' in each spatial region for it to be retained in the analysis. Default is 1.
#' @param ncores An integer specifying the number of cores to use for parallel computation. Default is 1.
#'
#' @return A list of sparse matrices where each matrix represents a similarity network (SN) for a sample.
#' The rows and columns of each matrix correspond to spatial regions, and the values represent similarity scores.
#'
#' @details
#' This function first trims the input embeddings to retain only the top `npcs` principal components or features.
#' It then filters out spatial regions that do not meet the minimum cell type threshold.
#' For each sample, the function computes a KNN graph using the trimmed embeddings and converts the resulting
#' distances to similarity scores. Missing spatial regions are filled with zeros to ensure all samples have the same regions.
#'
#' @importFrom RANN nn2
#' @importFrom Matrix Matrix drop0
#' @importFrom parallel mclapply
#'

GetSNList <- function(emb_list,
                      npcs = 20,
                      k = 50,
                      min.cts.per.region = 1,
                      ncores = 1){
  emb_list <- lapply(emb_list, function(x){
    x[1:min(npcs, nrow(x)), , drop=FALSE]
  })
  nspots <- table(unlist(lapply(emb_list, colnames)))
  if(sum(nspots<min.cts.per.region)>0){
    message("Removing ", sum(nspots<min.cts.per.region),
            " spatial neighborhoods with fewer than ",
            min.cts.per.region, " distinct cell types.")
    nspots <- names(nspots)[nspots>=min.cts.per.region]
    emb_list <- lapply(emb_list, function(x){
      x[, colnames(x) %in% nspots, drop = FALSE]
    })
  }
  snlist <- mclapply(emb_list, function(emb){
    getSN(emb, k = k)
  }, mc.cores = .n_workers(ncores, length(emb_list)))
  snlist = fillspots(snlist)
  return(snlist)
}

#' Handle Missing Values
#'
#' This function fills missing spatial regions in similarity network matrices with zeros.
#' It ensures that all matrices in the list have the same set of spatial regions.
#'
#' @param snlist A list of similarity network matrices where the rows and columns correspond to spatial regions.
#'
#' @return A list of similarity network matrices with missing spatial regions filled in with zero values.
#'
#' @details
#' The function first identifies all unique spatial regions across the input list of matrices.
#' It then ensures that each matrix has the same set of regions by adding missing regions
#' with zero similarity values. This step is crucial for downstream analyses that require consistent
#' dimensions across samples.
#'
fillspots <- function(snlist){
  ### consider missing cell types as 0
  spots <- unique(unlist(lapply(snlist, colnames)))
  lapply(snlist, function(x){
    if(is(x, "sparseMatrix") && !is.null(rownames(x)) && !is.null(colnames(x)) &&
       !anyDuplicated(rownames(x)) && !anyDuplicated(colnames(x))){
      ## Re-index the stored entries instead of binding dense zero blocks
      ## (which allocated an n x n_missing dense matrix per cell type).
      ri <- match(rownames(x), spots)
      ci <- match(colnames(x), spots)
    }else ri <- NA
    if(!anyNA(ri) && !anyNA(ci) && setequal(rownames(x), colnames(x))){
      xt <- as(as(x, "generalMatrix"), "TsparseMatrix")
      return(Matrix::sparseMatrix(i = ri[xt@i + 1L], j = ci[xt@j + 1L], x = as.numeric(xt@x),
                                  dims = c(length(spots), length(spots)),
                                  dimnames = list(spots, spots)))
    }
    miss = setdiff(spots, colnames(x))
    if(length(miss)>0){
      tmp = matrix(0, nrow = nrow(x), ncol = length(miss))
      colnames(tmp) = miss
      x = cbind(x, tmp)
      tmp = matrix(0, nrow = length(miss), ncol = ncol(x))
      rownames(tmp) = miss
      x = rbind(x, tmp)
      x
    }
    x[match(spots, rownames(x)), match(spots, colnames(x)), drop = FALSE]
  })
}
