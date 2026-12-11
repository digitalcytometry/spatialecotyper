#' Identify the most frequent category in a vector
#'
#' This function takes a vector as input and returns the most frequent
#' category or value. It works by converting the input into a table of
#' frequencies, sorting the frequencies in descending order, and returning
#' the most common value as a character string.
#'
#' @param x A vector of values (e.g., categorical or character data).
#'
#' @return A character string representing the most frequent value in the input vector.
#' @export
#'
mostFrequent <- function(x){ # compute the most frequent category
  ## Equivalent to sorting table(as.character(x)) by decreasing frequency with a
  ## stable sort and taking the first entry: ties resolve to the category that
  ## comes first in table() order. which.max() returns the first maximum.
  tab <- table(as.character(x))
  if(length(tab) == 0) return(character(0))
  names(tab)[which.max(tab)]
}

#' Transform a Sparse Matrix to Rank Space (Rank Non-zeros in Each Column)
#'
#' This function ranks the non-zero elements of a sparse matrix within each column.
#' The ranks are scaled by dividing them by the number of rows in the matrix,
#' resulting in ranks normalized between 0 and 1. The original zero values are left unchanged.
#'
#' @param sparseMat A sparse matrix
#'
#' @return A sparse matrix of the same dimensions as the input, where the non-zero elements
#'         are replaced by their ranks within each column, normalized by the number of rows.
#'
#' @import Matrix
#'
#' @examples
#' library(Matrix)
#' # Create a sample sparse matrix
#' sparseMat <- rsparsematrix(5, 5, density = 0.5)
#' # Apply the ranking function
#' rankedSparseMat <- rankSparse(sparseMat)
#' print(rankedSparseMat)
#'
#' @export
#'
rankSparse <- function(sparseMat){
  if(is(sparseMat, "dgeMatrix") && !anyNA(sparseMat@x)) return(.rank_dense_columns(sparseMat))
  if(!is(sparseMat, "sparseMatrix")) sparseMat <- as(sparseMat, "sparseMatrix")
  sparseMat = drop0(sparseMat)
  if(!is(sparseMat, "dgCMatrix") || any(is.na(sparseMat@x))){
    ## General case (e.g. symmetric or triangular storage): original code path.
    non_zero_indices <- which(sparseMat != 0, arr.ind = TRUE)
    non_zero_values <- sparseMat@x
    sparseMat@x <- ave(non_zero_values, non_zero_indices[, "col"], FUN = rank)
  }else{
    # Rank non-zero elements within each column. The stored entries of a
    # dgCMatrix are grouped by column, so each column is ranked in place
    # (same values and ties.method as ave(x, col, FUN = rank), without
    # materialising an nnz x 2 index matrix and split copies).
    p <- sparseMat@p
    x <- sparseMat@x
    for(j in which(diff(p) > 0)){
      ii <- (p[j] + 1L):p[j + 1L]
      x[ii] <- rank(x[ii])
    }
    sparseMat@x <- x
    rm(x)
  }
  sparseMat = sparseMat / nrow(sparseMat)
  return(sparseMat)
}

#' Generate a List of Colors
#'
#' This function generates a list of colors based on the specified number and palette type. It supports both categorical and continuous color palettes.
#'
#' @param n An integer specifying the number of colors required.
#' @param palette An integer specifying the color palette to use. For categorical palettes, valid values are 1 to 7, and for continuous palettes, valid values are 1 to 14.
#' @param categoric A logical value indicating whether to use categorical palettes (TRUE) or continuous palettes (FALSE). Default is TRUE.
#' @param exclude A character vector of colors to exclude from the generated list. Default is NULL.
#'
#' @return A vector of colors.
#'
#' @details
#' The function uses different sets of color palettes for categorical and continuous data. For categorical data, the function includes palettes such as kelly, cols25, polychrome, glasbey, alphabet2, and alphabet. For continuous data, the function includes palettes like viridis, parula, magma, coolwarm, warmcool, inferno, plasma, and several kovesi linear palettes.
#'
#' If the number of requested colors exceeds the available colors in the chosen palette, additional colors are sampled from a combined set of all available colors, ensuring the uniqueness of the generated colors.
#'
#' The function uses `setdiff` to exclude specified colors and ensures that no colors are repeated by setting a seed for reproducibility.
#'
#' @examples
#' # Generate 5 categorical colors using the first palette
#' getColors(5, palette = 1, categoric = TRUE)
#'
#' # Generate 10 continuous colors using the viridis palette
#' getColors(10, palette = 1, categoric = FALSE)
#'
#' @importFrom pals kelly cols25 polychrome glasbey alphabet2 alphabet
#' @importFrom pals brewer.set1 brewer.set2 brewer.dark2 viridis parula magma
#' @importFrom pals coolwarm warmcool inferno plasma
#' @importFrom pals kovesi.linear_bgy_10_95_c74 kovesi.linear_bgyw_15_100_c67
#' @importFrom pals kovesi.linear_blue_95_50_c20 kovesi.linear_bmw_5_95_c86
#' @importFrom pals kovesi.linear_bmy_10_95_c78 kovesi.linear_kry_5_95_c72
#' @export
#'
getColors <- function(n, palette = 1, categoric = TRUE, exclude = NULL){
  if(categoric){
    allcolors <- c(kelly()[c(3:6,2,7:22, 1)], cols25(), polychrome(), glasbey(), alphabet2(), alphabet())
    if(palette==1){
      colors <- kelly()[c(3:6,2,7:22, 1)]
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(1)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else if(palette==2){
      colors <- cols25()
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(2)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else if(palette==3){
      colors <- polychrome()
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(3)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else if(palette==4){
      colors <- brewer.set1(8)
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(4)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else if(palette==5){
      colors <- brewer.set2(8)
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(5)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else if(palette==6){
      colors <- brewer.dark2(8)
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(6)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else if(palette==7){
      colors <- brewer.dark2(12)
      colors <- setdiff(colors, exclude)
      if(n>length(colors)){
        set.seed(7)
        colors <- c(colors, sample(setdiff(allcolors, c(colors,exclude)), n-length(colors), replace = TRUE))
      }else colors <- colors[1:n]
    }else{
      colors <- allcolors
    }
    names(colors) <- NULL
    colors[1:n]
  }else{
    if(palette==1){
      viridis(n)
    }else if(palette==2){
      parula(n)
    }else if(palette==3){
      magma(n)
    }else if(palette==4){
      coolwarm(n)
    }else if(palette==5){
      warmcool(n)
    }else if(palette==6){
      inferno(n)
    }else if(palette==7){
      plasma(n)
    }else if(palette==8){
      kovesi.linear_bgy_10_95_c74(n)
    }else if(palette==9){
      kovesi.linear_bgyw_15_100_c67(n)
    }else if(palette==10){
      kovesi.linear_blue_95_50_c20(n)
    }else if(palette==11){
      kovesi.linear_bmw_5_95_c86(n)
    }else if(palette==12){
      kovesi.linear_bmy_10_95_c78(n)
    }else if(palette==13){
      kovesi.linear_kry_5_95_c72(n)
    }else if(palette==14){
      kovesi.linear_bgyw_15_100_c67(n)
    }else{
      stop("Palette not found. Please provide a valid palette name.")
    }
  }
}

## rankSparse() for a dense dgeMatrix (the fused SNF network): builds the
## column-ranked dgCMatrix directly, column by column, instead of converting
## to sparse, dropping zeros, ranking and dividing (several full copies).
## Same entries, same rank() calls and the same division, so the result is
## identical to the sparse code path.
.rank_dense_columns <- function(W){
  n <- W@Dim[1]; nc <- W@Dim[2]
  v <- W@x
  nnz_col <- vapply(seq_len(nc), function(j) sum(v[(j - 1) * n + seq_len(n)] != 0), 0L)
  p <- c(0L, cumsum(nnz_col))
  if(p[nc + 1] > .Machine$integer.max) stop("The fused network has more than 2^31 - 1 non-zero entries.")
  i <- integer(p[nc + 1]); x <- numeric(p[nc + 1])
  for(j in which(nnz_col > 0)){
    col <- v[(j - 1) * n + seq_len(n)]
    nz <- which(col != 0)
    ii <- (p[j] + 1L):p[j + 1L]
    i[ii] <- nz - 1L
    x[ii] <- rank(col[nz])
  }
  rm(v)
  out <- new("dgCMatrix", Dim = W@Dim, Dimnames = W@Dimnames, p = as.integer(p), i = i, x = x)
  out / n
}

## Drop-in replacement for NMF's 'connectivity' stopping criterion
## (NMF:::nmf.stop.connectivity). The original builds the n x n connectivity
## matrix outer(index, index, ==) of the cluster labels every `check.interval`
## iterations and counts how many consecutive checks it stays unchanged. Two
## connectivity matrices are equal exactly when the two labelings induce the
## same partition, which is checked here in O(n) without forming the matrix,
## so the stopping iteration (and the fit) is unchanged. Labels that the
## original could not handle cleanly (NA, or columns without a maximum) are
## passed to the original matrix computation, so behaviour there is unchanged
## too. A fresh closure is needed for every nmf() call.
.nmf_stop_connectivity <- function(){
  old <- NULL
  inc <- 0
  function(object, i, y, x, stopconv = 40, check.interval = 10, ...){
    if(i == 0L){
      old <<- NULL
      inc <<- 0
      return(FALSE)
    }
    if(i %% check.interval != 0) return(FALSE)
    h <- coef(x, all = FALSE)
    ## max.col(ties = "first") returns the first maximum like which.max();
    ## only used when there are no NAs, which which.max() would skip
    index <- if(nrow(h) > 0L && !anyNA(h)) max.col(t(h), ties.method = "first") else
      apply(h, 2, function(x) which.max(x))
    same <- if(is.integer(index) && !anyNA(index) && (is.null(old) || is.integer(old))){
      if(is.null(old)) length(index) == 0L else .same_partition(index, old)
    }else{
      ## reference computation
      cons <- outer(index, index, function(x, y) ifelse(x == y, 1, 0))
      consold <- if(is.null(old)) matrix(0, length(index), length(index)) else
        outer(old, old, function(x, y) ifelse(x == y, 1, 0))
      !any(cons != consold)
    }
    if(same) inc <<- inc + 1 else { old <<- index; inc <<- 0 }
    if(inc > stopconv) return(TRUE)
    FALSE
  }
}

## TRUE when integer labelings a and b (same length, no NA) define the same
## partition, i.e. (a[i] == a[j]) == (b[i] == b[j]) for all i, j.
.same_partition <- function(a, b){
  if(length(a) != length(b)) return(FALSE)
  if(length(a) == 0L) return(TRUE)
  ka <- length(unique(a)); kb <- length(unique(b))
  if(ka != kb) return(FALSE)
  pair <- (as.numeric(a) - min(a)) * (as.numeric(max(b)) - min(b) + 1) + (b - min(b))
  length(unique(pair)) == ka
}
