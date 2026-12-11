#' Enhanced Similarity Network Fusion
#'
#' Similarity Network Fusion (SNF) integrates multiple views (similarity matrices) to
#' construct an overall status matrix. This function is adopted from the SNFtool
#' (https://github.com/maxconway/SNFtool/) and has been enhanced for unsupervised analysis of spatial ecosystem.
#' The new function supports sparse matrix and missing data in the input matrices.
#'
#' @param Wall List of similarity matrices. Each element of the list is a square,
#' symmetric matrix that shows affinities of the data points from a certain view.
#' @param K Number of neighbors in K-nearest neighbors part of the algorithm.
#' @param t Number of iterations for the diffusion process.
#' @param minibatch Integer specifying the number of columns to process in each minibatch.
#' Default is 5000. This option splits the matrix into smaller chunks (minibatch),
#' thus reducing memory usage. Only used by the sparse diffusion mode (see Details).
#' @param ncores Integer specifying the number of CPU cores to use for parallel processing.
#' The effective number of workers is also limited by the number of views, the
#' number of detected cores and the memory budget (see \link{SpatialEcoTyper-resources}).
#' @param verbose Boolean specifying whether to show the progress messages.
#' @return A fused matrix (a dense \code{dgeMatrix}, as in previous versions).
#'
#' @details
#' After one or two diffusion iterations the fused networks are (almost) fully
#' dense. By default the diffusion is therefore carried out on dense matrices
#' (sparse x dense products), which is much faster and needs less memory than
#' storing dense data in sparse format. The arithmetic is performed in the same
#' order as the sparse implementation, so the result is identical. Before the
#' diffusion starts, the memory requirement is estimated and the number of
#' parallel workers is reduced, intermediate networks are spilled to disk, or an
#' informative error is raised when the job does not fit in the memory budget.
#' See \link{SpatialEcoTyper-resources} for the options that control this.
#'
#' @import Matrix
#' @export
#'
SNF2 <- function(Wall, K = 10, t = 10,
                 minibatch = 5000, ncores = 4,
                 verbose = FALSE){ #
  if(length(Wall) < 2) stop(">=2 similarity matrices are required.")
  require("Matrix")
  # Similarity Network Fusion takes multiple views of a network (Wall) and
  # fuses them together to create a overall affinity matrix.
  #
  # Args:
  #   Wall: List of matrices, each element is a square symmetric affinity
  #       matrix.
  #   K: Number of neighbors used in the K-nearest neighbours step
  #   t: Number of iterations for the diffusion process
  #
  # Returns:
  #   W: Unified similarity graph of all data types in Wall.

  check_wall_names <- function(Wall){
    name_match <- function(names_A, names_B){
      return(identical(dimnames(names_A), dimnames(names_B)))
    }

    return(all(unlist(lapply(Wall, FUN=name_match, Wall[[1]]))))
  }

  #Check if Wall names are consistant across all matrices in Wall
  wall.name.check <- check_wall_names(Wall)
  wall.names <- dimnames(Wall[[1]])
  if(!wall.name.check){
    warning("Dim names are not consistent across all matrices in Wall. Returned matrix will have no dim names.")
  }

  LW <- length(Wall)
  if(LW < 2) stop(">=2 similarity matrices are required.")
  n <- nrow(Wall[[1]])
  wk <- .n_workers(ncores, LW)

  #Normalize different networks to avoid scale problems.
  if(verbose) message(Sys.time(), " Normalize networks ...")
  Wall <- mclapply(Wall, .snf_normalize, mc.cores = wk)

  ### Calculate the local transition matrix.
  if(verbose) message(Sys.time(), " Calculate the local transition matrix ...")
  newW <- lapply(Wall, function(X){ (.dominateset(X, K, ncores)) })
  newW <- mclapply(newW, .snf_normalize, mc.cores = wk)

  plan <- .snf_plan(n = n, LW = LW, ncores = ncores, t = t)
  if(verbose) message(Sys.time(), " Perform the diffusion (", plan$label, ") ...")

  if(plan$mode == "sparse"){
    W <- .snf_diffuse_sparse(Wall, newW, t = t, minibatch = minibatch,
                             ncores = plan$workers, verbose = verbose)
  }else if(isTRUE(plan$stream)){
    W <- .snf_diffuse_stream(Wall, newW, t = t, verbose = verbose)
  }else{
    W <- .snf_diffuse_dense(Wall, newW, t = t, workers = plan$workers,
                            spill = plan$spill, lean = isTRUE(plan$lean), verbose = verbose)
  }
  rownames(W) = wall.names[[1]]
  colnames(W) = wall.names[[2]]
  return(W)
}

## Normalisation of an affinity matrix (unchanged from the original SNF2).
.snf_normalize <- function(X){
  if(is(X, "sparseMatrix")){
    row.sum.mdiag <- Matrix::rowSums(X) - diag(X)
  }else{
    row.sum.mdiag <- rowSums(X) - diag(X)
  }
  #If rowSumx(X) == diag(X), set row.sum.mdiag to 1 to avoid div by zero
  row.sum.mdiag[row.sum.mdiag == 0] <- 1
  X <- X / (2*(row.sum.mdiag))
  diag(X) <- 0.5
  if(is(X, "sparseMatrix")){
    X <- (X + Matrix::t(X))/2
  }else{
    X <- (X + t(X))/2
  }
  return(X)
}

## Choose the diffusion variant and number of workers so that the estimated
## peak memory stays within the budget. All variants give identical results.
## Coefficients (units of one dense network, m = 8 n^2 bytes) were measured
## with gc() "max used" (benchmarks/bench_snf2.R) and rounded up:
##   in memory     (2L + 1) m + 10 m per worker     (two generations in RAM)
##   spill         (L + 1) m  + 10 m per worker     (next generation on disk)
##   spill, lean   (L + 1) m  +  6 m per worker     (gc() inside each update)
##   stream        4 m, serial                      (all networks on disk;
##                 each update reads the L - 1 other networks block by block)
## Measured at n = 4000, L = 9: 28.3 m, 20.3 m, 15.3 m, stream 4.0 m (incl. the result).
## Preference: in memory > spill > spill, lean > stream; first within the memory
## currently available (soft budget), then serially within 90% of physical
## RAM (hard budget); otherwise stop with advice. Variants that write to disk
## are skipped when the temporary directory lacks the space.
## `post`: R-heap peak of the steps after SNF in SpatialEcoTyper() (rankSparse,
## CreateSeuratObject, ScaleData, RunPCA on the n x n network); measured 9.8 m
## for the whole pipeline at n = 9025 (100,000 cells) with streamed SNF.
.snf_coef <- list(per_worker = 10, per_worker_lean = 8, per_worker_lean_spill = 6, stream = 4, post = 10)
.snf_need <- function(n, LW, w, spill, lean, stream = FALSE){
  m <- 8 * as.numeric(n)^2
  if(stream) return(.snf_coef$stream * m)
  gen <- if(spill) LW + 1 else 2 * LW + 1
  pw <- if(!lean) .snf_coef$per_worker else if(spill) .snf_coef$per_worker_lean_spill else .snf_coef$per_worker_lean
  (gen + w * pw) * m
}
## Temporary disk space of a variant (bytes).
.snf_disk <- function(n, LW, spill, stream = FALSE){
  m <- 8 * as.numeric(n)^2
  if(stream) 2 * LW * m else if(spill) LW * m else 0
}
.snf_plan <- function(n, LW, ncores, t){
  mode <- match.arg(getOption("SpatialEcoTyper.snf.mode", "auto"), c("auto", "dense", "sparse"))
  if(mode == "sparse" || t < 1){
    return(list(mode = "sparse", workers = .n_workers(ncores, LW), spill = FALSE, lean = FALSE,
                stream = FALSE, label = "sparse"))
  }
  opt <- function(name){
    v <- getOption(name, "auto")
    if(isTRUE(v)) c(TRUE) else if(isFALSE(v)) c(FALSE) else c(FALSE, TRUE)
  }
  spills <- opt("SpatialEcoTyper.snf.spill")
  leans <- opt("SpatialEcoTyper.snf.lean")
  streams <- opt("SpatialEcoTyper.snf.stream")
  cand <- expand.grid(lean = leans, spill = spills)[, c("spill", "lean")]   # preference order
  ## Lean evaluation saves little without spilling; only use it there unless requested.
  if(length(leans) > 1) cand <- cand[cand$spill | !cand$lean, , drop = FALSE]
  cand$stream <- FALSE
  if(identical(streams, TRUE)) cand <- cand[0, ]
  if(TRUE %in% streams) cand <- rbind(cand, data.frame(spill = TRUE, lean = TRUE, stream = TRUE))
  tmpdir <- getOption("SpatialEcoTyper.tmpdir", tempdir())
  disk <- .free_disk(tmpdir)
  fits_disk <- function(k) is.na(disk) || .snf_disk(n, LW, cand$spill[k], cand$stream[k]) <= disk
  ok_disk <- vapply(seq_len(nrow(cand)), fits_disk, TRUE)
  if(!any(ok_disk)){
    stop(sprintf(paste0("Similarity network fusion of %d spatial neighborhoods x %d cell types needs %s of ",
                        "temporary disk space in '%s' (%s free). Set options(SpatialEcoTyper.tmpdir = ",
                        "'<directory on a larger disk>')."), n, LW,
                 .format_bytes(min(vapply(seq_len(nrow(cand)), function(k)
                   .snf_disk(n, LW, cand$spill[k], cand$stream[k]), 0))), tmpdir, .format_bytes(disk)),
         call. = FALSE)
  }
  cand <- cand[ok_disk, , drop = FALSE]
  need_k <- function(k, w) .snf_need(n, LW, w, cand$spill[k], cand$lean[k], cand$stream[k])
  budget <- .memory_budget()
  hard <- .memory_budget("hard")
  wmax <- .n_workers(ncores, LW)
  pick <- NULL
  for(k in seq_len(nrow(cand))){
    w <- if(cand$stream[k]) 1L else wmax
    if(!is.na(budget)) while(w >= 1 && need_k(k, w) > budget) w <- w - 1
    if(w >= 1){ pick <- c(as.list(cand[k, ]), workers = w); break }
  }
  if(is.null(pick)){
    ## Not within the memory currently available: run serially in the most
    ## frugal variant if it fits in physical RAM (other data may be paged out).
    last <- nrow(cand)
    pick <- c(as.list(cand[last, ]), workers = 1L)
    .check_memory(need_k(last, 1), sprintf("Similarity network fusion of %d spatial neighborhoods x %d cell types", n, LW),
                  advice = paste0("Memory grows with the square of the number of spatial neighborhoods. ",
                                  "Increase `grid.size` (fewer, larger neighborhoods), restrict the analysis with ",
                                  "`filter.region.by.celltypes`, analyze tissue regions separately, ",
                                  "or run on a machine with more memory."),
                  budget = hard)
  }
  w <- pick$workers
  need <- .snf_need(n, LW, w, pick$spill, pick$lean, pick$stream)
  label <- sprintf("dense, %d worker%s%s; est. peak %s (available %s)%s",
                   w, ifelse(w > 1, "s", ""),
                   if(pick$stream) ", streamed from disk" else paste0(ifelse(pick$spill, ", spill to disk", ""),
                                                                     ifelse(pick$lean, ", lean", "")),
                   .format_bytes(need), .format_bytes(budget),
                   if(pick$spill || pick$stream) sprintf("; temp disk %s in %s",
                     .format_bytes(.snf_disk(n, LW, pick$spill, pick$stream)), tmpdir) else "")
  .resource_message("SNF2: n = ", n, ", views = ", LW, "; ", label)
  list(mode = "dense", workers = as.integer(w), spill = isTRUE(pick$spill), lean = isTRUE(pick$lean),
       stream = isTRUE(pick$stream), label = label)
}

## Original sparse diffusion (kept as a fallback).
.snf_diffuse_sparse <- function(Wall, newW, t, minibatch, ncores, verbose){
  LW <- length(Wall)
  for (i in 1:t){
    if(verbose) message("\t", Sys.time(), " Iteration: ", i)
    Wall <- mclapply(1:LW, function(j){
      sumWJ <- Reduce("+", Wall[-j]) / (LW-1)
      x <- matrixMultiply(newW[[j]], sumWJ, minibatch = minibatch)
      x <- matrixMultiply(x, Matrix::t(newW[[j]]), minibatch = minibatch)
      .snf_normalize(x)
    }, mc.cores = ncores)
  }

  LW <- Reduce("+", mclapply(Wall, function(x) { x>0 }, mc.cores = ncores))
  LW <- as(LW, "sparseMatrix")

  Wall <- Reduce("+", Wall) / LW
  Wall@x[is.infinite(Wall@x)] <- 0
  Wall@x[is.nan(Wall@x)] <- 0
  Wall
}

## Dense diffusion. Every arithmetic operation is the one performed by the
## sparse implementation, in the same order, so results are bit-identical; only
## the storage differs (no structural zeros once the networks are dense).
.snf_diffuse_dense <- function(Wall, newW, t, workers, spill, verbose, lean = FALSE){
  LW <- length(Wall)
  n <- nrow(Wall[[1]])
  newWt <- lapply(newW, Matrix::t)
  Wall <- lapply(Wall, function(x){ x <- as.matrix(x); dimnames(x) <- NULL; x })
  files <- NULL
  if(spill){
    tmpdir <- getOption("SpatialEcoTyper.tmpdir", tempdir())
    dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)
    files <- vapply(seq_len(LW), function(j) tempfile(paste0("SNF2_view", j, "_"), tmpdir = tmpdir, fileext = ".bin"), "")
    on.exit(unlink(files), add = TRUE)
  }
  update_view <- function(j){
    if(lean){
      ## Same left-to-right sum as Reduce("+", Wall[-j]), collecting each
      ## discarded partial sum before the next one is allocated.
      idx <- seq_len(LW)[-j]
      sumWJ <- Wall[[idx[1]]]
      for(k in idx[-1]){ sumWJ <- sumWJ + Wall[[k]]; invisible(gc(FALSE)) }
      sumWJ <- sumWJ / (LW-1)
    }else{
      sumWJ <- Reduce("+", Wall[-j]) / (LW-1)
    }
    x <- newW[[j]] %*% sumWJ
    rm(sumWJ)
    x <- x %*% newWt[[j]]
    x <- as.matrix(x)
    dimnames(x) <- NULL
    if(lean) invisible(gc(FALSE))
    x <- .snf_normalize(x)
    if(spill){
      con <- file(files[j], "wb"); on.exit(close(con))
      writeBin(as.vector(x), con)
      return(TRUE)
    }
    x
  }
  for (i in 1:t){
    if(verbose) message("\t", Sys.time(), " Iteration: ", i)
    if(workers > 1){
      res <- mclapply(seq_len(LW), update_view, mc.cores = workers, mc.preschedule = FALSE)
    }else{
      res <- lapply(seq_len(LW), update_view)
    }
    bad <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"), TRUE)
    if(any(bad)){
      stop("SNF2: ", sum(bad), " parallel worker(s) failed (often because the operating system ran out of memory). ",
           "Reduce `ncores`, set options(SpatialEcoTyper.snf.spill = TRUE), or lower ",
           "options(SpatialEcoTyper.max.memory). First error: ",
           paste(utils::head(unlist(lapply(res[bad], function(r) if(is.null(r)) "no result" else as.character(r))), 1)),
           call. = FALSE)
    }
    if(spill){
      rm(res); Wall <- NULL; invisible(gc(verbose = FALSE))
      Wall <- lapply(files, function(f){
        con <- file(f, "rb"); on.exit(close(con))
        x <- readBin(con, "double", n = as.numeric(n) * n)
        dim(x) <- c(n, n)
        x
      })
    }else{
      Wall <- res; rm(res)
    }
  }
  ## Average over views in which a pair is connected (same as the sparse code:
  ## Reduce("+", Wall) / Reduce("+", Wall > 0), with 0/0 and x/0 set to 0).
  tot <- Wall[[1]]
  cnt <- Wall[[1]] > 0
  Wall[1] <- list(NULL)
  for(j in 2:LW){
    tot <- tot + Wall[[j]]
    cnt <- cnt + (Wall[[j]] > 0)
    Wall[j] <- list(NULL)
  }
  rm(Wall)
  tot <- tot / cnt
  rm(cnt)
  tot[is.infinite(tot)] <- 0
  tot[is.nan(tot)] <- 0
  dim(tot) <- NULL                                   # in place, avoids a copy
  new("dgeMatrix", Dim = c(as.integer(n), as.integer(n)), Dimnames = list(NULL, NULL), x = tot)
}

## Streamed dense diffusion: every network lives on disk; RAM holds only the
## sum of the other views and the network being updated (~2-3 networks,
## independent of the number of views). All operations are those of the
## in-memory implementation, in the same order, applied to column/row blocks
## (element-wise identical), so the result is bit-identical; the cost is disk
## I/O: each view update reads the L - 1 other networks.
.snf_diffuse_stream <- function(Wall, newW, t, verbose, block = NULL){
  LW <- length(Wall)
  n <- nrow(Wall[[1]])
  nn <- as.numeric(n) * n
  ## column blocks of <= 1/16 of a network and <= 128 MB
  if(is.null(block)) block <- max(1L, min(ceiling(n / 16), floor(2^24 / n)))
  cols <- split(seq_len(n), ceiling(seq_len(n) / block))
  newWt <- lapply(newW, Matrix::t)
  tmpdir <- getOption("SpatialEcoTyper.tmpdir", tempdir())
  dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)
  mk <- function(tag) vapply(seq_len(LW), function(j)
    tempfile(paste0("SNF2_", tag, j, "_"), tmpdir = tmpdir, fileext = ".bin"), "")
  cur <- mk("a"); nxt <- mk("b")
  on.exit(unlink(c(cur, nxt)), add = TRUE)
  ## column-block writer / readers on column-major binary files
  write_cols <- function(f, fill){
    con <- file(f, "wb"); on.exit(close(con))
    for(B in cols) writeBin(as.vector(fill(B)), con)
  }
  open_all <- function(fs) lapply(fs, function(f) file(f, "rb"))
  read_block <- function(con, B) {
    x <- readBin(con, "double", n = as.numeric(n) * length(B))
    if(length(x) != as.numeric(n) * length(B)) stop("SNF2: truncated temporary file (disk full?)", call. = FALSE)
    dim(x) <- c(n, length(B)); x
  }
  ## generation 0
  for(j in seq_len(LW)){
    x <- as.matrix(Wall[[j]]); dimnames(x) <- NULL
    write_cols(cur[j], function(B) x[, B, drop = FALSE])
    Wall[j] <- list(NULL); rm(x)
  }
  rm(Wall); invisible(gc(FALSE))
  for(i in seq_len(t)){
    if(verbose) message("\t", Sys.time(), " Iteration: ", i)
    for(j in seq_len(LW)){
      ## sumWJ = Reduce("+", Wall[-j]) / (LW - 1), one column block at a time
      others <- seq_len(LW)[-j]
      cons <- open_all(cur[others])
      sumWJ <- matrix(0, n, n)
      for(B in cols){
        acc <- read_block(cons[[1]], B)
        for(k in seq_along(others)[-1]) acc <- acc + read_block(cons[[k]], B)
        sumWJ[, B] <- acc / (LW - 1)
      }
      lapply(cons, close); rm(acc)
      ## x = P_j %*% sumWJ %*% t(P_j), one row block at a time
      y <- matrix(0, n, n)
      for(B in cols) y[B, ] <- as.matrix((newW[[j]][B, , drop = FALSE] %*% sumWJ) %*% newWt[[j]])
      rm(sumWJ); invisible(gc(FALSE))
      ## .snf_normalize(), block-wise
      rs <- rowSums(y) - diag(y)
      rs[rs == 0] <- 1
      d2 <- 2 * rs
      for(B in cols) y[, B] <- y[, B] / d2
      diag(y) <- 0.5
      write_cols(nxt[j], function(B) (y[, B] + t(y[B, , drop = FALSE])) / 2)
      rm(y); invisible(gc(FALSE))
    }
    tmp <- cur; cur <- nxt; nxt <- tmp
  }
  ## Average over views in which a pair is connected (as .snf_diffuse_dense)
  cons <- open_all(cur)
  on.exit(lapply(cons, function(cn) try(close(cn), silent = TRUE)), add = TRUE)
  tot <- matrix(0, n, n)
  for(B in cols){
    w <- read_block(cons[[1]], B)
    tb <- w; cb <- w > 0
    for(k in seq_len(LW)[-1]){
      w <- read_block(cons[[k]], B)
      tb <- tb + w
      cb <- cb + (w > 0)
    }
    tb <- tb / cb
    tb[is.infinite(tb)] <- 0
    tb[is.nan(tb)] <- 0
    tot[, B] <- tb
  }
  rm(w, tb, cb)
  dim(tot) <- NULL
  new("dgeMatrix", Dim = c(as.integer(n), as.integer(n)), Dimnames = list(NULL, NULL), x = tot)
}

## Keep the KK largest entries of every row (ties: the entry in the right-most
## column wins), as in the original implementation, which zeroed the first
## (n - KK) elements of the stable ascending sort of each (dense) row. This
## vectorised version only looks at the stored non-zero entries and never
## materialises a dense n x n matrix.
.dominateset <- function(xx, KK=20, ncores = 8){
  require("Matrix")
  n <- nrow(xx)
  if(n <= KK) return(.dominateset_legacy(xx, KK, ncores))
  cn <- colnames(xx)
  Xt <- as(as(Matrix::t(xx), "CsparseMatrix"), "generalMatrix")   # column i = row i of xx
  if(!is(Xt, "dgCMatrix")) Xt <- as(Xt, "dMatrix")
  Xt <- drop0(Xt)
  len <- diff(Xt@p)
  row <- rep.int(seq_len(n), len)
  ord <- order(row, Xt@x, Xt@i, decreasing = c(FALSE, TRUE, TRUE), method = "radix")
  keep <- ord[sequence(len) <= KK]
  sparseMatrix(i = row[keep], j = Xt@i[keep] + 1L, x = Xt@x[keep],
               dims = c(n, ncol(xx)), dimnames = list(NULL, cn))
}

## Original implementation (used only for tiny inputs where n <= KK).
.dominateset_legacy <- function(xx, KK=20, ncores = 8){
  if(nrow(xx)>5000) xx <- as(xx, "sparseMatrix")
  ###This function outputs the top KK neighbors.
  zero <- function(x) {
    s = sort(x, index.return=TRUE)
    x[s$ix[1:(length(x)-KK)]] = 0
    return(x)
  }
  xx <- parallel::mclapply(1:nrow(xx), function(i) {
    zero(xx[i,])
  }, mc.cores = ncores)
  xx <- do.call(rbind, xx)
  xx <- as(xx, "sparseMatrix")
  return(xx)
}

#' Matrix Multiplication with Minibatching and Parallel Processing
#'
#' This function performs matrix multiplication of two matrices (`mat1` and `mat2`)
#' using minibatching to manage memory usage and parallel processing to speed up
#' computation. It is particularly useful for large matrices where full multiplication
#' would otherwise be computationally intensive or memory prohibitive.
#'
#' @param mat1 A matrix with dimensions (m x n).
#' @param mat2 A matrix with dimensions (n x p).
#' @param minibatch The number of columns from `mat2` to process in each minibatch. Default is 5000.
#' @param ncores The number of cores to use for parallel processing. Default is 1 (no parallel processing).
#'
#' @return A matrix with dimensions (m x p) representing the product of `mat1` and `mat2`.
#' @examples
#' # Example usage:
#' mat1 <- matrix(runif(1000), nrow=100, ncol=10)
#' mat2 <- matrix(runif(2000), nrow=10, ncol=200)
#' result <- matrixMultiply(mat1, mat2, minibatch=100, ncores=2)
#' @import parallel
#' @export
matrixMultiply <- function(mat1, mat2, minibatch = 5000, ncores = 1){
  cycles = ceiling(ncol(mat2) / minibatch)
  if(cycles <= 1) return(mat1 %*% mat2)
  res = mclapply(1:cycles, function(ii){
    query_idx = ((ii-1)*minibatch+1):min(ii*minibatch, ncol(mat2))
    x = mat1 %*% mat2[, query_idx, drop = FALSE]
    return(x)
  }, mc.cores = .n_workers(ncores, cycles))
  do.call(cbind, res)
}
