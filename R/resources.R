#' Resource Controls for Large Datasets
#'
#' SpatialEcoTyper reads a small set of global options that control memory use,
#' parallelism and temporary files. None of them change the numerical results;
#' they only decide how (and whether) a computation is executed.
#'
#' \describe{
#'   \item{\code{SpatialEcoTyper.max.memory}}{Memory budget for the largest
#'   in-memory steps (similarity network fusion and the dense matrices derived
#'   from it). A number of bytes or a string such as \code{"24GB"}. Default
#'   (\code{NULL}): the memory currently available on the machine
#'   (Linux \code{MemAvailable}, macOS free + inactive pages, otherwise total RAM)
#'   is used to choose the number of workers and whether to spill to disk, and
#'   90\% of the physical RAM is used as the hard limit for the error below.}
#'   \item{\code{SpatialEcoTyper.memory.check}}{Logical, default \code{TRUE}.
#'   When the estimated requirement of a step exceeds the budget even in its
#'   most memory-frugal mode, stop with an informative error before allocating
#'   anything. Set to \code{FALSE} to proceed anyway (e.g. when swap is available).}
#'   \item{\code{SpatialEcoTyper.snf.mode}}{\code{"auto"} (default), \code{"dense"},
#'   or \code{"sparse"}. Representation used for the diffusion step of
#'   \code{\link{SNF2}}. The fused networks become (nearly) fully dense after
#'   one or two iterations, so dense storage is both faster and smaller;
#'   \code{"auto"} uses it whenever it fits in the memory budget and falls back
#'   to the original sparse implementation otherwise. Both modes give
#'   identical results.}
#'   \item{\code{SpatialEcoTyper.snf.spill}}{\code{"auto"} (default), \code{TRUE}
#'   or \code{FALSE}. In dense mode, write each updated network to a temporary
#'   file instead of keeping two generations in RAM. This roughly halves the
#'   peak memory of SNF at the cost of disk I/O. \code{"auto"} spills only
#'   when the in-memory variant does not fit the budget.}
#'   \item{\code{SpatialEcoTyper.snf.lean}}{\code{"auto"} (default), \code{TRUE}
#'   or \code{FALSE}. In dense mode, run the garbage collector after every
#'   step of a network update, so that discarded intermediates do not
#'   accumulate (working set of one update ~6 instead of ~10 networks). The
#'   arithmetic is unchanged; each update takes about one second longer.
#'   \code{"auto"} uses it only when the default variant does not fit.}
#'   \item{\code{SpatialEcoTyper.snf.stream}}{\code{"auto"} (default), \code{TRUE}
#'   or \code{FALSE}. Keep all networks on disk and read them back block by
#'   block, so that RAM holds only about three networks regardless of the
#'   number of cell types (identical results). Needs \eqn{2 L \times 8 n^2}
#'   bytes of temporary disk space and reads \eqn{L (L - 1)} networks per
#'   iteration, so a fast local disk is recommended. \code{"auto"} uses it
#'   only when no in-memory or spilled variant fits.}
#'   \item{\code{SpatialEcoTyper.tmpdir}}{Directory for spilled files (default
#'   \code{tempdir()}). Files are removed when SNF2 exits, including on error.}
#'   \item{\code{SpatialEcoTyper.stream.celltypes}}{Logical, default \code{TRUE}.
#'   In \code{\link{SpatialEcoTyper}}, build and embed the metacell matrix of
#'   one cell type at a time instead of building the merged matrix for all
#'   cell types first. Results are identical; set to \code{FALSE} to use the
#'   original code path.}
#'   \item{\code{SpatialEcoTyper.verbose.resources}}{Logical, default
#'   \code{TRUE}. Print the memory estimate and the chosen execution plan.}
#' }
#'
#' The number of parallel workers is always \code{min(ncores, number of tasks,
#' detectCores())}, further reduced when the memory budget cannot hold one
#' copy of the per-worker working set for every worker. Parallel execution uses
#' forked processes (\code{parallel::mclapply}); on Windows it is serial.
#' Results do not depend on \code{ncores}, except in
#' \code{\link{Colocalization}}, where permutations are drawn inside the
#' workers (use \code{ncores = 1}, or \code{RNGkind("L'Ecuyer-CMRG")} with a
#' fixed \code{ncores}, for reproducible permutations).
#'
#' The defaults suit most datasets. Memory is dominated by similarity network
#' fusion, which holds one dense \eqn{n \times n} network (\eqn{8 n^2} bytes)
#' per cell type, where \eqn{n} is the number of spatial neighborhoods
#' (roughly tissue area / \code{grid.size}^2). Before it starts,
#' \code{\link{SNF2}} prints its estimated peak memory and the chosen plan, and
#' it stops with an explanatory error if the job cannot fit or if
#' \eqn{n > 46340} (the largest network R can store). For larger tissues,
#' increase \code{grid.size} or analyze regions separately and combine them
#' with \code{\link{IntegrateSpatialEcoTyper}}.
#'
#' @name SpatialEcoTyper-resources
#' @aliases SpatialEcoTyper.resources
#' @examples
#' options(SpatialEcoTyper.max.memory = "32GB")
#' getOption("SpatialEcoTyper.max.memory")
#' options(SpatialEcoTyper.max.memory = NULL)
NULL

.parse_bytes <- function(x){
  if(is.null(x)) return(NULL)
  if(is.numeric(x)) return(as.numeric(x))
  x <- toupper(gsub("[[:space:]]", "", as.character(x)))
  num <- suppressWarnings(as.numeric(gsub("[A-Z]+$", "", x)))
  unit <- gsub("^[0-9.eE+-]+", "", x)
  if(unit == "") unit <- "B"
  mult <- switch(unit, "B" = 1, "K" = , "KB" = 1024, "M" = , "MB" = 1024^2,
                 "G" = , "GB" = 1024^3, "T" = , "TB" = 1024^4, NA)
  if(is.na(num) || is.na(mult)) stop("Cannot parse memory size '", x, "'. Use e.g. '16GB' or a number of bytes.")
  num * mult
}

.format_bytes <- function(x){
  if(is.null(x) || is.na(x)) return("unknown")
  units <- c("B", "KB", "MB", "GB", "TB")
  i <- max(1, min(length(units), floor(log(max(x, 1), 1024)) + 1))
  sprintf("%.1f %s", x / 1024^(i - 1), units[i])
}

.total_memory <- function(){
  out <- tryCatch({
    if(file.exists("/proc/meminfo")){
      l <- readLines("/proc/meminfo")
      as.numeric(gsub("[^0-9]", "", l[grepl("^MemTotal:", l)])) * 1024
    }else if(Sys.info()[["sysname"]] == "Darwin"){
      as.numeric(system("sysctl -n hw.memsize", intern = TRUE))
    }else NA_real_
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  if(length(out) != 1) out <- NA_real_
  out
}

.available_memory <- function(){
  out <- tryCatch({
    if(file.exists("/proc/meminfo")){
      l <- readLines("/proc/meminfo")
      v <- l[grepl("^MemAvailable:", l)]
      if(length(v) == 0) v <- l[grepl("^MemFree:", l)]
      as.numeric(gsub("[^0-9]", "", v)) * 1024
    }else if(Sys.info()[["sysname"]] == "Darwin"){
      vm <- system("vm_stat", intern = TRUE)
      pg <- as.numeric(gsub("[^0-9]", "", regmatches(vm[1], regexpr("[0-9]+ bytes", vm[1]))))
      grab <- function(key){
        v <- vm[grepl(key, vm)]
        if(length(v) == 0) return(0)
        as.numeric(gsub("[^0-9]", "", sub(".*:", "", v[1])))
      }
      (grab("Pages free") + grab("Pages inactive") + grab("Pages speculative") +
         grab("Pages purgeable")) * pg
    }else NA_real_
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  if(length(out) != 1 || is.na(out)) out <- .total_memory()
  out
}

## Memory budget (bytes); NA when unknown.
##  type = "soft": what can be used without pushing other data out of RAM
##                 (decides the number of workers and whether to spill to disk);
##  type = "hard": the limit beyond which a step is refused (90% of physical RAM).
## Free space (bytes) of the file system holding `dir`; NA when unknown.
.free_disk <- function(dir){
  if(.Platform$OS.type == "windows") return(NA_real_)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  out <- tryCatch(suppressWarnings(system2("df", c("-Pk", shQuote(dir)), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  if(length(out) < 2) return(NA_real_)
  v <- suppressWarnings(as.numeric(strsplit(trimws(out[length(out)]), "\\s+")[[1]][4]))
  if(is.na(v)) NA_real_ else v * 1024
}

## A user-supplied SpatialEcoTyper.max.memory sets both.
.memory_budget <- function(type = c("soft", "hard")){
  type <- match.arg(type)
  b <- .parse_bytes(getOption("SpatialEcoTyper.max.memory", NULL))
  if(!is.null(b)) return(b)
  if(type == "hard") return(0.9 * .total_memory())
  .available_memory()
}

.resource_message <- function(...){
  if(isTRUE(getOption("SpatialEcoTyper.verbose.resources", TRUE))) message(...)
}

## Stop with an informative error when `required` bytes exceed the budget.
.check_memory <- function(required, what, advice = NULL, budget = .memory_budget("hard")){
  if(!isTRUE(getOption("SpatialEcoTyper.memory.check", TRUE))) return(invisible(TRUE))
  if(is.na(budget) || required <= budget) return(invisible(TRUE))
  stop(sprintf(paste0("%s needs an estimated %s of memory, but the budget is %s.\n",
                      "%s",
                      "Set options(SpatialEcoTyper.max.memory = '<size>') to change the budget, ",
                      "or options(SpatialEcoTyper.memory.check = FALSE) to run anyway."),
               what, .format_bytes(required), .format_bytes(budget),
               if(is.null(advice)) "" else paste0(advice, "\n")), call. = FALSE)
}

## Number of worker processes: never more than tasks, cores or what fits in memory.
.n_workers <- function(ncores = 1, ntasks = 1, per_worker = 0, base = 0, budget = .memory_budget()){
  ncores <- suppressWarnings(as.integer(ncores))
  if(length(ncores) != 1 || is.na(ncores) || ncores < 1) ncores <- 1L
  if(.Platform$OS.type == "windows") return(1L)
  dc <- tryCatch(parallel::detectCores(), error = function(e) NA)
  w <- min(ncores, max(1L, ntasks), if(is.na(dc)) ncores else dc)
  if(per_worker > 0 && !is.na(budget)){
    fit <- floor((budget - base) / per_worker)
    w <- max(1L, min(w, fit))
  }
  as.integer(w)
}

## ---------------------------------------------------------------------------
## Sparse-aware helpers that return exactly what the dense expressions they
## replace return, without densifying a whole (sparse) matrix.
## ---------------------------------------------------------------------------

## log2(x + 1); keeps a dgCMatrix sparse (log2(0 + 1) == 0).
.log2p1 <- function(x){
  if(is(x, "dgCMatrix")){
    x@x <- log2(x@x + 1)
    return(x)
  }
  log2(x + 1)
}

## all(x >= 0) without building a dense logical matrix for sparse input.
.all_nonneg <- function(x){
  if(is(x, "dsparseMatrix") && .hasSlot(x, "x")) return(all(x@x >= 0))
  all(x >= 0)
}

## apply(x, 1, var, ...) evaluated on blocks of rows of a dense copy, so a
## sparse matrix is never converted to dense in full. Values are identical.
.row_vars <- function(x, ..., block = NULL){
  if(is.matrix(x) || is.data.frame(x)) return(apply(x, 1, var, ...))
  G <- nrow(x)
  if(G == 0) return(apply(as.matrix(x), 1, var, ...))
  if(is.null(block)) block <- max(1L, min(G, floor(2^24 / max(1, ncol(x)))))  # <= 128 MB
  out <- lapply(split(seq_len(G), ceiling(seq_len(G) / block)), function(b){
    apply(as.matrix(x[b, , drop = FALSE]), 1, var, ...)
  })
  out <- unlist(out, use.names = FALSE)
  names(out) <- rownames(x)
  out
}

## Row blocks of at most ~`target` dense cells.
.row_blocks <- function(G, ncol, target = 2^24){
  block <- max(2L, min(G, floor(target / max(1, ncol))))
  idx <- ceiling(seq_len(G) / block)
  nb <- max(idx)
  if(nb > 1 && sum(idx == nb) < 2) idx[idx == nb] <- nb - 1   # no single-row tail block
  unname(split(seq_len(G), idx))
}

## Dense "dgeMatrix" (the class log2(<sparse> + 1) returns), same values.
.as_dge <- function(x){
  if(is(x, "dgeMatrix")) return(x)
  as(as(as(x, "dMatrix"), "generalMatrix"), "unpackedMatrix")
}
