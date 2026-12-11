#' Generate Principal Component (PC) List for Spatial Neighborhoods
#'
#' This function performs principal component analysis based on cell-type-specific
#' gene expression of spatial neighborhoods.
#'
#' @param mergedncem A matrix of cell-type-specific gene expression data, with rows
#' representing genes and columns representing spatial neighborhoods by cell type.
#' @param min.cells Integer, minimum number of non-zero expression required to retain a gene in the analysis. Default is 3.
#' @param min.features Integer, minimum number of features (genes) required per
#' spatial neighborhood to retain the neighborhood in the analysis. Default is 5.
#' @param nfeatures Integer, number of variable features to select for PCA. Default is 3000.
#' @param ncores Integer, number of cores to use for parallel processing. Default is 1.
#' @param do.scale Logical, whether to scale data before performing PCA. Default is TRUE.
#'
#' @details
#' The function first filters the input matrix based on the specified minimum number
#' of cells and features. It then creates Seurat objects for each cell type, normalizes
#' the data, identifies variable features, scales the data, and performs PCA.
#' The resulting PCs for each cell type are returned as a list.
#'
#' With Seurat >= 5 the variable features are selected gene-block by gene-block
#' (same dispersion statistic and ranking as \code{FindVariableFeatures(selection.method = "dispersion")}),
#' and the Seurat object used for scaling and PCA only contains the selected
#' features. This avoids materialising a dense, centred genes x neighborhoods
#' matrix of all genes, while producing identical embeddings.
#'
#' @return A named list of matrices, where each matrix contains the PCs for a specific
#' cell type. Cell types with insufficient data are excluded from the result.
#'
#' @import parallel Seurat
#'
GetPCList <- function(mergedncem,
                      min.cells = 3,
                      min.features = 5,
                      nfeatures = 3000,
                      ncores = 1, do.scale = TRUE){
  celltypes <- .sn_celltype(colnames(mergedncem))
  emb_list <- parallel::mclapply(unique(celltypes), function(ct){
    ncem = mergedncem[, which(celltypes==ct), drop = FALSE]
    colnames(ncem) = .sn_spot(colnames(ncem))
    .pc_embedding(ncem, min.cells = min.cells, min.features = min.features,
                  nfeatures = nfeatures, do.scale = do.scale)
  }, mc.cores = .n_workers(ncores, length(unique(celltypes))))
  names(emb_list) = unique(celltypes)

  idx <- unlist(lapply(emb_list, is.null))
  if(sum(idx)>0){
    warning("Excluding cell types with insufficient spatial metacells: ", paste0(unique(celltypes)[idx], collapse = ", "), ".")
    emb_list <- emb_list[!idx]
  }
  emb_list
}

## PCA embedding (PCs x neighborhoods) of one cell type's metacell matrix.
.pc_embedding <- function(ncem, min.cells, min.features, nfeatures, do.scale = TRUE){
  idx = rowSums(ncem>0)>=min.cells # remove genes with low detection across cells
  if(sum(idx)<min.features) return(NULL)
  ncem = ncem[idx, ]
  idx = colSums(ncem>0)>=min.features # remove SNs with limited gene expression
  if(sum(idx)<min.cells) return(NULL)
  ncem = ncem[, idx]
  npcs = min(ncol(ncem)-3, 30)
  seurat_version = as.integer(gsub("\\..*", "", as.character(packageVersion("Seurat"))))
  if(seurat_version >= 5 && .fast_hvf_available()){
    return(.pc_embedding_v5(ncem, nfeatures = nfeatures, do.scale = do.scale, npcs = npcs))
  }
  ## Reference implementation (Seurat < 5)
  tmpobj = CreateSeuratObject(ncem - rowMeans(ncem))
  if(seurat_version>=5) tmpobj[["RNA"]]$data = tmpobj[["RNA"]]$counts
  tmpobj = tmpobj %>%
    FindVariableFeatures(selection.method = "dispersion",
                         nfeatures = nfeatures, verbose = FALSE) %>%
    ScaleData(do.scale = do.scale, verbose = FALSE) %>%
    RunPCA(verbose = FALSE, npcs = npcs)
  t(Embeddings(tmpobj, "pca"))
}

.fast_hvf_available <- function(){
  ns <- asNamespace("Seurat")
  if(!exists("FastLogVMR", envir = ns, inherits = FALSE) ||
     !exists("CalcDispersion", envir = ns, inherits = FALSE) ||
     !exists("DISP", envir = ns, inherits = FALSE)) return(FALSE)
  ## The fast path reproduces CalcDispersion()'s default dispersion function.
  identical(deparse(formals(get("CalcDispersion", envir = ns))$dispersion.function), "FastLogVMR")
}

## Seurat v5: FindVariableFeatures(selection.method = "dispersion") ranks genes by
## mvp.dispersion = FastLogVMR(data) (NA -> 0), a per-gene statistic, with a
## stable decreasing order. The statistic is computed on blocks of genes of the
## centred matrix, the top `nfeatures` are kept, and scaling + PCA are run on a
## Seurat object containing only those genes (ScaleData and RunPCA only use the
## variable features), so the embedding is identical to the full computation.
.pc_embedding_v5 <- function(ncem, nfeatures, do.scale, npcs){
  ns <- asNamespace("Seurat")
  FastLogVMR <- get("FastLogVMR", envir = ns)
  mu <- rowMeans(ncem)
  G <- nrow(ncem)
  block <- max(1L, min(G, floor(2^25 / max(1, ncol(ncem)))))   # <= 256 MB dense per block
  disp <- numeric(G)
  for(b in split(seq_len(G), ceiling(seq_len(G) / block))){
    cen <- as.matrix(ncem[b, , drop = FALSE]) - mu[b]
    disp[b] <- FastLogVMR(as(cen, "CsparseMatrix"), FALSE)
  }
  disp[is.na(disp)] <- 0
  top <- utils::head(order(disp, decreasing = TRUE), nfeatures)
  cen <- as.matrix(ncem[top, , drop = FALSE]) - mu[top]
  tmpobj <- CreateSeuratObject(as(cen, "CsparseMatrix"))
  rm(cen)
  tmpobj[["RNA"]]$data = tmpobj[["RNA"]]$counts
  VariableFeatures(tmpobj) <- rownames(tmpobj)
  tmpobj = tmpobj %>%
    ScaleData(do.scale = do.scale, verbose = FALSE) %>%
    RunPCA(verbose = FALSE, npcs = npcs)
  t(Embeddings(tmpobj, "pca"))
}
