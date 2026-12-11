# SpatialEcoTyper 1.0.6

Performance and memory release.

  * `SNF2`: the diffusion runs on dense matrices once the networks fill in
    (they are ~95-100% dense after 1-2 iterations), using sparse x dense
    products in the same arithmetic order. A memory planner sets
    the number of workers, spills networks to disk and collects intermediates
    eagerly ("lean" mode) when needed, and stops early with an informative error when a job cannot
    fit (`?SpatialEcoTyper-resources`).
  * `SNF2`: new exact "streamed" variant that keeps every network on disk and
    holds ~4 networks in RAM regardless of the number of cell types; chosen
    automatically when nothing else fits (`SpatialEcoTyper.snf.stream`). The
    planner checks free disk space in `SpatialEcoTyper.tmpdir`.
  * `SpatialEcoTyper`: about 2.5x more spatial neighborhoods fit in the same RAM
    than in 1.0.5.
  * `Colocalization`: the spatial neighbor graph is built once instead of once
    per permutation.
  * `ComputeNormalizedMoranI`: Moran's I of all SEs is computed in one pass;
    permutations are parallelised without changing the random-number stream
    (results no longer depend on `ncores`).
  * `NMFpredict`, `RecoverSE`, `DeconvoluteSE`, `NMFGenerateW`,
    `NMFGenerateWList`, `LoocvPredict`: the NMF "connectivity" stopping rule
    (checked every 10 iterations) no longer builds a cells x cells
    connectivity matrix; it compares the two cluster labelings as partitions
    in O(n), which gives the same decision, so the iterations and results are
    unchanged.
  * `ComputeSEAbundanceBySN`, `SmoothSEAbundances`: the kNN weight matrix is
    built in one step instead of one sparse assignment per spot.
  * New `cvPredict()`: cross-validated SE prediction with k-fold partitions
    (`k.fold`; whole samples are held out together), user-defined partitions
    (`folds`) and a `seed` for reproducible partitions. Trains `k.fold` models
    per repeat instead of one per sample. With the default `k.fold = NULL` it
    is leave-one-sample-out and identical to `LoocvPredict()`, which now calls
    it. `verbose = FALSE` now also silences the per-fold "Training on" message.
  * `cvPredict()`, `LoocvPredict()`: new arguments `balance.sample`,
    `min.cells` and `downsample` are passed to `NMFGenerateWList()` for
    training (same defaults as `NMFGenerateWList()`, so results are unchanged).
  * `LoocvPredict`: It called `RecoverSE()` with `custom = FALSE`, which filters and renames
    predictions for the built-in pan-cancer model, although the LOOCV models
    are trained on the user's own SE labels. It now uses `custom = TRUE`.
  * Fixed: `LoocvPredict` with a single sample (random train/test split)
    always failed ("missing value where TRUE/FALSE needed"): the metadata
    became a tibble without row names. The split is drawn as before.
  * `DeconvoluteSE`: `W` must now be supplied. The pre-trained model can be downloaded from (https://spatialecotyper.stanford.edu/download.php).
    `RecoverSE` gives the same guidance when `Ws` is missing.
  * `LoocvPredict`, `IntegrateSpatialEcoTyper`: no nested parallelism; `ncores`
    is the total number of worker processes.
  * `MultiSpatialEcoTyper`: per-sample results kept in memory for integration
    are slimmed (full results are still written to disk).
  * `NMFGenerateWList`, `NMFGenerateW`, `RecoverSE`, `ComputeFCs`: sparse input
    is no longer densified.
  * New options: `SpatialEcoTyper.max.memory`, `SpatialEcoTyper.memory.check`,
    `SpatialEcoTyper.snf.mode`, `SpatialEcoTyper.snf.spill`, `SpatialEcoTyper.snf.lean`, `SpatialEcoTyper.snf.stream`,
    `SpatialEcoTyper.tmpdir`, `SpatialEcoTyper.stream.celltypes`,
    `SpatialEcoTyper.verbose.resources`.
  * Added `?SpatialEcoTyper-resources` help page.

# SpatialEcoTyper 1.0.5

  * Restrict the use of deconvolution model
  * Fix some issues in LoocvPredict

# SpatialEcoTyper 1.0.4

  * Add function and tutorial for visualizing SE recovery results
  * Add function to smooth SE abundances across Visium spots
  
# SpatialEcoTyper 1.0.3

  * Add function to aggregate SE abundances across Visium spots
  * Add function to aggregate SE recovery models across runs

# SpatialEcoTyper 1.0.2

  * Add tutorial for SE recovery from single-cell ST data
  * Add tutorial for identifying SE-specific cell states
  * Reformat the tutorial for multi-sample integration analysis
  * Add functions for colocalization, Moran's I, and average expression of SE markers
  * Fixed potential issues in drawRectangleAnnotation function.

# SpatialEcoTyper 1.0.1

  * SpatialEcoTyper: SE discovery from a single sample
  * MultiSpatialEcoTyper: Integrative analysis of SEs from multiple samples
  * IntegrateSpatialEcoTyper: Integrative analysis of SEs from multiple samples
  * RecoverSE: SE recovery
  * nmfClustering: NMF clustering
  * SpatialView: draw spatial map of the tissue
  * HeatmapView: draw a heatmap
  * CreatePseudobulks: create pseudobulk mixtures
  * NMFGenerateW: train an NMF model for SE deconvolution from bulk expression profiles
  * NMFGenerateWList: train cell-type specific NMF model for SE recovery

# SpatialEcoTyper 0.0.6
* NMFpredict: warning when there are limited genes overlap with the model.

# SpatialEcoTyper 0.0.5
  * Reduce memory usage by computing distance of spatial neighbors and not all pairwise distances

# SpatialEcoTyper 0.0.4
  * Reduce memory usage by replacing Reduce() with loops
  * Add seeds to nmfClustering
  * Re-organize the documentation for integrative analysis
  * Test and refine all documentations
  
# SpatialEcoTyper 0.0.3
  * Test Seurat v4.2, v4.4 and v5 for the analysis and add related notes: they lead to different embedding and clustering results, but show high consistency (ARI=0.7) for the demo.
  * Add more figures to the output directory for integrative analysis
  * Add hints about the training of SE recovery model: the demo is less robust due to limited number of cells used. The training data should be as comprehensive as possible.
  * Add minibatch option to SNF2 function to reduce memory usage
  * Add hints about memory usage and parallel processing

# SpatialEcoTyper 0.0.2
  * Add `filter.region.by.celltypes` option to SpatialEcoTyper and MultiSpatialEcoTyper

# SpatialEcoTyper 0.0.1
  * Second release
  * Add option `dropcell` to SpatialEcoTyper function to drop NA regions

