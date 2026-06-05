# ============================================================
#   ADAM — main entry point
# ============================================================

#' Run the full ADAM differential-abundance pipeline
#'
#' @description
#' `ADAM_main` is the single entry point for the Adaptive Differential
#' Abundance Method. It performs the following steps:
#'
#' 1. **Threshold computation** — estimates LFC thresholds from the data.
#' 2. **Pseudo-taxa construction** — builds pairwise pseudo-taxa with known DA
#'    labels.
#' 3. **Training set assembly** — samples a labelled training set that mirrors
#'    the abundance distribution of the original data.
#' 4. **Bootstrap evaluation** — runs `B` permutation–bootstrap replicates and
#'    applies all candidate methods (optionally in parallel).
#' 5. **Method selection** — picks the method with the highest sensitivity
#'    subject to a user-specified FDR cap.
#' 6. **Final analysis** — applies the selected method to the original data.
#'
#' @param ps       A `phyloseq` object. Must have a binary `group` variable
#'   (values `0` and `1`, or two distinct character levels) in `sample_data`.
#' @param norm     Normalisation method for threshold computation and
#'   pseudo-taxon construction: `"TSS"` (default) or `"CLR"`.
#' @param alpha    Significance threshold for evaluating test results
#'   (default `0.05`).
#' @param B        Number of bootstrap replicates (default `100`). Fewer
#'   replicates speed up computation but increase variability in method
#'   selection.
#' @param prop_DA  Expected proportion of DA taxa used to size the training set
#'   (default `0.20`).
#' @param nbins    Number of abundance bins for stratified sampling in
#'   [training_data()] (default `5`).
#' @param fdr_cap  Maximum average FDR a method may exhibit in the bootstrap
#'   evaluation to remain eligible for selection (default `0.1`).
#'   **User-specified**: lower it to be stricter about false discoveries, raise
#'   it to allow more sensitive but less conservative methods.
#' @param methods  A named list of differential-abundance method functions
#'   defining the candidate panel. Defaults to [adam_default_methods()]. Provide
#'   your own (e.g. `c(adam_default_methods(), list(MyTest = my_fn))`) to extend
#'   or replace the panel. See [adam_default_methods()] for the method contract.
#' @param ncores   Number of CPU cores to use for the (embarrassingly parallel)
#'   bootstrap loop (default `1`). Values `> 1` use [parallel::mclapply()];
#'   this is the single largest speed-up available from the ADAM side.
#' @param seed     Optional integer random seed for reproducibility.
#'
#' @return A named list with six elements:
#' \describe{
#'   \item{`original_data`}{The trimmed original `phyloseq` object.}
#'   \item{`pseudo_data`}{The pseudo-taxa `phyloseq` object.}
#'   \item{`training_data`}{The labelled training `phyloseq` object.}
#'   \item{`best_method`}{Character string naming the selected method.}
#'   \item{`training_summary`}{`data.frame` with average bootstrap metrics for
#'     all candidate methods.}
#'   \item{`test_result`}{`data.frame` with taxonomy columns merged with
#'     differential-abundance results for each taxon in the trimmed original
#'     data.}
#' }
#'
#' @examples
#' \dontrun{
#' # Default panel
#' result <- ADAM_main(my_ps, B = 100, fdr_cap = 0.05, ncores = 4, seed = 42)
#' result$best_method
#'
#' # Custom method added to the default panel
#' my_method <- function(data) {
#'   counts <- as(phyloseq::otu_table(data), "matrix")
#'   grp    <- phyloseq::sample_data(data)$group
#'   pv     <- apply(counts, 1, function(x) stats::kruskal.test(x, grp)$p.value)
#'   data.frame(pval = pv, adjP = stats::p.adjust(pv, "BH"),
#'              row.names = rownames(counts))
#' }
#' methods <- c(adam_default_methods(), list(Kruskal = my_method))
#' result2 <- ADAM_main(my_ps, methods = methods, ncores = 4)
#' }
#'
#' @seealso [adam_default_methods()], [thresholds()], [pairwise_taxa()],
#'   [training_data()], [perm_boot()], [best_method()], [original_alz()]
#' @export
ADAM_main <- function(ps,
                      norm    = "TSS",
                      alpha   = 0.05,
                      B       = 100L,
                      prop_DA = 0.20,
                      nbins   = 5L,
                      fdr_cap = 0.1,
                      methods = adam_default_methods(),
                      ncores  = 1L,
                      seed    = NULL) {

  .validate_methods(methods)
  if (!is.null(seed)) set.seed(seed)

  thresh <- thresholds(ps, norm, auto = TRUE)

  pseudo_tax <- pairwise_taxa(
    ps,
    t0   = thresh$t0,
    t1   = thresh$t1,
    t2   = thresh$t2,
    norm = norm
  )

  train_ps <- training_data(
    ps        = ps,
    ps_pseudo = pseudo_tax$ps_pseudo,
    pairs     = pseudo_tax$pairs,
    RA0       = pseudo_tax$RA0,
    RA1       = pseudo_tax$RA1,
    prop_DA   = prop_DA,
    nbins     = nbins
  )

  test_sets <- perm_boot(
    train_ps, B = B, seed = seed,
    methods = methods, ncores = ncores
  )

  pick <- best_method(
    train_ps, test_sets,
    alpha        = alpha,
    fdr_cap      = fdr_cap,
    method_names = names(methods)
  )

  res <- original_alz(ps, method = pick$best_method, alpha = alpha,
                      methods = methods)

  list(
    original_data    = res$Orig_Trimmed,
    pseudo_data      = pseudo_tax$ps_pseudo,
    training_data    = train_ps,
    best_method      = pick$best_method,
    training_summary = pick$summary,
    test_result      = res$final_result
  )
}
