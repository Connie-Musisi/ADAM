# ============================================================
#   ADAM — core pipeline functions
# ============================================================

#' Evaluate differential-abundance performance metrics
#'
#' Computes Type I error rate, Sensitivity, and FDR for a single set of
#' adjusted p-values given known labels (used internally during bootstrap
#' evaluation).
#'
#' @param pval Named numeric vector of adjusted p-values, names are taxon IDs.
#' @param I0_id Integer indices (into `pval`) of truly non-DA taxa.
#' @param I1_id Integer indices (into `pval`) of truly DA taxa.
#' @param alpha Numeric significance threshold (default `0.05`).
#' @return A length-3 numeric vector: `Type_I_error`, `Sensitivity`, `FDR`.
#' @export
eval_sums <- function(pval, I0_id, I1_id, alpha = 0.05) {
  TN  <- sum(pval[I0_id] >= alpha, na.rm = TRUE)
  FP  <- sum(pval[I0_id] <  alpha, na.rm = TRUE)
  TP  <- sum(pval[I1_id] <  alpha, na.rm = TRUE)
  FN  <- sum(pval[I1_id] >= alpha, na.rm = TRUE)

  FPP <- FP / (FP + TN)
  TPP <- TP / (TP + FN)
  FDP <- if ((FP + TP) == 0L) 0 else FP / (FP + TP)

  c(Type_I_error = FPP, Sensitivity = TPP, FDR = FDP)
}

#' Trim low-prevalence taxa from a phyloseq object
#'
#' A thin wrapper around [signtrans::Trim()] that ensures the effective
#' prevalence threshold is never lower than `minNonZero / nsamples(ps)`,
#' preventing errors on small datasets.
#'
#' @param ps A `phyloseq` object.
#' @param minPrev Minimum prevalence fraction (default `0.05`).
#' @param minNonZero Minimum absolute number of non-zero samples (default `3`).
#' @return A filtered `phyloseq` object.
#' @importFrom phyloseq nsamples
#' @export
trim_prev <- function(ps, minPrev = 0.05, minNonZero = 3) {
  effPrev <- max(minPrev, minNonZero / phyloseq::nsamples(ps))
  signtrans::Trim(ps, minPrev = effPrev)
}

#' Compute LFC-based thresholds for pseudo-taxon labelling
#'
#' Normalises the phyloseq object, computes per-taxon log-fold changes between
#' the two groups, and (when `auto = TRUE`) derives the `t0` and `t1` thresholds
#' automatically using the median ± 3 × MAD of the LFC distribution.
#'
#' @param ps    A `phyloseq` object with a `group` variable in `sample_data`.
#' @param norm  Normalisation method: `"TSS"` (default) or `"CLR"`.
#' @param auto  Logical. If `TRUE` (default), compute thresholds automatically.
#' @return A named list:
#'   * `t0` — lower LFC threshold (non-DA boundary)
#'   * `t1` — upper LFC threshold (DA boundary)
#'   * `t2` — set to `Inf`
#'   * `lfc` — named numeric vector of per-taxon |LFC| values
#' @importFrom phyloseq otu_table taxa_are_rows sample_data prune_samples
#'   transform_sample_counts
#' @importFrom microbiome transform
#' @importFrom stats median mad
#' @export
thresholds <- function(ps, norm = "TSS", auto = TRUE) {
  stopifnot(inherits(ps, "phyloseq"))
  ps <- signtrans::Trim(ps, minPrev = 0.05)

  if (norm == "TSS") {
    ps_norm <- phyloseq::transform_sample_counts(
      ps, function(x) if (sum(x) > 0) x / sum(x) else x
    )
  } else if (norm == "CLR") {
    ps_norm <- microbiome::transform(ps, "clr")
  } else {
    stop("norm must be 'TSS' or 'CLR'")
  }

  ps_otu <- as(phyloseq::otu_table(ps_norm), "matrix")
  if (!phyloseq::taxa_are_rows(ps_norm)) ps_otu <- t(ps_otu)

  grp <- phyloseq::sample_data(ps_norm)$group
  g   <- sort(unique(as.character(grp)))
  stopifnot(length(g) == 2L)

  g0 <- phyloseq::prune_samples(grp == g[1L], ps_norm)
  g1 <- phyloseq::prune_samples(grp == g[2L], ps_norm)

  g0_otu <- as(phyloseq::otu_table(g0), "matrix")
  if (!phyloseq::taxa_are_rows(g0)) g0_otu <- t(g0_otu)

  g1_otu <- as(phyloseq::otu_table(g1), "matrix")
  if (!phyloseq::taxa_are_rows(g1)) g1_otu <- t(g1_otu)

  stopifnot(nrow(g0_otu) == nrow(g1_otu))

  if (norm == "TSS") {
    min.without.zero <- apply(ps_otu, 1, function(x) {
      xnz <- x[x != 0]
      if (length(xnz) == 0L) NA_real_ else min(xnz)
    })
    m0  <- rowMeans(g0_otu, na.rm = TRUE)
    m1  <- rowMeans(g1_otu, na.rm = TRUE)
    lfc <- abs(log2(m0 + min.without.zero) - log2(m1 + min.without.zero))
  } else {
    lfc <- abs((rowMeans(g0_otu, na.rm = TRUE) - rowMeans(g1_otu, na.rm = TRUE)) / log(2))
  }
  names(lfc) <- rownames(ps_otu)

  if (auto) {
    z    <- lfc[is.finite(lfc)]
    med  <- median(z, na.rm = TRUE)
    madv <- mad(z, constant = 1, na.rm = TRUE)
    list(t0 = med, t1 = med + 3 * madv, t2 = Inf, lfc = lfc)
  } else {
    list(t0 = NA_real_, t1 = NA_real_, t2 = NA_real_, lfc = lfc)
  }
}

#' Build pseudo-taxa from pairwise taxon ratios
#'
#' For each pair of taxa in group 0 of `ps`, constructs a "pseudo-taxon" whose
#' abundance profile is the concatenation of the two individual taxon profiles
#' across the two groups. Pseudo-taxa are labelled `I_0` (non-DA), `I_1` (DA),
#' or `I_B` (boundary) based on the LFC relative to thresholds `t0`/`t1`/`t2`.
#'
#' @param ps   A `phyloseq` object with a `group` variable.
#' @param t0   Lower LFC threshold (non-DA boundary).
#' @param t1   Upper LFC threshold (DA boundary).
#' @param t2   Upper bound for DA label (use `Inf` to include all above `t1`).
#' @param norm Normalisation method: `"TSS"` (default) or `"CLR"`.
#' @return A named list:
#'   * `pairs`     — `data.frame` with one row per retained pseudo-taxon pair
#'   * `RA0`       — named numeric vector of mean relative abundances in group 0
#'   * `RA1`       — named numeric vector of mean relative abundances in group 1
#'   * `ps_pseudo` — `phyloseq` object containing pseudo-taxa
#' @importFrom phyloseq otu_table taxa_are_rows sample_data sample_names
#'   nsamples prune_samples tax_table phyloseq
#' @importFrom microbiome transform
#' @export
pairwise_taxa <- function(ps, t0, t1, t2, norm = "TSS") {
  if (norm == "TSS") {
    ps_norm <- phyloseq::transform_sample_counts(ps, function(x) x / sum(x))
  } else {
    tmp     <- microbiome::transform(ps, "clr")
    ps_norm <- phyloseq::transform_sample_counts(tmp, function(z) { z <- exp(z); z / sum(z) })
  }

  g  <- sort(unique(as.integer(phyloseq::sample_data(ps_norm)$group)))
  g1 <- phyloseq::prune_samples(phyloseq::sample_data(ps_norm)$group == g[2L], ps_norm)
  n1 <- phyloseq::nsamples(g1)
  g0 <- phyloseq::prune_samples(phyloseq::sample_data(ps_norm)$group == g[1L], ps_norm)
  n0 <- phyloseq::nsamples(g0)

  otutab_g0   <- as(phyloseq::otu_table(g0), "matrix")
  if (phyloseq::taxa_are_rows(g0)) otutab_g0 <- t(as.matrix(otutab_g0))

  use              <- nrow(otutab_g0)
  n.taxa           <- ncol(otutab_g0)
  taxon_names      <- colnames(otutab_g0)
  taxon_name_pairs <- character(0L)
  pseudo_otu       <- NULL

  for (i in seq_len(n.taxa - 1L)) {
    pairotu_subgroup0 <- t(matrix(otutab_g0[, i], nrow = n.taxa - i, ncol = use, byrow = TRUE))
    pairotu_subgroup1 <- otutab_g0[, (i + 1L):n.taxa, drop = FALSE]

    taxon_name_pairs  <- c(
      taxon_name_pairs,
      paste(rep(taxon_names[i], n.taxa - i), taxon_names[(i + 1L):n.taxa], sep = "-")
    )
    block      <- rbind(pairotu_subgroup0, pairotu_subgroup1)
    pseudo_otu <- if (is.null(pseudo_otu)) block else cbind(pseudo_otu, block)
  }

  idx.keep.freq0 <- apply(pseudo_otu, 2, function(x) mean(x == 0)) < 0.8
  idx.keep.avg   <- apply(pseudo_otu, 2, function(x) mean(x)) > 0.001
  idx.keep       <- idx.keep.avg & idx.keep.freq0
  pseudo_otu     <- pseudo_otu[, idx.keep, drop = FALSE]

  samdf <- data.frame(
    group    = c(rep(g[1L], n0), rep(g[2L], n1)),
    row.names = c(phyloseq::sample_names(g0), phyloseq::sample_names(g1)),
    check.names = FALSE
  )
  samdata_new <- phyloseq::sample_data(samdf)

  rownames(pseudo_otu) <- rownames(samdata_new)
  colnames(pseudo_otu) <- taxon_name_pairs[idx.keep]
  otu_tab <- phyloseq::otu_table(t(pseudo_otu), taxa_are_rows = TRUE)

  min.without.zero <- apply(pseudo_otu, 2, function(x) min(x[x != 0]))
  m0  <- colMeans(pseudo_otu[seq_len(n0), , drop = FALSE])
  m1  <- colMeans(pseudo_otu[(n0 + 1L):(n0 + n1), , drop = FALSE])
  lfc <- abs(log2((m0 + min.without.zero) / (m1 + min.without.zero)))

  col_mean <- colMeans(pseudo_otu)
  col_var  <- apply(pseudo_otu, 2, var)
  col_zero <- apply(pseudo_otu, 2, function(x) mean(x == 0))
  col_sum  <- colSums(pseudo_otu)

  DA_ind <- ifelse(lfc < t0, "I_0", ifelse(lfc > t1 & lfc < t2, "I_1", "I_B"))

  tax_df <- data.frame(
    Pseudo_taxon  = taxon_name_pairs[idx.keep],
    DA_ind        = DA_ind,
    LFC           = lfc,
    row.names     = taxon_name_pairs[idx.keep],
    stringsAsFactors = FALSE
  )
  tax_data  <- phyloseq::tax_table(as.matrix(tax_df))
  ps_pseudo <- phyloseq::phyloseq(otu_tab, samdata_new, tax_data)

  RA0 <- rowMeans(as.matrix(
    if (phyloseq::taxa_are_rows(g0)) phyloseq::otu_table(g0) else t(phyloseq::otu_table(g0))
  ))
  RA1 <- rowMeans(as.matrix(
    if (phyloseq::taxa_are_rows(g1)) phyloseq::otu_table(g1) else t(phyloseq::otu_table(g1))
  ))
  RA0 <- pmin(pmax(RA0, 0), 1)
  RA1 <- pmin(pmax(RA1, 0), 1)

  pair_names  <- colnames(pseudo_otu)
  pair_split  <- strsplit(pair_names, "-", fixed = TRUE)
  otu1_names  <- vapply(pair_split, `[`, character(1L), 1L)
  otu2_names  <- vapply(pair_split, `[`, character(1L), 2L)

  out <- data.frame(
    pair   = pair_names,
    otu1   = otu1_names,
    otu2   = otu2_names,
    lfc    = lfc,
    mean   = col_mean,
    var    = col_var,
    zero   = col_zero,
    sumRA  = col_sum,
    DA_ind = DA_ind,
    RA_g0  = RA0[otu1_names],
    RA_g1  = RA1[otu2_names],
    idx    = seq_along(pair_names),
    row.names   = pair_names,
    check.names = FALSE
  )

  list(pairs = out, RA0 = RA0, RA1 = RA1, ps_pseudo = ps_pseudo)
}

#' Build a labelled training dataset from pseudo-taxa
#'
#' Samples pseudo-taxa pairs from the `I_0` and `I_1` sets using
#' abundance-stratified weights so that the training data reflect the marginal
#' abundance distribution of the original data. The result is a `phyloseq`
#' object with `isDA` labels in its `tax_table`.
#'
#' @param ps        Original `phyloseq` object.
#' @param ps_pseudo `phyloseq` object of pseudo-taxa (from [pairwise_taxa()]).
#' @param pairs     `data.frame` of pair information (from [pairwise_taxa()]).
#' @param RA0       Named numeric vector of mean relative abundances in group 0.
#' @param RA1       Named numeric vector of mean relative abundances in group 1.
#' @param prop_DA   Proportion of training taxa to be DA (default `0.20`).
#' @param nbins     Number of abundance bins for stratified sampling (default `5`).
#' @return A `phyloseq` object with `isDA` and `LFC` columns in `tax_table`.
#' @importFrom phyloseq otu_table taxa_are_rows sample_data ntaxa sample_names
#'   merge_phyloseq tax_table
#' @export
training_data <- function(ps, ps_pseudo, pairs, RA0, RA1, prop_DA, nbins = 5L) {
  n_I1 <- round(prop_DA * phyloseq::ntaxa(ps))
  n_I0 <- phyloseq::ntaxa(ps) - n_I1

  breaks <- seq(0, 1, length.out = nbins + 1L)

  f0 <- as.numeric(table(cut(RA0, breaks, include.lowest = TRUE))) / length(RA0)
  f1 <- as.numeric(table(cut(RA1, breaks, include.lowest = TRUE))) / length(RA1)

  I1_set <- subset(pairs, DA_ind == "I_1", select = c(idx, RA_g0, RA_g1, otu1, otu2))
  I0_set <- subset(pairs, DA_ind == "I_0", select = c(idx, RA_g0, RA_g1, otu1, otu2))
  stopifnot(nrow(I1_set) > 0L, nrow(I0_set) > 0L)

  .bin_weights <- function(set) {
    bin0 <- pmax(1L, cut(set$RA_g0, breaks, labels = FALSE))
    bin1 <- pmax(1L, cut(set$RA_g1, breaks, labels = FALSE))
    g0_freq <- as.numeric(table(cut(set$RA_g0, breaks, include.lowest = TRUE))) / nrow(set)
    g1_freq <- as.numeric(table(cut(set$RA_g1, breaks, include.lowest = TRUE))) / nrow(set)
    w <- pmin(
      f0[bin0] / (g0_freq[bin0] + 1e-7),
      f1[bin1] / (g1_freq[bin1] + 1e-7)
    )
    w[!is.finite(w)] <- 0
    w
  }

  weight_I1 <- .bin_weights(I1_set)
  weight_I0 <- .bin_weights(I0_set)

  pick_I1 <- if (sum(weight_I1) > 0)
    sample(I1_set$idx, size = min(n_I1, nrow(I1_set)), prob = weight_I1, replace = FALSE)
  else integer(0L)

  pick_I0 <- if (sum(weight_I0) > 0)
    sample(I0_set$idx, size = min(n_I0, nrow(I0_set)), prob = weight_I0, replace = FALSE)
  else integer(0L)

  keep <- c(pick_I1, pick_I0)

  g      <- sort(unique(as.integer(phyloseq::sample_data(ps)$group)))
  g0_ps  <- phyloseq::prune_samples(phyloseq::sample_data(ps)$group == g[1L], ps)
  group0 <- as(phyloseq::otu_table(g0_ps), "matrix")
  if (!phyloseq::taxa_are_rows(g0_ps)) group0 <- t(group0)

  sub    <- pairs[keep, , drop = FALSE]
  otuTab <- cbind(group0[sub$otu1, , drop = FALSE], group0[sub$otu2, , drop = FALSE])
  rownames(otuTab) <- paste(sub$otu1, sub$otu2, sep = "-")
  colnames(otuTab) <- phyloseq::sample_names(ps)

  otuTab <- phyloseq::otu_table(otuTab, taxa_are_rows = TRUE)

  isDA <- ifelse(
    rownames(otuTab) %in% paste(I1_set$otu1, I1_set$otu2, sep = "-"), "I_1", "I_0"
  )
  LFC  <- sub$lfc
  tax  <- cbind(LFC, isDA)
  rownames(tax) <- rownames(otuTab)
  tax  <- phyloseq::tax_table(as.matrix(tax))

  phyloseq::merge_phyloseq(otuTab, tax, phyloseq::sample_data(ps_pseudo))
}

#' Apply a registry of DA methods to a single dataset
#'
#' Runs each method in `methods` on `data` inside a [.safe()] wrapper so that
#' failures of individual methods do not abort the pipeline.
#'
#' @param data    A `phyloseq` object.
#' @param methods A named list of method functions (see [adam_default_methods()]
#'   for the contract). Defaults to the built-in registry.
#' @return A named list of `data.frame` results, one per method, keyed by the
#'   names of `methods`. Elements are `NULL` if the corresponding method failed.
#' @seealso [adam_default_methods()]
#' @export
apply_methods_stat <- function(data, methods = adam_default_methods()) {
  .validate_methods(methods)
  lapply(methods, function(fn) .safe(fn(data)))
}

#' Permutation–bootstrap evaluation of DA methods
#'
#' Generates `B` bootstrap replicates of the training dataset by:
#' 1. Permuting `I_0` (non-DA) rows across all samples.
#' 2. Bootstrapping `I_1` (DA) rows within each group.
#'
#' Each replicate is analysed with [apply_methods_stat()]. The replicates are
#' independent and can be evaluated in parallel via `ncores`.
#'
#' @param ps_train A labelled training `phyloseq` object (from [training_data()]).
#' @param B        Number of bootstrap replicates (default `100`).
#' @param seed     Optional integer seed for reproducibility. When `ncores > 1`
#'   the RNG kind is switched to `"L'Ecuyer-CMRG"` so that parallel streams are
#'   reproducible; results are then reproducible for a *fixed* `ncores` and
#'   `seed`, but may differ if `ncores` changes.
#' @param methods  A named list of method functions (see [adam_default_methods()]).
#' @param ncores   Number of CPU cores for the bootstrap loop (default `1`).
#'   Values `> 1` use [parallel::mclapply()]. On Windows, `mclapply()` falls
#'   back to sequential execution.
#' @return A list of length `B`, each element being the output of
#'   [apply_methods_stat()] for one replicate.
#' @importFrom phyloseq tax_table otu_table taxa_are_rows sample_data
#' @importFrom parallel mclapply
#' @export
perm_boot <- function(ps_train, B, seed = NULL,
                      methods = adam_default_methods(), ncores = 1L) {
  .validate_methods(methods)

  data_trim <- trim_prev(ps_train, minPrev = 0.05, minNonZero = 3L)

  lab   <- as.vector(phyloseq::tax_table(data_trim)[, "isDA"])
  id_I0 <- which(lab == "I_0")
  id_I1 <- which(lab == "I_1")

  grp <- as.vector(phyloseq::sample_data(data_trim)[["group"]])
  g   <- sort(unique(grp))
  if (length(g) != 2L) stop("Expected exactly 2 groups in 'group'.")
  idx0 <- which(grp == g[1L]); idx1 <- which(grp == g[2L])
  n0 <- length(idx0); n1 <- length(idx1)

  # Extract OTU matrix (taxa x samples) ONCE, then copy per replicate.
  M0 <- as(phyloseq::otu_table(data_trim), "matrix")
  if (!phyloseq::taxa_are_rows(data_trim)) M0 <- t(M0)

  one_rep <- function(i) {
    M <- M0

    ## 1) Permute I_0 rows across all samples
    if (length(id_I0)) {
      M[id_I0, ] <- t(apply(M[id_I0, , drop = FALSE], 1, sample, replace = FALSE))
    }

    ## 2) Bootstrap I_1 rows within each group
    if (length(id_I1)) {
      boot0 <- sample(idx0, size = n0, replace = TRUE)
      boot1 <- sample(idx1, size = n1, replace = TRUE)
      M[id_I1, idx0] <- M[id_I1, boot0, drop = FALSE]
      M[id_I1, idx1] <- M[id_I1, boot1, drop = FALSE]
    }

    tmp <- data_trim
    phyloseq::otu_table(tmp) <- phyloseq::otu_table(M, taxa_are_rows = TRUE)
    apply_methods_stat(tmp, methods = methods)
  }

  if (ncores > 1L) {
    if (!is.null(seed)) {
      RNGkind("L'Ecuyer-CMRG")
      set.seed(seed)
    }
    parallel::mclapply(seq_len(B), one_rep, mc.cores = ncores)
  } else {
    if (!is.null(seed)) set.seed(seed)
    lapply(seq_len(B), one_rep)
  }
}

#' Select the best DA method from bootstrap results
#'
#' Scores each candidate method across all bootstrap replicates (Type I error,
#' Sensitivity, FDR) and selects the method with the highest average sensitivity
#' among those whose average FDR does not exceed `fdr_cap`.
#'
#' Method names are inferred dynamically from the bootstrap results, so any
#' custom method registry passed to [perm_boot()] is handled automatically.
#'
#' @param ps_train     Labelled training `phyloseq` object.
#' @param test_sets    List of bootstrap results from [perm_boot()].
#' @param alpha        Significance threshold (default `0.05`).
#' @param fdr_cap      Maximum acceptable average FDR for a method to be
#'                     eligible for selection (default `0.1`). User-specified.
#' @param method_names Optional character vector of method names to score. If
#'                     `NULL` (default) they are inferred from `test_sets`.
#' @return A named list:
#'   * `best_method` — character name of the selected method (or `NA`)
#'   * `summary`     — `data.frame` of average metrics for all methods
#' @importFrom phyloseq tax_table taxa_names
#' @export
best_method <- function(ps_train, test_sets, alpha, fdr_cap, method_names = NULL) {
  data_trim <- trim_prev(ps_train, minPrev = 0.1, minNonZero = 3L)
  lab   <- as.vector(phyloseq::tax_table(data_trim)[, "isDA"])
  id_I0 <- which(lab == "I_0")
  id_I1 <- which(lab == "I_1")
  tax   <- phyloseq::taxa_names(data_trim)

  # Infer method names from the first non-null replicate if not supplied
  if (is.null(method_names)) {
    non_null <- Filter(Negate(is.null), test_sets)
    if (length(non_null) == 0L)
      stop("All bootstrap replicates are NULL; cannot select a method.")
    method_names <- names(non_null[[1L]])
  }

  avg <- function(x) colMeans(x, na.rm = TRUE)

  score_one <- function(df) {
    if (is.null(df) || is.null(df$adjP)) return(rep(NA_real_, 3L))
    v <- df$adjP
    if (is.null(names(v)) && !is.null(rownames(df))) names(v) <- rownames(df)
    a <- rep(NA_real_, length(tax)); names(a) <- tax
    common <- intersect(names(v), tax)
    a[common] <- v[common]
    eval_sums(a, id_I0, id_I1, alpha)
  }

  mats <- lapply(method_names, function(.) {
    matrix(NA_real_, nrow = length(test_sets), ncol = 3L)
  })
  names(mats) <- method_names

  for (i in seq_along(test_sets)) {
    r <- test_sets[[i]]
    if (is.null(r)) next
    for (m in method_names) {
      mats[[m]][i, ] <- score_one(r[[m]])
    }
  }

  tab <- do.call(rbind, lapply(mats, avg))
  colnames(tab) <- c("Type I error rate", "Sensitivity", "FDR")
  tab <- cbind(Method = rownames(tab), as.data.frame(tab), row.names = NULL)

  ok   <- subset(tab, is.finite(FDR) & FDR <= fdr_cap)
  best <- if (nrow(ok) > 0L) ok[which.max(ok$Sensitivity), "Method"] else NA_character_

  list(best_method = best, summary = tab)
}

#' Apply the selected DA method to the original data
#'
#' Trims the phyloseq object, then looks up and runs the specified method from
#' the registry, appending taxonomy information to the result.
#'
#' @param ps      A `phyloseq` object.
#' @param method  Character string naming the method (a name in `methods`).
#'   Falls back to the first method in `methods` if missing, `NA`, or not found.
#' @param alpha   Significance threshold (passed for downstream consistency).
#' @param methods A named list of method functions (see [adam_default_methods()]).
#' @return A named list:
#'   * `method`       — the method used
#'   * `final_result` — `data.frame` of taxonomy + test results (or `NULL`)
#'   * `Orig_Trimmed` — the trimmed `phyloseq` object
#' @importFrom phyloseq tax_table
#' @export
original_alz <- function(ps, method, alpha, methods = adam_default_methods()) {
  .validate_methods(methods)
  ps2 <- trim_prev(ps, minPrev = 0.05, minNonZero = 3L)

  method <- if (missing(method) || is.null(method) || length(method) == 0L)
    NA_character_ else as.character(method)[1L]

  # Fall back to the first registry method if missing / not found
  if (is.na(method) || !nzchar(method) || !(method %in% names(methods))) {
    method <- names(methods)[1L]
  }

  fn  <- methods[[method]]
  fit <- .safe(fn(ps2))

  if (is.null(fit)) {
    return(list(method = method, final_result = NULL, Orig_Trimmed = ps2,
                eval_res = "no result"))
  }

  taxps2    <- as.data.frame(as.matrix(phyloseq::tax_table(ps2)))
  taxps2    <- taxps2[rownames(fit), , drop = FALSE]
  final_res <- cbind(taxps2, fit)

  list(method = method, final_result = final_res, Orig_Trimmed = ps2)
}
