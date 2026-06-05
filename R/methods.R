# ============================================================
#   ADAM — individual differential-abundance test wrappers
# ============================================================

#' Wilcoxon rank-sum test on CLR-transformed counts
#'
#' Applies a centred log-ratio (CLR) transformation via
#' [microbiome::transform()] and then runs a Wilcoxon rank-sum test for each
#' taxon between the two groups defined by `sample_data(data)$group`.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `stat`, `pval`, and `adjP` (BH-adjusted
#'   p-values), one row per taxon.
#' @importFrom phyloseq otu_table taxa_are_rows sample_data
#' @importFrom microbiome transform
#' @importFrom stats wilcox.test p.adjust
#' @export
WilcoxTest_clr <- function(data) {
  data_norm <- microbiome::transform(data, transform = "clr")
  counts <- as(phyloseq::otu_table(data_norm), "matrix")
  if (!phyloseq::taxa_are_rows(data_norm)) counts <- t(counts)

  grp <- as.vector(phyloseq::sample_data(data_norm)[["group"]])
  g   <- sort(unique(grp))
  if (length(g) != 2L) stop("Expected exactly 2 groups in 'group'.")
  idx0 <- which(grp == g[1L]); idx1 <- which(grp == g[2L])

  stat     <- apply(counts, 1, function(x) wilcox.test(x[idx0], x[idx1], exact = FALSE)$statistic)
  pVals    <- apply(counts, 1, function(x) wilcox.test(x[idx0], x[idx1], exact = FALSE)$p.value)
  adjPVals <- p.adjust(pVals, method = "BH")

  out <- data.frame(stat = stat, pval = pVals, adjP = adjPVals)
  rownames(out) <- rownames(counts)
  out
}

#' Wilcoxon rank-sum test on TSS-normalised counts
#'
#' Applies total-sum scaling (TSS) normalisation and then runs a Wilcoxon
#' rank-sum test for each taxon between the two groups in
#' `sample_data(data)$group`.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `pval`, `adjP` (BH), and `stat`, one row
#'   per taxon.
#' @importFrom phyloseq otu_table taxa_are_rows sample_data transform_sample_counts
#' @importFrom stats wilcox.test p.adjust
#' @export
WilcoxTest_TSS <- function(data) {
  if (!phyloseq::taxa_are_rows(data)) {
    phyloseq::otu_table(data) <- t(phyloseq::otu_table(data))
  }

  data_norm <- phyloseq::transform_sample_counts(
    data, function(x) if (sum(x) > 0) x / sum(x) else x
  )
  counts <- as(phyloseq::otu_table(data_norm), "matrix")

  grp <- as.vector(phyloseq::sample_data(data_norm)[["group"]])
  g   <- sort(unique(grp))
  if (length(g) != 2L) stop("Expected exactly 2 groups in 'group'.")
  idx0 <- which(grp == g[1L]); idx1 <- which(grp == g[2L])

  stat  <- apply(counts, 1, function(x) wilcox.test(x[idx0], x[idx1], exact = FALSE)$statistic)
  pVals <- apply(counts, 1, function(x) wilcox.test(x[idx0], x[idx1], exact = FALSE)$p.value)

  out <- data.frame(pval = pVals, adjP = p.adjust(pVals, "BH"), stat = stat)
  rownames(out) <- rownames(counts)
  out
}

#' LinDA differential abundance test
#'
#' Wraps [MicrobiomeStat::linda()] for two-group comparison using the `group`
#' variable in `sample_data`.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `pval`, `adjP`, and `stat`.
#' @importFrom phyloseq otu_table taxa_are_rows sample_data
#' @export
LinDA_test <- function(data) {
  if (!phyloseq::taxa_are_rows(data)) {
    otu_matrix <- as.data.frame(t(phyloseq::otu_table(data)))
  } else {
    otu_matrix <- as.data.frame(phyloseq::otu_table(data))
  }
  group <- data.frame(group = phyloseq::sample_data(data)$group)

  linda.obj <- MicrobiomeStat::linda(otu_matrix, group, formula = "~group", alpha = 0.05)
  pVals    <- linda.obj[["output"]][["group"]][["pvalue"]]
  adjPVals <- linda.obj[["output"]][["group"]][["padj"]]
  stat     <- linda.obj[["output"]][["group"]][["stat"]]

  out <- data.frame(pval = pVals, adjP = adjPVals, stat = stat)
  out
}

#' DESeq2 differential abundance test
#'
#' Runs [DESeq2::DESeq()] on the phyloseq object with `~ group` design.
#' Positive-count size-factor estimation is used to handle zero-inflation.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `stat`, `pval`, and `adjP` (BH), one row
#'   per taxon.
#' @importFrom phyloseq taxa_are_rows otu_table sample_data
#' @importFrom DESeq2 estimateSizeFactors DESeq results
#' @importFrom stats p.adjust
#' @export
deseq2_method <- function(data) {
  if (!phyloseq::taxa_are_rows(data)) {
    phyloseq::otu_table(data) <- t(phyloseq::otu_table(data))
  }
  phyloseq::sample_data(data)$group <- factor(phyloseq::sample_data(data)$group)

  dds <- phyloseq::phyloseq_to_deseq2(data, design = ~group)
  dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq2::DESeq(dds)

  res <- DESeq2::results(dds, independentFiltering = FALSE)
  out <- data.frame(
    stat = res$stat,
    pval = res$pvalue,
    adjP = p.adjust(as.numeric(res$pvalue), method = "BH")
  )
  rownames(out) <- rownames(res)
  out
}

#' ANCOM-BC differential abundance test (v1)
#'
#' Wraps [ANCOMBC::ancombc()] for two-group comparison. Taxa with zero variance
#' are removed before testing.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `stat`, `pval`, and `adjP` (BH), one row
#'   per retained taxon.
#' @importFrom phyloseq taxa_are_rows otu_table prune_taxa
#' @importFrom ANCOMBC ancombc
#' @importFrom stats p.adjust var
#' @export
ANCOMBC_method <- function(data) {
  if (!phyloseq::taxa_are_rows(data)) {
    phyloseq::otu_table(data) <- t(phyloseq::otu_table(data))
  }

  otu_table_data <- as(phyloseq::otu_table(data), "matrix")
  variances <- apply(otu_table_data, 1, var)
  data2 <- phyloseq::prune_taxa(variances > 0, data)

  res <- ANCOMBC::ancombc(data2, formula = "group", prv_cut = 0.1)

  res_pval <- res[["res"]][["p_val"]][["group"]]
  names(res_pval) <- res[["res"]][["p_val"]][["taxon"]]
  res_adjP <- p.adjust(res_pval, method = "BH")
  res_stat <- res[["res"]][["W"]][["group"]]
  names(res_stat) <- res[["res"]][["p_val"]][["taxon"]]

  out <- data.frame(stat = res_stat, pval = res_pval, adjP = res_adjP)
  rownames(out) <- res[["res"]][["taxon"]]
  out
}

#' ANCOM-BC2 differential abundance test
#'
#' Wraps [ANCOMBC::ancombc2()] for two-group comparison. Taxa with zero variance
#' and those not passing a 20 % prevalence cut-off are removed before testing.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `pval`, `adjP` (method-internal q-value),
#'   and `adjP_BH` (BH-adjusted p-value), one row per retained taxon.
#' @importFrom phyloseq taxa_are_rows otu_table sample_data prune_taxa
#' @importFrom ANCOMBC ancombc2
#' @importFrom stats p.adjust var
#' @export
ancombc2_method <- function(data) {
  if (!phyloseq::taxa_are_rows(data)) {
    phyloseq::otu_table(data) <- t(phyloseq::otu_table(data))
  }
  phyloseq::sample_data(data)$group <- as.factor(phyloseq::sample_data(data)$group)

  otu_table_data <- as(phyloseq::otu_table(data), "matrix")
  variances <- apply(otu_table_data, 1, var)
  data2 <- phyloseq::prune_taxa(variances > 0, data)

  res <- ANCOMBC::ancombc2(
    data2,
    taxa_are_rows = TRUE,
    fix_formula   = "group",
    group         = "group",
    prv_cut       = 0.20
  )

  pVals        <- res[["res"]][["p_group1"]]
  adjPVals     <- res[["res"]][["q_group1"]]
  adjPVals_BH  <- p.adjust(pVals, method = "BH")

  out <- data.frame(pval = pVals, adjP = adjPVals, adjP_BH = adjPVals_BH)
  rownames(out) <- res[["res"]][["taxon"]]
  out
}

#' ALDEx2 differential abundance test
#'
#' Runs [ALDEx2::aldex()] with a Welch's t-test / Wilcoxon test and returns
#' results based on the Wilcoxon p-value (Bayesian p-value `wi.ep`).
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A named list:
#'   * `ALDEx2_w`: `data.frame` with columns `stat` (effect size), `pval`
#'     (Wilcoxon expected p), and `adjP` (BH).
#'   * `total`: the full ALDEx2 result object.
#' @importFrom phyloseq taxa_are_rows otu_table sample_data
#' @importFrom ALDEx2 aldex
#' @importFrom stats p.adjust
#' @export
aldex_method <- function(data) {
  counts <- if (!phyloseq::taxa_are_rows(data)) {
    data.frame(t(phyloseq::otu_table(data)))
  } else {
    data.frame(phyloseq::otu_table(data))
  }

  group <- phyloseq::sample_data(data)$group
  res   <- ALDEx2::aldex(counts, group, test = "t")

  res_stat    <- res$effect
  names(res_stat) <- rownames(res)
  res_pvalue_w  <- res$wi.ep
  res_adjP_w    <- p.adjust(res_pvalue_w, method = "BH")

  out_w <- data.frame(stat = res_stat, pval = res_pvalue_w, adjP = res_adjP_w)
  rownames(out_w) <- rownames(res)

  list(ALDEx2_w = out_w, total = res)
}

#' ZicoSeq differential abundance test
#'
#' Wraps [GUniFrac::ZicoSeq()] with standard prevalence and abundance filters.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `stat`, `pval`, `adjP` (BH), and
#'   `adjP2` (ZicoSeq-internal FDR), one row per tested feature.
#' @importFrom phyloseq otu_table taxa_are_rows sample_data
#' @importFrom GUniFrac ZicoSeq
#' @importFrom stats p.adjust
#' @export
ZicoSeq_method <- function(data) {
  otu_matrix <- as(phyloseq::otu_table(data), "matrix")
  if (!phyloseq::taxa_are_rows(data)) otu_matrix <- t(otu_matrix)
  feature_data <- otu_matrix[rowSums(otu_matrix) > 0, , drop = FALSE]
  meta_data    <- data.frame(phyloseq::sample_data(data))

  res <- GUniFrac::ZicoSeq(
    meta.dat          = meta_data,
    feature.dat       = feature_data,
    grp.name          = "group",
    feature.dat.type  = "count",
    prev.filter       = 0.2,
    mean.abund.filter = 0,
    max.abund.filter  = 0.002,
    min.prop          = 0
  )

  out <- data.frame(
    stat  = res$F0,
    pval  = res$p.raw,
    adjP  = p.adjust(as.numeric(res$p.raw), method = "BH"),
    adjP2 = res$p.adj.fdr
  )
  if (!is.null(rownames(feature_data))) rownames(out) <- rownames(feature_data)
  out
}

#' ADAPT differential abundance test
#'
#' Wraps [ADAPT::adapt()] for two-group comparison using the `group` variable.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `pval`, `adjP` (ADAPT internal),
#'   `adjP_BH` (BH), and `teststat`, one row per taxon.
#' @importFrom ADAPT adapt
#' @importFrom stats p.adjust
#' @export
ADAPT_method <- function(data) {
  adapt_res  <- ADAPT::adapt(data, cond.var = "group")
  pVals      <- adapt_res@details[["pval"]]
  adjPVals   <- adapt_res@details[["adjusted_pval"]]
  adjPVals_BH <- p.adjust(pVals, method = "BH")
  teststat   <- adapt_res@details[["teststat"]]

  out <- data.frame(pval = pVals, adjP = adjPVals, adjP_BH = adjPVals_BH, teststat = teststat)
  rownames(out) <- adapt_res@details[["Taxa"]]
  out
}

#' ADATEST differential abundance test
#'
#' Wraps [ADATEST::ADATEST()] for two-group comparison (groups coded as `"0"`
#' and `"1"`).
#'
#' @param data A `phyloseq` object with groups `"0"` and `"1"` in the `group`
#'   variable of `sample_data`.
#' @return A `data.frame` with columns `stat`, `pval`, and `adjP`.
#' @export
ADATEST_method <- function(data) {
  res <- ADATEST::ADATEST(
    data,
    group_var      = "group",
    group_levels   = c("0", "1"),
    t0             = 1.5,
    t1             = 3,
    p.adjust.method = "BH",
    empirical_adjust = FALSE
  )
  out <- data.frame(
    stat = res$test_statistic,
    pval = res$p_value,
    adjP = res$p_adj
  )
  rownames(out) <- rownames(res$Original_results$Original_results)
  out
}

#' CAMP differential abundance test
#'
#' Wraps [camp::camp()] for two-group comparison.
#'
#' @param data A `phyloseq` object with a `group` variable in `sample_data`.
#' @return A `data.frame` with columns `pval` and `adjP` (BH), one row per
#'   taxon.
#' @importFrom phyloseq otu_table sample_data tax_table
#' @importFrom stats p.adjust
#' @export
camp_method <- function(data) {
  OTU   <- as.data.frame(phyloseq::otu_table(data))
  group <- phyloseq::sample_data(data)$group

  camp_res  <- camp::camp(as.matrix(OTU), group)
  pVals     <- camp_res
  adjPVals  <- p.adjust(pVals, method = "BH")

  out <- data.frame(pval = pVals, adjP = adjPVals)
  rownames(out) <- rownames(phyloseq::tax_table(data))
  out
}
