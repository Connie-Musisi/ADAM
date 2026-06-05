#' ADAM: Adaptive Differential Abundance Method
#'
#' @description
#' The ADAM package implements an adaptive pipeline for differential abundance
#' analysis of microbiome count data. Rather than committing to a single
#' statistical test, ADAM uses a bootstrap-based evaluation strategy on
#' labelled pseudo-taxa to select the best-performing method for each dataset.
#'
#' ## Workflow
#'
#' 1. **[thresholds()]** — compute data-driven LFC thresholds.
#' 2. **[pairwise_taxa()]** — construct pairwise pseudo-taxa with known labels.
#' 3. **[training_data()]** — assemble an abundance-stratified training set.
#' 4. **[perm_boot()]** — evaluate candidate methods via bootstrap.
#' 5. **[best_method()]** — select the best method.
#' 6. **[original_alz()]** — apply the selected method to the real data.
#'
#' The convenience wrapper **[ADAM_main()]** runs all steps in sequence.
#'
#' ## Candidate methods
#'
#' | Function | Package |
#' |---|---|
#' | [WilcoxTest_TSS()] | base R |
#' | [WilcoxTest_clr()] | microbiome |
#' | [aldex_method()] | ALDEx2 |
#' | [ancombc2_method()] | ANCOMBC |
#' | [deseq2_method()] | DESeq2 |
#' | [ZicoSeq_method()] | GUniFrac |
#' | [ADAPT_method()] | ADAPT |
#' | []
#'
#' @keywords internal
"_PACKAGE"
