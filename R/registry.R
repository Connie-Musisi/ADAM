# ============================================================
#   ADAM — method registry
# ============================================================

#' Default ADAM method registry
#'
#' @description
#' Returns the built-in set of differential-abundance methods used by ADAM,
#' as a **named list of functions**. Each entry maps a method name to a
#' function that accepts a single `phyloseq` object and returns a `data.frame`
#' containing (at minimum) a column named `adjP` with adjusted p-values, and
#' row names equal to the taxon identifiers.
#'
#' ## The method contract
#'
#' A valid ADAM method is any function `fn(data)` where:
#'
#' * `data` is a `phyloseq` object with a binary `group` variable in
#'   `sample_data`;
#' * the return value is a `data.frame` (or `NULL` on failure) with
#'   - row names = taxon IDs, and
#'   - a numeric column `adjP` (adjusted p-values).
#'
#' Any additional columns (`pval`, `stat`, ...) are preserved in the final
#' output but ignored during method selection.
#'
#' ## Adding your own method
#'
#' ```r
#' # A custom method must return a data.frame with an 'adjP' column
#' my_method <- function(data) {
#'   counts <- as(phyloseq::otu_table(data), "matrix")
#'   grp    <- phyloseq::sample_data(data)$group
#'   pv     <- apply(counts, 1, function(x)
#'             stats::kruskal.test(x, grp)$p.value)
#'   data.frame(pval = pv, adjP = stats::p.adjust(pv, "BH"),
#'              row.names = rownames(counts))
#' }
#'
#' methods <- c(adam_default_methods(), list(Kruskal = my_method))
#' res <- ADAM_main(my_ps, methods = methods)
#' ```
#'
#' @return A named list of functions, one per default method.
#' @seealso [ADAM_main()], [apply_methods_stat()]
#' @export
adam_default_methods <- function() {
  list(
    Aldex2       = function(data) {
      r <- aldex_method(data)
      if (is.null(r)) NULL else r$ALDEx2_w
    },
    `ANCOM-BC2`   = ancombc2_method,
    Wilcoxon_TSS  = WilcoxTest_TSS,
    DESeq2        = deseq2_method,
    ADAPT         = ADAPT_method,
    ZicoSeq       = ZicoSeq_method
  )
}

#' Validate a method registry
#'
#' Checks that `methods` is a non-empty, uniquely named list of functions.
#' Called internally by [ADAM_main()] and [apply_methods_stat()].
#'
#' @param methods A named list of method functions.
#' @return Invisibly, the validated `methods` list (errors otherwise).
#' @keywords internal
.validate_methods <- function(methods) {
  if (!is.list(methods) || length(methods) == 0L)
    stop("'methods' must be a non-empty named list of functions.")
  if (is.null(names(methods)) || any(!nzchar(names(methods))))
    stop("All entries in 'methods' must be named.")
  if (anyDuplicated(names(methods)))
    stop("Method names in 'methods' must be unique.")
  if (!all(vapply(methods, is.function, logical(1L))))
    stop("Every entry in 'methods' must be a function.")
  invisible(methods)
}
