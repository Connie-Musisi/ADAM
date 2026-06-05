# ============================================================
#   ADAM — internal helpers
# ============================================================

#' Safe wrapper for error-prone expressions
#'
#' Evaluates an expression and returns `NULL` instead of throwing an error.
#' Used throughout the pipeline so that the failure of a single
#' differential-abundance method does not abort the whole run.
#'
#' @param expr An R expression to evaluate.
#' @return The result of `expr`, or `NULL` if an error occurs.
#' @keywords internal
.safe <- function(expr) {
  tryCatch(expr, error = function(e) NULL)
}
