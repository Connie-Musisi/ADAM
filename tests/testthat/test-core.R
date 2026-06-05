test_that("eval_sums returns correct structure", {
  set.seed(1)
  pval <- c(runif(10, 0.1, 1), runif(10, 0, 0.04))
  names(pval) <- paste0("taxon", seq_along(pval))

  result <- eval_sums(pval, I0_id = 1:10, I1_id = 11:20, alpha = 0.05)

  expect_length(result, 3)
  expect_named(result, c("Type_I_error", "Sensitivity", "FDR"))
  expect_true(all(result >= 0 & result <= 1))
})

test_that("eval returns correct structure", {
  pval <- c(0.01, 0.5, 0.03, 0.8)
  isDA <- c("TRUE", "FALSE", "TRUE", "FALSE")

  result <- eval(alpha = 0.05, pval = pval, isDA = isDA)

  expect_type(result, "list")
  expect_named(result, c("FDR", "Sensitivity", "Specificity", "Type_1_error", "Power"))
  expect_equal(result$Sensitivity, 1)
  expect_equal(result$FDR, 0)
})

test_that(".safe returns NULL on error", {
  expect_null(ADAM:::.safe(stop("error")))
})

test_that(".safe returns value on success", {
  expect_equal(ADAM:::.safe(1 + 1), 2)
})

test_that("adam_default_methods is a valid registry", {
  m <- adam_default_methods()
  expect_type(m, "list")
  expect_true(all(nzchar(names(m))))
  expect_true(all(vapply(m, is.function, logical(1))))
  expect_false(anyDuplicated(names(m)) > 0)
})

test_that(".validate_methods rejects bad registries", {
  expect_error(ADAM:::.validate_methods(list()), "non-empty")
  expect_error(ADAM:::.validate_methods(list(WilcoxTest_TSS)), "named")
  expect_error(ADAM:::.validate_methods(list(a = 1)), "must be a function")
  expect_error(ADAM:::.validate_methods(list(a = identity, a = identity)), "unique")
})

test_that("custom methods can be added to the registry", {
  my_fn <- function(data) data.frame(adjP = 0.5)
  m <- c(adam_default_methods(), list(MyTest = my_fn))
  expect_true("MyTest" %in% names(m))
  expect_silent(ADAM:::.validate_methods(m))
})
