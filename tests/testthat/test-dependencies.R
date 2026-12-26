test_that("loading lori imports data.table without attaching it", {
  expect_false("package:data.table" %in% search())
  expect_true(isNamespaceLoaded("data.table"))
})

test_that("cv.lori builds parameter grid using imported data.table", {
  set.seed(123)
  X <- matrix(rnorm(20), nrow = 10)
  Y <- matrix(rpois(10, 1:10), nrow = 5)
  res <- cv.lori(Y, X, N = 2, len = 2)

  expect_type(res, "list")
  expect_named(res, c("lambda1", "lambda2", "errors"))
  expect_equal(nrow(res$errors), 4L)
})
