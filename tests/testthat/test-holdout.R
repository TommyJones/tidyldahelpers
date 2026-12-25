dtm <- tidylda::nih_sample_dtm

test_that("holdout_tokens splits every token once", {
  set.seed(1)
  out <- holdout_tokens(dtm, prop = 0.2)

  expect_s4_class(out$train, "dgCMatrix")
  expect_true(validObject(out$train))
  expect_true(validObject(out$test))
  expect_equal(max(abs(out$train + out$test - dtm)), 0)
  expect_equal(dimnames(out$train), dimnames(dtm))
  expect_equal(dimnames(out$test), dimnames(dtm))
  expect_true(all(out$train@x > 0) && all(out$test@x > 0))

  n <- sum(dtm)
  expect_lt(abs(sum(out$test) - 0.2 * n), 5 * sqrt(n * 0.2 * 0.8))
})

test_that("holdout_tokens draws tokens, not whole counts", {
  set.seed(2)
  big <- matrix(1000, 200, 5)
  x <- as.vector(as.matrix(holdout_tokens(big, 0.3)$test))

  expect_equal(mean(x), 300, tolerance = 0.01)
  expect_equal(var(x), 210, tolerance = 0.2)
})

test_that("holdout_tokens follows the seed", {
  set.seed(3)
  a <- holdout_tokens(dtm)
  set.seed(3)
  b <- holdout_tokens(dtm)

  expect_identical(a, b)
  expect_false(identical(a, holdout_tokens(dtm)))
})

test_that("holdout_tokens rejects bad input", {
  expect_error(holdout_tokens(dtm, 0), "prop")
  expect_error(holdout_tokens(dtm, 1), "prop")
  expect_error(holdout_tokens(dtm, NA), "prop")
  expect_error(holdout_tokens(matrix(0.5, 2, 2)), "whole numbers")
  expect_error(holdout_tokens(matrix(-1, 2, 2)), "non-negative")
  expect_error(holdout_tokens(data.frame(a = 1)), "matrix")
})

test_that("calc_perplexity matches the definition", {
  set.seed(4)
  theta <- matrix(rexp(12), 4, 3)
  theta <- theta / rowSums(theta)
  beta <- matrix(rexp(30), 3, 10)
  beta <- beta / rowSums(beta)
  x <- matrix(rpois(40, 1), 4, 10)

  expected <- exp(-sum(x * log(theta %*% beta)) / sum(x))

  expect_equal(calc_perplexity(x, theta, beta), expected)
  expect_equal(calc_perplexity(Matrix::Matrix(x, sparse = TRUE), theta, beta), expected)
})

test_that("calc_perplexity gives the same answer in blocks", {
  # 6,000 topics make the block smaller than the number of non-zero counts
  set.seed(5)
  theta <- matrix(1 / 6000, 40, 6000)
  beta <- matrix(rexp(6000 * 60), 6000, 60)
  beta <- beta / rowSums(beta)
  x <- matrix(rpois(2400, 3) + 1, 40, 60)

  expect_gt(length(x), 1e7 / 6000)
  expect_equal(
    calc_perplexity(x, theta, beta),
    exp(-sum(x * log(theta %*% beta)) / sum(x))
  )
})

test_that("calc_perplexity has its known values", {
  flat <- matrix(1 / 8, 2, 8)
  theta <- matrix(0.5, 3, 2)
  expect_equal(calc_perplexity(matrix(2, 3, 8), theta, flat), 8)

  # a word the model says is impossible
  beta <- rbind(c(1, 0), c(1, 0))
  expect_equal(calc_perplexity(matrix(1, 3, 2), theta, beta), Inf)
  expect_equal(calc_perplexity(cbind(rep(1, 3), 0), theta, beta), 1)
})

test_that("calc_perplexity rejects mismatched input", {
  x <- matrix(1, 3, 2, dimnames = list(c("a", "b", "c"), c("u", "v")))
  theta <- matrix(0.5, 3, 2, dimnames = list(c("a", "b", "c"), NULL))
  beta <- matrix(0.5, 2, 2, dimnames = list(NULL, c("u", "v")))

  expect_equal(calc_perplexity(x, theta, beta), 2)
  expect_error(calc_perplexity(x, theta[c(2, 1, 3), ], beta), "row names")
  expect_error(calc_perplexity(x, theta, beta[, 2:1]), "column names")
  expect_error(calc_perplexity(x[1:2, ], theta, beta), "one row for each row")
  expect_error(calc_perplexity(x, theta, beta[1, , drop = FALSE]), "nrow\\(beta\\)")
  expect_error(calc_perplexity(x * 0, theta, beta), "no tokens")
})
