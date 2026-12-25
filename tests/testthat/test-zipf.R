zipf_probs <- function(v, g) (1:v)^-g / sum((1:v)^-g)

test_that("estimate_zipf recovers a known exponent", {
  for (g in c(0.8, 1.07, 1.5)) {
    # expected counts, so there is no sampling error
    exact <- matrix(round(1e9 * zipf_probs(500, g)), 1)
    expect_equal(estimate_zipf(exact)$exponent, g, tolerance = 1e-4)

    set.seed(1)
    sampled <- t(rmultinom(5, 40000, zipf_probs(2000, g)))
    expect_equal(estimate_zipf(sampled)$exponent, g, tolerance = 0.02)
  }
})

test_that("the estimate maximizes the likelihood", {
  set.seed(2)
  x <- matrix(rmultinom(1, 5000, zipf_probs(300, 1.2)), 1)
  loglik <- function(g) sum(sort(x, decreasing = TRUE) * log(zipf_probs(300, g)))

  fit <- estimate_zipf(x)$exponent
  expect_gt(loglik(fit), loglik(fit + 0.01))
  expect_gt(loglik(fit), loglik(fit - 0.01))
})

test_that("shape is the fitted distribution in column order", {
  x <- cbind(a = c(1, 2), b = c(50, 50), c = c(10, 10), d = c(3, 0), e = c(0, 0))
  out <- estimate_zipf(x)
  p <- zipf_probs(5, out$exponent)

  expect_named(out$shape, colnames(x))
  expect_equal(sum(out$shape), 1)

  # a and d both occur 3 times, so they share ranks 3 and 4. e never occurs.
  expect_equal(unname(out$shape), c(mean(p[3:4]), p[1], p[2], mean(p[3:4]), p[5]))
  expect_equal(estimate_zipf(x[, 5:1])$shape, rev(out$shape))
})

test_that("equal counts give a flat shape", {
  out <- estimate_zipf(matrix(4, 3, 10))
  expect_equal(out$exponent, 0, tolerance = 1e-6)
  expect_equal(out$shape, rep(0.1, 10))
})

test_that("estimate_zipf works as a tidylda prior", {
  data <- tidylda::nih_sample_dtm
  eta <- 500 * estimate_zipf(data)$shape

  set.seed(3)
  model <- tidylda::tidylda(data, k = 3, eta = eta, iterations = 20, burnin = 10,
                            verbose = FALSE)
  expect_equal(dim(model$beta), c(3, ncol(data)))
})

test_that("estimate_zipf rejects data without a distribution to fit", {
  expect_error(estimate_zipf(matrix(0, 2, 3)), "two different words")
  expect_error(estimate_zipf(cbind(c(1, 2), 0)), "two different words")
  expect_error(estimate_zipf(matrix(0.5, 2, 2)), "whole numbers")
})

test_that("dropping words after the fit gives the right shape, before does not", {
  p <- zipf_probs(5000, 1.07)
  x <- matrix(round(1e9 * p), 1)
  keep <- -(1:50)
  truth <- rbind(p[keep] / sum(p[keep]))

  after <- estimate_zipf(x)$shape[keep]
  before <- estimate_zipf(x[, keep, drop = FALSE])$shape

  expect_lt(calc_hellinger(rbind(after / sum(after)), truth), 0.001)
  expect_gt(calc_hellinger(rbind(before), truth), 0.1)
})
