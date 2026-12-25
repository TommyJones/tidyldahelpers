random_topics <- function(k, v) {
  x <- matrix(rexp(k * v), k, v)
  x / rowSums(x)
}

test_that("calc_hellinger matches the definition", {
  set.seed(1)
  x <- random_topics(3, 20)
  y <- random_topics(4, 20)

  expected <- outer(1:3, 1:4, Vectorize(function(i, j) {
    sqrt(sum((sqrt(x[i, ]) - sqrt(y[j, ]))^2) / 2)
  }))

  expect_equal(calc_hellinger(x, y), expected)
  expect_equal(diag(calc_hellinger(x)), rep(0, 3), tolerance = 1e-7)
  expect_equal(calc_hellinger(x), t(calc_hellinger(x)))
})

test_that("calc_hellinger is 1 for distributions with nothing in common", {
  expect_equal(calc_hellinger(diag(3)), 1 - diag(3))
})

test_that("calc_hellinger rejects bad input", {
  x <- rbind(c(a = 0.5, b = 0.5))

  expect_error(calc_hellinger(x * 2), "sum to 1")
  expect_error(calc_hellinger(rbind(c(-0.5, 1.5))), "probabilities")
  expect_error(calc_hellinger(c(0.5, 0.5)), "matrix")
  expect_error(calc_hellinger(x, diag(3)), "same number of columns")
  expect_error(calc_hellinger(x, rbind(c(b = 0.5, a = 0.5))), "same column names")
})

test_that("match_topics recovers a permutation", {
  set.seed(2)
  truth <- random_topics(6, 50)
  shuffle <- c(4, 1, 6, 2, 5, 3)

  out <- match_topics(truth[shuffle, ], truth)

  expect_s3_class(out, "tbl_df")
  expect_equal(out$topic, 1:6)
  expect_equal(out$reference, shuffle)
  expect_equal(out$distance, rep(0, 6), tolerance = 1e-7)
})

test_that("match_topics minimizes the total distance, not each one greedily", {
  # The first topic is closest to reference 1, but so is the second, which has no
  # good alternative
  topics <- rbind(c(0.8, 0.2, 0), c(1, 0, 0))
  reference <- rbind(c(0.9, 0.1, 0), c(0.5, 0.5, 0))
  d <- calc_hellinger(topics, reference)
  expect_equal(apply(d, 1, which.min), c(1, 1))

  out <- match_topics(topics, reference)
  expect_equal(out$reference, c(2, 1))
  expect_equal(out$distance, c(d[1, 2], d[2, 1]))
})

test_that("match_topics reports leftover topics on either side", {
  set.seed(3)
  truth <- random_topics(5, 50)

  few <- match_topics(truth[c(5, 2), ], truth)
  expect_equal(few$topic, c(1, 2, NA, NA, NA))
  expect_equal(few$reference, c(5, 2, 1, 3, 4))
  expect_equal(is.na(few$distance), c(FALSE, FALSE, TRUE, TRUE, TRUE))

  many <- match_topics(truth, truth[c(5, 2), ])
  expect_equal(many$topic, c(2, 5, 1, 3, 4))
  expect_equal(many$reference, c(2, 1, NA, NA, NA))

  one <- match_topics(truth[3, , drop = FALSE], truth[3, , drop = FALSE])
  expect_equal(nrow(one), 1)
})
