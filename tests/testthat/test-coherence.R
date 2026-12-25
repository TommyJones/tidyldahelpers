# Four documents. Document frequencies: a 4, b 2, c 2, d 1. b and c never meet; b and
# d meet once.
x <- rbind(
  c(a = 1, b = 3, c = 0, d = 1),
  c(1, 1, 0, 0),
  c(2, 0, 1, 0),
  c(1, 0, 5, 0)
)

topics <- rbind(
  c(0.1, 0.5, 0.0, 0.4), # b, d
  c(0.0, 0.5, 0.4, 0.1), # b, c
  c(0.5, 0.4, 0.1, 0.0)  # a, b
)
colnames(topics) <- colnames(x)

test_that("measures match values worked out by hand", {
  expect_equal(
    calc_coherence(topics, x, "npmi", m = 2),
    c(log((1 / 4) / (2 / 4 * 1 / 4)) / -log(1 / 4), -1, 0)
  )

  expect_equal(
    calc_coherence(topics, x, "umass", m = 2),
    c(log((1 + 1) / 2), log((0 + 1) / 2), log((2 + 1) / 4))
  )

  # P(b | a) - P(b)
  expect_equal(
    calc_coherence(topics, x, "prob", m = 2),
    c(1 / 2 - 1 / 4, 0 - 2 / 4, 2 / 4 - 2 / 4)
  )
})

test_that("measures average over all pairs", {
  # top words of topic 1 are b, d, a
  expect_equal(
    calc_coherence(topics, x, "umass", m = 3)[1],
    mean(c(log(2 / 2), log(3 / 2), log(2 / 1)))
  )
})

test_that("npmi limits hold", {
  # always together, but not in every document
  y <- cbind(a = c(1, 1, 0), b = c(2, 1, 0))
  beta <- rbind(c(a = 0.6, b = 0.4))
  expect_equal(calc_coherence(beta, y, "npmi", m = 2), 1)

  # in every document
  expect_equal(calc_coherence(beta, y[1:2, ], "npmi", m = 2), 0)
})

test_that("probabilistic coherence is tidylda's", {
  data <- tidylda::nih_sample_dtm
  set.seed(1)
  beta <- matrix(rexp(4 * ncol(data)), 4, dimnames = list(NULL, colnames(data)))

  expect_equal(
    calc_coherence(beta, data),
    as.numeric(tidylda::calc_prob_coherence(beta, data, m = 5))
  )
})

test_that("columns are matched by name", {
  for (measure in c("prob", "npmi", "umass")) {
    expected <- calc_coherence(topics, x, measure, m = 2)

    expect_equal(calc_coherence(topics, x[, c(3, 1, 4, 2)], measure, m = 2), expected)
    named <- `rownames<-`(topics, 1:3)
    expect_identical(calc_coherence(named, x, measure, m = 2), expected)
    expect_equal(calc_coherence(topics, cbind(z = 1, x), measure, m = 2), expected)
  }
})

test_that("min_count removes rare words from the ranking", {
  # d occurs once, so topic 1 becomes b, a
  for (measure in c("prob", "npmi", "umass")) {
    expect_equal(
      calc_coherence(topics, x, measure, m = 2, min_count = 2)[1],
      calc_coherence(rbind(c(a = 0.4, b = 0.6)), x, measure, m = 2)
    )
  }

  # words that never occur can't be top words, even by default
  absent <- cbind(topics, z = 0.9)
  expect_equal(
    calc_coherence(absent, cbind(x, z = 0), "umass", m = 2),
    calc_coherence(topics, x, "umass", m = 2)
  )
})

test_that("calc_coherence rejects bad input", {
  expect_error(calc_coherence(unname(topics), x), "column names")
  expect_error(calc_coherence(cbind(topics, z = 1), x), "every column name")
  expect_error(calc_coherence(topics, x, "c_v"), "should be one of")
  expect_error(calc_coherence(topics, x, m = 1), "m must be")
  expect_error(calc_coherence(topics, x, m = 5), "fewer than m")
  expect_error(calc_coherence(topics, x, min_count = 0), "min_count")
})
