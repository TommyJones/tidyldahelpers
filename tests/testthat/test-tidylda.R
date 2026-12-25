test_that("the functions work together on a tidylda model", {
  data <- tidylda::nih_sample_dtm

  set.seed(1)
  split <- holdout_tokens(data)
  words <- Matrix::colSums(split$train) > 0

  fit <- function() {
    tidylda::tidylda(split$train[, words], k = 4, iterations = 40, burnin = 20,
                     verbose = FALSE)
  }
  model <- fit()
  other <- fit()

  held_out <- calc_perplexity(split$test[, words], model$theta, model$beta)
  expect_gt(held_out, 1)
  expect_lt(held_out, sum(words))

  expect_equal(sort(match_topics(model$beta, other$beta)$reference), 1:4)

  for (measure in c("prob", "npmi", "umass")) {
    expect_length(calc_coherence(model$beta, data, measure), 4)
    expect_true(all(is.finite(calc_coherence(model$lambda, data, measure, min_count = 5))))
  }
})
