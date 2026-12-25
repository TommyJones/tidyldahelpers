
<!-- README.md is generated from README.Rmd. Please edit that file -->

# tidyldahelpers

<!-- badges: start -->

[![R-CMD-check](https://github.com/TommyJones/tidyldahelpers/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/TommyJones/tidyldahelpers/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Functions for evaluating LDA topic models, built to work with
[tidylda](https://github.com/TommyJones/tidylda). This package is in
early development, and its functions may change.

| Function | Purpose |
|----|----|
| `calc_hellinger()` | Hellinger distance between topics |
| `match_topics()` | Best one-to-one pairing of topics from two models, or a model and the truth |
| `holdout_tokens()` | Split a document term matrix by holding out random tokens |
| `calc_perplexity()` | Perplexity, held-out or not |
| `calc_coherence()` | Probabilistic, NPMI or UMass coherence, on words ranked by `beta` or `lambda` |
| `estimate_zipf()` | Exponent of Zipf’s law, and the smooth word distribution it implies |

## Installation

This also installs the development version of tidylda.

``` r
# install.packages("remotes")
remotes::install_github("TommyJones/tidyldahelpers")
```

## Example

``` r
library(tidylda)
library(tidyldahelpers)

set.seed(1)

# Hold out 20% of tokens, and drop words with none left to train on
split <- holdout_tokens(nih_sample_dtm, prop = 0.2)
words <- Matrix::colSums(split$train) > 0

train <- split$train[, words]
test <- split$test[, words]

fit <- function() tidylda(train, k = 5, iterations = 200, burnin = 150, verbose = FALSE)
model <- fit()

calc_perplexity(test, model$theta, model$beta)
#> [1] 1676.169

calc_coherence(model$beta, train, measure = "npmi")
#> [1] 0.04443910 0.25015696 0.20300962 0.05978840 0.08298107

# How similar are the topics if we fit the model again?
match_topics(model$beta, fit()$beta)
#> # A tibble: 5 × 3
#>   topic reference distance
#>   <int>     <int>    <dbl>
#> 1     1         2    0.593
#> 2     2         4    0.294
#> 3     3         5    0.399
#> 4     4         3    0.615
#> 5     5         1    0.440
```

## What belongs here

A function goes in once its definition is settled, usually because it is
published. Methods still being tested don’t, since being in a package
reads as a recommendation. If tidylda already does something, wrap it
instead of copying it.
