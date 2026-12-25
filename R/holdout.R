#' Hold Out Random Tokens
#' @description Split a document term matrix into training and test sets by assigning
#'   each token to one of them at random. Every document appears in both, so a model
#'   fit to the training set has topic mixtures for the test set.
#' @param data A document term matrix of counts: a \code{matrix} or a sparse matrix
#'   from the \code{Matrix} package.
#' @param prop Probability that each token is held out.
#' @return Returns a list with two \code{\link[Matrix]{dgCMatrix-class}} objects,
#'   \code{train} and \code{test}, that sum to \code{data}. Both have the rows and
#'   columns of \code{data}, including any left with no tokens.
#' @details Each count is split by a binomial draw, which is the same as assigning its
#'   tokens independently. Set the seed with \code{\link{set.seed}}.
#'
#'   Short documents and rare words can lose all of their training tokens. If you drop
#'   empty rows or columns from \code{train}, drop the same ones from \code{test}.
#' @seealso \code{\link{calc_perplexity}}
#' @examples
#' data <- tidylda::nih_sample_dtm
#'
#' split <- holdout_tokens(data, prop = 0.2)
#'
#' sum(split$test) / sum(data)
#' @export
holdout_tokens <- function(data, prop = 0.2) {
  data <- as_counts(data)

  if (! is.numeric(prop) || length(prop) != 1 || is.na(prop) || prop <= 0 || prop >= 1) {
    stop("prop must be a single number between 0 and 1")
  }

  held_out <- as.numeric(stats::rbinom(length(data@x), data@x, prop))

  train <- test <- data
  train@x <- data@x - held_out
  test@x <- held_out

  list(train = Matrix::drop0(train), test = Matrix::drop0(test))
}

#' Perplexity of a Topic Model
#' @description Calculate the perplexity of a set of tokens given a model's topic
#'   mixtures and topics. Lower is better.
#' @param data A document term matrix of counts: a \code{matrix} or a sparse matrix
#'   from the \code{Matrix} package. For held-out perplexity, use \code{test} from
#'   \code{\link{holdout_tokens}}.
#' @param theta Matrix whose rows are documents and columns are topics. Rows must
#'   correspond to rows of \code{data}.
#' @param beta Matrix whose rows are topics and columns are words. Columns must
#'   correspond to columns of \code{data}.
#' @return Returns a single number. It is \code{Inf} if the model gives zero
#'   probability to a word that occurs.
#' @details Perplexity is \code{exp(-sum(data * log(theta \%*\% beta)) / sum(data))}.
#'   A model that spreads probability evenly over \code{V} words has perplexity
#'   \code{V}.
#'
#'   Perplexity on the data used to fit the model tends to improve as topics are added,
#'   whether or not they are real.
#' @examples
#' data <- tidylda::nih_sample_dtm
#'
#' set.seed(1)
#' split <- holdout_tokens(data)
#'
#' # tidylda needs every word to occur in the training data
#' words <- Matrix::colSums(split$train) > 0
#'
#' model <- tidylda::tidylda(
#'   split$train[, words], k = 5, iterations = 50, burnin = 25, verbose = FALSE
#' )
#'
#' calc_perplexity(split$test[, words], model$theta, model$beta)
#' @export
calc_perplexity <- function(data, theta, beta) {
  data <- as_counts(data)
  check_distributions(theta, "theta")
  check_distributions(beta, "beta")
  check_same_words(data, beta, "data", "beta")

  if (nrow(theta) != nrow(data)) {
    stop("theta must have one row for each row of data")
  }

  if (! is.null(rownames(theta)) && ! is.null(rownames(data)) &&
      ! identical(rownames(theta), rownames(data))) {
    stop("theta and data must have the same row names in the same order")
  }

  if (ncol(theta) != nrow(beta)) {
    stop("ncol(theta) must equal nrow(beta)")
  }

  if (length(data@x) == 0) {
    stop("data has no tokens")
  }

  # Only words that occur matter, so theta %*% beta is never formed in full. Work in
  # blocks to limit memory to about 80 MB for each of the two factors.
  doc <- data@i + 1L
  word <- rep(seq_len(ncol(data)), diff(data@p))
  words_by_topic <- t(beta)

  block <- max(1, floor(1e7 / ncol(theta)))
  log_lik <- 0

  for (start in seq(1, length(doc), by = block)) {
    n <- start:min(start + block - 1, length(doc))

    p <- rowSums(
      theta[doc[n], , drop = FALSE] * words_by_topic[word[n], , drop = FALSE]
    )

    log_lik <- log_lik + sum(data@x[n] * log(p))
  }

  exp(-log_lik / sum(data@x))
}
