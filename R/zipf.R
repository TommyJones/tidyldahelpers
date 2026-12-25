#' Estimate Zipf's Law
#' @description Estimate the exponent of Zipf's law from a document term matrix, along
#'   with the smooth word distribution it implies.
#' @param data A document term matrix of counts: a \code{matrix} or a sparse matrix
#'   from the \code{Matrix} package.
#' @return Returns a list with
#'   \describe{
#'     \item{exponent}{The estimated exponent. Probability is proportional to
#'       \code{1 / rank^exponent}.}
#'     \item{shape}{Numeric vector with the fitted probability of each word, in the
#'       order of the columns of \code{data}. It sums to 1, and every entry is
#'       positive, even for words that never occur.}
#'   }
#' @details Words are ranked by total count, and the exponent is the maximum likelihood
#'   estimate for a power law over \code{ncol(data)} ranks. Words with the same count
#'   get the average of the probabilities for the ranks they share.
#'
#'   The \code{shape} can be used as the shape of the word prior in
#'   \code{\link[tidylda]{tidylda}}: under LDA, expected word frequencies are
#'   proportional to \code{eta}. Multiply it by the magnitude you want.
#'
#'   The estimate is biased when there are few tokens for the size of the vocabulary. If
#'   \code{data} has only words that occur, it tends to be too low, because the rare words
#'   that are missing would have made the tail longer. If it has a column for every
#'   possible word, it tends to be slightly too high, because ranks come from the same
#'   counts used to fit the curve (Pilgrim and Hills 2021).
#' @note Fit this before removing stopwords. Without its most frequent words, a corpus no
#'   longer follows a power law in rank, and the exponent comes out much too low. To get
#'   the shape for the words you keep, drop the others from \code{shape} and divide by
#'   the new sum.
#' @references
#' Pilgrim, C. and Hills, T. T. (2021). Bias in Zipf's law estimators. \emph{Scientific
#' Reports}, 11, 17309. \doi{10.1038/s41598-021-96214-w}
#' @examples
#' data <- tidylda::nih_sample_dtm
#'
#' zipf <- estimate_zipf(data)
#'
#' zipf$exponent
#'
#' # a word prior worth 500 tokens per topic
#' eta <- 500 * zipf$shape
#' @export
estimate_zipf <- function(data) {
  counts <- Matrix::colSums(as_counts(data))

  if (sum(counts > 0) < 2) {
    stop("data must contain at least two different words")
  }

  log_rank <- log(seq_along(counts))
  by_rank <- order(counts, decreasing = TRUE)

  # The negative log likelihood per token is convex in the exponent, and needs only the
  # average log rank of a token
  mean_log_rank <- sum(counts[by_rank] * log_rank) / sum(counts)

  exponent <- stats::optimize(
    function(g) g * mean_log_rank + log(sum(exp(-g * log_rank))),
    interval = c(0, 20),
    tol = 1e-8
  )$minimum

  shape <- counts
  shape[by_rank] <- exp(-exponent * log_rank)
  shape <- stats::ave(shape, counts)

  list(exponent = exponent, shape = shape / sum(shape))
}
