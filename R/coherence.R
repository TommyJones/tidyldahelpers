#' Coherence of Topics
#' @description Score how often each topic's top words occur in the same documents.
#' @param beta Matrix whose rows are topics and columns are words. The highest values
#'   in each row pick the topic's top words, so \code{lambda} from a
#'   \code{\link[tidylda]{tidylda}} model works too. Must have column names.
#' @param data A document term matrix of counts used to judge co-occurrence: a
#'   \code{matrix} or a sparse matrix from the \code{Matrix} package. Its column names
#'   must include those of \code{beta}, in any order.
#' @param measure Which measure to calculate. See details.
#' @param m Number of top words for each topic.
#' @param min_count Words that occur fewer times than this in \code{data} can't be top
#'   words. Consider raising it for \code{lambda}, which often ranks very rare words
#'   first.
#' @return Returns a numeric vector with one entry per topic. Higher is more coherent.
#' @details Each measure is the average, over pairs of a topic's top words, of a
#'   function of document frequencies. Below, \code{a} ranks above \code{b}, \code{D}
#'   counts documents, and \code{P} is a share of documents.
#'   \describe{
#'     \item{prob}{Probabilistic coherence, \code{P(b | a) - P(b)}, from
#'       \code{\link[tidylda]{calc_prob_coherence}}.}
#'     \item{npmi}{Normalized pointwise mutual information (Bouma 2009; Aletras and
#'       Stevenson 2013), \code{log(P(a, b) / (P(a) P(b))) / -log(P(a, b))}. Between -1
#'       and 1. It is -1 for words that never occur together, and is set to 0 for two
#'       words that are both in every document, where it is not defined.}
#'     \item{umass}{Mimno and others (2011), \code{log((D(a, b) + 1) / D(a))}. They sum
#'       over pairs. For their value, multiply by \code{m * (m - 1) / 2}.}
#'   }
#'
#'   Words count as occurring together if they are in the same document. NPMI is often
#'   calculated on a sliding window of text instead, which gives different values. A
#'   document term matrix does not record word order, so measures that need a window,
#'   such as C_V, are not available.
#' @references
#' Aletras, N. and Stevenson, M. (2013). Evaluating topic coherence using distributional
#' semantics. \emph{IWCS}.
#'
#' Bouma, G. (2009). Normalized (pointwise) mutual information in collocation
#' extraction. \emph{GSCL}.
#'
#' Mimno, D., Wallach, H., Talley, E., Leenders, M. and McCallum, A. (2011). Optimizing
#' semantic coherence in topic models. \emph{EMNLP}.
#' @examples
#' data <- tidylda::nih_sample_dtm
#'
#' set.seed(1)
#' model <- tidylda::tidylda(
#'   data, k = 5, iterations = 50, burnin = 25, verbose = FALSE
#' )
#'
#' calc_coherence(model$beta, data, "npmi")
#'
#' # rank words by lambda, ignoring rare ones
#' calc_coherence(model$lambda, data, "npmi", min_count = 10)
#' @export
calc_coherence <- function(
  beta,
  data,
  measure = c("prob", "npmi", "umass"),
  m = 5,
  min_count = 1
) {
  measure <- match.arg(measure)
  data <- as_counts(data)

  if (! is.matrix(beta) || ! is.numeric(beta) || is.null(colnames(beta))) {
    stop("beta must be a numeric matrix with column names")
  }

  if (anyNA(beta)) {
    stop("beta contains NA values")
  }

  if (anyDuplicated(colnames(beta)) || anyDuplicated(colnames(data))) {
    stop("column names of beta and data must be unique")
  }

  if (! all(colnames(beta) %in% colnames(data))) {
    stop("every column name of beta must be a column name of data")
  }

  if (! is.numeric(m) || length(m) != 1 || is.na(m) || m < 2 || m != round(m)) {
    stop("m must be a whole number that is 2 or greater")
  }

  if (! is.numeric(min_count) || length(min_count) != 1 || is.na(min_count) ||
      min_count < 1) {
    stop("min_count must be a single number that is 1 or greater")
  }

  # put the words of data in the order of beta, then drop rare ones from both
  data <- data[, colnames(beta), drop = FALSE]
  keep <- Matrix::colSums(data) >= min_count

  if (sum(keep) < m) {
    stop("fewer than m words occur at least min_count times")
  }

  data <- data[, keep, drop = FALSE]
  beta <- beta[, keep, drop = FALSE]

  if (measure == "prob") {
    return(as.numeric(tidylda::calc_prob_coherence(beta, data, m = m)))
  }

  # document and co-document frequencies of every topic's top words
  top <- apply(beta, 1, function(x) order(x, decreasing = TRUE)[seq_len(m)])
  words <- sort(unique(as.vector(top)))
  present <- data[, words, drop = FALSE]
  present@x <- rep(1, length(present@x))
  co_docs <- as.matrix(Matrix::crossprod(present))

  pairs <- which(upper.tri(diag(m)), arr.ind = TRUE)

  score <- switch(measure, npmi = score_npmi, umass = score_umass)

  out <- apply(top, 2, function(x) {
    ids <- match(x, words)
    a <- ids[pairs[, 1]]
    b <- ids[pairs[, 2]]

    mean(score(co_docs[cbind(a, b)], diag(co_docs)[a], diag(co_docs)[b], nrow(data)))
  })

  unname(out)
}

# Scores for pairs of words. Arguments are the number of documents with both words,
# with the higher ranked word, with the lower ranked word, and in total.
score_npmi <- function(both, a, b, n) {
  out <- log(both * n / (a * b)) / -log(both / n)

  out[both == 0] <- -1
  out[both == n] <- 0

  out
}

score_umass <- function(both, a, b, n) {
  log((both + 1) / a)
}
