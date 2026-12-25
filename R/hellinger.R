#' Hellinger Distance Between Topics
#' @description Calculate the Hellinger distance between every row of one matrix and
#'   every row of another.
#' @param x,y Numeric matrices with the same columns, whose rows are probability
#'   distributions, such as \code{beta} from two models with the same vocabulary. By
#'   default, rows of \code{x} are compared with each other.
#' @return Returns a matrix with a row for each row of \code{x} and a column for each
#'   row of \code{y}. Distances are between 0 (identical) and 1 (no outcomes in
#'   common).
#' @details The Hellinger distance between distributions \code{p} and \code{q} is
#'   \code{sqrt(sum((sqrt(p) - sqrt(q))^2) / 2)}.
#' @examples
#' p <- rbind(c(0.5, 0.5, 0), c(0, 0, 1))
#'
#' calc_hellinger(p)
#' @export
calc_hellinger <- function(x, y = x) {
  check_distributions(x, "x")
  check_distributions(y, "y")
  check_same_words(x, y, "x", "y")

  # Expand the square: the squared distance is the average of the row sums, which are
  # 1 up to rounding, minus the overlap. Rounding can take it slightly below zero.
  total <- outer(rowSums(x), rowSums(y), "+") / 2

  sqrt(pmax(total - tcrossprod(sqrt(x), sqrt(y)), 0))
}

#' Match Topics Between Two Models
#' @description Pair each topic in one model with at most one topic in another, so
#'   that the total Hellinger distance between paired topics is as small as possible.
#' @param beta Matrix whose rows are topics and columns are words, such as
#'   \code{beta} from a fitted model.
#' @param reference Matrix with the same columns to match against, such as the true
#'   topics of a simulated corpus or \code{beta} from another model.
#' @return Returns a \code{\link[tibble]{tibble}} with one row for each pair, then
#'   one for each topic left over, and columns
#'   \describe{
#'     \item{topic}{Row number in \code{beta}, or \code{NA}.}
#'     \item{reference}{Row number in \code{reference}, or \code{NA}.}
#'     \item{distance}{Hellinger distance between the two, or \code{NA}.}
#'   }
#' @details If the models have different numbers of topics, the extra topics of the
#'   larger one are left unmatched. The average distance of the pairs does not reflect
#'   them, so report how many there are.
#'
#'   Every topic of the smaller model gets a partner, even a poor one. Check
#'   \code{distance} before treating a pair as the same topic.
#'
#'   Pairs are found with \code{\link[clue]{solve_LSAP}}.
#' @examples
#' truth <- rbind(c(0.8, 0.1, 0.1), c(0.1, 0.8, 0.1), c(0.1, 0.1, 0.8))
#'
#' # same topics in a different order, with one missing
#' match_topics(truth[c(3, 1), ], truth)
#' @export
match_topics <- function(beta, reference) {
  distance <- calc_hellinger(beta, reference)

  # solve_LSAP needs at least as many columns as rows
  if (nrow(distance) <= ncol(distance)) {
    topic <- seq_len(nrow(distance))
    ref <- as.integer(clue::solve_LSAP(distance))
  } else {
    ref <- seq_len(ncol(distance))
    topic <- as.integer(clue::solve_LSAP(t(distance)))
  }

  pairs <- order(topic)
  topic <- topic[pairs]
  ref <- ref[pairs]

  paired <- distance[cbind(topic, ref)]

  extra_topic <- setdiff(seq_len(nrow(distance)), topic)
  extra_ref <- setdiff(seq_len(ncol(distance)), ref)

  tibble::tibble(
    topic = c(topic, extra_topic, rep(NA_integer_, length(extra_ref))),
    reference = c(ref, rep(NA_integer_, length(extra_topic)), extra_ref),
    distance = c(paired, rep(NA_real_, length(extra_topic) + length(extra_ref)))
  )
}
