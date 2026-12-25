# Internal helpers

# Convert a document term matrix to a dgCMatrix of counts, without stored zeros
as_counts <- function(data) {
  if (! inherits(data, c("Matrix", "matrix"))) {
    stop("data must be a matrix or a sparse matrix from the Matrix package")
  }

  data <- methods::as(
    methods::as(methods::as(data, "dMatrix"), "generalMatrix"),
    "CsparseMatrix"
  )

  if (any(! is.finite(data@x)) || any(data@x < 0) || any(data@x != round(data@x))) {
    stop("data must contain non-negative whole numbers")
  }

  Matrix::drop0(data)
}

# Stop unless x is a matrix whose rows are probability distributions
check_distributions <- function(x, name) {
  if (! is.matrix(x) || ! is.numeric(x) || length(x) == 0) {
    stop(name, " must be a numeric matrix")
  }

  if (any(! is.finite(x)) || any(x < 0) || any(abs(rowSums(x) - 1) > 1e-6)) {
    stop("rows of ", name, " must be probabilities that sum to 1")
  }
}

# Stop if two sets of words are both named and differ. Order matters.
check_same_words <- function(x, y, name_x, name_y) {
  if (ncol(x) != ncol(y)) {
    stop(name_x, " and ", name_y, " must have the same number of columns")
  }

  if (! is.null(colnames(x)) && ! is.null(colnames(y)) &&
      ! identical(colnames(x), colnames(y))) {
    stop(name_x, " and ", name_y, " must have the same column names in the same order")
  }
}
