# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# utils.R  -  small internal helpers shared across methods.
# =============================================================================

# null-coalescing operator:  a %||% b  ==  a unless a is NULL, then b
`%||%` <- function(a, b) if (is.null(a)) b else a


# Coerce user input to a clean numeric matrix (rows = observations).
# Accepts a numeric vector (-> 1 column), matrix, or data.frame.
# Drops rows containing NA/Inf and remembers which rows were kept.
.as_data_matrix <- function(data) {
  if (is.data.frame(data)) data <- as.matrix(data)
  if (is.vector(data) && is.numeric(data)) data <- matrix(data, ncol = 1)
  if (!is.matrix(data) || !is.numeric(data))
    stop("'data' must be a numeric vector, matrix, or data.frame")
  keep <- apply(data, 1, function(r) all(is.finite(r)))
  list(X = data[keep, , drop = FALSE], keep = keep)
}


# Given the data matrix X and integer cluster labels, compute the per-cluster
# centres, sizes and within-cluster sums of squares, plus the totals.
# This is the single source of truth for full-space WCSS, so every method
# reports comparable numbers.
.cluster_stats <- function(X, cluster, k) {
  X <- as.matrix(X); p <- ncol(X)
  centers  <- matrix(NA_real_, nrow = k, ncol = p)
  size     <- integer(k)
  withinss <- numeric(k)
  for (h in seq_len(k)) {
    rows <- which(cluster == h)
    size[h] <- length(rows)
    if (size[h] == 0L) { withinss[h] <- 0; next }
    sub <- X[rows, , drop = FALSE]
    mu  <- colMeans(sub)
    centers[h, ] <- mu
    withinss[h]  <- sum(sweep(sub, 2, mu)^2)   # sum over rows and columns
  }
  grand <- colMeans(X)
  totss <- sum(sweep(X, 2, grand)^2)
  tot.w <- sum(withinss)
  list(centers = centers, size = size, withinss = withinss,
       tot.withinss = tot.w, totss = totss, betweenss = totss - tot.w)
}
###############################################################################
