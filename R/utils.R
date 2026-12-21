# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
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
  keep <- rowSums(!is.finite(data)) == 0L
  list(X = data[keep, , drop = FALSE], keep = keep)
}


# Given the data matrix X and integer cluster labels, compute the per-cluster
# centres, sizes and within-cluster sums of squares, plus the totals.
# This is the single source of truth for full-space WCSS, so every method
# reports comparable numbers.
.cluster_stats <- function(X, cluster, k, w = NULL) {
  X <- as.matrix(X); p <- ncol(X)
  if (is.null(w)) w <- rep(1, nrow(X))
  centers  <- matrix(NA_real_, nrow = k, ncol = p)
  size     <- integer(k)
  wsize    <- numeric(k)
  withinss <- numeric(k)
  for (h in seq_len(k)) {
    rows <- which(cluster == h)
    size[h] <- length(rows)
    if (size[h] == 0L) { withinss[h] <- 0; next }
    sub <- X[rows, , drop = FALSE]; sw <- w[rows]
    wsize[h] <- sum(sw)
    mu  <- colSums(sub * sw) / sum(sw)
    centers[h, ] <- mu
    withinss[h]  <- sum(sweep(sub, 2, mu)^2 * sw)   # sum over rows and columns
  }
  grand <- colSums(X * w) / sum(w)
  totss <- sum(sweep(X, 2, grand)^2 * w)
  tot.w <- sum(withinss)
  list(centers = centers, size = size, wsize = wsize, withinss = withinss,
       tot.withinss = tot.w, totss = totss, betweenss = totss - tot.w)
}
###############################################################################
