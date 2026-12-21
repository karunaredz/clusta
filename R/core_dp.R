# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# core_dp.R
# The Dynamic Programming (DP) engines shared by every clustering method.
#
# Once points are placed on a single ORDER, an optimal partition into k
# clusters is a set of CONTIGUOUS
# segments. The DP finds those segment boundaries exactly by minimising the sum
# of per-segment "within-cluster sum of squares" (WCSS). Segment costs are read
# in O(1) from prefix sums, so the solver is fast and exact.
# =============================================================================


# -----------------------------------------------------------------------------
# 1-D exact DP clustering (the original clusta core), now with a choice of
# per-segment objective ("cost"):
#
#   "wcss"     : within-cluster sum of squares  (classic k-means objective)
#   "neyman"   : sum of Wh * Sh  = sum (n_h/N) * sd_h
#                (minimises downstream estimation variance)
#   "gaussian" : per-segment Gaussian negative log-likelihood core, (n_h/2)*log(var_h)
#                (model-based, with a small variance floor for a stable result)
#
# All three are additive over segments, and for "wcss"/"neyman" the optimal
# partition is contiguous, so this DP returns the global optimum.
#
#   x : numeric vector with one variable
#   k : number of clusters
#
# `tot.withinss` is always reported as WCSS for comparison. `obj_value`
# holds the value of the chosen objective at the optimum. Labels in `cluster`
# follow the sorted data. `order` maps them back to the input order.
# -----------------------------------------------------------------------------
cluster.dp <- function(x, k, cost = c("wcss", "neyman", "gaussian"),
                       w = NULL) {

  cost <- match.arg(cost)
  if (is.null(w)) w <- rep(1, length(x))
  if (length(w) != length(x)) stop("'w' must have one weight per value")
  keep <- is.finite(x)                       # drop NA / Inf
  x <- x[keep]; w <- as.numeric(w[keep])
  n <- length(x)
  k <- as.integer(k)
  if (k < 1L) stop("'k' must be >= 1")
  if (n < k) stop(sprintf("need at least k = %d points, got %d", k, n))
  if (length(unique(x)) < k)
    stop(sprintf("only %d distinct values but k = %d", length(unique(x)), k))

  ord <- order(x)                            # sort once
  xs  <- x[ord]
  ws  <- w[ord]
  weighted <- any(ws != 1)
  # variance floor keeps the Gaussian objective finite for tight/duplicate points
  v0 <- if (weighted) {
    mu <- sum(ws * xs) / sum(ws)
    sum(ws * (xs - mu)^2) / sum(ws)
  } else stats::var(xs)
  vfloor <- max(v0, 1e-8) * 1e-6

  # The recurrence runs in compiled code. For WCSS the optimal split points are
  # monotone, so each layer is filled by divide and conquer.
  cc  <- match(cost, c("wcss", "neyman", "gaussian")) - 1L
  res <- dp1d_cpp(xs, ws, k, cc, vfloor, TRUE)
  starts <- res$starts
  ends <- c(starts[-1L] - 1L, n)

  cluster  <- integer(n); centers <- numeric(k)
  size     <- integer(k); withinss <- numeric(k)
  for (h in seq_len(k)) {
    idx <- starts[h]:ends[h]
    cluster[idx] <- h
    seg <- xs[idx]; sw <- ws[idx]
    centers[h] <- if (weighted) sum(sw * seg) / sum(sw) else mean(seg)
    size[h] <- length(seg)
    withinss[h] <- sum(sw * (seg - centers[h])^2)
  }

  # internal split points = midpoints between neighbouring clusters
  internal <- if (k >= 2L)
    vapply(seq_len(k - 1L),
           function(h) (xs[ends[h]] + xs[starts[h + 1L]]) / 2, numeric(1))
  else numeric(0)

  S1 <- sum(ws * xs); S0 <- sum(ws)
  list(cluster = cluster, order = ord, x_sorted = xs,
       boundaries = c(xs[1L], internal, xs[n]),
       centers = centers, size = size, withinss = withinss,
       tot.withinss = sum(withinss),          # always WCSS, for comparability
       obj_value = res$obj,                    # value of the CHOSEN objective
       cost = cost,
       totss = sum(ws * xs^2) - S1^2 / S0)
}


# -----------------------------------------------------------------------------
# Certified lower bound on the multivariate minimum sum-of-squares (MSSC).
#
# For any partition, the total WCSS is the sum over columns of that column's
# within-cluster SS. Optimising each column SEPARATELY with the exact 1-D DP can
# only do better, so the sum of the per-column optima is a valid lower bound on
# the true multivariate optimum. It is cheap (reuses cluster.dp) and always
# valid, which lets us report a guaranteed optimality gap for any method.
# -----------------------------------------------------------------------------
.mssc_lower_bound <- function(X, k, w = NULL) {
  X <- as.matrix(X)
  sum(vapply(seq_len(ncol(X)),
             function(d) {
               # If a coordinate has fewer than k distinct values, its relaxed
               # one-dimensional optimum is zero. Returning zero is both exact
               # for that coordinate and a valid contribution to the bound.
               if (length(unique(X[, d])) < k) return(0)
               cluster.dp(X[, d], k, cost = "wcss", w = w)$tot.withinss
             },
             numeric(1)))
}


# -----------------------------------------------------------------------------
# Multivariate ordered segment DP.
#
#   X : numeric matrix (n rows x p columns) ALREADY in the desired order
#   k : number of clusters
#
# Partitions the rows 1..n into k contiguous segments minimising the total
# multivariate WCSS. WCSS is separable across columns, so we keep prefix sums
# per column and each segment cost is O(p). Exact for ordered data.
#
# Returns cluster labels (in the given row order) plus centres and WCSS.
# -----------------------------------------------------------------------------
.segment_dp <- function(X, k, w = NULL) {

  X <- as.matrix(X)
  n <- nrow(X)
  k <- as.integer(k)
  if (n < k) stop(sprintf("need at least k = %d rows, got %d", k, n))
  if (is.null(w)) w <- rep(1, n)
  storage.mode(X) <- "double"

  res <- segdp_cpp(X, as.numeric(w), k)
  starts <- res$starts
  ends <- c(starts[-1L] - 1L, n)

  cluster <- integer(n)
  for (h in seq_len(k)) cluster[starts[h]:ends[h]] <- h
  list(cluster = cluster, tot.withinss = res$obj, starts = starts, ends = ends)
}
###############################################################################
