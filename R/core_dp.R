# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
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
cluster.dp <- function(x, k, cost = c("wcss", "neyman", "gaussian")) {

  cost <- match.arg(cost)
  x <- x[is.finite(x)]                       # drop NA / Inf
  n <- length(x)
  k <- as.integer(k)
  if (k < 1L) stop("'k' must be >= 1")
  if (n < k) stop(sprintf("need at least k = %d points, got %d", k, n))
  if (length(unique(x)) < k)
    stop(sprintf("only %d distinct values but k = %d", length(unique(x)), k))

  ord <- order(x)                            # sort once
  xs  <- x[ord]
  S1  <- c(0, cumsum(xs))                    # prefix sum of values
  S2  <- c(0, cumsum(xs^2))                  # prefix sum of squared values
  # variance floor keeps the Gaussian objective finite for tight/duplicate points
  vfloor <- max(stats::var(xs), 1e-8) * 1e-6

  # cost of the sorted points i..j (1-based, inclusive), computed in O(1)
  seg_cost <- function(i, j) {
    m  <- j - i + 1L
    s1 <- S1[j + 1L] - S1[i]
    s2 <- S2[j + 1L] - S2[i]
    ss <- s2 - (s1 * s1) / m                 # within-segment sum of squares
    if (ss < 0) ss <- 0                      # guard tiny negative round-off
    switch(cost,
      wcss     = ss,
      neyman   = (m / n) * sqrt(ss / m),                 # Wh * Sh
      gaussian = (m / 2) * log(max(ss / m, vfloor))      # Gaussian NLL core
    )
  }

  # D[m, j] = best WCSS clustering points 1..j into m clusters
  # B[m, j] = start index of the m-th (last) cluster in that optimum
  INF <- .Machine$double.xmax
  D <- matrix(INF, nrow = k, ncol = n)
  B <- matrix(0L,  nrow = k, ncol = n)

  for (j in seq_len(n)) { D[1L, j] <- seg_cost(1L, j); B[1L, j] <- 1L }

  if (k >= 2L) for (m in 2:k) for (j in m:n) {
    best <- INF; arg <- m
    for (i in m:j) {                         # the m-th cluster starts at i
      v <- D[m - 1L, i - 1L] + seg_cost(i, j)
      if (v < best) { best <- v; arg <- i }
    }
    D[m, j] <- best; B[m, j] <- arg
  }

  # backtrack the optimal segment starts
  starts <- integer(k); j <- n
  for (m in k:1L) { starts[m] <- B[m, j]; j <- starts[m] - 1L }
  ends <- c(starts[-1L] - 1L, n)

  cluster  <- integer(n); centers <- numeric(k)
  size     <- integer(k); withinss <- numeric(k)
  for (h in seq_len(k)) {
    idx <- starts[h]:ends[h]
    cluster[idx] <- h
    seg <- xs[idx]
    centers[h] <- mean(seg); size[h] <- length(seg)
    withinss[h] <- sum((seg - centers[h])^2)
  }

  # internal split points = midpoints between neighbouring clusters
  internal <- if (k >= 2L)
    vapply(seq_len(k - 1L),
           function(h) (xs[ends[h]] + xs[starts[h + 1L]]) / 2, numeric(1))
  else numeric(0)

  list(cluster = cluster, order = ord, x_sorted = xs,
       boundaries = c(xs[1L], internal, xs[n]),
       centers = centers, size = size, withinss = withinss,
       tot.withinss = sum(withinss),          # always WCSS, for comparability
       obj_value = D[k, n],                    # value of the CHOSEN objective
       cost = cost,
       totss = S2[n + 1L] - (S1[n + 1L]^2) / n)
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
.mssc_lower_bound <- function(X, k) {
  X <- as.matrix(X)
  sum(vapply(seq_len(ncol(X)),
             function(d) {
               # If a coordinate has fewer than k distinct values, its relaxed
               # one-dimensional optimum is zero. Returning zero is both exact
               # for that coordinate and a valid contribution to the bound.
               if (length(unique(X[, d])) < k) return(0)
               cluster.dp(X[, d], k, cost = "wcss")$tot.withinss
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
.segment_dp <- function(X, k) {

  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  k <- as.integer(k)
  if (n < k) stop(sprintf("need at least k = %d rows, got %d", k, n))

  # prefix sums per column: P1[[d]][t+1] = sum of column d over first t rows
  P1 <- vector("list", p); P2 <- vector("list", p)
  for (d in seq_len(p)) {
    P1[[d]] <- c(0, cumsum(X[, d]))
    P2[[d]] <- c(0, cumsum(X[, d]^2))
  }

  # WCSS of rows i..j (1-based inclusive) summed over all p columns
  seg_cost <- function(i, j) {
    m <- j - i + 1L; tot <- 0
    for (d in seq_len(p)) {
      s1 <- P1[[d]][j + 1L] - P1[[d]][i]
      s2 <- P2[[d]][j + 1L] - P2[[d]][i]
      tot <- tot + (s2 - (s1 * s1) / m)
    }
    if (tot < 0) 0 else tot
  }

  INF <- .Machine$double.xmax
  D <- matrix(INF, nrow = k, ncol = n)
  B <- matrix(0L,  nrow = k, ncol = n)

  for (j in seq_len(n)) { D[1L, j] <- seg_cost(1L, j); B[1L, j] <- 1L }

  if (k >= 2L) for (m in 2:k) for (j in m:n) {
    best <- INF; arg <- m
    for (i in m:j) {
      v <- D[m - 1L, i - 1L] + seg_cost(i, j)
      if (v < best) { best <- v; arg <- i }
    }
    D[m, j] <- best; B[m, j] <- arg
  }

  starts <- integer(k); j <- n
  for (m in k:1L) { starts[m] <- B[m, j]; j <- starts[m] - 1L }
  ends <- c(starts[-1L] - 1L, n)

  cluster <- integer(n)
  for (h in seq_len(k)) cluster[starts[h]:ends[h]] <- h
  list(cluster = cluster, tot.withinss = D[k, n], starts = starts, ends = ends)
}
###############################################################################
