# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# methods_fit.R
# The individual clustering strategies. Each ".fit_*" function receives the
# clean data matrix X (rows = observations) and returns a small list with, at
# minimum, `cluster` = integer labels in the ORIGINAL row order. Method-specific
# extras (projection direction, separating line, ordering) are added too.
# The public clusta() facade calls one of these, then attaches statistics.
# =============================================================================


# ---- method = "wcss" : exact global clustering of ONE variable --------------
.fit_wcss <- function(X, k, w = NULL) {
  if (ncol(X) != 1L)
    stop('method = "wcss" is for a single variable; use "projection" for >1')
  fit <- cluster.dp(X[, 1], k, w = w)
  labels <- integer(length(fit$cluster))
  labels[fit$order] <- fit$cluster            # map sorted labels to input order
  list(cluster = labels, scores = X[, 1], axis_label = "value",
       boundaries = fit$boundaries)
}


# ---- method = "projection" : reduce to 1-D, then exact 1-D DP ---------------
# Build a 1-D score for a data matrix.
# Priority: user `score` (length n) > user `direction` (length p) > PC1.
.project_scores <- function(X, score = NULL, direction = NULL, scale = FALSE,
                           w = NULL) {
  n <- nrow(X); p <- ncol(X); info <- list()
  if (!is.null(score)) {
    if (length(score) != n) stop("'score' must have one value per row")
    info$scores <- as.numeric(score); info$source <- "user score"
  } else if (!is.null(direction)) {
    if (length(direction) != p) stop("'direction' must have length ncol(data)")
    u <- direction / sqrt(sum(direction^2))
    ctr <- if (is.null(w)) colMeans(X) else colSums(X * w) / sum(w)
    info$scores <- as.numeric(sweep(X, 2, ctr) %*% u)
    info$source <- "user direction"; info$direction <- u
  } else {
    keep <- rep(TRUE, p)
    if (isTRUE(scale)) {
      s <- if (is.null(w)) apply(X, 2, stats::sd) else
        sqrt(colSums(sweep(X, 2, colSums(X * w) / sum(w))^2 * w) / sum(w))
      keep <- is.finite(s) & s > sqrt(.Machine$double.eps)
      if (!any(keep))
        stop("cannot standardise the projection: every column is constant")
    }
    if (is.null(w)) {
      pr <- stats::prcomp(X[, keep, drop = FALSE], center = TRUE, scale. = scale)
      rot1 <- pr$rotation[, 1]; ev <- pr$sdev^2
      info$scores <- pr$x[, 1]
    } else {
      # Weighted principal components: centre and scale with weighted moments,
      # then take the leading right singular vector of sqrt(w) * Xc.
      Z  <- X[, keep, drop = FALSE]
      mu <- colSums(Z * w) / sum(w)
      Zc <- sweep(Z, 2, mu)
      if (isTRUE(scale)) Zc <- sweep(Zc, 2, sqrt(colSums(Zc^2 * w) / sum(w)), "/")
      sv <- svd(Zc * sqrt(w), nu = 0, nv = 1)
      rot1 <- sv$v[, 1]; ev <- sv$d^2
      info$scores <- as.numeric(Zc %*% rot1)
    }
    info$source <- "PC1"
    # Map loadings back to the original feature space. Constant columns have
    # zero loading because they carry no information after centring.
    info$direction <- numeric(p)
    names(info$direction) <- colnames(X)
    info$direction[keep] <- rot1
    info$var_explained <- ev[1] / sum(ev)
  }
  info
}

# ---- method = "projection" : reduce to 1-D score, then exact 1-D WCSS DP -----
.fit_projection <- function(X, k, score = NULL, direction = NULL,
                            scale = FALSE, w = NULL) {
  pj <- .project_scores(X, score, direction, scale, w = w)
  fit <- cluster.dp(pj$scores, k, cost = "wcss", w = w)
  labels <- integer(nrow(X)); labels[fit$order] <- fit$cluster
  list(cluster = labels, scores = pj$scores, axis_label = "projection score",
       boundaries = fit$boundaries, direction = pj$direction,
       var_explained = pj$var_explained)
}


# ---- method = "estvar" : exact 1-D DP under an estimation-variance criterion -
# Works on one variable directly, or on the PC1 score for several variables.
# objective = "neyman" minimises sum(Wh*Sh)
# This is the variance under Neyman allocation and has a global solution.
# "gaussian" minimises the Gaussian NLL core. "wcss" is ordinary k-means.
.fit_distributional <- function(X, k, objective = c("neyman", "gaussian", "wcss"),
                                score = NULL, direction = NULL, scale = FALSE,
                                w = NULL) {
  objective <- match.arg(objective)
  n <- nrow(X); p <- ncol(X)
  if (p == 1L) {
    s <- X[, 1]; axis <- "value"; dir <- NULL; ve <- NULL
  } else {
    pj <- .project_scores(X, score, direction, scale, w = w)
    s <- pj$scores; axis <- "projection score"
    dir <- pj$direction; ve <- pj$var_explained
  }
  fit <- cluster.dp(s, k, cost = objective, w = w)
  labels <- integer(n); labels[fit$order] <- fit$cluster
  list(cluster = labels, scores = s, axis_label = axis,
       boundaries = fit$boundaries, direction = dir, var_explained = ve,
       objective = objective, obj_value = fit$obj_value)
}


# ---- method = "exact2d": global optimum for k = 2 in two variables ----------
# An optimal 2-means partition is separated by a straight line. We enumerate all
# distinct separating directions (each induces one ordering of the projected
# points), run the exact 1-D split along each, and keep the best FULL-space WCSS.
.fit_exact2d <- function(X, k) {
  if (ncol(X) != 2L)
    stop('method = "exact2d" requires exactly two variables')
  if (k != 2L)
    stop('method = "exact2d" only solves k = 2 (that is where it is global)')
  n <- nrow(X)
  if (n < 2L) stop("need at least 2 points")
  # Cost is O(n^3): there are O(n^2) candidate directions and each is scanned in
  # O(n). That is the price of a certificate of global optimality, but it grows
  # fast, so warn rather than let a large call look like a hang.
  if (n > 400L)
    warning(sprintf(paste("exact2d enumerates all %.0f separating directions for n = %d;",
                          "this is O(n^3) and may take several minutes. Use",
                          "method = 'projection' for a fast approximation."),
                    n * (n - 1) / 2, n), call. = FALSE)

  # candidate normal directions: angle of every pairwise difference vector,
  # taken modulo pi (a direction and its opposite give the same ordering)
  ang <- c()
  for (i in 1:(n - 1L)) for (j in (i + 1L):n) {
    dx <- X[i, 1] - X[j, 1]; dy <- X[i, 2] - X[j, 2]
    if (dx == 0 && dy == 0) next
    ang <- c(ang, atan2(dy, dx) %% pi)
  }
  ang <- sort(unique(ang))
  # test a direction in the middle of each gap between critical angles, so the
  # projection order is unambiguous (no ties)
  m <- length(ang)
  dirs <- if (m == 0L) 0 else vapply(seq_len(m), function(i) {
    a1 <- ang[i]; a2 <- if (i < m) ang[i + 1L] else ang[1L] + pi
    (a1 + a2) / 2
  }, numeric(1))

  best <- Inf; best_lab <- NULL; best_u <- c(1, 0); best_off <- 0
  for (th in dirs) {
    u  <- c(cos(th), sin(th))
    s  <- X %*% u                       # 1-D projection
    o  <- order(s)
    xs <- X[o, , drop = FALSE]
    # per-column prefix sums along the projected order for O(1) segment WCSS
    Sx1 <- c(0, cumsum(xs[, 1])); Sx2 <- c(0, cumsum(xs[, 1]^2))
    Sy1 <- c(0, cumsum(xs[, 2])); Sy2 <- c(0, cumsum(xs[, 2]^2))
    cost <- function(a, b) {
      mm <- b - a + 1L
      cx <- (Sx2[b + 1L] - Sx2[a]) - (Sx1[b + 1L] - Sx1[a])^2 / mm
      cy <- (Sy2[b + 1L] - Sy2[a]) - (Sy1[b + 1L] - Sy1[a])^2 / mm
      cx + cy
    }
    for (sp in 1:(n - 1L)) {            # left = 1..sp, right = sp+1..n
      v <- cost(1L, sp) + cost(sp + 1L, n)
      if (v < best - 1e-12) {
        best <- v
        lab <- integer(n); lab[o[1:sp]] <- 1L; lab[o[(sp + 1L):n]] <- 2L
        best_lab <- lab; best_u <- u
        # separating offset halfway between the two groups on the u-axis
        best_off <- (s[o[sp]] + s[o[sp + 1L]]) / 2
      }
    }
  }

  list(cluster = best_lab,
       line = list(normal = as.numeric(best_u), offset = as.numeric(best_off)),
       tot.withinss = best)
}


# ---- method = "sweep" : general-k direction sweep in two variables ----------
# Generalises exact2d to any k. For every candidate separating direction we
# project to 1-D and run the exact k-cluster DP, then keep the best FULL-space
# WCSS. For k = 2, this is the certified global optimum and matches exact2d.
# For k >= 3, it returns the best clustering that parallel lines can separate.
# Use the reported optimality gap to assess the result.
.fit_sweep <- function(X, k) {
  if (ncol(X) != 2L)
    stop('method = "sweep" needs exactly two variables')
  n <- nrow(X)
  # Cost is roughly O(k n^4). There are O(n^2) candidate directions, and each
  # one runs the full 1-D DP. This method becomes slow as n grows, so warn early.
  if (n > 150L)
    warning(sprintf(paste("sweep runs the 1-D DP along each of %.0f directions for n = %d;",
                          "cost grows roughly as n^4 and this will be slow. Consider",
                          "method = 'projection', or run sweep on a subsample."),
                    n * (n - 1) / 2, n), call. = FALSE)

  # candidate normal directions from pairwise angles (same idea as exact2d)
  ang <- c()
  for (i in 1:(n - 1L)) for (j in (i + 1L):n) {
    dx <- X[i, 1] - X[j, 1]; dy <- X[i, 2] - X[j, 2]
    if (dx == 0 && dy == 0) next
    ang <- c(ang, atan2(dy, dx) %% pi)
  }
  ang <- sort(unique(ang)); m <- length(ang)
  dirs <- if (m == 0L) 0 else vapply(seq_len(m), function(i) {
    a1 <- ang[i]; a2 <- if (i < m) ang[i + 1L] else ang[1L] + pi
    (a1 + a2) / 2
  }, numeric(1))

  best <- Inf; best_lab <- NULL; best_u <- c(1, 0); best_off <- numeric(0)
  for (th in dirs) {
    u   <- c(cos(th), sin(th))
    s   <- as.numeric(X %*% u)
    fit <- cluster.dp(s, k, cost = "wcss")
    lab <- integer(n); lab[fit$order] <- fit$cluster
    w <- 0                                     # full 2-D WCSS of this labelling
    for (h in seq_len(k)) {
      sub <- X[lab == h, , drop = FALSE]
      if (nrow(sub) > 0) w <- w + sum(sweep(sub, 2, colMeans(sub))^2)
    }
    if (w < best - 1e-9) {
      best <- w; best_lab <- lab; best_u <- u
      # internal boundaries on the projection axis -> parallel separating lines
      best_off <- fit$boundaries[-c(1, length(fit$boundaries))]
    }
  }
  list(cluster = best_lab,
       line = list(normal = best_u, offsets = best_off),
       tot.withinss = best)
}


# ---- method = "sequence" : exact clustering of ORDERED multivariate data ----
.fit_sequence <- function(X, k, order = NULL, w = NULL) {
  n <- nrow(X)
  ord <- if (is.null(order)) seq_len(n) else {
    if (length(order) != n) stop("'order' must have one value per row")
    order(order)
  }
  fit <- .segment_dp(X[ord, , drop = FALSE], k,
                     w = if (is.null(w)) NULL else w[ord])
  labels <- integer(n)
  labels[ord] <- fit$cluster                # map ordered labels to input order
  list(cluster = labels, order = ord)
}


# ---- method = "graph" : contiguity-constrained (MST + SKATER-style) ---------
# NOTE: this is a HEURISTIC. Exact WCSS partitioning is polynomial only on a
# path. Use "sequence" for that case. On a general graph, build a minimum spanning tree and
# greedily remove the k-1 edges giving the largest WCSS reduction, exactly like
# the SKATER method used in spatial statistics.
.fit_graph <- function(X, k) {
  n <- nrow(X)
  if (n < k) stop(sprintf("need at least k = %d rows", k))

  wcss <- function(idx) {                    # WCSS of a subset of rows
    if (length(idx) <= 1L) return(0)
    sub <- X[idx, , drop = FALSE]
    sum(sweep(sub, 2, colMeans(sub))^2)
  }

  # ---- build a minimum spanning tree (Prim's algorithm on Euclidean dists) --
  D <- as.matrix(stats::dist(X))
  in_tree <- rep(FALSE, n); in_tree[1] <- TRUE
  nearest <- rep(1L, n); mindist <- D[1, ]
  edges <- matrix(0L, nrow = n - 1L, ncol = 2)
  for (e in seq_len(n - 1L)) {
    cand <- which(!in_tree)
    j <- cand[which.min(mindist[cand])]
    edges[e, ] <- c(nearest[j], j)
    in_tree[j] <- TRUE
    upd <- !in_tree & (D[j, ] < mindist)
    mindist[upd] <- D[j, upd]; nearest[upd] <- j
  }
  edge_list <- lapply(seq_len(nrow(edges)), function(i) edges[i, ])

  # adjacency helper over the CURRENT set of (not-removed) edges
  comp_of <- function(active_edges) {
    adj <- vector("list", n)
    for (ed in active_edges) { a <- ed[1]; b <- ed[2]
      adj[[a]] <- c(adj[[a]], b); adj[[b]] <- c(adj[[b]], a) }
    lab <- integer(n); cur <- 0L
    for (v in seq_len(n)) if (lab[v] == 0L) {
      cur <- cur + 1L; stack <- v; lab[v] <- cur
      while (length(stack)) {
        x <- stack[length(stack)]; stack <- stack[-length(stack)]
        for (w in adj[[x]]) if (lab[w] == 0L) { lab[w] <- cur; stack <- c(stack, w) }
      }
    }
    lab
  }

  # reachable set from `start` using active edges but forbidding one edge
  reach <- function(active_edges, start, forbid) {
    adj <- vector("list", n)
    for (ei in seq_along(active_edges)) {
      if (ei == forbid) next
      ed <- active_edges[[ei]]; a <- ed[1]; b <- ed[2]
      adj[[a]] <- c(adj[[a]], b); adj[[b]] <- c(adj[[b]], a)
    }
    seen <- logical(n); stack <- start; seen[start] <- TRUE
    while (length(stack)) {
      x <- stack[length(stack)]; stack <- stack[-length(stack)]
      for (w in adj[[x]]) if (!seen[w]) { seen[w] <- TRUE; stack <- c(stack, w) }
    }
    which(seen)
  }

  # greedily cut k-1 edges maximising WCSS reduction
  active <- edge_list
  for (step in seq_len(k - 1L)) {
    best_gain <- -Inf; best_e <- NA_integer_
    for (ei in seq_along(active)) {
      partA <- reach(active, active[[ei]][1], ei)   # side of endpoint a, edge cut
      comp  <- reach(active, active[[ei]][1], 0L)    # whole component (no edge cut)
      partB <- setdiff(comp, partA)                  # the other side
      if (length(partB) == 0L) next
      gain <- wcss(comp) - wcss(partA) - wcss(partB)
      if (gain > best_gain) { best_gain <- gain; best_e <- ei }
    }
    active <- active[-best_e]                 # remove the chosen edge
  }

  list(cluster = comp_of(active))
}
###############################################################################
