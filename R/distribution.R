# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# distribution.R
# The distribution-FITTING clustering method. Instead of clustering the raw
# points, we:
#   1. fit the best-matching parametric distribution to the variable (by AIC),
#   2. place the cluster boundaries by running the same contiguous-segment DP on
#      the FITTED MODEL's cost (sum of Wh * Sh, integrated over the density),
#   3. assign each observation to the stratum its value falls in.
#
# The per-cluster weight Wh and standard deviation Sh are obtained by numerical
# integration of the fitted density on a grid. The DP minimises the total
# Wh * Sh exactly to grid resolution.
# =============================================================================


# Fit a handful of standard distributions and keep the best one by AIC.
# Returns the family name and a density function with the fitted parameters.
.fit_bestdist <- function(x) {
  x <- x[is.finite(x)]
  fams <- "norm"
  if (min(x) > 0) fams <- c(fams, "lnorm", "gamma", "weibull", "exp")

  best <- NULL; best_aic <- Inf; best_name <- "norm"
  have_fdp <- requireNamespace("fitdistrplus", quietly = TRUE)

  for (fam in fams) {
    # Warnings are not treated as failures. fitdistrplus can emit "NaNs
    # produced" while the optimiser probes invalid values and still return a
    # valid fit. The code suppresses those warnings. Only genuine errors skip
    # a candidate family.
    fit <- tryCatch(
      suppressWarnings({
        if (have_fdp) fitdistrplus::fitdist(x, fam)
        else if (fam == "norm") list(estimate = c(mean = mean(x), sd = stats::sd(x)),
                                     aic = NA_real_)
        else NULL
      }),
      error = function(e) NULL)
    if (is.null(fit)) next
    # a family with no usable AIC cannot be compared, so it does not compete
    aic <- if (!is.null(fit$aic) && is.finite(fit$aic)) fit$aic else Inf
    if (aic < best_aic) { best_aic <- aic; best <- fit$estimate; best_name <- fam }
  }
  # fall back to a moment-matched normal only if nothing could be fitted at all
  if (is.null(best)) { best <- c(mean = mean(x), sd = stats::sd(x)); best_name <- "norm" }

  e <- best
  pdf <- switch(best_name,
    norm    = function(t) stats::dnorm(t, e[["mean"]], e[["sd"]]),
    lnorm   = function(t) stats::dlnorm(t, e[["meanlog"]], e[["sdlog"]]),
    gamma   = function(t) stats::dgamma(t, shape = e[["shape"]], rate = e[["rate"]]),
    weibull = function(t) stats::dweibull(t, shape = e[["shape"]], scale = e[["scale"]]),
    exp     = function(t) stats::dexp(t, rate = e[["rate"]]),
    function(t) stats::dnorm(t, mean(x), stats::sd(x))
  )
  list(name = best_name, pdf = pdf, params = e, engine = "fitdistrplus")
}


# Fit distributions with the optional FitVerse package. FitVerse provides 52
# continuous families and several estimation methods. This extends the small
# candidate set above. Standard families are passed to fitdistrplus, so the two
# engines should agree where they overlap. The tests check this result. Return
# NULL when FitVerse is unavailable or produces no usable fit.
.fit_bestdist_fitverse <- function(x, dists = "all", est_method = "MLE",
                                   criterion = "AIC") {
  if (!requireNamespace("FitVerse", quietly = TRUE)) return(NULL)
  x <- x[is.finite(x)]
  dists <- .fv_keys(dists)

  # fitverse() prints notes for candidates that do not converge. Capture that
  # output so a clusta() call keeps the console clear.
  fv <- NULL
  invisible(utils::capture.output(
    fv <- tryCatch(
      suppressWarnings(suppressMessages(
        FitVerse::fitverse(x, dists = dists, method = est_method,
                           criterion = criterion, plot = FALSE,
                           interactive = FALSE, verbose = FALSE)
      )),
      error = function(e) NULL)
  ))
  if (is.null(fv) || is.null(fv$best_fit) || is.null(fv$best_fit$dist_key))
    return(NULL)

  # Use the fitted density. Set the density to zero outside its support.
  pdf <- function(t) {
    d <- tryCatch(suppressWarnings(FitVerse::dfitverse(t, fv)),
                  error = function(e) rep(NA_real_, length(t)))
    d[!is.finite(d)] <- 0
    d
  }
  if (all(pdf(stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)) == 0))
    return(NULL)

  list(name = fv$best_fit$dist_key, pdf = pdf, params = fv$best_fit$params,
       ranking = fv$ranking, engine = "fitverse")
}


# Translate the short family names used elsewhere in clusta (and in
# fitdistrplus) into FitVerse registry keys. Names FitVerse already knows are
# passed through unchanged.
.fv_keys <- function(dists) {
  if (identical(dists, "all")) return(dists)
  map <- c(norm = "normal", lnorm = "lognormal", exp = "exponential",
           unif = "uniform", triangle = "triangular")
  d <- tolower(trimws(dists))
  hit <- d %in% names(map)
  d[hit] <- map[d[hit]]
  unique(d)
}


# The objective the parametric method is actually judged on: the Neyman cost
# sum(Wh * Sh) evaluated on the DATA rather than on the fitted model. Used to
# compare two candidate boundary sets without reference to either fitted
# density, which is what makes fit_engine = "best" a non-regression guarantee.
.empirical_wh_sh <- function(v, edges) {
  lab <- findInterval(v, edges, rightmost.closed = TRUE, all.inside = TRUE)
  n <- length(v)
  sum(vapply(sort(unique(lab)), function(h) {
    vv <- v[lab == h]
    if (length(vv) < 2L) return(0)
    (length(vv) / n) * stats::sd(vv)
  }, numeric(1)))
}


# Model-based DP: optimal k-stratum boundaries under a fitted density, obtained
# by minimising the total Wh * Sh over a grid. Returns the k-1 internal cut
# values (on the data scale).
.model_dp_boundaries <- function(pdf, lo, hi, k, G = 400L) {
  xs <- seq(lo, hi, length.out = G)
  dx <- (hi - lo) / (G - 1)
  f  <- pdf(xs); f[!is.finite(f)] <- 0

  # cumulative integrals of f, x*f, x^2*f (trapezoid rule)
  tri <- function(g) c(0, cumsum(0.5 * (g[-1] + g[-length(g)]) * dx))
  C0 <- tri(f); C1 <- tri(f * xs); C2 <- tri(f * xs^2)

  cost <- function(a, b) {                    # grid indices a < b
    Wh <- C0[b] - C0[a]
    if (Wh <= 1e-12) return(0)
    mu <- (C1[b] - C1[a]) / Wh
    s2 <- max((C2[b] - C2[a]) / Wh - mu^2, 0)
    Wh * sqrt(s2)                             # Wh * Sh (Neyman objective)
  }

  INF <- .Machine$double.xmax
  D <- matrix(INF, k, G); B <- matrix(1L, k, G)
  for (j in seq_len(G)) D[1L, j] <- cost(1L, j)
  if (k >= 2L) for (m in 2:k) for (j in m:G) {
    best <- INF; arg <- m
    for (i in (m - 1L):(j - 1L)) {
      v <- D[m - 1L, i] + cost(i, j)
      if (v < best) { best <- v; arg <- i }
    }
    D[m, j] <- best; B[m, j] <- arg
  }
  cuts <- numeric(0); j <- G
  for (m in k:2L) { i <- B[m, j]; cuts <- c(xs[i], cuts); j <- i }
  cuts
}


# ---- method = "parametric" : fit a distribution, then model-based DP ---------
.fit_distribution <- function(X, k, score = NULL, direction = NULL,
                              scale = FALSE, grid = 400L,
                              fit_engine = c("auto", "fitverse", "fitdistrplus", "best"),
                              fit_dists = "all") {
  fit_engine <- match.arg(fit_engine)
  # "auto" uses FitVerse when it is installed and fitdistrplus otherwise.
  # Falling back is quiet here, because the user did not ask for FitVerse.
  quiet <- fit_engine == "auto"
  if (quiet) fit_engine <- if (requireNamespace("FitVerse", quietly = TRUE))
    "fitverse" else "fitdistrplus"
  if (k < 2L) stop('method = "parametric" needs k >= 2')
  n <- nrow(X); p <- ncol(X)
  if (p == 1L) {
    v <- X[, 1]; axis <- "value"; dir <- NULL; ve <- NULL
  } else {
    pj <- .project_scores(X, score, direction, scale)
    v <- pj$scores; axis <- "projection score"
    dir <- pj$direction; ve <- pj$var_explained
  }
  lo <- min(v); hi <- max(v)

  # boundaries implied by one fitted density
  edges_of <- function(bd) {
    cuts <- .model_dp_boundaries(bd$pdf, lo, hi, k, G = grid)
    cuts <- sort(cuts[cuts > lo & cuts < hi])
    if (length(cuts) > (k - 1L)) cuts <- cuts[seq_len(k - 1L)]
    c(lo, cuts, hi)
  }

  want_fv <- fit_engine %in% c("fitverse", "best")
  if (want_fv && !requireNamespace("FitVerse", quietly = TRUE)) {
    warning('fit_engine = "', fit_engine, '" needs the FitVerse package; ',
            'using "fitdistrplus"', call. = FALSE)
    want_fv <- FALSE
    fit_engine <- "fitdistrplus"
  }

  bd_fv <- if (want_fv) .fit_bestdist_fitverse(v, dists = fit_dists) else NULL
  if (want_fv && is.null(bd_fv)) {
    if (!quiet)
      warning("FitVerse produced no usable fit; using \"fitdistrplus\"",
              call. = FALSE)
    fit_engine <- "fitdistrplus"
  }

  if (fit_engine == "fitverse") {
    bd <- bd_fv; edges <- edges_of(bd)
  } else if (fit_engine == "best" && !is.null(bd_fv)) {
    # Fit with both engines and compare the boundaries on the data's Neyman
    # cost. Keep the boundary set with the lower empirical cost. A family that
    # wins on AIC does not always place better boundaries.
    bd_fd    <- .fit_bestdist(v)
    e_fd     <- edges_of(bd_fd)
    e_fv     <- edges_of(bd_fv)
    o_fd     <- .empirical_wh_sh(v, e_fd)
    o_fv     <- .empirical_wh_sh(v, e_fv)
    if (o_fv < o_fd) { bd <- bd_fv; edges <- e_fv } else { bd <- bd_fd; edges <- e_fd }
    bd$compared <- c(fitdistrplus = o_fd, fitverse = o_fv)
  } else {
    bd <- .fit_bestdist(v); edges <- edges_of(bd)
  }

  labels <- findInterval(v, edges, rightmost.closed = TRUE, all.inside = TRUE)
  list(cluster = as.integer(labels), scores = v, axis_label = axis,
       boundaries = edges, direction = dir, var_explained = ve,
       distr = bd$name, fit_engine = bd$engine, fit_ranking = bd$ranking,
       fit_compared = bd$compared, fit_params = bd$params,
       objective = sprintf("neyman (fitted %s via %s)", bd$name, bd$engine))
}
###############################################################################
