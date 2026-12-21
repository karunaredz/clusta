# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# spectral.R
# The Spectral Mathematical Programming Dynamic Programming (S-MPDP) clustering
# method in clusta.
#
# Method outline:
#   Stage 1 (spectral unfolding). Complex, non-convex shapes in many dimensions
#   are turned into a single ordered 1-D "signal". We build a locally scaled,
#   mutual k-nearest-neighbour graph, take its normalised Laplacian, weight the
#   leading eigenvectors by their cumulative variance (CVS), row-normalise
#   (NJW), and project to one dimension with PCA. The aim is to place points
#   from the same group near each other on this line.
#
#   Stage 2 (distribution-aware DP). The 1-D signal is fitted to a set of
#   candidate probability distributions (best chosen by AIC). Using the closed
#   form for the chosen distribution, a dynamic-programming recurrence places
#   the cluster boundaries that minimise the total weighted within-cluster
#   spread, sum of Wh * sigma_h. On one dimension this split is globally
#   optimal for the fitted model.
#
# This file implements S-MPDP. It uses fitdistrplus to estimate the standard
# families. The incomplete-gamma terms and the Pareto and triangular densities
# use base R. This avoids hard dependencies on zipfR and triangle.
# =============================================================================


# -----------------------------------------------------------------------------
# Small distribution helpers (base R), so we do not depend on extra packages.
# -----------------------------------------------------------------------------

# Regularised lower incomplete gamma  P(a, x) = gamma_lower(a, x) / Gamma(a).
# With rate = 1 this is exactly stats::pgamma(x, shape = a). Used by the
# Weibull and Gamma closed forms below.
.reg_gamma <- function(a, x) stats::pgamma(x, shape = a)

# Pareto Type II (Lomax) distribution, parameterised by shape and scale so it
# matches the closed-form survival S(x) = (scale / (x + scale))^shape used in
# the DP objective. Defined here so 'fitdistrplus::fitdist(., "pareto")' works
# without the 'actuar' package.
dpareto <- function(x, shape, scale) {
  d <- ifelse(x < 0, 0,
              shape * scale^shape / (x + scale)^(shape + 1))
  d
}
ppareto <- function(q, shape, scale) {
  ifelse(q < 0, 0, 1 - (scale / (q + scale))^shape)
}
qpareto <- function(p, shape, scale) {
  scale * ((1 - p)^(-1 / shape) - 1)
}


# -----------------------------------------------------------------------------
# Stage 2, part A: fit the candidate distributions and keep the best by AIC.
#
# `x` is the (already 0-1 scaled) 1-D signal. Ten families are tried, exactly
# in the S-MPDP method: pareto, triangle, rtriangle, weibull, gamma, exp, unif,
# norm, lnorm, cauchy. Each family that fails to fit is skipped (its AIC stays
# Inf), and the family with the smallest AIC wins. Akaike weights give a simple
# "fit confidence" for the winner.
# -----------------------------------------------------------------------------
.mpdp_get_dist <- function(x, fit_engine = "fitdistrplus") {

  # Silence any console chatter from fitdistrplus. When a candidate
  # distribution fails to fit, fitdistrplus can print its caught optim/Hessian
  # error (for example "<simpleError in optim(...): non-finite finite-difference
  # value>") straight to the console. The overall fit is unaffected (that family
  # is simply skipped), so we redirect stdout and the message stream to a
  # scratch connection for the duration of the fitting loop and restore them on
  # exit. This keeps the console clean for the user.
  .zz <- file(tempfile(), open = "wt")
  sink(.zz); sink(.zz, type = "message")
  on.exit({ sink(type = "message"); sink(); close(.zz) }, add = TRUE)

  distr  <- c("pareto", "triangle", "rtriangle", "weibull", "gamma",
              "exp", "unif", "norm", "lnorm", "cauchy")
  params <- vector("list", length(distr));  names(params) <- distr
  aic    <- stats::setNames(rep(Inf,  length(distr)), distr)
  bic    <- stats::setNames(rep(Inf,  length(distr)), distr)
  loglik <- stats::setNames(rep(-Inf, length(distr)), distr)

  # sample mode (used to seed the triangular fits)
  mode_val <- function(z) { uz <- unique(z); uz[which.max(tabulate(match(z, uz)))] }

  # vectorised (asymmetric) triangular density on [min, max] with peak at mode
  dtriang_vec <- function(t, mn, mx, mo) {
    out <- numeric(length(t))
    lo  <- (t >= mn) & (t < mo)
    hi  <- (t >= mo) & (t <= mx)
    if (mo > mn) out[lo] <- 2 * (t[lo] - mn) / ((mx - mn) * (mo - mn))
    if (mx > mo) out[hi] <- 2 * (mx - t[hi]) / ((mx - mn) * (mx - mo))
    out[(t < mn) | (t > mx)] <- 0
    out
  }

  # Optional FitVerse fits for the eight standard families. The two triangular
  # families keep clusta's own fits below: FitVerse's right triangular family
  # has its mode at the minimum, whereas S-MPDP uses the mode at the maximum.
  # Positive-only families are offered only for strictly positive data, as in
  # the fitdistrplus path.
  fv_fits <- NULL
  if (identical(fit_engine, "fitverse")) {
    fv_map <- c(pareto = "pareto", weibull = "weibull", gamma = "gamma",
                exp = "exponential", unif = "uniform", norm = "normal",
                lnorm = "lognormal", cauchy = "cauchy")
    use <- if (all(x > 0)) names(fv_map) else c("unif", "norm", "cauchy")
    fv <- tryCatch(suppressWarnings(suppressMessages(
      FitVerse::fitverse(x, dists = unname(fv_map[use]), method = "MLE",
                         criterion = "AIC", plot = FALSE,
                         interactive = FALSE, verbose = FALSE))),
      error = function(e) NULL)
    if (!is.null(fv)) {
      af <- FitVerse::all_fits(fv)
      fv_fits <- lapply(stats::setNames(use, use), function(dn) {
        f <- af[[paste0(fv_map[[dn]], "_MLE")]]
        if (is.null(f) || !isTRUE(f$converged) || !is.finite(f$loglik)) NULL
        else f
      })
    }
  }

  for (i in seq_along(distr)) {
    dn  <- distr[i]
    fit <- NULL

    if (identical(fit_engine, "fitverse") && !dn %in% c("triangle", "rtriangle")) {
      f <- fv_fits[[dn]]
      if (!is.null(f)) {
        k <- length(f$params)
        params[[i]] <- f$params
        loglik[i]   <- f$loglik
        aic[i]      <- 2 * k - 2 * loglik[i]
        bic[i]      <- log(length(x)) * k - 2 * loglik[i]
      }
      next
    }

    if (dn == "pareto") {
      # Pareto only makes sense for strictly positive data
      if (all(x > 0)) {
        fit <- suppressWarnings(tryCatch(
          fitdistrplus::fitdist(x, "pareto", method = "mle",
                                start = list(shape = 1.5, scale = min(x)),
                                lower = c(0.001, 0.001)),
          error = function(e) NULL))
      }

    } else if (dn == "triangle") {
      # asymmetric triangular, MLE over (min, max, mode) by direct optimisation
      eps <- 1e-8; a <- min(x); b <- max(x); c <- mode_val(x)
      nll <- function(par) {
        dens <- dtriang_vec(x, par[1], par[2], par[3])
        if (any(dens <= 0)) return(1e6)
        -sum(log(dens))
      }
      fit <- suppressWarnings(tryCatch(
        stats::optim(c(a, b, c), nll, method = "L-BFGS-B",
                     lower = c(a - eps, b + eps, a),
                     upper = c(b - eps, b + eps, b)),
        error = function(e) NULL))
      if (!is.null(fit)) {
        params[[i]] <- stats::setNames(fit$par, c("min", "max", "mode"))
        loglik[i] <- -fit$value
        aic[i] <- 2 * 3 - 2 * loglik[i]
        bic[i] <- log(length(x)) * 3 - 2 * loglik[i]
      }
      next

    } else if (dn == "rtriangle") {
      # right triangular: peak fixed at the upper bound (mode = max)
      eps <- 1e-8; a <- min(x); b <- max(x)
      nll <- function(par) {
        dens <- dtriang_vec(x, par[1], par[2], par[2])
        if (any(dens <= 0)) return(1e6)
        -sum(log(dens))
      }
      fit <- suppressWarnings(tryCatch(
        stats::optim(c(a, b), nll, method = "L-BFGS-B",
                     lower = c(a - eps, b + eps),
                     upper = c(b - eps, b + eps)),
        error = function(e) NULL))
      if (!is.null(fit)) {
        params[[i]] <- stats::setNames(c(fit$par, fit$par[2]),
                                       c("min", "max", "mode")) # mode == max
        loglik[i] <- -fit$value
        aic[i] <- 2 * 2 - 2 * loglik[i]           # 2 free parameters
        bic[i] <- log(length(x)) * 2 - 2 * loglik[i]
      }
      next

    } else if (dn == "lnorm") {
      if (all(x > 0)) {
        lx <- log(x)
        fit <- suppressWarnings(tryCatch(
          fitdistrplus::fitdist(x, "lnorm", method = "mle",
                                start = list(meanlog = mean(lx), sdlog = stats::sd(lx))),
          error = function(e) NULL))
      }

    } else if (dn == "norm") {
      fit <- suppressWarnings(tryCatch(
        fitdistrplus::fitdist(x, "norm", method = "mle",
                              start = list(mean = mean(x), sd = stats::sd(x))),
        error = function(e) NULL))

    } else if (dn %in% c("weibull", "gamma", "exp")) {
      if (all(x > 0)) {
        fit <- suppressWarnings(tryCatch(
          fitdistrplus::fitdist(x, dn, method = "mle", lower = c(1e-4, 1e-4)),
          error = function(e) NULL))
      }

    } else {  # unif, cauchy
      fit <- suppressWarnings(tryCatch(
        fitdistrplus::fitdist(x, dn, method = "mle"),
        error = function(e) NULL))
    }

    # generic branch: pull estimate / loglik / aic straight from fitdist
    if (!is.null(fit) && dn %in% c("pareto", "lnorm", "norm", "weibull",
                                   "gamma", "exp", "unif", "cauchy")) {
      k <- length(fit$estimate)
      params[[i]] <- fit$estimate
      loglik[i]   <- fit$loglik
      aic[i]      <- fit$aic
      bic[i]      <- log(length(x)) * k - 2 * loglik[i]
    }
  }

  ranking  <- order(aic)
  best_idx <- ranking[1]

  delta   <- aic - min(aic, na.rm = TRUE)
  weights <- exp(-0.5 * delta)
  weights <- weights / sum(weights, na.rm = TRUE)

  list(distr   = distr[best_idx],
       params  = params[[best_idx]],
       aic     = aic[best_idx],
       bic     = bic[best_idx],
       loglik  = loglik[best_idx],
       all_aic = aic,
       all_bic = bic,
       fit_percent   = round(weights[best_idx] * 100, 2),
       akaike_weights = weights)
}


# -----------------------------------------------------------------------------
# Stage 2, part B: the DP objective for one candidate cluster width `y`.
#
# For the fitted distribution and a cluster occupying [xh1, xh1 + y] (in scaled
# units, with xh1 = d - y + initval), this returns Wh * sigma_h using the
# closed-form weight, mean and variance of that distribution over the interval.
# The DP below adds these up over clusters and minimises the total. Returns -1
# when the value is invalid (so the DP skips that transition).
# -----------------------------------------------------------------------------
.mpdp_data_root <- function(d, y, env) {

  # error-function helpers (needed by the normal / lognormal forms)
  erf <- function(z) 2 * stats::pnorm(z * sqrt(2)) - 1

  distr   <- as.character(env$obj[["distr"]])
  params  <- env$obj[["params"]]
  initval <- env$initval

  calc <- switch(
    distr,

    "unif" = {
      minp <- params["min"]; maxp <- params["max"]
      wh    <- y / (maxp - minp)
      sig2h <- (y^2) / 12
      (wh^2) * sig2h
    },

    "exp" = {
      lambda <- params["rate"]
      A <- (1 / (lambda^2)) * ((1 - exp(-lambda * y))^2)
      B <- (y^2) * exp(-lambda * y)
      C <- exp(-2 * lambda * (d - y + initval))
      (A - B) * C
    },

    "rtriangle" = {
      a <- params["min"]; b <- params["max"]
      eps <- 1e-10; if (initval == 0) initval <- initval + eps
      xh1 <- d - y + initval
      wh    <- (y * (2 * (b - xh1) - y)) / ((b - a)^2)
      sig2h <- ((y^2) * (y^2 - 6 * (b - xh1) * y + 6 * ((b - xh1)^2))) /
        (18 * ((2 * (b - xh1) - y)^2))
      (wh^2) * sig2h
    },

    "triangle" = {
      a <- params["min"]; b <- params["max"]; c <- params["mode"]
      eps <- 1e-10; if (initval == 0) initval <- initval + eps
      xh1 <- d - y + initval
      wh1    <- (y * (y + 2 * (xh1 - a))) / ((b - a) * (c - a))
      sig2h1 <- ((y^2) * ((y^2) + 6 * y * (xh1 - a) + 6 * (xh1 - a)^2)) /
        (18 * (y + 2 * (xh1 - a))^2)
      wh2    <- (y * (2 * (b - xh1) - y)) / ((b - a) * (b - c))
      sig2h2 <- ((y^2) * (6 * (b - xh1)^2 - 6 * y * (b - xh1) + y^2)) /
        (18 * (2 * (b - xh1) - y)^2)
      if (d <= c) (wh1^2) * sig2h1 else (wh2^2) * sig2h2
    },

    "pareto" = {
      a <- params["shape"]; s <- params["scale"]
      xh1 <- d - y + initval
      Wh <- (s / (xh1 + s))^a - (s / ((y + xh1) + s))^a
      A  <- ((y + xh1 + s)^(2 - a)) / (2 - a)
      B  <- (2 * s * (y + xh1 + s)^(1 - a)) / (1 - a)
      C  <- ((s^2) * (y + xh1 + s)^(-a)) / a
      D  <- ((xh1 + s)^(2 - a)) / (2 - a)
      E  <- (2 * s * (xh1 + s)^(1 - a)) / (1 - a)
      G  <- ((s^2) * (xh1 + s)^(-a)) / a
      H  <- (a * (y + xh1) + s) / ((y + xh1 + s)^a)
      I  <- (a * xh1 + s) / ((xh1 + s)^a)
      ((a * s^a) * Wh * (A - B - C - D + E + G) -
          ((s^(2 * a)) / ((1 - a)^2)) * (H - I)^2)
    },

    "weibull" = {
      r <- params["shape"]; t <- params["scale"]
      # complete gammas Gamma(1 + 1/r), Gamma(1 + 2/r)
      g1r <- gamma(1 + 1 / r); g2r <- gamma(1 + 2 / r)
      A <- (t^2) * g2r * (exp(-((d - y + initval) / t)^r) - exp(-((d + initval) / t)^r))
      B <- .reg_gamma((2 / r) + 1, ((d - y + initval) / t)^r) -
        .reg_gamma((2 / r) + 1, ((d + initval) / t)^r)
      C <- t * g1r * (.reg_gamma((1 / r) + 1, ((d - y + initval) / t)^r) -
                        .reg_gamma((1 / r) + 1, ((d + initval) / t)^r))
      A * B - (C^2)
    },

    "norm" = {
      mu <- params["mean"]; sigma <- params["sd"]
      A <- erf((d + initval - mu) / (sigma * sqrt(2))) -
        erf((d - y + initval - mu) / (sigma * sqrt(2)))
      B <- ((d - y + initval - mu) / sigma) *
        exp(-(((d - y + initval - mu) / (sigma * sqrt(2)))^2)) -
        ((d + initval - mu) / sigma) *
        exp(-(((d + initval - mu) / (sigma * sqrt(2)))^2))
      C <- exp(-(((d - y + initval - mu) / (sigma * sqrt(2)))^2)) -
        exp(-(((d + initval - mu) / (sigma * sqrt(2)))^2))
      (((sigma^2) / (2 * sqrt(2 * pi))) * A * B + 0.25 * (sigma^2) * (A^2) -
          ((sigma^2) / (2 * pi)) * (C^2))
    },

    "gamma" = {
      r <- params["shape"]; f <- params["rate"]; t <- 1 / f
      A <- (t^2) * r * (r + 1) * (.reg_gamma(r, (d - y + initval) / t) -
                                    .reg_gamma(r, (d + initval) / t))
      B <- .reg_gamma(r + 2, (d - y + initval) / t) -
        .reg_gamma(r + 2, (d + initval) / t)
      C <- t * r * (.reg_gamma(r + 1, (d - y + initval) / t) -
                      .reg_gamma(r + 1, (d + initval) / t))
      A * B - (C^2)
    },

    "lnorm" = {
      mu <- params["meanlog"]; sigma <- params["sdlog"]
      A <- erf((log(d + initval) - mu - 2 * sigma^2) / (sigma * sqrt(2))) -
        erf((log(d - y + initval) - mu - 2 * sigma^2) / (sigma * sqrt(2)))
      B <- erf((log(d + initval) - mu) / (sigma * sqrt(2))) -
        erf((log(d - y + initval) - mu) / (sigma * sqrt(2)))
      C <- erf((log(d + initval) - mu - sigma^2) / (sigma * sqrt(2))) -
        erf((log(d - y + initval) - mu - sigma^2) / (sigma * sqrt(2)))
      0.25 * exp(2 * mu + 2 * sigma^2) * A * B - 0.25 * exp(2 * mu + sigma^2) * (C^2)
    },

    "cauchy" = vapply(y, function(y) {
      location <- unname(params["location"])
      scale <- unname(params["scale"])
      upper <- (d + initval - location) / scale
      width <- y / scale
      lower <- upper - width
      midpoint <- upper - width / 2

      if (width == 0) {
        0
      } else if (width <= 0.01 * max(1, abs(midpoint))) {
        # For narrow intervals the closed-form second moment subtracts
        # nearly equal terms. Integrate centred moments on [-1, 1] using
        # five-point Gauss-Legendre quadrature, where the density is smooth.
        nodes <- c(-0.906179845938664, -0.538469310105683, 0,
                    0.538469310105683,  0.906179845938664)
        weights <- c(0.236926885056189, 0.478628670499366, 0.568888888888889,
                     0.478628670499366, 0.236926885056189)
        half_width <- width / 2
        density_weights <- weights * stats::dcauchy(midpoint + half_width * nodes)
        mass <- half_width * sum(density_weights)
        # Normalise before taking the variance to avoid squaring small masses.
        probability <- density_weights / sum(density_weights)
        variance <- sum(probability * (nodes - sum(probability * nodes))^2)
        (mass * (y / 2) * sqrt(variance))^2
      } else {
        # Moments of the standard Cauchy on [lower, upper]. Working in
        # standardised coordinates makes the determinant independent of location.
        angle <- atan2(width, 1 + lower * upper)
        log_ratio <- log1p(upper^2) - log1p(lower^2)
        # W^2 Var(Z | interval) = M0 * M2 - M1^2.
        (scale / pi)^2 * (angle * (width - angle) - (log_ratio / 2)^2)
      }
    }, numeric(1)),

    {  # default: distribution not implemented
      warning(sprintf("Distribution '%s' not implemented in the DP objective", distr))
      rep(NA_real_, length(y))
    }
  )

  # one value per width; -1 marks an invalid segment
  out <- rep(-1, length(y))
  ok  <- !is.na(calc) & calc >= 0
  out[ok] <- sqrt(calc[ok])                   # Wh * sigma_h
  out
}


# -----------------------------------------------------------------------------
# Stage 2, part C: the memoised forward dynamic-programming recurrence.
#
# This DP splits the total range into k contiguous
# clusters and choose the widths that minimise the summed objective. `data.optim`
# fills a memo table (env$minkf2) and records the optimal last-cluster width in
# env$dk2. It runs twice from mpdp(): a coarse pass on a 0.001 grid, then a fine
# pass on a 0.00001 grid around the coarse optimum.
# -----------------------------------------------------------------------------
.mpdp_data_optim <- function(k, n, incf, minYk, maxYk, isFirstRun, env) {
  if (length(k) > 1 || !is.numeric(k) || !is.finite(k) || k < 1)
    stop("choice of 'k' is not valid")

  d <- n * incf
  miny <- 0; ret <- NA

  if (k == 1) {
    y <- d
    ret <- .mpdp_data_root(d, y, env)
    miny <- y
  } else {
    idx   <- seq(minYk, maxYk - 1)
    ys    <- idx * incf
    roots <- .mpdp_data_root(d, ys, env)        # all widths at once
    cols  <- as.integer(n - idx)
    valid <- roots != -1 & cols >= 0L

    # Fill the memo for every remaining width that is still missing. Each
    # entry depends only on (k - 1, col), so the order does not matter.
    vcols <- cols[valid]
    need  <- vcols[env$minkf2[k, vcols + 1L] == -9999]
    distr <- as.character(env$obj[["distr"]])
    if (k == 2L && length(need) && !distr %in% c("triangle", "cauchy")) {
      # Stage k - 1 = 1 is a single segment: its value is the root at
      # d = y = col * incf, so all missing entries are filled in one call.
      dd <- need * incf
      .memo_set(env, "minkf2", 2L, need + 1L, .mpdp_data_root(dd, dd, env))
      .memo_set(env, "dk2", 2L, need + 1L, dd)
      need <- integer(0)
    }
    for (col in need) {
      if (isFirstRun) {
        .mpdp_data_optim(k - 1, col, incf, 0, col, TRUE, env)
      } else {
        ylims <- env$ylimits[k]; fctz <- env$factor * env$z
        .mpdp_data_optim(k - 1, col, incf, ylims - fctz, ylims + fctz,
                         FALSE, env)
      }
    }

    vals <- rep(Inf, length(idx))
    vals[valid] <- roots[valid] + env$minkf2[k, vcols + 1L]
    j <- which.min(vals)
    ret  <- vals[j]
    miny <- ys[j]
  }

  .memo_set(env, "minkf2", k + 1, n + 1, ret)
  .memo_set(env, "dk2", k + 1, n + 1, miny)
  ret
}

# Write into a memo matrix held in an environment without copying it.
# Writing through env$m[i, j] <- v inside a function copies the whole matrix
# on every call; taking the matrix out of the environment first lets R
# modify it in place.
.memo_set <- function(env, name, i, j, value) {
  m <- env[[name]]
  env[[name]] <- NULL
  m[i, j] <- value
  env[[name]] <- m
  invisible(NULL)
}


# -----------------------------------------------------------------------------
# Stage 2, part D: allocation table. Given the final boundaries, tabulate each
# cluster's weight Wh, variance Vh and the objective term Wh * sqrt(Vh).
# -----------------------------------------------------------------------------
.mpdp_data_alloc <- function(data, env) {
  initval <- env$initval * env$maxval
  x_vals  <- c(initval, (env$df)$x * env$maxval)
  m       <- length(x_vals) - 1
  data    <- sort(data); N <- length(data)

  Wh <- numeric(m); varh <- numeric(m); nume <- numeric(m)
  for (i in seq_len(m)) {
    slice <- data[data >= x_vals[i] & data <= x_vals[i + 1]]
    Nh <- length(slice)
    Wh[i]   <- Nh / N
    varh[i] <- if (Nh > 1) stats::var(slice) else 0
    nume[i] <- Wh[i] * sqrt(varh[i])
  }
  env$output <- data.frame(Wh = round(Wh, 2), Vh = round(varh, 2),
                           WhSh = round(nume, 3))
  env$deno  <- round(sum(nume), 3)
  env$WhTot <- round(sum(Wh), 0)
  env$VhTot <- round(sum(varh), 2)
}


#' Univariate distribution-aware dynamic-programming clustering (MP-DP)
#'
#' \code{mpdp()} clusters a single numeric variable by the Mathematical
#' Programming - Dynamic Programming method. It fits the best of ten candidate
#' distributions to the data (by AIC), then uses the closed form of that
#' distribution in a dynamic-programming recurrence to place the cluster
#' boundaries that minimise the total weighted within-cluster spread,
#' \eqn{\sum_h W_h \sigma_h}. On one dimension the split is globally optimal for
#' the fitted model. This is Stage 2 of \code{\link{spectral_mpdp}} and can also
#' be used on its own.
#'
#' @param data Numeric vector to cluster (for example the 1-D signal produced by
#'   Stage 1). Values should be non-negative for the positive-support families.
#' @param h Integer number of clusters.
#' @param verbose Logical. Print a progress note and the boundary summary
#'   (default \code{FALSE}).
#' @param fit_engine Engine for the Stage 2 distribution fits.
#'   \code{"fitdistrplus"} (default) reproduces the results of earlier versions.
#'   \code{"fitverse"} fits the eight standard families (Pareto, Weibull,
#'   gamma, exponential, uniform, normal, log-normal, Cauchy) with
#'   \pkg{FitVerse}, which must be installed. The two triangular families are
#'   fitted by \pkg{clusta} under both engines, because \pkg{FitVerse}
#'   defines its right triangular family with the mode at the minimum.
#'   The candidate set and the selection rule are the same for both engines.
#'
#' @return A list of class \code{"mpdp"} with, among others: \code{distr} (the
#'   chosen distribution), \code{OSB} (optimum cluster boundaries on the data
#'   scale), \code{cluster_membership} (integer label per observation),
#'   \code{Wh}, \code{Vh}, \code{WhSh} per cluster, \code{fit_percent} (the
#'   Akaike weight of the winning distribution), \code{akaike_weights} (one
#'   per candidate family) and \code{all_aic} (the AIC of each candidate on the
#'   internal scale \code{data / maxval}; \code{Inf} when a family could not
#'   be fitted), and \code{fit_engine}.
#'
#' @seealso \code{\link{spectral_mpdp}}
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
mpdp <- function(data, h, verbose = FALSE,
                 fit_engine = c("fitdistrplus", "fitverse")) {

  stopifnot(!missing(data), !missing(h))
  fit_engine <- match.arg(fit_engine)
  if (fit_engine == "fitverse" && !requireNamespace("FitVerse", quietly = TRUE))
    stop('fit_engine = "fitverse" needs the FitVerse package', call. = FALSE)
  data <- as.numeric(data)

  env <- new.env(parent = emptyenv())
  env$h <- h
  env$N <- length(data)

  # scale the data to [0, 1] for numerical stability, then fit distributions
  env$maxval  <- max(data)
  scaled      <- data / env$maxval
  env$initval <- min(scaled)
  env$finval  <- max(scaled)
  env$dist    <- env$finval - env$initval

  env$obj <- .mpdp_get_dist(scaled, fit_engine = fit_engine)

  # DP grid controls (kept identical to the original research code so results
  # reproduce exactly): coarse grid step 1e-3, fine grid step 1e-5.
  env$z <- 100; env$factor <- 4
  env$inc <- 0.001; env$inc2 <- 0.00001; env$points <- 1000

  env$stages  <- h + 1
  env$ylimits <- integer(h + 1)
  env$p <- as.integer(env$dist * env$points)
  env$e <- as.integer(env$dist * env$points * env$z + 1)

  env$minkf2 <- matrix(-9999, nrow = env$stages, ncol = env$e)
  env$dk2    <- matrix(-9999, nrow = env$stages, ncol = env$e)
  if (verbose) cat("The program is running, it will take some time!\n")

  # coarse optimisation
  .mpdp_data_optim(h, env$p, env$inc, 0, env$p, TRUE, env)

  # read back coarse boundaries
  d <- y <- x <- numeric(h)
  for (i in h:1) {
    if (i == h) {
      d[i] <- env$dist; y[i] <- env$dk2[i + 1, env$p + 1]; x[i] <- env$initval + env$dist
    } else if (i == 1) {
      d[i] <- d[i + 1] - y[i + 1]; y[i] <- d[i]; x[i] <- y[i] + env$initval
    } else {
      d[i] <- d[i + 1] - y[i + 1]
      tmp  <- as.integer(d[i] * env$points)
      y[i] <- env$dk2[i + 1, tmp + 1]; x[i] <- x[i + 1] - y[i + 1]
    }
  }
  for (i in h:1) env$ylimits[i + 1] <- as.integer(y[i] * env$points * env$z)

  # fine optimisation around the coarse optimum
  .mpdp_data_optim(h, env$e - 1, env$inc2,
                   env$ylimits[h + 1] - env$factor * env$z,
                   env$ylimits[h + 1] + env$factor * env$z, FALSE, env)

  # read back fine boundaries
  for (i in h:1) {
    if (i == h) {
      d[i] <- env$dist; y[i] <- env$dk2[i + 1, env$e]; x[i] <- env$initval + env$dist
    } else if (i == 1) {
      d[i] <- d[i + 1] - y[i + 1]; y[i] <- d[i]; x[i] <- y[i] + env$initval
    } else {
      d[i] <- d[i + 1] - y[i + 1]
      tmp  <- as.integer(d[i] * env$points * env$z)
      y[i] <- env$dk2[i + 1, tmp + 1]; x[i] <- x[i + 1] - y[i + 1]
    }
  }

  env$df <- data.frame(Cluster = 1:h, d, y, x)
  OSB   <- round(env$df$x * env$maxval, 2)
  distr <- as.character(env$obj[["distr"]])

  # assign each observation to the cluster whose interval it falls in
  if (h == 1) {
    cluster_ids <- rep(1L, length(data)); cluster_N <- length(data)
  } else {
    breaks      <- c(-Inf, OSB[1:(h - 1)], Inf)
    cluster_ids <- findInterval(data, breaks, rightmost.closed = TRUE, all.inside = TRUE)
    cluster_N   <- tabulate(cluster_ids, nbins = h)
  }

  .mpdp_data_alloc(data, env)
  out <- list(
    distr = distr, maxval = env$maxval, initval = env$initval,
    finval = env$finval, dist = env$dist, h = env$df$Cluster,
    OSB = OSB, Wh = env$output$Wh, Vh = env$output$Vh, WhSh = env$output$WhSh,
    N = cluster_N, cluster_membership = cluster_ids,
    WhTot = env$WhTot, VhTot = env$VhTot, WhShTot = env$deno,
    fit_percent = env$obj$fit_percent, akaike_weights = env$obj$akaike_weights,
    all_aic = env$obj$all_aic,
    fit_engine = fit_engine
  )
  class(out) <- "mpdp"
  if (verbose) print(summary(out))
  invisible(out)
}


#' @export
summary.mpdp <- function(object, ...) {
  h <- length(object$h)
  cat("____________________________________________________\n")
  cat("Optimum cluster boundaries for h =", h, "\n")
  cat(sprintf("Data range: [%g, %g]  with d = %g\n",
              object$maxval * object$initval,
              object$maxval * object$finval,
              object$maxval * object$dist))
  cat("Best-fit distribution:", object$distr,
      sprintf("(Akaike weight %.2f%%)\n", object$fit_percent))
  tab <- data.frame(
    Cluster = c(object$h, "Total"),
    OCP     = c(if (h > 1) object$OSB[1:(h - 1)] else NULL, rep("", 2)),
    N       = c(object$N, sum(object$N)),
    WhSh    = c(object$WhSh, object$WhShTot)
  )
  print(tab, row.names = FALSE)
  cat("____________________________________________________\n")
  invisible(object)
}

#' @export
print.mpdp <- function(x, ...) { summary(x); invisible(x) }


# -----------------------------------------------------------------------------
# Number of connected components of a symmetric affinity matrix, by iterative
# depth-first search. Neighbour lookups are vectorised (one which() per node
# visited), so the whole traversal is O(n^2) in compiled code and adds a
# negligible amount to a routine that has already formed an n x n distance
# matrix and taken its eigendecomposition.
# -----------------------------------------------------------------------------
.graph_components <- function(adj) {
  n <- nrow(adj)
  if (n == 0L) return(0L)
  seen <- logical(n); comp <- 0L
  for (v in seq_len(n)) {
    if (seen[v]) next
    comp <- comp + 1L
    stack <- v; seen[v] <- TRUE
    while (length(stack)) {
      x <- stack[length(stack)]; stack <- stack[-length(stack)]
      nb <- which(adj[x, ] > 0 & !seen)
      if (length(nb)) { seen[nb] <- TRUE; stack <- c(stack, nb) }
    }
  }
  comp
}


# -----------------------------------------------------------------------------
# Stage 1: spectral unfolding of multivariate data to a single 1-D signal.
# Returns the scaled 1-D signal (0-100) plus a small data frame of signal
# values and ranks. This is the front end that feeds mpdp().
# -----------------------------------------------------------------------------
.spectral_unfold <- function(data_mat, h, k_neighbors, mutual = TRUE) {

  n <- nrow(data_mat)

  # Step 1-2: squared Euclidean distances and per-point local scale sigma_i
  # (distance to the k-th nearest neighbour).
  dist_sq <- as.matrix(stats::dist(data_mat, method = "euclidean")^2)
  sigmas  <- apply(dist_sq, 1, function(z) sqrt(sort(z)[k_neighbors + 1]))
  sigmas[sigmas == 0 | is.na(sigmas)] <- 1e-10       # guard duplicate points

  # Step 3: Build a k-NN graph with locally scaled Gaussian affinities. Edges below 0.1
  # are pruned to keep the graph clean. With mutual = TRUE an edge (i, j) needs
  # BOTH i in N_k(j) AND j in N_k(i) (the "mutual" rule used to produce the
  # S-MPDP benchmark results). With mutual = FALSE either direction suffices
  # (the symmetric/union rule).
  # K[i, j] is TRUE when j is among the k nearest neighbours of i. The graph
  # rule is then a single elementwise operation on K and its transpose.
  K <- matrix(FALSE, n, n)
  for (i in seq_len(n)) K[i, order(dist_sq[i, ])[2:(k_neighbors + 1)]] <- TRUE
  connect <- if (mutual) K & t(K) else K | t(K)
  diag(connect) <- FALSE
  val <- exp(-dist_sq / outer(sigmas, sigmas))
  keep <- connect & is.finite(val) & val >= 0.1
  adj <- matrix(0, n, n)
  adj[keep] <- val[keep]

  # Step 3b: connectivity audit of the graph we just built.
  #
  # This matters more than it looks. A node with no surviving edges, or a
  # handful of nodes in their own small component, contributes a near-perfect
  # indicator eigenvector with eigenvalue close to 1. Because Stage 1 ranks
  # eigenvectors by |eigenvalue| and then compresses with PCA, such a vector can
  # dominate the 1-D signal: every real observation piles up at one end and the
  # few stragglers sit at the other. The DP then does its job perfectly on a
  # signal that describes the wrong structure, and the user gets a confident,
  # silently wrong answer (for example a 3807/3 split of a balanced two-class
  # problem). So we measure it and let spectral_mpdp() warn.
  n_iso  <- sum(rowSums(adj > 0) == 0)
  n_comp <- .graph_components(adj)

  # Step 4: normalised symmetric Laplacian affinity  L_sym = D^-1/2 A D^-1/2
  d_vec      <- rowSums(adj)
  d_inv_sqrt <- 1 / sqrt(d_vec)
  d_inv_sqrt[!is.finite(d_inv_sqrt)] <- 0
  L_sym <- outer(d_inv_sqrt, d_inv_sqrt) * adj

  # Step 5: eigen-decomposition, eigenvectors ordered by decreasing |eigenvalue|
  eig <- eigen(L_sym, symmetric = TRUE)
  ord <- order(abs(eig$values), decreasing = TRUE)
  eig$values  <- eig$values[ord]
  eig$vectors <- eig$vectors[, ord, drop = FALSE]

  h_eff <- min(h, ncol(eig$vectors))
  U <- eig$vectors[, seq_len(h_eff), drop = FALSE]

  # Step 6: cumulative variance scaling (CVS): weight the leading eigenvectors
  # by their cumulative share of the absolute spectrum, then NJW row-normalise.
  abs_ev  <- abs(eig$values)
  totvar  <- sum(abs_ev); if (totvar == 0) totvar <- 1e-10
  cvs_w   <- cumsum(abs_ev / totvar)[seq_len(h_eff)]
  U_scaled <- U %*% diag(cvs_w, nrow = h_eff)
  rn <- sqrt(rowSums(U_scaled^2)); rn[rn == 0 | is.na(rn)] <- 1e-10
  Y  <- U_scaled / rn

  # Step 7: PCA compression to a single dimension (first principal component)
  if (h_eff > 1) {
    signal <- stats::prcomp(Y, center = TRUE, scale. = FALSE)$x[, 1]
  } else {
    signal <- Y[, 1]
  }

  # rescale the 1-D signal to [0, 100]
  rng  <- range(signal, na.rm = TRUE)
  span <- rng[2] - rng[1]; if (span == 0) span <- 1e-10
  signal_scaled <- (signal - rng[1]) / span * 100

  list(signal = signal_scaled, h_eff = h_eff,
       # Stage 1 diagnostics. `affinity` is the locally scaled (mutual or union)
       # k-NN affinity matrix actually used to build the Laplacian, and
       # `eigenvalues` its spectrum ordered by decreasing absolute value. Both
       # are returned so the eigen-gap and block-diagonal similarity views can
       # be drawn from the same graph the clustering used, rather than a
       # re-computed approximation of it.
       affinity = adj, eigenvalues = eig$values,
       n_components = n_comp, n_isolated = n_iso,
       df = data.frame(Original_Idx = seq_len(n),
                       Signal_Value = round(signal_scaled, 1),
                       Rank = rank(signal_scaled)))
}


# -----------------------------------------------------------------------------
# Stage 1 on a sparse graph, for larger data sets.
#
# The neighbour search uses a k-d tree (RANN), the affinity is held as a sparse
# matrix, and only the leading eigenpairs are computed (RSpectra). The graph
# rule, local scales, pruning threshold, eigenvector ordering by absolute
# eigenvalue, cumulative weights, row normalisation and PCA step are the same
# as in the dense path. A common factor in the cumulative weights cancels in
# the row normalisation, so the sum over the full spectrum is not needed.
# -----------------------------------------------------------------------------
.spectral_unfold_sparse <- function(data_mat, h, k_neighbors, mutual = TRUE,
                                    n_eigen = NULL) {
  n <- nrow(data_mat)
  kk <- k_neighbors + 1L
  nn <- RANN::nn2(data_mat, k = kk)
  idx <- nn$nn.idx; dst <- nn$nn.dists
  # Order each row by (distance, index) and drop the first entry, as the dense
  # path does with order() on a full distance row.
  for (i in seq_len(n)) {
    o <- order(dst[i, ], idx[i, ])
    idx[i, ] <- idx[i, o]; dst[i, ] <- dst[i, o]
  }
  sigmas <- dst[, kk]
  sigmas[sigmas == 0 | is.na(sigmas)] <- 1e-10
  from <- rep(seq_len(n), each = k_neighbors)
  to   <- as.vector(t(idx[, -1L, drop = FALSE]))
  ok   <- from != to
  from <- from[ok]; to <- to[ok]
  a <- pmin(from, to); b <- pmax(from, to)
  key <- (a - 1) * n + b
  cnt <- table(key)
  ukey <- as.numeric(names(cnt))
  sel <- if (mutual) cnt == 2L else cnt >= 1L
  ukey <- ukey[sel]
  ia <- as.integer((ukey - 1) %/% n + 1); ib <- as.integer((ukey - 1) %% n + 1)
  d2 <- rowSums((data_mat[ia, , drop = FALSE] - data_mat[ib, , drop = FALSE])^2)
  val <- exp(-d2 / (sigmas[ia] * sigmas[ib]))
  keep <- is.finite(val) & val >= 0.1
  ia <- ia[keep]; ib <- ib[keep]; val <- val[keep]
  adj <- Matrix::sparseMatrix(i = c(ia, ib), j = c(ib, ia), x = c(val, val),
                              dims = c(n, n))

  deg <- Matrix::rowSums(adj)
  n_iso  <- sum(deg == 0)
  n_comp <- components_cpp(n, ia, ib)

  d_inv_sqrt <- 1 / sqrt(deg)
  d_inv_sqrt[!is.finite(d_inv_sqrt)] <- 0
  Dm <- Matrix::Diagonal(x = d_inv_sqrt)
  L_sym <- methods::as(Dm %*% adj %*% Dm, "generalMatrix")

  h_eff <- min(h, n - 2L)
  nev <- min(n - 2L, max(h_eff + 1L, if (is.null(n_eigen)) 11L else n_eigen))
  eg <- RSpectra::eigs_sym(L_sym, k = nev, which = "LM",
                           opts = list(maxitr = 5000L, tol = 1e-10))
  ord <- order(abs(eg$values), decreasing = TRUE)
  values  <- eg$values[ord]
  vectors <- eg$vectors[, ord, drop = FALSE]
  U <- vectors[, seq_len(h_eff), drop = FALSE]

  cvs_w <- cumsum(abs(values))[seq_len(h_eff)]
  cvs_w <- cvs_w / max(cvs_w[h_eff], 1e-10)
  U_scaled <- U %*% diag(cvs_w, nrow = h_eff)
  rn <- sqrt(rowSums(U_scaled^2)); rn[rn == 0 | is.na(rn)] <- 1e-10
  Y  <- U_scaled / rn

  signal <- if (h_eff > 1) stats::prcomp(Y, center = TRUE, scale. = FALSE)$x[, 1]
            else Y[, 1]
  rng  <- range(signal, na.rm = TRUE)
  span <- rng[2] - rng[1]; if (span == 0) span <- 1e-10
  signal_scaled <- (signal - rng[1]) / span * 100

  list(signal = signal_scaled, h_eff = h_eff,
       affinity = adj, eigenvalues = values,
       n_components = n_comp, n_isolated = n_iso,
       df = data.frame(Original_Idx = seq_len(n),
                       Signal_Value = round(signal_scaled, 1),
                       Rank = rank(signal_scaled)))
}

# Choose the Stage 1 engine. "auto" keeps the dense computation for moderate
# sizes, so results for small and medium data are unchanged from earlier
# versions, and switches to the sparse one above 3000 rows.
.resolve_engine <- function(engine, n) {
  engine <- match.arg(engine, c("auto", "dense", "sparse"))
  if (engine == "auto") engine <- if (n > 3000L) "sparse" else "dense"
  if (engine == "sparse" && n < 4L) engine <- "dense"
  engine
}

.unfold <- function(data_mat, h, k_neighbors, mutual = TRUE, engine = "auto",
                    n_eigen = NULL) {
  if (.resolve_engine(engine, nrow(data_mat)) == "sparse")
    .spectral_unfold_sparse(data_mat, h, k_neighbors, mutual, n_eigen = n_eigen)
  else .spectral_unfold(data_mat, h, k_neighbors, mutual)
}


# -----------------------------------------------------------------------------
# Per-point assignment confidence.
#
# Every observation sits somewhere on the 1-D signal. Its distance to the
# nearest cluster boundary is a natural margin: a point in the middle of a
# cluster is far from every cut and is assigned with confidence, a point right
# on a cut could go either way. We divide by the largest margin so the score
# reads 0 (on a boundary) to 1 (most confident point in the sample).
#
# This falls out of the DP for free and has no analogue in distance-only
# methods such as k-means, so it is reported as part of the standard output.
# -----------------------------------------------------------------------------
.smpdp_confidence <- function(signal, cuts) {
  if (length(cuts) == 0L) return(rep(1, length(signal)))
  margin <- vapply(signal, function(v) min(abs(v - cuts)), numeric(1))
  mx <- max(margin, na.rm = TRUE)
  if (!is.finite(mx) || mx <= 0) return(rep(1, length(signal)))
  margin / mx
}


#' Spectral Mathematical Programming Dynamic Programming clustering (S-MPDP)
#'
#' \code{spectral_mpdp()} is the proposed distribution-aware, spectral clustering
#' method. Stage 1 unfolds multivariate data into a single ordered 1-D signal
#' using a locally scaled mutual k-nearest-neighbour graph, a normalised
#' Laplacian, cumulative variance scaling of the leading eigenvectors, NJW row
#' normalisation and a PCA projection. Stage 2 clusters that 1-D signal with
#' \code{\link{mpdp}}, which fits the best distribution and places globally
#' optimal boundaries on that 1-D signal by dynamic programming.
#'
#' The optimality is of the boundary placement on the 1-D signal for the
#' fitted distribution. S-MPDP does not claim a global optimum of the original
#' multivariate clustering problem.
#'
#' @param data Numeric matrix or data.frame of features (rows = observations,
#'   columns = variables).
#' @param h Integer number of clusters (the target number of groups).
#' @param k_neighbors Integer neighbourhood size for the local scaling and
#'   mutual k-NN graph in Stage 1 (default 15). This is the main tuning setting.
#'   Larger values connect more of the graph. Smaller values keep it local.
#' @param verbose Logical. Print Stage 2 progress (default \code{FALSE}).
#' @param engine Stage 1 computation. \code{"dense"} forms the full distance
#'   and affinity matrices and a full eigendecomposition. \code{"sparse"} uses
#'   a k-d tree neighbour search, a sparse affinity matrix and the leading
#'   eigenpairs only, which allows much larger data sets. \code{"auto"}
#'   (default) uses the dense engine up to 3000 rows and the sparse one above.
#'   Both engines apply the same graph rule and the same Stage 1 steps. With
#'   the sparse engine the \code{"affinity"} attribute is a sparse matrix and
#'   \code{"eigenvalues"} holds only the leading part of the spectrum.
#' @param fit_engine Engine for the Stage 2 distribution fits, passed to
#'   \code{\link{mpdp}}. \code{"fitdistrplus"} (default) or
#'   \code{"fitverse"}.
#' @param mutual Logical. Graph rule in Stage 1. \code{TRUE} (default) uses the
#'   mutual k-NN rule, used for the S-MPDP benchmark results. \code{FALSE}
#'   uses the symmetric/union rule, where either direction is enough.
#'
#' @return An object of class \code{"smpdp"}: a list whose
#'   \code{cluster_results} element is a data frame with the original data
#'   columns, the 1-D \code{score}, the integer \code{cluster} label and the
#'   per-point \code{confidence} (0 = the point sits on a cluster boundary,
#'   1 = the point furthest from any boundary). Stage 1 and Stage 2 details are
#'   carried as attributes: \code{"mpdp"} (the fitted Stage 2 object),
#'   \code{"signal"} (the 1-D signal), \code{"affinity"} (the locally scaled
#'   k-NN affinity matrix), \code{"eigenvalues"} (the normalised-Laplacian
#'   spectrum), \code{"boundaries"} (the internal cuts) and \code{"settings"}.
#'   Works with \code{print}, \code{summary}, \code{\link[=plot.smpdp]{plot}}
#'   and \code{autoplot}.
#'
#' @examples
#' \donttest{
#' data(iris)
#' res <- spectral_mpdp(iris[, 1:4], h = 3, k_neighbors = 50)
#' table(res$cluster_results$cluster, iris$Species)
#' }
#'
#' @seealso \code{\link{mpdp}}, \code{\link{cluster_metrics}}
#' @references Reddy, K. G., Bulivou, G. and Khan, M. G. M. Spectral
#'   Mathematical Programming Dynamic Programming Clustering: A Distribution-Aware
#'   Multivariate Clustering Algorithm with Optimal Boundary Selection.
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
spectral_mpdp <- function(data, h = 4, k_neighbors = 15, verbose = FALSE,
                          mutual = TRUE, engine = c("auto", "dense", "sparse"),
                          fit_engine = c("fitdistrplus", "fitverse")) {
  fit_engine <- match.arg(fit_engine)

  data_mat <- as.matrix(data)
  if (any(is.na(data_mat)))
    warning("NA values found in the input data. Remove or impute them first.")
  if (k_neighbors >= nrow(data_mat))
    stop("'k_neighbors' must be smaller than the number of observations")

  engine <- .resolve_engine(engine[1L], nrow(data_mat))

  # Stage 1: spectral unfolding to a 1-D signal
  uf <- .unfold(data_mat, h, k_neighbors, mutual = mutual, engine = engine)

  # Warn when the graph has fragmented. The DP can still return a result, but
  # the signal may not represent the intended structure.
  if (uf$n_isolated > 0L)
    warning(sprintf(paste("%d observation(s) have no neighbours in the Stage 1 graph at",
                          "k_neighbors = %d. Isolated points contribute indicator",
                          "eigenvectors that can dominate the 1-D signal and produce a",
                          "degenerate split. Increase 'k_neighbors', or use",
                          "mutual = FALSE for the looser union rule."),
                    uf$n_isolated, k_neighbors), call. = FALSE)
  else if (uf$n_components > h)
    warning(sprintf(paste("the Stage 1 graph has %d connected components but only %d",
                          "cluster(s) were requested at k_neighbors = %d. The extra",
                          "components can dominate the 1-D signal; check",
                          "table(<result>$cluster_results$cluster) for a degenerate",
                          "split, and raise 'k_neighbors' if you see one."),
                    uf$n_components, h, k_neighbors), call. = FALSE)

  # Stage 2: distribution-aware DP on the 1-D signal
  fit <- mpdp(uf$signal, h = uf$h_eff, verbose = verbose,
              fit_engine = fit_engine)

  # internal cut points on the 1-D signal (OSB ends at the upper edge)
  cuts <- if (length(fit$OSB) > 1L) fit$OSB[seq_len(length(fit$OSB) - 1L)] else numeric(0)
  conf <- .smpdp_confidence(uf$signal, cuts)

  final <- data.frame(as.data.frame(data),
                      score      = round(uf$signal, 1),
                      cluster    = fit$cluster_membership,
                      confidence = round(conf, 3))

  out <- list(cluster_results = final)
  attr(out, "mpdp")        <- fit
  attr(out, "signal")      <- uf$signal
  attr(out, "affinity")    <- uf$affinity
  attr(out, "eigenvalues") <- uf$eigenvalues
  attr(out, "boundaries")  <- cuts
  attr(out, "settings")    <- list(h = h, h_eff = uf$h_eff,
                                   h_occupied = sum(fit$N > 0L),
                                   k_neighbors = k_neighbors, mutual = mutual,
                                   n = nrow(data_mat), p = ncol(data_mat),
                                   n_components = uf$n_components,
                                   n_isolated = uf$n_isolated,
                                   engine = engine, fit_engine = fit_engine)
  class(out) <- "smpdp"
  out
}


#' @export
print.smpdp <- function(x, ...) {
  st <- attr(x, "settings"); m <- attr(x, "mpdp")
  cr <- x$cluster_results
  cat(sprintf("S-MPDP clustering  |  n = %d, p = %d  |  h = %d  |  k_neighbors = %d (%s k-NN)\n",
              st$n, st$p, st$h, st$k_neighbors,
              if (isTRUE(st$mutual)) "mutual" else "union"))
  cat(sprintf("Stage 2 distribution: %s (Akaike weight %.2f%%)\n",
              m$distr, m$fit_percent))
  cat(sprintf("Cluster sizes: %s\n", paste(as.integer(table(cr$cluster)), collapse = ", ")))
  cat(sprintf("Groups: %d requested, %d occupied\n", st$h, sum(m$N > 0L)))
  cat(sprintf("Boundaries on the 1-D signal: %s\n",
              paste(round(attr(x, "boundaries"), 2), collapse = ", ")))
  cat(sprintf("Mean assignment confidence: %.3f\n", mean(cr$confidence)))
  # graph health: a fragmented Stage 1 graph is the main way this method goes
  # quietly wrong, so it is reported every time rather than only on warning
  if (!is.null(st$n_components)) {
    cat(sprintf("Stage 1 graph: %d %s, %d %s\n",
                st$n_components, if (st$n_components == 1L) "component" else "components",
                st$n_isolated, if (st$n_isolated == 1L) "isolated row" else "isolated rows"))
  }
  invisible(x)
}


#' @export
summary.smpdp <- function(object, ...) {
  st <- attr(object, "settings"); m <- attr(object, "mpdp")
  cr <- object$cluster_results
  print(object)
  h <- length(m$h)
  # per-cluster mean confidence, padded so an empty cluster still gets a row
  cmean <- rep(NA_real_, h)
  cm <- tapply(cr$confidence, cr$cluster, mean)
  cmean[as.integer(names(cm))] <- as.numeric(cm)
  tab <- data.frame(
    cluster    = m$h,
    size       = as.integer(m$N),
    Wh         = m$Wh,
    Vh         = m$Vh,
    WhSh       = m$WhSh,
    confidence = round(cmean, 3),
    stringsAsFactors = FALSE
  )
  cat(sprintf("\nTotal Wh*Sh (the minimised objective) = %.3f\n", m$WhShTot))
  print(tab, row.names = FALSE)
  invisible(tab)
}


# -----------------------------------------------------------------------------
# Adapter so clusta(method = "spectral") returns a standard "clusta"
# object (labels + the 1-D score + boundaries + chosen distribution).
# -----------------------------------------------------------------------------
.fit_spectral <- function(X, k, k_neighbors = 15, engine = "auto",
                          fit_engine = "fitdistrplus") {
  if (k < 2L) stop('method = "spectral" needs k >= 2')
  res <- spectral_mpdp(X, h = k, k_neighbors = k_neighbors, engine = engine,
                       fit_engine = fit_engine)
  m   <- attr(res, "mpdp")
  list(cluster = res$cluster_results$cluster,
       scores = attr(res, "signal"), axis_label = "spectral 1-D signal",
       boundaries = c(0, m$OSB[seq_len(max(0, length(m$OSB) - 1))], 100),
       distr = m$distr,
       objective = sprintf("neyman (spectral + fitted %s)", m$distr))
}
###############################################################################
