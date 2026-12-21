# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# datasets.R
# Generators for the six synthetic benchmark datasets used for S-MPDP. Each
# returns a data.frame with numeric feature columns (x, y) and a factor
# `class` holding the ground-truth labels, so they drop straight into
# spectral_mpdp() and cluster_metrics(). Seeds are set inside each generator so
# the shapes reproduce exactly.
# =============================================================================


#' Simulated benchmark datasets for clustering
#'
#' A family of generators for the non-convex two-dimensional datasets used to
#' evaluate S-MPDP: two moons, a V-shape, concentric circles, a smiley face,
#' three spirals, and (optionally) the Cassini shape. Each returns a data.frame
#' with columns \code{x}, \code{y} and a factor \code{class}.
#'
#' @param n Total number of points (where applicable).
#' @param noise Standard deviation of the Gaussian jitter (spirals).
#' @param cycles Number of turns each spiral arm makes.
#'
#' @return A data.frame with numeric columns \code{x}, \code{y} and factor
#'   \code{class}.
#' @name simulated_datasets
#' @examples
#' d <- gen_two_moons()
#' plot(d$x, d$y, col = d$class)
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
NULL

#' @rdname simulated_datasets
#' @export
gen_two_moons <- function(n = 500) {
  set.seed(123)
  theta1 <- stats::runif(n / 2, 0, pi)
  theta2 <- stats::runif(n / 2, pi, 2 * pi)
  moon1 <- data.frame(x = 1   + 0.8 * cos(theta1) + stats::rnorm(n / 2, 0, 0.06),
                      y = 0.5 + 0.8 * sin(theta1) + stats::rnorm(n / 2, 0, 0.06),
                      class = 1L)
  moon2 <- data.frame(x = 1.3 + 0.8 * cos(theta2) + stats::rnorm(n / 2, 0, 0.06),
                      y = -0.5 + 0.8 * sin(theta2) + stats::rnorm(n / 2, 0, 0.06),
                      class = 2L)
  out <- rbind(moon1, moon2); out$class <- factor(out$class); out
}

#' @rdname simulated_datasets
#' @export
gen_v_shape <- function(n = 400) {
  npc <- n / 2
  t   <- seq(-1, 1, length.out = npc)
  v1  <- cbind(x = t, y = abs(t))
  v2  <- cbind(x = t, y = abs(t) + 1)
  data.frame(rbind(v1, v2), class = factor(rep(1:2, each = npc)))
}

#' @rdname simulated_datasets
#' @export
gen_concentric_circles <- function(n = 2000) {
  set.seed(456)
  n_outer <- round(n * 0.6); n_inner <- n - n_outer
  r_o <- stats::rnorm(n_outer, 2.5, 0.25); th_o <- stats::runif(n_outer, 0, 2 * pi)
  r_i <- stats::rnorm(n_inner, 1.0, 0.18); th_i <- stats::runif(n_inner, 0, 2 * pi)
  data.frame(x = c(r_o * cos(th_o), r_i * cos(th_i)),
             y = c(r_o * sin(th_o), r_i * sin(th_i)),
             class = factor(c(rep(1, n_outer), rep(2, n_inner))))
}

#' @rdname simulated_datasets
#' @export
gen_smiley <- function(n = 400) {
  set.seed(123)
  t     <- stats::runif(300, 0, pi)
  smile <- cbind(x = 2 * cos(t), y = sin(t))

  # Eyes: bivariate normal, mean (+-0.7, 0.6), Sigma = diag(0.01, 2), i.e. two
  # independent coordinates with sd 0.1.
  #
  # Keep this draw order to match the reference data from MASS::mvrnorm. That
  # function draws the matrix by column and then applies the eigenvectors of
  # Sigma. For Sigma = diag(0.01, 2), LAPACK uses a rotated basis. The mapping
  # below reproduces the benchmark dataset without adding MASS as a dependency.
  eye <- function(mu) {
    Z <- matrix(stats::rnorm(100), 50, 2)
    cbind(x = mu[1] - 0.1 * Z[, 2], y = mu[2] + 0.1 * Z[, 1])
  }
  eye1 <- eye(c(-0.7, 0.6))
  eye2 <- eye(c( 0.7, 0.6))

  data.frame(rbind(smile, eye1, eye2),
             class = factor(c(rep(1, 300), rep(2, 50), rep(3, 50))))
}

#' @rdname simulated_datasets
#' @export
gen_three_spirals <- function(n = 1200, noise = 0.02, cycles = 1.4) {
  set.seed(42)
  npa   <- ceiling(n / 3)
  t     <- seq(0.1, 1, length.out = npa)
  theta <- t * cycles * 2 * pi
  r     <- t
  arm <- function(shift) cbind(
    x = r * cos(theta + shift) + stats::rnorm(npa, sd = noise),
    y = r * sin(theta + shift) + stats::rnorm(npa, sd = noise))
  X <- rbind(arm(0), arm(2 * pi / 3), arm(4 * pi / 3))
  lab <- rep(1:3, each = npa)
  X <- X[seq_len(n), ]; lab <- lab[seq_len(n)]
  data.frame(x = X[, 1], y = X[, 2], class = factor(lab))
}

#' @rdname simulated_datasets
#' @export
gen_cassini <- function(n = 2000) {
  set.seed(123)
  # Preferred path: mlbench's reference generator, so the dataset is bit-for-bit
  # the one used for the benchmarks. It is only Suggested, so when it is absent we
  # fall back to an equivalent construction below rather than failing.
  if (requireNamespace("mlbench", quietly = TRUE)) {
    cas <- mlbench::mlbench.cassini(n)
    return(data.frame(x = cas$x[, 1], y = cas$x[, 2],
                      class = factor(cas$classes)))
  }

  # Base-R fallback. Two outer bands and a central disc in the 2:2:1
  # proportions of the Cassini construction: each band is the upper (or lower)
  # part of an annulus centred just off the origin, clipped in x and y, which
  # gives the characteristic wide arc with ends that curve back down. The
  # middle group is uniform on a disc that sits in the gap between them.
  n1 <- round(n * 0.4); n2 <- round(n * 0.4); n3 <- n - n1 - n2

  band <- function(m, sign) {
    out <- matrix(0, 0, 2)
    while (nrow(out) < m) {                  # rejection sampling on the annulus
      k  <- 4 * (m - nrow(out)) + 50
      th <- stats::runif(k, 0, pi)
      r  <- sqrt(stats::runif(k, 1.25^2, 2.30^2))
      xx <- r * cos(th); yy <- r * sin(th) - 0.4
      ok <- abs(xx) <= 1.4 & yy >= 0.6
      out <- rbind(out, cbind(xx[ok], yy[ok]))
    }
    out <- out[seq_len(m), , drop = FALSE]
    cbind(x = out[, 1], y = sign * out[, 2])
  }

  disc <- function(m, rad) {                 # uniform on a disc of radius `rad`
    th <- stats::runif(m, 0, 2 * pi)
    rr <- rad * sqrt(stats::runif(m))
    cbind(x = rr * cos(th), y = rr * sin(th))
  }

  data.frame(rbind(band(n1, -1), band(n2, 1), disc(n3, 0.6)),
             class = factor(rep(1:3, times = c(n1, n2, n3))))
}

#' @rdname simulated_datasets
#' @export
gen_non_convex <- function(n = 2000) gen_cassini(n)
###############################################################################
