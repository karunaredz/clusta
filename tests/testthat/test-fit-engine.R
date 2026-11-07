# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# test-fit-engine.R
#
# Cross-validation of the two distribution-fitting engines available to
# method = "parametric". 'FitVerse' routes the standard families through
# 'fitdistrplus' itself, so the two engines are expected to recover the SAME
# maximum-likelihood estimates where their candidate sets overlap: what
# FitVerse adds is reach (52 families, plus bounded families whose likelihood
# fitdistrplus cannot optimise), not different arithmetic. These tests assert
# the agreement, so the claim can be made in print and checked by a reader.
# =============================================================================

test_that("FitVerse and fitdistrplus recover the same MLEs on shared families", {
  skip_if_not_installed("FitVerse")
  skip_if_not_installed("fitdistrplus")

  set.seed(11)
  cases <- list(
    list(x = stats::rnorm(800, 10, 2),                fd = "norm",    fv = "normal"),
    list(x = stats::rlnorm(800, 1, 0.5),              fd = "lnorm",   fv = "lognormal"),
    list(x = stats::rgamma(800, shape = 2, rate = 0.5), fd = "gamma", fv = "gamma"),
    list(x = stats::rweibull(800, shape = 1.8, scale = 5), fd = "weibull", fv = "weibull"),
    list(x = stats::rexp(800, rate = 0.4),            fd = "exp",     fv = "exponential")
  )

  for (cs in cases) {
    fd <- suppressWarnings(fitdistrplus::fitdist(cs$x, cs$fd))
    fv <- suppressWarnings(suppressMessages(
      FitVerse::fitverse(cs$x, dists = cs$fv, method = "MLE",
                         plot = FALSE, verbose = FALSE)))

    expect_identical(fv$best_fit$dist_key, cs$fv)

    p_fd <- unlist(as.list(fd$estimate))
    p_fv <- unlist(as.list(fv$best_fit$params))
    expect_equal(length(p_fv), length(p_fd), info = cs$fv)

    # same parameters to four significant figures, order-insensitive
    expect_equal(sort(unname(p_fv)), sort(unname(p_fd)),
                 tolerance = 1e-4, info = cs$fv)

    # and the same log-likelihood.
    expect_equal(as.numeric(fv$best_fit$loglik), as.numeric(fd$loglik),
                 tolerance = 1e-4, info = cs$fv)
  }
})


test_that("FitVerse fits the two bounded families clusta's own optimiser cannot", {
  skip_if_not_installed("FitVerse")

  # triangle and rtriangle are among the ten S-MPDP candidates but their
  # likelihood is not differentiable at the mode, so the L-BFGS-B call in
  # spectral.R does not converge on them. FitVerse carries purpose-built
  # fitters, which is a real (as opposed to nominal) difference between the
  # engines. This checks that they work. It does not change the published
  # candidate set used by S-MPDP.
  set.seed(12)
  u <- stats::runif(600); v <- stats::runif(600)
  x <- pmax(u, v) * 10                       # right-triangular on (0, 10)

  fv <- suppressWarnings(suppressMessages(
    FitVerse::fitverse(x, dists = c("rtriangle", "triangular"),
                       method = "MLE", plot = FALSE, verbose = FALSE)))
  expect_true(!is.null(fv$best_fit))
  expect_true(fv$best_fit$dist_key %in% c("rtriangle", "triangular"))
  expect_true(is.finite(as.numeric(fv$best_fit$loglik)))
})


test_that('fit_engine = "fitverse" runs and is recorded on the result', {
  skip_if_not_installed("FitVerse")

  set.seed(13)
  x  <- stats::rgamma(400, shape = 2, rate = 0.5)
  fv <- clusta(x, k = 4, method = "parametric", fit_engine = "fitverse")

  expect_s3_class(fv, "clusta")
  expect_identical(fv$fit_engine, "fitverse")
  expect_identical(length(unique(fv$cluster)), 4L)
  expect_true(is.character(fv$distr) && nzchar(fv$distr))
  expect_true(all(diff(fv$boundaries) > 0))
  # the ranking table comes back so the user can see what was rejected
  expect_true(is.data.frame(fv$fit_ranking))
  expect_true(nrow(fv$fit_ranking) > 5L)
})


test_that('fit_engine = "best" never scores worse than the default engine', {
  skip_if_not_installed("FitVerse")

  set.seed(14)
  obj <- function(v, edges) clusta:::.empirical_wh_sh(v, edges)

  for (x in list(stats::rgamma(400, shape = 2, rate = 0.5),
                 stats::rlnorm(400, 1, 0.6),
                 stats::rnorm(400, 5, 1.5))) {
    fd <- clusta(x, k = 4, method = "parametric", fit_engine = "fitdistrplus")
    bs <- clusta(x, k = 4, method = "parametric", fit_engine = "best")

    expect_identical(length(bs$fit_compared), 2L)
    # "best" is a non-regression guarantee, not an improvement guarantee
    expect_lte(obj(bs$scores, bs$boundaries),
               obj(fd$scores, fd$boundaries) + 1e-8)
  }
})


test_that("the engine argument is inert for every other method", {
  set.seed(15)
  X  <- cbind(c(stats::rnorm(40), stats::rnorm(40, 5)),
              c(stats::rnorm(40), stats::rnorm(40, 5)))
  a  <- clusta(X, k = 2, method = "projection")
  b  <- clusta(X, k = 2, method = "projection", fit_engine = "fitverse")
  expect_identical(a$cluster, b$cluster)
  expect_null(b$fit_engine)
})

test_that("scaled projection ignores constant columns safely", {
  set.seed(16)
  X <- data.frame(a = rnorm(60), constant = 5, b = rnorm(60, 3))
  fit <- clusta(X, k = 3, method = "projection", scale = TRUE)

  expect_s3_class(fit, "clusta")
  expect_length(fit$cluster, nrow(X))
  expect_true(all(is.finite(fit$scores)))
  expect_equal(unname(fit$direction[["constant"]]), 0)
})
