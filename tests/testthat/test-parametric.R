# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
# =============================================================================

test_that("method='parametric' identifies the generating family", {
  skip_if_not_installed("fitdistrplus")
  # Regression test for a real defect: the fitting loop caught fitdistrplus's
  # routine "NaNs produced" warnings as failures, which discarded every
  # candidate family on typical data. The loop then fell through to a
  # moment-matched normal, so method = "parametric" silently meant "normal" and
  # the AIC comparison never ran. Each case below returned "norm" before the fix.
  set.seed(42); expect_equal(clusta(rgamma(800, 2, 0.5),      k = 3, method = "parametric",
                                      fit_engine = "fitdistrplus")$distr, "gamma")
  set.seed(9);  expect_equal(clusta(rlnorm(800, 1, 0.6),      k = 3, method = "parametric",
                                      fit_engine = "fitdistrplus")$distr, "lnorm")
  set.seed(9);  expect_equal(clusta(rweibull(800, 1.8, 4),    k = 3, method = "parametric",
                                      fit_engine = "fitdistrplus")$distr, "weibull")
  set.seed(9);  expect_equal(clusta(rnorm(800, 10, 2),        k = 3, method = "parametric",
                                      fit_engine = "fitdistrplus")$distr, "norm")
})

test_that("parametric boundaries beat uninformative equal-width cuts", {
  skip_if_not_installed("fitdistrplus")
  # The objective this method targets is sum(Wh * Sh), the variance under
  # Neyman allocation. Model-based boundaries should be far closer to optimal
  # than cutting the range into equal parts.
  emp <- function(v, cuts) {
    g <- findInterval(v, c(-Inf, sort(cuts), Inf), rightmost.closed = TRUE, all.inside = TRUE)
    sum(vapply(seq_len(length(cuts) + 1L), function(i) {
      s <- v[g == i]; if (length(s) < 2L) 0 else (length(s) / length(v)) * stats::sd(s)
    }, numeric(1)))
  }
  set.seed(42); x <- rgamma(1000, shape = 2, rate = 0.5)
  cl <- clusta(x, k = 4, method = "parametric")
  cuts <- cl$boundaries[-c(1, length(cl$boundaries))]
  eqw  <- min(x) + seq_len(3) * diff(range(x)) / 4
  expect_lt(emp(x, cuts), emp(x, eqw))            # model-based is tighter
  expect_lt(emp(x, cuts), 0.9 * emp(x, eqw))      # and by a wide margin
})
