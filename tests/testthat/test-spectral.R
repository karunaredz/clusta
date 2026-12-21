# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
# =============================================================================

test_that("mpdp recovers two well-separated groups on one variable", {
  set.seed(1)
  x <- c(rnorm(60, 5, 0.5), rnorm(60, 20, 0.5))
  fit <- mpdp(x, h = 2)
  expect_s3_class(fit, "mpdp")
  expect_length(fit$OSB, 2)                      # one internal cut + upper edge
  # the internal boundary should fall between the two groups
  expect_true(fit$OSB[1] > 6 && fit$OSB[1] < 19)
  # membership should split 60/60
  expect_equal(sort(as.integer(table(fit$cluster_membership))), c(60L, 60L))
})

test_that("spectral_mpdp reproduces the 8-point worked example", {
  data(smpdp_toy)
  # the worked example uses the symmetric/union graph rule
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)
  m <- cluster_metrics(smpdp_toy[, 1:2], smpdp_toy$class,
                       res$cluster_results$cluster)
  expect_equal(unname(m["ARI"]), 1, tolerance = 1e-8)   # perfect recovery
})

test_that("clusta(method = 'spectral') returns a valid clusta object", {
  data(smpdp_toy)
  # with the default mutual rule, 2 of these 8 points have no mutual neighbour
  # at k = 2, so the connectivity warning is expected. The worked
  # example uses the union rule for this reason.
  expect_warning(cl <- clusta(smpdp_toy[, 1:2], k = 2, method = "spectral",
                              k_neighbors = 2),
                 "no neighbours")
  expect_s3_class(cl, "clusta")
  expect_length(cl$cluster, nrow(smpdp_toy))
  expect_equal(cl$distr, "unif")               # uniform 1-D signal
})

test_that("spectral_mpdp reproduces the Ceramic benchmark (ARI = 1)", {
  skip_on_cran()
  data(ceramic)
  X <- ceramic[, setdiff(names(ceramic), "class")]
  set.seed(12345)
  res <- spectral_mpdp(X, h = 2, k_neighbors = 41)
  m <- cluster_metrics(X, ceramic$class, res$cluster_results$cluster)
  expect_equal(unname(m["ARI"]), 1, tolerance = 1e-8)
})

test_that("Cauchy intervals use probability times conditional spread", {
  cases <- data.frame(location = c(0, 0.23, -0.4, 0, .5, 0),
                      scale = c(1, 0.09, 0.025, 1, 1e-4, 1e-3),
                      lower = c(-1, 0, 0.2, 0.98, 0.5, 0.99),
                      upper = c(2, 0.55, 0.4, 0.98001, 0.500001, 1))
  for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    width <- x$upper - x$lower
    scaled_width <- width / x$scale
    midpoint <- (x$lower - x$location) / x$scale + scaled_width / 2
    # Integrate in interval-centred coordinates to resolve small variances.
    moments <- vapply(0:2, function(j) {
      integrate(function(t) {
        t^j * dcauchy(midpoint + scaled_width * t)
      }, -0.5, 0.5, rel.tol = 1e-11, abs.tol = 1e-13)$value * scaled_width
    }, numeric(1))
    expected <- width * sqrt(moments[1] * moments[3] - moments[2]^2)
    env <- list(initval = x$lower, obj = list(
      distr = "cauchy", params = c(location = x$location, scale = x$scale)))
    actual <- .mpdp_data_root(width, width, env)
    expect_gt(actual, 0)
    expect_equal(actual / expected, 1, tolerance = 1e-7)
  }
})

test_that("Cauchy spectral fits return valid cuts in the original row order", {
  set.seed(1729)
  X <- rbind(matrix(rnorm(340, sd = 0.4), ncol = 2),
             cbind(seq(1, 7, length.out = 10), rnorm(10, sd = 0.08)))
  fit <- spectral_mpdp(X, h = 2L, k_neighbors = 45L)
  score <- attr(fit, "signal")
  cut <- attr(fit, "boundaries")
  expect_identical(attr(fit, "mpdp")$distr, "cauchy")
  expect_length(cut, 1L)
  expect_gt(cut, 0)
  expect_lt(cut, 100)
  expect_identical(fit$cluster_results$cluster,
                   findInterval(score, c(-Inf, cut, Inf)))
})

test_that("spectral printing reports graph counts before assignment", {
  fit <- structure(list(cluster_results = data.frame(cluster = c(1L, 2L),
                                                      confidence = c(1, 1))),
                   class = "smpdp",
                   settings = list(n = 2L, p = 1L, h = 2L, k_neighbors = 1L,
                                   mutual = TRUE, n_components = 1L, n_isolated = 0L),
                   mpdp = list(distr = "unif", fit_percent = 100, N = c(1L, 1L)),
                   boundaries = 50)
  expect_output(print(fit), "Stage 1 graph: 1 component, 0 isolated rows",
                fixed = TRUE)
})
