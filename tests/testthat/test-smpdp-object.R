# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
# =============================================================================

test_that("spectral_mpdp returns a classed object with Stage 1 diagnostics", {
  data(smpdp_toy)
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)

  expect_s3_class(res, "smpdp")
  # Stage 1 diagnostics travel with the result
  A <- attr(res, "affinity")
  expect_true(is.matrix(A))
  expect_equal(dim(A), c(nrow(smpdp_toy), nrow(smpdp_toy)))
  expect_true(isTRUE(all.equal(A, t(A))))            # affinity is symmetric
  expect_length(attr(res, "eigenvalues"), nrow(smpdp_toy))
  expect_length(attr(res, "boundaries"), 1L)          # h - 1 internal cuts
  expect_equal(attr(res, "settings")$k_neighbors, 2)

  # per-point confidence is on [0, 1] and reaches 1 at its most confident point
  cf <- res$cluster_results$confidence
  expect_length(cf, nrow(smpdp_toy))
  expect_true(all(cf >= 0 & cf <= 1))
  expect_equal(max(cf), 1, tolerance = 1e-8)
})

test_that("confidence is lowest for the point nearest a boundary", {
  data(smpdp_toy)
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)
  sig <- attr(res, "signal"); cut <- attr(res, "boundaries")
  expect_equal(which.min(res$cluster_results$confidence),
               which.min(abs(sig - cut[1])))
})

test_that("print and summary methods run and return invisibly", {
  data(smpdp_toy)
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)
  expect_output(print(res), "S-MPDP clustering")
  expect_output(print(res), "Stage 2 distribution")
  tab <- NULL
  expect_output(tab <- summary(res), "Total Wh\\*Sh")
  expect_true(is.data.frame(tab))
  expect_equal(nrow(tab), 2L)
})

test_that("all six plot views render without error", {
  data(smpdp_toy)
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)
  f <- tempfile(fileext = ".png"); on.exit(unlink(f))
  for (w in c("clusters", "signal", "confidence", "eigengap",
              "similarity", "profile")) {
    grDevices::png(f, 500, 400)
    expect_silent(plot(res, w))
    grDevices::dev.off()
  }
})

test_that("plot methods leave a caller's par(mfrow) alone", {
  data(smpdp_toy)
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)
  f <- tempfile(fileext = ".png"); on.exit(unlink(f))
  grDevices::png(f, 600, 400)
  op <- graphics::par(mfrow = c(1, 2))
  plot(res, "clusters")
  expect_equal(graphics::par("mfrow"), c(1, 2))
  graphics::par(op); grDevices::dev.off()
})

test_that("a fragmented Stage 1 graph is reported, not silently clustered", {
  skip_on_cran()
  e <- new.env(); utils::data(rice, package = "clusta", envir = e)
  X <- get("rice", e)[, 1:7]
  # k_neighbors = 30 on rice leaves 3 components: the signal is then dominated
  # by the stragglers and the DP returns a 3807/3 split. The numbers are not
  # the main point. The test checks that the user receives a warning.
  expect_warning(res <- spectral_mpdp(X, h = 2, k_neighbors = 30),
                 "connected components|no neighbours")
  st <- attr(res, "settings")
  expect_gt(st$n_components, st$h)
  expect_output(print(res), "Stage 1 graph")
})

test_that("a well-connected graph produces no connectivity warning", {
  data(smpdp_toy)
  expect_silent(spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2,
                              mutual = FALSE))
  st <- attr(spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2,
                           mutual = FALSE), "settings")
  expect_equal(st$n_isolated, 0L)
})
