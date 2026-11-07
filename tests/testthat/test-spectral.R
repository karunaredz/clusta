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

test_that("spectral_mpdp reproduces the paper's 8-point numerical example", {
  data(smpdp_toy)
  # the paper's Section 4 example uses the symmetric/union graph rule
  res <- spectral_mpdp(smpdp_toy[, 1:2], h = 2, k_neighbors = 2, mutual = FALSE)
  m <- cluster_metrics(smpdp_toy[, 1:2], smpdp_toy$class,
                       res$cluster_results$cluster)
  expect_equal(unname(m["ARI"]), 1, tolerance = 1e-8)   # perfect recovery
})

test_that("clusta(method = 'spectral') returns a valid clusta object", {
  data(smpdp_toy)
  # with the default mutual rule, 2 of these 8 points have no mutual neighbour
  # at k = 2, so the connectivity warning is expected. The paper's worked
  # example uses the union rule for this reason.
  expect_warning(cl <- clusta(smpdp_toy[, 1:2], k = 2, method = "spectral",
                              k_neighbors = 2),
                 "no neighbours")
  expect_s3_class(cl, "clusta")
  expect_length(cl$cluster, nrow(smpdp_toy))
  expect_equal(cl$distr, "unif")               # uniform 1-D signal, as in paper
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
