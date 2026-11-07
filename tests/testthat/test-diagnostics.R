# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
# =============================================================================

test_that("suggest_k returns a sane eigengap object", {
  data(ceramic)
  X <- ceramic[, setdiff(names(ceramic), "class")]
  sk <- suggest_k(X, k_neighbors = 41, k_max = 8)

  expect_s3_class(sk, "smpdp_k")
  expect_true(sk$k >= 1L && sk$k <= 8L)
  # the spectrum is read on absolute values, so it decreases and the gaps are
  # never negative
  expect_true(all(diff(sk$eigenvalues) <= 1e-12))
  expect_true(all(sk$gaps >= -1e-12))
  expect_equal(sk$k, which.max(sk$gaps))
  expect_output(print(sk), "Eigen-gap suggestion")
})

test_that("suggest_k recovers two groups on well-separated data", {
  data(ceramic)
  X <- ceramic[, setdiff(names(ceramic), "class")]
  expect_equal(suggest_k(X, k_neighbors = 41, k_max = 8)$k, 2L)
})

test_that("cluster_stability returns Jaccard scores in the right shape", {
  skip_on_cran()
  data(ceramic)
  X <- ceramic[, setdiff(names(ceramic), "class")]
  cs <- cluster_stability(X, h = 2, k_neighbors = 41, B = 5, seed = 1)

  expect_s3_class(cs, "smpdp_stability")
  expect_equal(dim(cs$jaccard), c(2L, 5L))
  expect_length(cs$stability, 2L)
  expect_true(all(cs$jaccard >= 0 & cs$jaccard <= 1, na.rm = TRUE))
  expect_true(cs$overall >= 0 && cs$overall <= 1)
  # two clean, well-separated clusters should be stable
  expect_gt(cs$overall, 0.6)
  expect_output(print(cs), "Bootstrap cluster stability")
})

test_that("cluster_stability rejects impossible settings", {
  X <- matrix(rnorm(40), 20, 2)
  expect_error(cluster_stability(X, h = 1), "at least 2")
  expect_error(cluster_stability(X, h = 2, k_neighbors = 50), "smaller than")
})

test_that("cluster_stability reports reference and resample progress", {
  data(ceramic)
  X <- ceramic[, setdiff(names(ceramic), "class")]
  seen <- list()
  cb <- function(done, total, detail) {
    seen[[length(seen) + 1L]] <<- list(done = done, total = total, detail = detail)
  }
  cluster_stability(X, h = 2, k_neighbors = 41, B = 3, seed = 1,
                    progress = cb)
  expect_length(seen, 4L)
  expect_equal(vapply(seen, `[[`, integer(1), "done"), 1:4)
  expect_true(all(vapply(seen, `[[`, integer(1), "total") == 4L))
})
