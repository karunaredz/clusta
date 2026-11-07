# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
# =============================================================================

test_that("cluster_metrics scores a perfect clustering as 1", {
  set.seed(1)
  X <- rbind(matrix(rnorm(40, 0), 20, 2), matrix(rnorm(40, 8), 20, 2))
  truth <- rep(1:2, each = 20)
  pred  <- truth                       # perfect
  m <- cluster_metrics(X, truth, pred)
  expect_equal(unname(m["ARI"]),      1, tolerance = 1e-8)
  expect_equal(unname(m["NMI"]),      1, tolerance = 1e-8)
  expect_equal(unname(m["Purity"]),   1, tolerance = 1e-8)
  expect_equal(unname(m["Accuracy"]), 1, tolerance = 1e-8)
})

test_that("cluster_metrics returns NA for a single-cluster prediction", {
  X <- matrix(rnorm(20), 10, 2)
  m <- cluster_metrics(X, rep(1:2, 5), rep(1L, 10))
  expect_true(is.na(m["ARI"]))
})

test_that("base-R ARI matches the known Rand-adjusted value", {
  # two labellings that agree on 3 of 4 pairings
  a <- c(1, 1, 2, 2); b <- c(1, 1, 2, 3)
  expect_equal(round(clusta:::.ari_score(a, b), 3), 0.571, tolerance = 1e-3)
})

test_that("cluster_metrics returns all eight scores", {
  set.seed(1)
  X <- rbind(matrix(rnorm(40, 0), 20, 2), matrix(rnorm(40, 8), 20, 2))
  truth <- rep(1:2, each = 20)
  m <- cluster_metrics(X, truth, truth)
  expect_named(m, c("ARI", "NMI", "Silhouette", "Purity", "Accuracy",
                    "CH", "DB", "Dunn"))
})

test_that("internal indices are still returned without ground truth", {
  set.seed(1)
  X <- rbind(matrix(rnorm(40, 0), 20, 2), matrix(rnorm(40, 8), 20, 2))
  pred <- rep(1:2, each = 20)
  m <- cluster_metrics(X, NULL, pred)
  expect_true(all(is.na(m[c("ARI", "NMI", "Purity", "Accuracy")])))
  expect_true(all(is.finite(m[c("CH", "DB", "Dunn")])))
})

test_that("internal indices match their definitions on a known example", {
  # two points per cluster, placed so every quantity is exact
  X <- rbind(c(0, 0), c(0, 2), c(10, 0), c(10, 2))
  g <- c(1, 1, 2, 2)
  # Centres are (0,1) and (10,1). The grand mean is (5,1).
  # SSB = 4 * 25 = 100 with k-1 = 1 df. SSW = 4 * 1 = 4 with n-k = 2 df.
  expect_equal(unname(clusta:::.ch_score(X, g)), (100 / 1) / (4 / 2))
  # mean spread is 1 in each cluster, centres are 10 apart: (1+1)/10
  expect_equal(unname(clusta:::.db_score(X, g)), 0.2)
  # The nearest points across clusters are 10 apart. The largest diameter is 2.
  expect_equal(unname(clusta:::.dunn_score(X, g)), 5)
})

test_that("a single-cluster prediction gives all NA", {
  X <- matrix(rnorm(20), 10, 2)
  m <- cluster_metrics(X, rep(1:2, 5), rep(1L, 10))
  expect_true(all(is.na(m)))
})

test_that("cluster_metrics computes only the selected metrics", {
  set.seed(9)
  X <- rbind(matrix(rnorm(40), 20, 2), matrix(rnorm(40, 7), 20, 2))
  g <- rep(1:2, each = 20)
  m <- cluster_metrics(X, g, g, metrics = c("ARI", "CH"))
  expect_equal(unname(m["ARI"]), 1)
  expect_true(is.finite(m["CH"]))
  expect_true(all(is.na(m[setdiff(names(m), c("ARI", "CH"))])))
  expect_error(cluster_metrics(X, g, g, metrics = "not-a-metric"),
               "unknown metric")
})

test_that("benchmark methods can be selected", {
  set.seed(19)
  X <- rbind(matrix(rnorm(40), 20, 2), matrix(rnorm(40, 6), 20, 2))
  got <- run_clustering_benchmarks(
    X, L = 2, methods = c("K-Means", "Agglomerative")
  )
  expect_named(got, c("K-Means", "Agglomerative"))
  expect_true(all(vapply(got, length, integer(1)) == nrow(X)))
  expect_error(run_clustering_benchmarks(X, L = 2, methods = "unknown"),
               "unknown method")
})

test_that("MSC output variants are normalised to integer labels", {
  mat <- cbind(level1 = c("1", "1", "2"), level2 = c("1", "2", "2"))
  expect_equal(clusta:::.extract_msc_labels(mat, 3), c(1L, 2L, 2L))
  expect_equal(
    clusta:::.extract_msc_labels(list(cluster = c("a", "b", "b")), 3),
    c(1L, 2L, 2L)
  )
})
