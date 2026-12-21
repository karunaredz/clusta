# Tests for the compiled dynamic programs, observation weights and the sparse
# Stage 1 engine introduced in version 1.1-0.

# Two labellings describe the same partition up to relabelling.
same_partition <- function(a, b) {
  length(unique(paste(a, b))) == length(unique(a)) &&
    length(unique(a)) == length(unique(b))
}

# Exhaustive search over contiguous partitions of a small sorted vector.
brute_1d <- function(x, w, k, cost) {
  n <- length(x)
  best <- Inf
  for (cuts in utils::combn(n - 1L, k - 1L, simplify = FALSE)) {
    st <- c(1L, cuts + 1L); en <- c(cuts, n)
    v <- 0
    for (h in seq_len(k)) {
      i <- st[h]:en[h]; m <- sum(w[i]); mu <- sum(w[i] * x[i]) / m
      ss <- sum(w[i] * (x[i] - mu)^2)
      v <- v + switch(cost, wcss = ss, neyman = (m / sum(w)) * sqrt(ss / m))
    }
    best <- min(best, v)
  }
  best
}

test_that("weighted 1-D DP matches exhaustive search", {
  set.seed(11)
  for (r in 1:20) {
    n <- sample(6:10, 1); k <- sample(2:3, 1)
    x <- sort(rnorm(n)); w <- runif(n, 0.2, 3)
    for (cost in c("wcss", "neyman")) {
      fit <- clusta:::cluster.dp(x, k, cost = cost, w = w)
      expect_equal(fit$obj_value, brute_1d(x, w, k, cost), tolerance = 1e-6)
    }
  }
})

test_that("divide-and-conquer WCSS layer agrees with the full scan", {
  set.seed(12)
  for (r in 1:30) {
    n <- sample(20:200, 1); k <- sample(2:6, 1)
    x <- sort(c(rnorm(n), rnorm(n %/% 3, 4)))
    w <- if (r %% 2) rep(1, length(x)) else runif(length(x), 0.1, 5)
    fast <- clusta:::dp1d_cpp(x, w, k, 0L, 1e-8, TRUE)
    full <- clusta:::dp1d_cpp(x, w, k, 0L, 1e-8, FALSE)
    expect_equal(fast$obj, full$obj, tolerance = 1e-10)
  }
})

test_that("weighted WCSS agrees with Ckmeans.1d.dp", {
  skip_if_not_installed("Ckmeans.1d.dp")
  set.seed(13)
  x <- c(rnorm(80, 0), rnorm(60, 5), rnorm(40, 11))
  w <- runif(length(x), 0.5, 4)
  a <- clusta(x, 3, "wcss", weights = w)
  b <- Ckmeans.1d.dp::Ckmeans.1d.dp(x, 3, y = w)
  expect_equal(a$tot.withinss, sum(b$withinss), tolerance = 1e-8)
  expect_true(same_partition(a$cluster, b$cluster))
})

test_that("integer weights equal replicated rows", {
  set.seed(14)
  x <- c(rnorm(30), rnorm(30, 4))
  w <- sample(1:3, length(x), replace = TRUE)
  a <- clusta(x, 2, "wcss", weights = w)
  b <- clusta(rep(x, w), 2, "wcss")
  expect_equal(a$tot.withinss, b$tot.withinss, tolerance = 1e-10)
  S <- cbind(c(rnorm(20), rnorm(20, 3)), rnorm(40))
  ws <- sample(1:3, 40, replace = TRUE)
  a2 <- clusta(S, 2, "sequence", weights = ws)
  b2 <- clusta(S[rep(seq_len(40), ws), ], 2, "sequence")
  expect_equal(a2$tot.withinss, b2$tot.withinss, tolerance = 1e-10)
})

test_that("unit weights reproduce the unweighted fit", {
  X <- scale(iris[, 1:4])
  a <- clusta(X, 3, "projection")
  b <- clusta(X, 3, "projection", weights = rep(1, 150))
  expect_identical(a$cluster, b$cluster)
  expect_equal(a$tot.withinss, b$tot.withinss)
  expect_true(is.na(b$bic))
})

test_that("weights are validated and restricted to supported methods", {
  x <- c(rnorm(20), rnorm(20, 4))
  expect_error(clusta(x, 2, weights = rep(1, 3)), "one value per row")
  expect_error(clusta(x, 2, weights = c(-1, rep(1, 39))), "positive")
  expect_error(clusta(cbind(x, x), 2, "graph", weights = rep(1, 40)),
               "weights are supported")
})

test_that("sparse Stage 1 reproduces the dense partition", {
  skip_on_cran()
  X <- scale(iris[, 1:4])
  d <- spectral_mpdp(X, h = 3, k_neighbors = 30, engine = "dense")
  s <- spectral_mpdp(X, h = 3, k_neighbors = 30, engine = "sparse")
  expect_identical(d$cluster_results$cluster, s$cluster_results$cluster)
  expect_equal(attr(s, "settings")$engine, "sparse")
  expect_s4_class(attr(s, "affinity"), "sparseMatrix")
  rings <- gen_concentric_circles(400)
  d2 <- spectral_mpdp(rings[, 1:2], h = 2, k_neighbors = 15, engine = "dense")
  s2 <- spectral_mpdp(rings[, 1:2], h = 2, k_neighbors = 15, engine = "sparse")
  expect_equal(attr(d2, "settings")$n_components, attr(s2, "settings")$n_components)
  expect_identical(d2$cluster_results$cluster, s2$cluster_results$cluster)
})

test_that("the component count matches a dense search", {
  set.seed(15)
  n <- 30
  from <- c(1:9, 11:19, 21:28); to <- from + 1L
  expect_equal(clusta:::components_cpp(n, from, to), 4L)
})
