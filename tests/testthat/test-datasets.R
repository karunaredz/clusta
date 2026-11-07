# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
# =============================================================================

test_that("simulated-data generators return the right shape", {
  d1 <- gen_two_moons(200)
  expect_equal(nrow(d1), 200)
  expect_true(all(c("x", "y", "class") %in% names(d1)))
  expect_equal(nlevels(d1$class), 2)

  d2 <- gen_three_spirals(300)
  expect_equal(nrow(d2), 300)
  expect_equal(nlevels(d2$class), 3)
})

test_that("bundled datasets load with a class column", {
  data(glass); data(ceramic); data(smpdp_toy)
  data(image_segmentation); data(waveform); data(v_shape); data(cassini)
  expect_true("class" %in% names(glass))
  expect_true("class" %in% names(ceramic))
  expect_equal(nrow(smpdp_toy), 8)
  expect_equal(dim(image_segmentation), c(2310L, 20L))
  expect_equal(nlevels(image_segmentation$class), 7L)
  expect_equal(dim(waveform), c(5000L, 22L))
  expect_equal(nlevels(waveform$class), 3L)
  expect_identical(names(waveform), c(paste0("V", 1:21), "class"))
  expect_equal(as.integer(table(waveform$class)), c(1657L, 1647L, 1696L))
  expect_equal(dim(v_shape), c(400L, 3L))
  expect_equal(nlevels(v_shape$class), 2L)
  expect_equal(dim(cassini), c(2000L, 3L))
  expect_equal(nlevels(cassini$class), 3L)
})

test_that("Pareto helpers are internally consistent", {
  expect_equal(ppareto(qpareto(0.4, 2, 3), 2, 3), 0.4, tolerance = 1e-8)
  expect_true(all(dpareto(c(-1, 0, 5), 2, 1) >= 0))
})

test_that("every simulated generator works without optional packages", {
  gens <- list(gen_two_moons, gen_v_shape, gen_concentric_circles,
               gen_smiley, gen_three_spirals, gen_cassini, gen_non_convex)
  for (g in gens) {
    d <- g(300)
    expect_true(all(c("x", "y", "class") %in% names(d)))
    expect_true(is.factor(d$class))
    expect_gte(nlevels(d$class), 2)
    expect_true(all(is.finite(d$x)) && all(is.finite(d$y)))
  }
})

test_that("gen_cassini has the 2:2:1 class proportions of the Non-convex data", {
  d <- gen_cassini(1500)
  expect_equal(nrow(d), 1500)
  expect_equal(nlevels(d$class), 3)
  expect_equal(sort(as.integer(table(d$class))), c(300L, 600L, 600L))
})

test_that("generators reproduce the reference implementation's datasets", {
  # The reference code builds the eye clusters with MASS::mvrnorm. Its draw
  # order and rotation differ from two simple rnorm() calls. gen_smiley()
  # reproduces the reference data.
  skip_if_not_installed("MASS")
  set.seed(123)
  t <- stats::runif(300, 0, pi)
  smile <- cbind(x = 2 * cos(t), y = sin(t))
  e1 <- MASS::mvrnorm(50, mu = c(-0.7, 0.6), Sigma = diag(0.01, 2))
  e2 <- MASS::mvrnorm(50, mu = c( 0.7, 0.6), Sigma = diag(0.01, 2))
  colnames(e1) <- colnames(e2) <- c("x", "y")
  ref <- as.matrix(data.frame(rbind(smile, e1, e2)))
  got <- as.matrix(gen_smiley(400)[, c("x", "y")])
  dimnames(ref) <- dimnames(got) <- NULL
  expect_equal(got, ref, tolerance = 1e-12)
})
