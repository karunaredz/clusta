test_that("the graph strategy uses the Euclidean minimum spanning tree", {
  x <- cbind(c(0, 1, 5, 6), c(0, 1, 5, 5))
  expect_error(clusta(x, 2, "graph", adjacency = diag(4)), "unused argument")
  fit <- clusta(x, 2, "graph")
  expect_equal(fit$k_occupied, 2L)
})

test_that("empty groups retain their rows and missing silhouettes in summaries", {
  fit <- clusta(c(0, 1, 5, 6), 2)
  fit$k <- 3L
  fit$size <- c(fit$size[1], 0L, fit$size[2])
  fit$centers <- rbind(fit$centers[1, ], NA_real_, fit$centers[2, ])
  fit$withinss <- c(fit$withinss[1], 0, fit$withinss[2])
  expect_output(tab <- summary(fit), "3 requested, 2 occupied")
  expect_true(is.na(tab$sil.width[2]))
})

test_that("a zero WCSS lower bound does not supply a relative gap", {
  fit <- clusta(matrix(1, nrow = 5, ncol = 2), 2, "sequence")
  expect_equal(fit$lower_bound, 0)
  expect_null(fit$gap_pct)
})
