# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
# =============================================================================

test_that("friedman_ranks ranks methods and matches stats::friedman.test", {
  scores <- rbind(
    d1 = c(A = 0.90, B = 0.70, C = 0.50),
    d2 = c(0.80, 0.75, 0.40),
    d3 = c(0.95, 0.60, 0.55),
    d4 = c(0.85, 0.65, 0.45)
  )
  fr <- friedman_ranks(scores)

  expect_s3_class(fr, "clusta_ranks")
  expect_equal(fr$best, "A")
  expect_equal(unname(fr$avg_rank[["A"]]), 1)
  expect_equal(unname(fr$avg_rank[["C"]]), 3)
  # the chi-squared agrees with base R's own Friedman test
  ref <- stats::friedman.test(-scores)
  expect_equal(fr$statistic, unname(ref$statistic), tolerance = 1e-8)
  expect_equal(fr$p.value,   unname(ref$p.value),   tolerance = 1e-8)
  expect_output(print(fr), "Friedman average ranks")
})

test_that("friedman_ranks honours higher_better = FALSE", {
  scores <- rbind(d1 = c(A = 0.2, B = 0.9), d2 = c(0.3, 0.8), d3 = c(0.1, 0.7))
  expect_equal(friedman_ranks(scores, higher_better = FALSE)$best, "A")
  expect_equal(friedman_ranks(scores, higher_better = TRUE)$best,  "B")
})

test_that("smpdp_sensitivity fills a k x h grid", {
  skip_on_cran()
  d <- gen_two_moons(200)
  s <- smpdp_sensitivity(d[, c("x", "y")], d$class,
                         k_grid = c(5, 10), h_grid = 2:3)
  expect_s3_class(s, "smpdp_sensitivity")
  expect_equal(nrow(s$grid), 4L)
  expect_true(all(c("k_neighbors", "h", "ARI", "NMI", "Silhouette") %in% names(s$grid)))
  expect_true(any(is.finite(s$grid$ARI)))
  expect_output(print(s), "sensitivity")
})

test_that("smpdp_sensitivity reports determinate progress", {
  d <- gen_two_moons(60)
  seen <- list()
  cb <- function(done, total, detail) {
    seen[[length(seen) + 1L]] <<- list(done = done, total = total, detail = detail)
  }
  smpdp_sensitivity(d[, c("x", "y")], d$class,
                    k_grid = c(5, 10), h_grid = 2, progress = cb)
  expect_length(seen, 2L)
  expect_equal(vapply(seen, `[[`, integer(1), "done"), 1:2)
  expect_true(all(vapply(seen, `[[`, integer(1), "total") == 2L))
})
