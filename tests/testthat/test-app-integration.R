# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
# =============================================================================

test_that("comparison forwards method-specific clusta arguments", {
  set.seed(81)
  X <- data.frame(a = rnorm(24), b = 4 * rnorm(24))
  direct <- clusta(X, k = 3, method = "projection", scale = TRUE)
  cmp <- clusta_compare(X, k = 3, method = "projection", scale = TRUE,
                        nstart = 2, seed = 1)
  expect_equal(cmp$tot.withinss[1], direct$tot.withinss)
})

test_that("benchmark S-MPDP honours the selected graph rule", {
  X <- iris[, 1:4]
  direct <- spectral_mpdp(X, h = 3, k_neighbors = 20, mutual = FALSE)
  got <- run_clustering_benchmarks(X, L = 3, k_neb = 20, mutual = FALSE,
                                   methods = "S-MPDP")
  expect_equal(got[["S-MPDP"]], direct$cluster_results$cluster)
})

test_that("the bundled DP plot renders after a successful fit", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")

  app_file <- system.file("app", "app.R", package = "clusta")
  expect_true(nzchar(app_file))
  app_env <- new.env(parent = globalenv())
  source(app_file, local = app_env)

  shiny::testServer(app_env$server, {
    session$setInputs(src = "builtin", builtin = names(app_env$builtin_loaders)[1],
                      scale = FALSE, dp_method = "wcss", dp_k = 3,
                      dp_obj = "neyman", dp_scale = FALSE,
                      dp_engine = "fitdistrplus", dp_var = "Sepal.Length",
                      dp_vars = c("Sepal.Length", "Sepal.Width"), dp_cap = 30,
                      kn = 20, run_dp = 1)
    session$flushReact()
    expect_s3_class(dp_fit(), "clusta")
    expect_s3_class(plot_dp(), "ggplot")
    expect_no_error(ggplot2::ggplot_build(plot_dp()))
  })
})

test_that("the bundled app exposes the complete dataset collection", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")

  app_file <- system.file("app", "app.R", package = "clusta")
  app_env <- new.env(parent = globalenv())
  source(app_file, local = app_env)

  expected <- c("V-shape (simulated)", "Cassini (simulated)",
                "Image segmentation (2310 x 19, 7 classes)",
                "Waveform (5000 x 21, 3 classes)")
  expect_true(all(expected %in% names(app_env$builtin_loaders)))

  settings <- lapply(app_env$builtin_loaders, function(f) {
    z <- f()
    expect_true(all(c("X", "truth", "k", "kn", "scale") %in% names(z)))
    expect_equal(nrow(z$X), length(z$truth))
    c(k = z$k, kn = z$kn, scale = as.integer(z$scale))
  })
  expect_equal(unname(settings[["Three spirals (simulated)"]]["kn"]), 13)
  expect_equal(nrow(app_env$builtin_loaders[["Three spirals (simulated)"]]()$X), 900)
  expect_equal(unname(settings[["Rice (3810 x 7, 2 classes)"]]["kn"]), 15)
  expect_equal(unname(settings[["Rice (3810 x 7, 2 classes)"]]["scale"]), 1)
  expect_equal(unname(settings[["Waveform (5000 x 21, 3 classes)"]]["kn"]), 50)
})

test_that("uploaded numeric labels cannot leak into clustering features", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")

  app_file <- system.file("app", "app.R", package = "clusta")
  app_env <- new.env(parent = globalenv())
  source(app_file, local = app_env)

  d <- data.frame(x = 1:6, y = 7:12, classes = rep(0:1, 3))
  clean <- app_env$prepare_uploaded_data(d, c("x", "y"), "classes")
  expect_identical(names(clean$X), c("x", "y"))
  expect_identical(clean$truth, d$classes)
  expect_error(
    app_env$prepare_uploaded_data(d, c("x", "y", "classes"), "classes"),
    "cannot also be used"
  )
})

test_that("PCA diagnostics omit constant columns and report them", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")

  app_file <- system.file("app", "app.R", package = "clusta")
  app_env <- new.env(parent = globalenv())
  source(app_file, local = app_env)

  X <- cbind(a = 1:8, constant = 4, b = c(2, 1, 4, 3, 6, 5, 8, 7))
  got <- app_env$pca_without_constant_columns(X)
  expect_s3_class(got$fit, "prcomp")
  expect_identical(got$kept, c("a", "b"))
  expect_identical(got$omitted, "constant")
  expect_true(all(is.finite(got$fit$x)))
})

test_that("app standardisation represents constant features safely", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")

  app_file <- system.file("app", "app.R", package = "clusta")
  app_env <- new.env(parent = globalenv())
  source(app_file, local = app_env)

  X <- data.frame(a = 1:6, constant = 9, b = c(2, 4, 1, 6, 3, 5))
  Z <- app_env$standardise_features(X)
  expect_identical(names(Z), names(X))
  expect_true(all(is.finite(as.matrix(Z))))
  expect_equal(Z$constant, rep(0, nrow(X)))
  expect_equal(colMeans(Z)[c("a", "b")], c(a = 0, b = 0), tolerance = 1e-12)
})

test_that("bundled loaders are not masked by global objects", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")

  app_file <- system.file("app", "app.R", package = "clusta")
  app_env <- new.env(parent = globalenv())
  source(app_file, local = app_env)

  assign("waveform", data.frame(wrong = 1), envir = .GlobalEnv)
  on.exit(rm("waveform", envir = .GlobalEnv), add = TRUE)
  got <- app_env$builtin_loaders[["Waveform (5000 x 21, 3 classes)"]]()
  expect_equal(dim(got$X), c(5000L, 21L))
  expect_equal(length(got$truth), 5000L)
  expect_equal(as.integer(table(got$truth)), c(1657L, 1647L, 1696L))
})
