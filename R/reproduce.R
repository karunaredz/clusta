# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# reproduce.R
# Functions for two analyses reported in the paper:
#
#   * S-MPDP sensitivity to k_neighbors and the cluster count h
#   * Friedman average ranks across datasets and methods
#
# These functions let readers reproduce the tables and figures directly.
# =============================================================================


#' Sensitivity of S-MPDP to its neighbourhood size and cluster count
#'
#' Runs \code{\link{spectral_mpdp}} over a grid of \code{k_neighbors} and
#' \code{h} values and scores every cell. This is the sensitivity analysis
#' reported in the paper. It shows the values for which the method is stable.
#'
#' Without \code{truth}, the grid uses average silhouette width. With
#' \code{truth}, the grid also reports ARI and NMI.
#'
#' @param data Numeric matrix or data.frame of features.
#' @param truth Optional vector of ground-truth labels.
#' @param k_grid Integer vector of \code{k_neighbors} values to try.
#' @param h_grid Integer vector of cluster counts to try.
#' @param mutual Logical. Graph rule used by \code{\link{spectral_mpdp}}.
#' @param seed Optional seed for reproducibility.
#' @param progress Optional callback used by interactive front ends. When
#'   supplied, it is called after every fitted grid cell as
#'   \code{progress(completed, total, detail)}. The default \code{NULL} keeps
#'   console use unchanged.
#'
#' @return An object of class \code{"smpdp_sensitivity"}: a list with
#'   \code{grid}, a data frame of one row per cell holding \code{k_neighbors},
#'   \code{h}, \code{ARI}, \code{NMI} and \code{Silhouette}, plus the grids
#'   used. Has \code{print} and \code{plot} (heatmap) methods.
#'
#' @examples
#' \donttest{
#' d <- gen_two_moons(300)
#' s <- smpdp_sensitivity(d[, c("x", "y")], d$class,
#'                        k_grid = c(5, 10, 15, 20), h_grid = 2:3)
#' s
#' plot(s)
#' }
#' @seealso \code{\link{spectral_mpdp}}, \code{\link{suggest_k}}
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
smpdp_sensitivity <- function(data, truth = NULL, k_grid = c(5, 10, 15, 20, 30, 40),
                              h_grid = 2:4, mutual = TRUE, seed = NULL,
                              progress = NULL) {

  X <- as.data.frame(data)
  n <- nrow(X)
  k_grid <- sort(unique(as.integer(k_grid)))
  k_grid <- k_grid[k_grid >= 1L & k_grid < n]
  h_grid <- sort(unique(as.integer(h_grid)))
  h_grid <- h_grid[h_grid >= 2L]
  if (!length(k_grid) || !length(h_grid))
    stop("'k_grid' and 'h_grid' must contain usable values")
  if (!is.null(progress) && !is.function(progress))
    stop("'progress' must be NULL or a function")
  if (!is.null(seed)) set.seed(seed)

  grid <- expand.grid(k_neighbors = k_grid, h = h_grid)
  grid$ARI <- NA_real_; grid$NMI <- NA_real_; grid$Silhouette <- NA_real_

  for (i in seq_len(nrow(grid))) {
    # Some settings can fragment the graph. These cells show where the method
    # breaks down. Suppress repeated connectivity warnings for each cell.
    p <- tryCatch(
      suppressWarnings(
        spectral_mpdp(X, h = grid$h[i], k_neighbors = grid$k_neighbors[i],
                      mutual = mutual)$cluster_results$cluster),
      error = function(e) NULL)
    if (!is.null(p) && length(unique(p)) >= 2L) {
      m <- suppressWarnings(cluster_metrics(X, truth, p))
      grid$ARI[i] <- m[["ARI"]]; grid$NMI[i] <- m[["NMI"]]
      grid$Silhouette[i] <- m[["Silhouette"]]
    }
    if (!is.null(progress))
      progress(i, nrow(grid),
               sprintf("k_neighbors = %d, h = %d", grid$k_neighbors[i], grid$h[i]))
  }

  out <- list(grid = grid, k_grid = k_grid, h_grid = h_grid,
              labelled = !is.null(truth), mutual = mutual)
  class(out) <- "smpdp_sensitivity"
  out
}


#' @export
print.smpdp_sensitivity <- function(x, ...) {
  metric <- if (x$labelled) "ARI" else "Silhouette"
  cat(sprintf("S-MPDP sensitivity over %d k_neighbors x %d h settings (scored by %s)\n",
              length(x$k_grid), length(x$h_grid), metric))
  v <- x$grid[[metric]]
  if (all(is.na(v))) { cat("No cell produced a usable clustering.\n"); return(invisible(x)) }
  best <- which.max(v)
  cat(sprintf("Best cell: k_neighbors = %d, h = %d  (%s = %.3f)\n",
              x$grid$k_neighbors[best], x$grid$h[best], metric, v[best]))
  cat(sprintf("Across the grid %s ranges %.3f to %.3f (median %.3f).\n",
              metric, min(v, na.rm = TRUE), max(v, na.rm = TRUE),
              stats::median(v, na.rm = TRUE)))
  m <- stats::reshape(x$grid[, c("k_neighbors", "h", metric)], direction = "wide",
                      idvar = "k_neighbors", timevar = "h")
  names(m) <- c("k_neighbors", paste0("h=", x$h_grid))
  print(m, row.names = FALSE)
  invisible(x)
}


#' @export
plot.smpdp_sensitivity <- function(x, metric = NULL, ...) {
  metric <- metric %||% (if (x$labelled) "ARI" else "Silhouette")
  if (!metric %in% names(x$grid)) stop("unknown 'metric'")
  g <- x$grid
  nk <- length(x$k_grid); nh <- length(x$h_grid)
  M <- matrix(NA_real_, nrow = nk, ncol = nh)
  M[cbind(match(g$k_neighbors, x$k_grid), match(g$h, x$h_grid))] <- g[[metric]]

  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(4.6, 4.6, 3.6, 1.4), las = 1)
  on.exit(graphics::par(op))
  pal <- grDevices::colorRampPalette(c("#eef3fb", "#14427a"))(64)
  graphics::image(seq_len(nk), seq_len(nh), M, col = pal, axes = FALSE,
                  zlim = c(min(0, min(M, na.rm = TRUE)), max(M, na.rm = TRUE)),
                  xlab = "k_neighbors", ylab = "h (clusters)",
                  main = sprintf("S-MPDP sensitivity (%s)", metric))
  graphics::axis(1, at = seq_len(nk), labels = x$k_grid)
  graphics::axis(2, at = seq_len(nh), labels = x$h_grid)
  rng <- range(M, na.rm = TRUE)
  for (i in seq_len(nk)) for (j in seq_len(nh)) {
    if (is.na(M[i, j])) next
    dark <- (M[i, j] - rng[1]) / max(rng[2] - rng[1], 1e-9) > 0.55
    graphics::text(i, j, sprintf("%.2f", M[i, j]), cex = 0.85,
                   col = if (dark) "white" else "#0b2545", font = 2)
  }
  graphics::box(col = "grey70")
  invisible(x)
}


#' Friedman average-rank comparison of clustering methods
#'
#' Summarises a datasets-by-methods table of scores the way a benchmarking
#' study does: rank the methods within each dataset (rank 1 = best), average
#' each method's rank over datasets, and test with Friedman's rank test whether
#' the methods differ at all. Average ranks are the fair way to combine
#' datasets whose scores live on different scales.
#'
#' The Iman-Davenport F statistic is reported alongside the Friedman
#' chi-squared, as it is the less conservative of the two and is the one
#' usually quoted in method comparisons.
#'
#' @param scores A numeric matrix or data.frame with one row per dataset and
#'   one column per method (row and column names are used as labels).
#' @param higher_better Logical. Use \code{TRUE} (default) when a larger score is a
#'   better result (ARI, NMI, Purity, Accuracy, Silhouette, CH, Dunn), and
#'   \code{FALSE} for scores where smaller is better (Davies-Bouldin).
#'
#' @return An object of class \code{"clusta_ranks"}: a list with \code{ranks}
#'   (the per-dataset rank matrix), \code{avg_rank} (sorted, best first),
#'   \code{best}, \code{statistic} and \code{p.value} (Friedman chi-squared),
#'   \code{iman_f} and \code{iman_p}, \code{n_datasets} and \code{n_methods}.
#'   Has \code{print} and \code{plot} methods.
#'
#' @examples
#' scores <- rbind(
#'   iris    = c(`S-MPDP` = 0.773, `K-Means` = 0.730, Spectral = 0.716),
#'   glass   = c(0.281, 0.248, 0.231),
#'   ceramic = c(1.000, 0.909, 0.909)
#' )
#' friedman_ranks(scores)
#'
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
friedman_ranks <- function(scores, higher_better = TRUE) {

  S <- as.matrix(scores)
  if (!is.numeric(S)) stop("'scores' must be numeric")
  if (ncol(S) < 2L) stop("need at least two methods (columns)")
  keep <- apply(S, 1, function(r) all(is.finite(r)))
  if (!any(keep)) stop("no dataset row has a complete set of scores")
  S <- S[keep, , drop = FALSE]
  N <- nrow(S); k <- ncol(S)
  if (is.null(colnames(S))) colnames(S) <- paste0("method", seq_len(k))
  if (is.null(rownames(S))) rownames(S) <- paste0("dataset", seq_len(N))

  # Rank within each dataset. Rank 1 is best. Ties get the average rank.
  R <- t(apply(S, 1, function(r) rank(if (higher_better) -r else r, ties.method = "average")))
  dimnames(R) <- dimnames(S)
  avg <- colMeans(R)

  # Friedman chi-squared and the Iman-Davenport F refinement
  chi2 <- (12 * N) / (k * (k + 1)) * (sum(avg^2) - (k * (k + 1)^2) / 4)
  p_chi <- stats::pchisq(chi2, df = k - 1, lower.tail = FALSE)
  denom <- N * (k - 1) - chi2
  if (is.finite(denom) && abs(denom) > 1e-12) {
    fstat <- ((N - 1) * chi2) / denom
    p_f   <- stats::pf(fstat, df1 = k - 1, df2 = (k - 1) * (N - 1), lower.tail = FALSE)
  } else { fstat <- NA_real_; p_f <- NA_real_ }

  out <- list(ranks = R, avg_rank = sort(avg), best = names(which.min(avg))[1],
              statistic = chi2, p.value = p_chi,
              iman_f = fstat, iman_p = p_f,
              n_datasets = N, n_methods = k, higher_better = higher_better)
  class(out) <- "clusta_ranks"
  out
}


#' @export
print.clusta_ranks <- function(x, ...) {
  cat(sprintf("Friedman average ranks  |  %d datasets x %d methods  |  %s score is better\n",
              x$n_datasets, x$n_methods,
              if (isTRUE(x$higher_better)) "higher" else "lower"))
  tab <- data.frame(method = names(x$avg_rank),
                    avg_rank = round(as.numeric(x$avg_rank), 3),
                    stringsAsFactors = FALSE)
  print(tab, row.names = FALSE)
  cat(sprintf("Best average rank: %s\n", x$best))
  cat(sprintf("Friedman chi-squared = %.3f, df = %d, p = %.4g\n",
              x$statistic, x$n_methods - 1L, x$p.value))
  if (is.finite(x$iman_f))
    cat(sprintf("Iman-Davenport F = %.3f, df = (%d, %d), p = %.4g\n",
                x$iman_f, x$n_methods - 1L,
                (x$n_methods - 1L) * (x$n_datasets - 1L), x$iman_p))
  cat(if (is.finite(x$p.value) && x$p.value < 0.05)
    "The methods do not all perform alike (p < 0.05).\n" else
    "No significant difference between the methods at the 5% level.\n")
  invisible(x)
}


#' @export
plot.clusta_ranks <- function(x, ...) {
  a <- rev(x$avg_rank)                     # best rank at the top of the chart
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(4.6, 9, 3.6, 1.4), las = 1)
  on.exit(graphics::par(op))
  bp <- graphics::barplot(as.numeric(a), horiz = TRUE, names.arg = names(a),
                          col = grDevices::adjustcolor("#14427a", 0.85), border = NA,
                          xlim = c(0, x$n_methods + 0.5),
                          xlab = "average rank (1 = best)",
                          main = "Friedman average ranks", ...)
  graphics::text(as.numeric(a), bp, labels = sprintf("%.2f", as.numeric(a)),
                 pos = 4, cex = 0.9, col = "#0b2545", xpd = NA)
  graphics::mtext(sprintf("%d datasets; Friedman p = %.3g",
                          x$n_datasets, x$p.value),
                  side = 3, line = 0.2, cex = 0.85, col = "grey30")
  invisible(x)
}
###############################################################################
