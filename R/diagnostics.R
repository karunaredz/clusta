# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# diagnostics.R
# Two common questions after a clustering run are:
#   "how many clusters should I be asking for?"   -> suggest_k()
#   "would I get these same clusters again?"      -> cluster_stability()
#
# Both functions use information from S-MPDP. suggest_k() reads the Stage 1
# Laplacian spectrum. cluster_stability() resamples the data and runs the full
# method again.
# =============================================================================


#' Suggest the number of clusters from the spectral gap
#'
#' Builds the Stage 1 graph of \code{\link{spectral_mpdp}} once and reads its
#' normalised-Laplacian spectrum. The standard eigengap heuristic looks for a
#' clear separation after the first \eqn{k} eigenvalues. The largest drop
#' suggests a value of \eqn{k}.
#'
#' This diagnostic does not use silhouette or reference labels. The graph is
#' built once. A clear, isolated gap supports a candidate value of \eqn{k}.
#' A flat spectrum does not strongly support any single value.
#'
#' @param data Numeric matrix or data.frame of features.
#' @param k_neighbors Neighbourhood size for the Stage 1 graph (default 15),
#'   matching the argument of the same name in \code{\link{spectral_mpdp}}.
#' @param k_max Largest number of clusters to consider (default 10).
#' @param engine Stage 1 computation, as in \code{\link{spectral_mpdp}}.
#' @param mutual Logical. Use \code{TRUE} (default) for the mutual k-NN rule,
#'   \code{FALSE} for the union rule.
#'
#' @return An object of class \code{"smpdp_k"}: a list with \code{k} (the
#'   suggested number of clusters), \code{eigenvalues} (the leading spectrum),
#'   \code{gaps} (the drop after each eigenvalue) and \code{k_max}. Has
#'   \code{print} and \code{plot} methods.
#'
#' @examples
#' data(ceramic)
#' X <- ceramic[, setdiff(names(ceramic), "class")]
#' sk <- suggest_k(X, k_neighbors = 41)
#' sk
#' plot(sk)
#' @seealso \code{\link{spectral_mpdp}}, \code{\link{cluster_stability}}
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
suggest_k <- function(data, k_neighbors = 15, k_max = 10, mutual = TRUE,
                      engine = c("auto", "dense", "sparse")) {

  data_mat <- as.matrix(data)
  if (any(is.na(data_mat)))
    stop("NA values found in the input data. Remove or impute them first.")
  n <- nrow(data_mat)
  if (k_neighbors >= n)
    stop("'k_neighbors' must be smaller than the number of observations")
  k_max <- max(2L, min(as.integer(k_max), n - 1L))

  uf <- .unfold(data_mat, k_max, k_neighbors, mutual = mutual,
               engine = engine[1L], n_eigen = k_max + 1L)
  # Stage 1 selects eigenvectors by DECREASING ABSOLUTE eigenvalue, so the gap
  # must be read on that same scale. Signed differences would report a
  # negative "gap" wherever the signed spectrum turns back upwards.
  ev <- abs(uf$eigenvalues)

  m   <- min(length(ev) - 1L, k_max)
  top <- ev[seq_len(m + 1L)]
  gaps <- -diff(top)                       # drop between eigenvalue i and i+1
  khat <- if (length(gaps)) which.max(gaps) else 1L

  out <- list(k = as.integer(khat), eigenvalues = top, gaps = gaps,
              k_max = k_max, k_neighbors = k_neighbors, mutual = mutual)
  class(out) <- "smpdp_k"
  out
}


#' @export
print.smpdp_k <- function(x, ...) {
  cat(sprintf("Eigen-gap suggestion  |  k_neighbors = %d (%s k-NN)\n",
              x$k_neighbors, if (isTRUE(x$mutual)) "mutual" else "union"))
  cat(sprintf("Largest gap follows eigenvalue %d, so the spectrum suggests k = %d.\n",
              x$k, x$k))
  gt <- utils::head(round(x$gaps, 4), 10)
  cat("Gaps after eigenvalue 1, 2, ...:", paste(gt, collapse = ", "), "\n")
  invisible(x)
}


#' @export
plot.smpdp_k <- function(x, ...) {
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(4.6, 4.6, 3.4, 1.4), las = 1)
  on.exit(graphics::par(op))
  idx <- seq_along(x$eigenvalues)
  graphics::plot(idx, x$eigenvalues, type = "b", pch = 19, col = "#14427a",
                 lwd = 2, xlab = "eigenvalue index", ylab = "|eigenvalue|",
                 main = "Eigenvalue spectrum of the normalised Laplacian",
                 xaxt = "n", ...)
  graphics::axis(1, at = idx)
  graphics::rect(x$k, graphics::par("usr")[3], x$k + 1, graphics::par("usr")[4],
                 col = grDevices::adjustcolor("#E69F00", 0.18), border = NA)
  graphics::points(idx, x$eigenvalues, pch = 19, col = "#14427a")
  graphics::mtext(sprintf("largest gap after eigenvalue %d  ->  suggested k = %d",
                          x$k, x$k), side = 3, line = 0.2, cex = 0.85,
                  col = "grey30")
  invisible(x)
}


# Jaccard overlap of two index sets.
.jaccard <- function(a, b) {
  u <- length(union(a, b))
  if (u == 0L) return(NA_real_)
  length(intersect(a, b)) / u
}


#' Bootstrap stability of S-MPDP clusters
#'
#' Resamples the observations with replacement, re-runs the whole S-MPDP
#' pipeline on each resample, and measures how well each of the original
#' clusters reappears. For every original cluster the score is its best Jaccard
#' overlap with any cluster found in the resample, so a cluster that dissolves
#' or merges scores low. This is the Jaccard bootstrap used to validate
#' clusterings in the style of \code{fpc::clusterboot}.
#'
#' A common reading of the per-cluster mean: above 0.85 highly stable,
#' 0.75--0.85 stable, 0.60--0.75 doubtful, below 0.60 unstable (treat such a
#' cluster as an artefact of the sample rather than a finding).
#'
#' Each resample is a complete run of both stages, so cost scales with
#' \code{B} times the cost of one \code{\link{spectral_mpdp}} call.
#'
#' @param data Numeric matrix or data.frame of features.
#' @param h Number of clusters.
#' @param k_neighbors Neighbourhood size for Stage 1 (default 15).
#' @param B Number of bootstrap resamples (default 25).
#' @param mutual Logical. Graph rule used by \code{\link{spectral_mpdp}}.
#' @param seed Optional seed so the resampling is reproducible.
#' @param progress Optional callback used by interactive front ends. When
#'   supplied, it is called after the reference fit and after every bootstrap
#'   resample as \code{progress(completed, total, detail)}. The default
#'   \code{NULL} keeps console use unchanged.
#'
#' @return An object of class \code{"smpdp_stability"}: a list with
#'   \code{jaccard} (an \code{h} by \code{B} matrix of best overlaps),
#'   \code{stability} (the per-cluster mean), \code{overall} (the mean over
#'   clusters), \code{B} and \code{h}. Has \code{print} and \code{plot} methods.
#'
#' @examples
#' \donttest{
#' data(ceramic)
#' X <- ceramic[, setdiff(names(ceramic), "class")]
#' cs <- cluster_stability(X, h = 2, k_neighbors = 41, B = 20, seed = 12345)
#' cs
#' plot(cs)
#' }
#' @seealso \code{\link{spectral_mpdp}}, \code{\link{suggest_k}}
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
cluster_stability <- function(data, h, k_neighbors = 15, B = 25,
                              mutual = TRUE, seed = NULL, progress = NULL) {

  X <- as.data.frame(data)
  n <- nrow(X)
  h <- as.integer(h); B <- as.integer(B)
  if (h < 2L) stop("'h' must be at least 2")
  if (B < 2L) stop("'B' must be at least 2")
  if (!is.null(progress) && !is.function(progress))
    stop("'progress' must be NULL or a function")
  if (k_neighbors >= n)
    stop("'k_neighbors' must be smaller than the number of observations")
  if (!is.null(seed)) set.seed(seed)

  # reference clustering on the full sample
  ref <- spectral_mpdp(X, h = h, k_neighbors = k_neighbors,
                       mutual = mutual)$cluster_results$cluster
  if (!is.null(progress)) progress(1L, B + 1L, "reference clustering")
  ref_sets <- lapply(seq_len(h), function(i) which(ref == i))

  J <- matrix(NA_real_, nrow = h, ncol = B,
              dimnames = list(paste0("cluster", seq_len(h)), NULL))

  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    uidx <- sort(unique(idx))
    # a resample must still support the neighbourhood size and the cluster count
    if (length(uidx) <= k_neighbors + 1L || length(uidx) < h) {
      if (!is.null(progress))
        progress(b + 1L, B + 1L, sprintf("resample %d of %d (skipped)", b, B))
      next
    }

    # a resample holds fewer distinct points than the full sample, so it can
    # fragment where the original did not. That gives a low Jaccard score for
    # the affected cluster, which is the signal we want, so the per-resample
    # connectivity warning is suppressed
    pb <- tryCatch(
      suppressWarnings(
        spectral_mpdp(X[uidx, , drop = FALSE], h = h, k_neighbors = k_neighbors,
                      mutual = mutual)$cluster_results$cluster),
      error = function(e) NULL)
    if (is.null(pb)) {
      if (!is.null(progress))
        progress(b + 1L, B + 1L, sprintf("resample %d of %d (failed)", b, B))
      next
    }

    # resample clusters expressed as sets of ORIGINAL row indices
    boot_sets <- lapply(sort(unique(pb)), function(l) uidx[pb == l])

    for (i in seq_len(h)) {
      a <- intersect(ref_sets[[i]], uidx)     # the reference cluster, as seen
      if (length(a) == 0L) next               # in this resample
      J[i, b] <- max(vapply(boot_sets, function(s) .jaccard(a, s), numeric(1)))
    }
    if (!is.null(progress))
      progress(b + 1L, B + 1L, sprintf("resample %d of %d", b, B))
  }

  stab <- apply(J, 1, mean, na.rm = TRUE)
  stab[!is.finite(stab)] <- NA_real_
  out <- list(jaccard = J, stability = as.numeric(stab),
              overall = mean(stab, na.rm = TRUE),
              B = B, h = h, k_neighbors = k_neighbors, mutual = mutual)
  class(out) <- "smpdp_stability"
  out
}


# verbal grade for a Jaccard mean, shared by print and plot
.stability_grade <- function(v) {
  if (is.na(v)) return("not available")
  if (v >= 0.85) "highly stable" else if (v >= 0.75) "stable" else
    if (v >= 0.60) "doubtful" else "unstable"
}


#' @export
print.smpdp_stability <- function(x, ...) {
  cat(sprintf("Bootstrap cluster stability  |  h = %d  |  B = %d resamples\n",
              x$h, x$B))
  cat(sprintf("Overall mean Jaccard: %.3f (%s)\n",
              x$overall, .stability_grade(x$overall)))
  tab <- data.frame(cluster = seq_len(x$h),
                    jaccard = round(x$stability, 3),
                    grade   = vapply(x$stability, .stability_grade, character(1)),
                    stringsAsFactors = FALSE)
  print(tab, row.names = FALSE)
  cat("Guide: >0.85 highly stable, 0.75-0.85 stable, 0.60-0.75 doubtful, <0.60 unstable.\n")
  invisible(x)
}


#' @export
plot.smpdp_stability <- function(x, col = NULL, ...) {
  if (is.null(col)) col <- clusta_palette(x$h)
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(4.6, 4.6, 3.4, 1.4), las = 1)
  on.exit(graphics::par(op))
  vals <- split(as.numeric(x$jaccard), rep(seq_len(x$h), times = ncol(x$jaccard)))
  graphics::boxplot(vals, col = grDevices::adjustcolor(col, 0.55), border = "grey25",
                    ylim = c(0, 1), names = seq_len(x$h),
                    xlab = "cluster", ylab = "Jaccard overlap with resampled clusters",
                    main = sprintf("Bootstrap cluster stability (B = %d)", x$B), ...)
  graphics::abline(h = c(0.60, 0.85), lty = 2, col = "grey60")
  graphics::points(seq_len(x$h), x$stability, pch = 18, cex = 1.6, col = "#0b2545")
  graphics::mtext("diamonds = mean Jaccard; dashed lines at 0.60 and 0.85",
                  side = 3, line = 0.2, cex = 0.85, col = "grey30")
  invisible(x)
}
###############################################################################
