# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# plot_smpdp.R
# The six standard figures for an S-MPDP result, in base graphics (plot) and in
# ggplot2 (autoplot). Keeping them in the package rather than in a separate
# Shiny app means the app is a thin front end: every figure a user sees on
# screen can be reproduced from the console with a single call, and both come
# from the same code.
# =============================================================================


## silence R CMD check notes for bare aes() names used with ggplot2 NSE
utils::globalVariables(c("A", "B", "conf", "signal", "idx", "value",
                         "i", "j", "w", "feature", "z"))

# ---- shared helpers ---------------------------------------------------------

# Two coordinates to draw a cluster map in: the features themselves when there
# are exactly two, otherwise the first two principal components.
.smpdp_coords <- function(x) {
  st <- attr(x, "settings")
  cr <- x$cluster_results
  featnames <- setdiff(names(cr), c("score", "cluster", "confidence"))
  X <- as.matrix(cr[, featnames, drop = FALSE])
  if (ncol(X) == 2L) {
    list(A = X[, 1], B = X[, 2], ax = featnames[1], bx = featnames[2])
  } else {
    pr <- stats::prcomp(X, center = TRUE, scale. = FALSE)
    ve <- 100 * pr$sdev^2 / sum(pr$sdev^2)
    list(A = pr$x[, 1], B = pr$x[, 2],
         ax = sprintf("PC1 (%.1f%%)", ve[1]),
         bx = sprintf("PC2 (%.1f%%)", ve[2]))
  }
}

# Standardised feature means per cluster, rows ordered by how strongly each
# feature separates the clusters (eta-squared).
.smpdp_profile <- function(x) {
  cr <- x$cluster_results
  featnames <- setdiff(names(cr), c("score", "cluster", "confidence"))
  X <- as.matrix(cr[, featnames, drop = FALSE])
  g <- factor(cr$cluster)
  Z <- scale(X); Z[!is.finite(Z)] <- 0
  prof <- t(vapply(featnames, function(v) tapply(Z[, v], g, mean),
                   numeric(nlevels(g))))
  rownames(prof) <- featnames; colnames(prof) <- levels(g)
  eta2 <- apply(X, 2, function(v) {
    grand <- mean(v)
    ssb <- sum(tapply(v, g, function(z) length(z) * (mean(z) - grand)^2))
    sst <- sum((v - grand)^2)
    if (sst <= 0) 0 else ssb / sst
  })
  list(prof = prof[order(eta2), , drop = FALSE], eta2 = eta2)
}

# Leading eigenvalues and the largest gap between consecutive values.
.smpdp_eigen <- function(x, max_show = 15L) {
  # absolute values: Stage 1 ranks eigenvectors by |eigenvalue|, so the gap
  # heuristic is read on the same monotone-decreasing scale.
  ev <- abs(attr(x, "eigenvalues"))
  m  <- min(length(ev) - 1L, max_show)
  top <- ev[seq_len(m + 1L)]
  gaps <- -diff(top)
  list(top = top, gaps = gaps, gpos = which.max(gaps))
}


#' Standard figures for an S-MPDP clustering
#'
#' Draws one of the six views of a \code{"smpdp"} object returned by
#' \code{\link{spectral_mpdp}}. \code{plot()} uses base graphics and needs no
#' extra package. \code{autoplot()} returns the same figure as a \pkg{ggplot2}
#' object you can theme or save.
#'
#' \describe{
#'   \item{\code{"clusters"}}{The cluster map: the two features, or the first
#'     two principal components when there are more, coloured by cluster.}
#'   \item{\code{"signal"}}{The 1-D spectral signal with the optimum boundaries
#'     placed by the Stage 2 dynamic program.}
#'   \item{\code{"confidence"}}{The cluster map again, with each point faded and
#'     shrunk in proportion to how close it sits to a boundary. Pale points are
#'     the ones that would switch first if the settings changed.}
#'   \item{\code{"eigengap"}}{The normalised-Laplacian spectrum with the largest
#'     gap marked. This is a spectral guide to the number of clusters.}
#'   \item{\code{"similarity"}}{The Stage 1 affinity matrix with rows and
#'     columns ordered by cluster. Clear diagonal blocks support separation in
#'     the graph.}
#'   \item{\code{"profile"}}{Standardised feature means for each cluster.}
#' }
#'
#' @param x,object An object of class \code{"smpdp"}.
#' @param which One of \code{"clusters"}, \code{"signal"}, \code{"confidence"},
#'   \code{"eigengap"}, \code{"similarity"}, \code{"profile"}.
#' @param col,palette Optional cluster colours (default colour-blind-safe
#'   Okabe-Ito).
#' @param max_show Largest number of eigenvalues to draw for
#'   \code{which = "eigengap"} (default 15).
#' @param max_points Similarity matrices larger than this are thinned for
#'   display (default 600). The block structure is unchanged.
#' @param ... Passed to the underlying plotting call.
#'
#' @return \code{plot} returns \code{x} invisibly. \code{autoplot} returns a
#'   \code{ggplot} object.
#'
#' @examples
#' data(ceramic)
#' res <- spectral_mpdp(ceramic[, setdiff(names(ceramic), "class")],
#'                      h = 2, k_neighbors = 41)
#' plot(res, "clusters")
#' plot(res, "signal")
#' plot(res, "eigengap")
#' @name plot.smpdp
#' @seealso \code{\link{spectral_mpdp}}
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
plot.smpdp <- function(x, which = c("clusters", "signal", "confidence",
                                    "eigengap", "similarity", "profile"),
                       col = NULL, max_show = 15L, max_points = 600L, ...) {

  which <- match.arg(which)
  cr <- x$cluster_results
  k  <- length(unique(cr$cluster))
  if (is.null(col)) col <- clusta_palette(k)
  col <- rep(col, length.out = k)
  lab <- as.integer(factor(cr$cluster))

  if (which %in% c("clusters", "confidence")) {
    co <- .smpdp_coords(x)
    # save only what we change, so a caller's par(mfrow=) survives
    op <- graphics::par(mar = c(4.6, 4.6, 3.6, 1.4), las = 1)
    on.exit(graphics::par(op))
    if (which == "clusters") {
      graphics::plot(co$A, co$B, pch = 19, cex = 0.9,
                     col = grDevices::adjustcolor(col[lab], 0.85),
                     xlab = co$ax, ylab = co$bx,
                     main = sprintf("S-MPDP clusters (h = %d)", k), ...)
    } else {
      cf <- cr$confidence
      pcol <- vapply(seq_along(cf), function(i)
        grDevices::adjustcolor(col[lab[i]], 0.18 + 0.77 * cf[i]), character(1))
      graphics::plot(co$A, co$B, pch = 19, cex = 0.5 + 1.1 * cf, col = pcol,
                     xlab = co$ax, ylab = co$bx,
                     main = "Assignment confidence", ...)
      graphics::mtext("faded, smaller points sit near a cluster boundary",
                      side = 3, line = 0.2, cex = 0.85, col = "grey30")
    }
    graphics::legend("topright", bty = "n", pch = 19, col = col,
                     legend = sprintf("cluster %d (n=%d)", seq_len(k),
                                      as.integer(table(lab))))
    return(invisible(x))
  }

  if (which == "signal") {
    sig <- attr(x, "signal"); bnd <- attr(x, "boundaries")
    # save only what we change, so a caller's par(mfrow=) survives
    op <- graphics::par(mar = c(4.6, 4.6, 3.6, 1.4), las = 1)
    on.exit(graphics::par(op))
    br <- graphics::hist(sig, breaks = 40, plot = FALSE)$breaks
    graphics::plot.new()
    hs <- lapply(seq_len(k), function(i) graphics::hist(sig[lab == i], breaks = br, plot = FALSE))
    ymax <- max(vapply(hs, function(z) max(z$counts), numeric(1))) * 1.1
    graphics::plot.window(range(br), c(0, ymax))
    for (i in seq_len(k))
      graphics::rect(hs[[i]]$breaks[-length(hs[[i]]$breaks)], 0,
                     hs[[i]]$breaks[-1], hs[[i]]$counts,
                     col = grDevices::adjustcolor(col[i], 0.85), border = "white")
    if (length(bnd)) graphics::abline(v = bnd, lty = 2, lwd = 2, col = "#0b2545")
    graphics::axis(1); graphics::axis(2)
    graphics::title(main = "Spectral 1-D signal", xlab = "1-D signal (0-100)",
                    ylab = "count")
    graphics::mtext("dashed lines = optimum cluster boundaries", side = 3,
                    line = 0.2, cex = 0.85, col = "grey30")
    graphics::legend("topright", bty = "n", fill = col, border = NA,
                     legend = sprintf("cluster %d", seq_len(k)))
    return(invisible(x))
  }

  if (which == "eigengap") {
    ei <- .smpdp_eigen(x, max_show)
    idx <- seq_along(ei$top)
    # save only what we change, so a caller's par(mfrow=) survives
    op <- graphics::par(mar = c(4.6, 4.6, 3.6, 1.4), las = 1)
    on.exit(graphics::par(op))
    graphics::plot(idx, ei$top, type = "b", pch = 19, lwd = 2, col = "#14427a",
                   xlab = "eigenvalue index", ylab = "|eigenvalue|", xaxt = "n",
                   main = "Eigenvalue spectrum of the normalised Laplacian", ...)
    graphics::axis(1, at = idx)
    graphics::rect(ei$gpos, graphics::par("usr")[3], ei$gpos + 1,
                   graphics::par("usr")[4],
                   col = grDevices::adjustcolor("#E69F00", 0.18), border = NA)
    graphics::points(idx, ei$top, type = "b", pch = 19, lwd = 2, col = "#14427a")
    graphics::abline(v = attr(x, "settings")$h, lty = 2, col = "#0f9d69", lwd = 2)
    graphics::mtext(sprintf("largest gap after eigenvalue %d (suggests k = %d); dashed green = the h you used",
                            ei$gpos, ei$gpos),
                    side = 3, line = 0.2, cex = 0.85, col = "grey30")
    return(invisible(x))
  }

  if (which == "similarity") {
    A <- attr(x, "affinity")
    ord <- order(cr$cluster, attr(x, "signal"))
    A <- A[ord, ord]; l2 <- lab[ord]
    n <- nrow(A)
    if (n > max_points) {
      sel <- round(seq(1, n, length.out = max_points))
      A <- A[sel, sel]; l2 <- l2[sel]; n <- length(sel)
    }
    A <- as.matrix(A)
    diag(A) <- max(A, na.rm = TRUE)
    # save only what we change, so a caller's par(mfrow=) survives
    op <- graphics::par(mar = c(4.6, 4.6, 3.6, 1.4), las = 1)
    on.exit(graphics::par(op))
    pal <- grDevices::colorRampPalette(c("#ffffff", "#14427a"))(64)
    graphics::image(seq_len(n), seq_len(n), A[, rev(seq_len(n))], col = pal,
                    axes = FALSE, xlab = "observations (ordered by cluster)",
                    ylab = "observations (ordered by cluster)",
                    main = "Similarity matrix (ordered by cluster)")
    brk <- cumsum(rle(l2)$lengths); brk <- brk[-length(brk)] + 0.5
    if (length(brk)) {
      graphics::abline(v = brk, col = "#0b2545", lwd = 0.8)
      graphics::abline(h = n - brk + 0.5, col = "#0b2545", lwd = 0.8)
    }
    graphics::box(col = "grey70")
    graphics::mtext("bright blocks on the diagonal mean the clusters are well separated",
                    side = 3, line = 0.2, cex = 0.85, col = "grey30")
    return(invisible(x))
  }

  # which == "profile"
  pf <- .smpdp_profile(x); P <- pf$prof
  lim <- max(abs(P), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(4.6, max(6, 0.6 * max(nchar(rownames(P)))), 3.6, 1.4), las = 1)
  on.exit(graphics::par(op))
  pal <- grDevices::colorRampPalette(c("#B2182B", "#f7f7f7", "#14427a"))(64)
  graphics::image(seq_len(ncol(P)), seq_len(nrow(P)), t(P), col = pal,
                  zlim = c(-lim, lim), axes = FALSE, xlab = "cluster", ylab = "",
                  main = "Cluster profiles")
  graphics::axis(1, at = seq_len(ncol(P)), labels = colnames(P))
  graphics::axis(2, at = seq_len(nrow(P)), labels = rownames(P), cex.axis = 0.8)
  for (i in seq_len(ncol(P))) for (j in seq_len(nrow(P)))
    graphics::text(i, j, sprintf("%+.2f", P[j, i]), cex = 0.75, font = 2,
                   col = if (abs(P[j, i]) > lim * 0.6) "white" else "#0b2545")
  graphics::box(col = "grey70")
  graphics::mtext("standardised mean of each feature per cluster (blue high, red low)",
                  side = 3, line = 0.2, cex = 0.85, col = "grey30")
  invisible(x)
}


# -----------------------------------------------------------------------------
# ggplot2 version. Registered as a method for ggplot2::autoplot in .onLoad, so
# ggplot2 stays in Suggests: the package installs and works without it.
# -----------------------------------------------------------------------------

#' @rdname plot.smpdp
#' @export
autoplot.smpdp <- function(object, which = c("clusters", "signal", "confidence",
                                             "eigengap", "similarity", "profile"),
                           palette = NULL, max_show = 15L, max_points = 600L, ...) {

  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("autoplot() needs 'ggplot2'; use plot() for base graphics.")
  which <- match.arg(which)
  gg <- asNamespace("ggplot2")
  cr <- object$cluster_results
  clus <- factor(cr$cluster)
  k <- nlevels(clus)
  cols <- if (is.null(palette)) clusta_palette(k) else rep(palette, length.out = k)

  thm <- gg$theme_minimal(base_size = 13) +
    gg$theme(plot.title = gg$element_text(face = "bold"),
             panel.grid.minor = gg$element_blank(),
             legend.position = "bottom")

  if (which %in% c("clusters", "confidence")) {
    co <- .smpdp_coords(object)
    df <- data.frame(A = co$A, B = co$B, cluster = clus, conf = cr$confidence)
    p <- gg$ggplot(df, gg$aes(A, B, colour = cluster))
    p <- if (which == "clusters")
      p + gg$geom_point(size = 2, alpha = 0.85) +
        gg$labs(title = sprintf("S-MPDP clusters (h = %d)", k))
    else
      p + gg$geom_point(gg$aes(alpha = conf, size = conf)) +
        gg$scale_alpha(range = c(0.18, 0.95), guide = "none") +
        gg$scale_size(range = c(1.1, 3.2), guide = "none") +
        gg$labs(title = "Assignment confidence",
                subtitle = "faded, smaller points sit near a cluster boundary")
    return(p + gg$scale_colour_manual(values = cols) +
             gg$labs(x = co$ax, y = co$bx, colour = "Cluster") +
             gg$coord_equal() + thm)
  }

  if (which == "signal") {
    df <- data.frame(signal = attr(object, "signal"), cluster = clus)
    return(gg$ggplot(df, gg$aes(signal, fill = cluster)) +
             gg$geom_histogram(bins = 40, colour = "white", alpha = 0.9) +
             gg$geom_vline(xintercept = attr(object, "boundaries"),
                           linetype = "dashed", colour = "#0b2545") +
             gg$scale_fill_manual(values = cols) +
             gg$labs(title = "Spectral 1-D signal",
                     subtitle = "dashed lines = optimum cluster boundaries",
                     x = "1-D signal (0-100)", y = "count", fill = "Cluster") + thm)
  }

  if (which == "eigengap") {
    ei <- .smpdp_eigen(object, max_show)
    df <- data.frame(idx = seq_along(ei$top), value = ei$top)
    return(gg$ggplot(df, gg$aes(idx, value)) +
             gg$annotate("rect", xmin = ei$gpos, xmax = ei$gpos + 1,
                         ymin = -Inf, ymax = Inf, fill = "#E69F00", alpha = 0.16) +
             gg$geom_line(colour = "#14427a", linewidth = 0.9) +
             gg$geom_point(colour = "#14427a", size = 2.8) +
             gg$geom_vline(xintercept = attr(object, "settings")$h,
                           linetype = "dashed", colour = "#0f9d69") +
             gg$scale_x_continuous(breaks = df$idx) +
             gg$labs(title = "Eigenvalue spectrum of the normalised Laplacian",
                     subtitle = sprintf("largest gap after eigenvalue %d (suggests k = %d)", ei$gpos, ei$gpos),
                     x = "eigenvalue index", y = "|eigenvalue|") + thm)
  }

  if (which == "similarity") {
    A <- attr(object, "affinity")
    ord <- order(cr$cluster, attr(object, "signal"))
    A <- A[ord, ord]; l2 <- as.integer(clus)[ord]; n <- nrow(A)
    if (n > max_points) {
      sel <- round(seq(1, n, length.out = max_points))
      A <- A[sel, sel]; l2 <- l2[sel]; n <- length(sel)
    }
    A <- as.matrix(A)
    diag(A) <- max(A, na.rm = TRUE)
    df <- expand.grid(i = seq_len(n), j = seq_len(n)); df$w <- as.vector(A)
    brk <- cumsum(rle(l2)$lengths); brk <- brk[-length(brk)] + 0.5
    p <- gg$ggplot(df, gg$aes(i, j, fill = w)) + gg$geom_raster()
    if (length(brk)) p <- p +
      gg$geom_vline(xintercept = brk, colour = "#0b2545", linewidth = 0.4) +
      gg$geom_hline(yintercept = brk, colour = "#0b2545", linewidth = 0.4)
    return(p + gg$scale_fill_gradient(low = "#ffffff", high = "#14427a", name = "similarity") +
             gg$scale_y_reverse(expand = c(0, 0)) +
             gg$scale_x_continuous(expand = c(0, 0)) + gg$coord_equal() +
             gg$labs(title = "Similarity matrix (ordered by cluster)",
                     subtitle = "bright blocks on the diagonal mean the clusters are well separated",
                     x = "observations (ordered by cluster)",
                     y = "observations (ordered by cluster)") +
             thm + gg$theme(axis.text = gg$element_blank(),
                            axis.ticks = gg$element_blank(),
                            panel.grid = gg$element_blank()))
  }

  # which == "profile"
  P <- .smpdp_profile(object)$prof
  lim <- max(abs(P), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  long <- expand.grid(feature = rownames(P), cluster = colnames(P),
                      stringsAsFactors = FALSE)
  long$z <- as.vector(P)
  long$feature <- factor(long$feature, levels = rownames(P))
  long$cluster <- factor(long$cluster, levels = colnames(P))
  gg$ggplot(long, gg$aes(cluster, feature, fill = z)) +
    gg$geom_tile(colour = "white", linewidth = 0.6) +
    gg$geom_text(gg$aes(label = sprintf("%+.2f", z),
                        colour = ifelse(abs(z) > lim * 0.6, "#ffffff", "#0b2545")),
                 size = 3.4, fontface = "bold") +
    gg$scale_colour_identity() +
    gg$scale_fill_gradient2(low = "#B2182B", mid = "#f7f7f7", high = "#14427a",
                            midpoint = 0, limits = c(-lim, lim), name = "z-score") +
    gg$labs(title = "Cluster profiles",
            subtitle = "standardised mean of each feature per cluster (blue high, red low)",
            x = "cluster", y = NULL) +
    thm + gg$theme(panel.grid = gg$element_blank())
}
###############################################################################
