# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# plot_base.R  -  dependency-free (base graphics) plotting for "clusta".
#   - one variable / projection  -> shaded density figure along the axis
#   - two+ variables             -> scatter coloured by cluster (PC1/PC2 if p>2)
#   - exact2d                    -> the separating line is drawn
#   - which = "silhouette"       -> silhouette bar plot
# =============================================================================

#' Plot an clusta clustering (base graphics)
#'
#' @param x An \code{"clusta"} object.
#' @param which \code{"clusters"} (default) or \code{"silhouette"}.
#' @param col Optional cluster colours (default colour-blind-safe palette).
#' @param main,xlab,ylab Labels (sensible defaults chosen per method).
#' @param ... Passed to the underlying plotting call.
#' @return \code{x}, invisibly.
#' @export
plot.clusta <- function(x, which = c("clusters", "silhouette"),
                           col = NULL, main = NULL, xlab = NULL, ylab = NULL,
                           ...) {
  which <- match.arg(which)
  k <- x$k
  if (is.null(col)) col <- clusta_palette(k)
  col <- rep(col, length.out = k)

  if (which == "silhouette") return(.plot_sil_base(x, col))

  # ---- decide 1-D vs 2-D view -----------------------------------------------
  if (!is.null(x$scores)) {
    .plot_density_base(x, col, vals = x$scores, edges = x$boundaries,
                       main = main, xlab = xlab %||% (x$axis_label %||% "value"),
                       ...)
  } else if (x$p == 1L) {
    v <- x$data[, 1]
    ord <- order(x$centers[, 1])
    mids <- if (k >= 2L) (sort(x$centers[, 1])[-k] + sort(x$centers[, 1])[-1]) / 2 else numeric(0)
    edges <- c(min(v), mids, max(v))
    .plot_density_base(x, col, vals = v, edges = edges,
                       main = main, xlab = xlab %||% "value", ...)
  } else {
    .plot_scatter_base(x, col, main = main, xlab = xlab, ylab = ylab, ...)
  }
  invisible(x)
}


# ---- 1-D shaded density figure ----------------------------------------------
.plot_density_base <- function(x, col, vals, edges, main, xlab, ...) {
  k <- x$k
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(5.1, 4.6, 4.1, 1.6), las = 1)
  on.exit(graphics::par(op))
  if (is.null(main))
    main <- sprintf("clusta (%s): %d clusters", x$method, k)

  h <- graphics::hist(vals, breaks = "FD", plot = FALSE)
  d <- stats::density(vals)
  yhi <- max(h$density, d$y) * 1.15

  graphics::plot.new(); graphics::plot.window(range(h$breaks), c(0, yhi))
  for (i in seq_len(k))
    graphics::rect(edges[i], 0, edges[i + 1L], yhi,
                   col = grDevices::adjustcolor(col[i], 0.10), border = NA)
  # density curve shaded per cluster region
  for (i in seq_len(k)) {
    sel <- d$x >= edges[i] & d$x <= edges[i + 1L]
    if (sum(sel) > 1)
      graphics::polygon(c(edges[i], d$x[sel], edges[i + 1L]),
                        c(0, d$y[sel], 0),
                        col = grDevices::adjustcolor(col[i], 0.30), border = NA)
  }
  graphics::lines(d$x, d$y, col = "grey20", lwd = 2)
  if (k >= 2L) graphics::abline(v = edges[2:k], lty = 2, col = "grey35")
  graphics::points(vals, rep(-yhi * 0.02, length(vals)), pch = "|", cex = 0.6,
                   col = grDevices::adjustcolor(col[x$cluster], 0.7), xpd = NA)
  graphics::axis(1); graphics::axis(2)
  graphics::title(main = main, xlab = xlab, ylab = "density")
  graphics::mtext(.oc_caption(x), side = 1, line = 3.4, cex = 0.8, col = "grey30")
  graphics::legend("topright", bty = "n",
                   legend = sprintf("cluster %d (n=%d)", seq_len(k), x$size),
                   fill = grDevices::adjustcolor(col, 0.6), border = NA)
}


# ---- 2-D scatter (uses first two variables, or PC1/PC2 when p > 2) ----------
.plot_scatter_base <- function(x, col, main, xlab, ylab, ...) {
  k <- x$k
  if (x$p == 2L) {
    P <- x$data; ax <- colnames(x$data) %||% c("V1", "V2")
    cen <- x$centers
  } else {
    pr <- stats::prcomp(x$data, center = TRUE, scale. = FALSE)
    P  <- pr$x[, 1:2]; ax <- c("PC1", "PC2")
    cc <- x$centers; colnames(cc) <- colnames(x$data)   # predict.prcomp needs names
    cen <- predict(pr, cc)[, 1:2]
  }
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(5.1, 4.6, 4.1, 1.6), las = 1)
  on.exit(graphics::par(op))
  if (is.null(main)) main <- sprintf("clusta (%s): %d clusters", x$method, k)

  graphics::plot(P[, 1], P[, 2], col = grDevices::adjustcolor(col[x$cluster], 0.8),
                 pch = 19, cex = 0.8,
                 xlab = xlab %||% ax[1], ylab = ylab %||% ax[2], main = main, ...)
  # separating line(s) for exact2d (one) and sweep (k-1 parallel lines)
  if (x$method %in% c("exact2d", "sweep") && x$p == 2L && !is.null(x$line)) {
    u <- x$line$normal
    offs <- c(x$line$offset, x$line$offsets)   # scalar (exact2d) or vector (sweep)
    xr <- range(P[, 1])
    for (c0 in offs) {
      if (abs(u[2]) > 1e-9)
        graphics::lines(xr, (c0 - u[1] * xr) / u[2], lty = 2, lwd = 2, col = "grey25")
      else
        graphics::abline(v = c0 / u[1], lty = 2, lwd = 2, col = "grey25")
    }
  }
  graphics::points(cen[, 1], cen[, 2], pch = 21, bg = col, col = "black",
                   cex = 1.8, lwd = 1.5)
  graphics::legend("topright", bty = "n",
                   legend = sprintf("cluster %d (n=%d)", seq_len(k), x$size),
                   pch = 19, col = col)
  graphics::mtext(.oc_caption(x), side = 1, line = 3.4, cex = 0.8, col = "grey30")
}


# shared caption text: within-SS, between/total, BIC, and certified gap
.oc_caption <- function(x) {
  gaptxt <- if (!is.null(x$gap_pct)) {
    if (x$gap_pct < 1e-6) "   gap = 0% (global)"
    else sprintf("   gap <= %.1f%%", x$gap_pct)
  } else ""
  sprintf("within-SS = %.2f   between/total = %.1f%%   BIC = %.1f%s",
          x$tot.withinss, 100 * x$betweenss / x$totss, x$bic, gaptxt)
}


# ---- silhouette bar plot ----------------------------------------------------
.plot_sil_base <- function(x, col) {
  sil <- x$silinfo
  if (is.null(sil)) { message("silhouette undefined for k < 2"); return(invisible(x)) }
  w <- sil$widths
  ord <- order(w$cluster, -w$sil_width)
  w2 <- w[ord, ]
  # save only what we change, so a caller's par(mfrow=) survives
  op <- graphics::par(mar = c(5.1, 4.6, 4.1, 1.6), las = 1)
  on.exit(graphics::par(op))
  graphics::barplot(w2$sil_width, horiz = TRUE, border = NA,
                    col = clusta_palette(x$k)[w2$cluster],
                    xlim = c(min(0, min(w2$sil_width)), 1),
                    xlab = "silhouette width  s(i)",
                    main = sprintf("Silhouette (avg = %.2f)", sil$avg.width))
  graphics::abline(v = sil$avg.width, lty = 2, col = "grey25")
  invisible(x)
}
###############################################################################
