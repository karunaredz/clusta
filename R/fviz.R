# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# fviz.R  -  publication-quality ggplot2 figures (factoextra-style naming).
# Returns a ggplot object. This needs the suggested ggplot2 package.
# =============================================================================

## silence R CMD check notes for bare aes() names used with ggplot2 NSE
utils::globalVariables(c("X1", "X2", "cluster", "xx", "yy", "sil_width",
                         "pos", "value", "dens"))

#' Publication-quality visualisation of an clusta clustering (ggplot2)
#'
#' \code{type = "clusters"} draws the clusters: a shaded density along the axis
#' for one-variable/projection results, or a coloured scatter (with the
#' separating line for \code{exact2d}) for two or more variables. \code{type =
#' "silhouette"} draws the silhouette bar plot. Returns a \code{ggplot} object.
#'
#' @param object An \code{"clusta"} object.
#' @param type \code{"clusters"} (default) or \code{"silhouette"}.
#' @param palette Optional cluster colours (default colour-blind-safe).
#' @param bins Histogram bins for the 1-D view (default 30).
#' @param base_size Base font size (default 13).
#' @return A \code{ggplot} object.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   X  <- rbind(matrix(rnorm(40, 0), 20, 2), matrix(rnorm(40, 5), 20, 2))
#'   cl <- clusta(X, k = 2, method = "exact2d")
#'   fviz_clusta(cl)
#' }
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
fviz_clusta <- function(object, type = c("clusters", "silhouette"),
                           palette = NULL, bins = 30, base_size = 13) {
  if (!inherits(object, "clusta")) stop("'object' must be an 'clusta'")
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("fviz_clusta() needs 'ggplot2'. Use plot() for base graphics.")
  type <- match.arg(type)
  k    <- object$k
  cols <- if (is.null(palette)) clusta_palette(k) else rep(palette, length.out = k)

  theme_opti <- ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "top",
                   legend.title = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold"))

  # ---- silhouette -----------------------------------------------------------
  if (type == "silhouette") {
    sil <- object$silinfo
    if (is.null(sil)) stop("silhouette undefined for k < 2")
    w <- sil$widths
    w <- w[order(w$cluster, -w$sil_width), ]
    w$pos <- seq_len(nrow(w)); w$cluster <- factor(w$cluster)
    return(
      ggplot2::ggplot(w, ggplot2::aes(pos, sil_width, fill = cluster)) +
        ggplot2::geom_col(width = 1) +
        ggplot2::geom_hline(yintercept = sil$avg.width, linetype = 2) +
        ggplot2::scale_fill_manual(values = cols) +
        ggplot2::coord_flip() +
        ggplot2::labs(title = "Silhouette", x = NULL,
                      y = "silhouette width  s(i)",
                      subtitle = sprintf("avg width = %.3f", sil$avg.width)) +
        theme_opti + ggplot2::theme(axis.text.y = ggplot2::element_blank())
    )
  }

  gaptxt <- if (!is.null(object$gap_pct)) {
    if (object$gap_pct < 1e-6) "   gap = 0% (global)"
    else sprintf("   gap <= %.1f%%", object$gap_pct)
  } else ""
  cap <- sprintf("within-SS = %.2f   between/total = %.1f%%   BIC = %.1f%s",
                 object$tot.withinss, 100 * object$betweenss / object$totss,
                 object$bic, gaptxt)

  # ---- 1-D density view (wcss / projection / single variable) ---------------
  if (!is.null(object$scores) || object$p == 1L) {
    vals  <- object$scores %||% object$data[, 1]
    edges <- object$boundaries
    if (is.null(edges)) {
      cs <- sort(object$centers[, 1])
      edges <- c(min(vals), if (k >= 2) (cs[-k] + cs[-1]) / 2 else NULL, max(vals))
    }
    df <- data.frame(value = vals, cluster = factor(object$cluster))
    dd <- stats::density(vals)
    reg <- pmin(pmax(findInterval(dd$x, edges[-c(1, length(edges))]) + 1L, 1L), k)
    dens_df <- data.frame(xx = dd$x, dens = dd$y, cluster = factor(reg))
    p <- ggplot2::ggplot() +
      ggplot2::geom_histogram(data = df,
        ggplot2::aes(value, ggplot2::after_stat(density), fill = cluster),
        bins = bins, colour = "white", alpha = 0.5) +
      ggplot2::geom_area(data = dens_df,
        ggplot2::aes(xx, dens, fill = cluster), alpha = 0.3) +
      ggplot2::geom_line(data = dens_df, ggplot2::aes(xx, dens),
                         colour = "grey20", linewidth = 0.7) +
      ggplot2::geom_vline(xintercept = if (k >= 2) edges[2:k] else numeric(0),
                          linetype = 2, colour = "grey35") +
      ggplot2::geom_rug(data = df, ggplot2::aes(value, colour = cluster),
                        alpha = 0.5) +
      ggplot2::scale_fill_manual(values = cols) +
      ggplot2::scale_colour_manual(values = cols, guide = "none") +
      ggplot2::labs(title = sprintf("clusta (%s): %d clusters",
                                    object$method, k),
                    x = object$axis_label %||% "value", y = "density",
                    caption = cap) +
      theme_opti
    return(p)
  }

  # ---- 2-D scatter (first two variables, or PC1/PC2 when p > 2) -------------
  if (object$p == 2L) {
    P <- as.data.frame(object$data); names(P) <- c("X1", "X2")
    cen <- as.data.frame(object$centers); names(cen) <- c("X1", "X2")
    axlab <- colnames(object$data) %||% c("V1", "V2")
  } else {
    pr <- stats::prcomp(object$data, center = TRUE, scale. = FALSE)
    P <- as.data.frame(pr$x[, 1:2]); names(P) <- c("X1", "X2")
    cc <- object$centers; colnames(cc) <- colnames(object$data)  # predict needs names
    cen <- as.data.frame(stats::predict(pr, cc)[, 1:2]); names(cen) <- c("X1", "X2")
    axlab <- c("PC1", "PC2")
  }
  P$cluster <- factor(object$cluster)
  p <- ggplot2::ggplot(P, ggplot2::aes(X1, X2, colour = cluster)) +
    ggplot2::geom_point(alpha = 0.8, size = 1.8)

  # separating line(s): exact2d (one) or sweep (k-1 parallel), 2-D space only
  if (object$method %in% c("exact2d", "sweep") && object$p == 2L && !is.null(object$line)) {
    u <- object$line$normal
    for (c0 in c(object$line$offset, object$line$offsets)) {
      if (abs(u[2]) > 1e-9)
        p <- p + ggplot2::geom_abline(slope = -u[1] / u[2], intercept = c0 / u[2],
                                      linetype = 2, colour = "grey25")
      else
        p <- p + ggplot2::geom_vline(xintercept = c0 / u[1], linetype = 2,
                                     colour = "grey25")
    }
  }

  p +
    ggplot2::geom_point(data = cen, ggplot2::aes(X1, X2), inherit.aes = FALSE,
                        shape = 21, fill = cols, colour = "black", size = 3.5) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::labs(title = sprintf("clusta (%s): %d clusters",
                                  object$method, k),
                  x = axlab[1], y = axlab[2], caption = cap) +
    theme_opti
}
###############################################################################
