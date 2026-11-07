# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# elbow.R  -  choose k by scanning a range and plotting the diagnostics.
# Runs clusta() for each k and collects WCSS, BIC, silhouette and the
# certified optimality gap, then (optionally) draws a publication-style panel.
# =============================================================================

#' Scan a range of k and plot model-selection diagnostics
#'
#' Fits \code{clusta()} for every \code{k} in \code{k_range} and returns a
#' table of total within-cluster SS (for the elbow), BIC, average silhouette
#' width, and the certified optimality gap. With \code{plot = TRUE} it draws a
#' three-panel diagnostic figure.
#'
#' @param data,method,objective,... Passed to \code{\link{clusta}}.
#' @param k_range Integer vector of cluster counts to try (default \code{2:8}).
#' @param plot Logical. Draw the diagnostic panel (default TRUE).
#' @return A data frame (invisibly if plotting) with one row per \code{k}.
#' @examples
#' \dontrun{
#' x <- c(rnorm(80, 0), rnorm(80, 6), rnorm(80, 13))
#' clusta_elbow(x, k_range = 1:8)
#' }
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
clusta_elbow <- function(data, k_range = 2:8, method = NULL,
                            objective = "neyman", plot = TRUE, ...) {
  rows <- lapply(k_range, function(k) {
    cl <- tryCatch(clusta(data, k, method = method, objective = objective, ...),
                   error = function(e) NULL)
    if (is.null(cl)) return(NULL)
    data.frame(k = k, tot.withinss = cl$tot.withinss, betweenss = cl$betweenss,
               bic = cl$bic, avg.silwidth = cl$avg.silwidth,
               gap_pct = cl$gap_pct %||% NA_real_)
  })
  tab <- do.call(rbind, rows)

  if (isTRUE(plot) && nrow(tab) >= 2L) {
    op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op))
    graphics::par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1), las = 1)
    graphics::plot(tab$k, tab$tot.withinss, type = "b", pch = 19, col = "#0072B2",
                   xlab = "k", ylab = "total within-SS", main = "Elbow (WCSS)")
    graphics::plot(tab$k, tab$bic, type = "b", pch = 19, col = "#D55E00",
                   xlab = "k", ylab = "BIC", main = "BIC (lower = better)")
    kbest <- tab$k[which.min(tab$bic)]
    graphics::abline(v = kbest, lty = 2, col = "grey40")
    if (any(!is.na(tab$avg.silwidth)))
      graphics::plot(tab$k, tab$avg.silwidth, type = "b", pch = 19,
                     col = "#009E73", xlab = "k", ylab = "avg silhouette",
                     main = "Silhouette (higher = better)")
    else
      graphics::plot.new()
  }
  if (isTRUE(plot)) invisible(tab) else tab
}
###############################################################################
