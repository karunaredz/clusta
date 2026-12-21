# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# methods_s3.R  -  display and accessor methods for the "clusta" class,
# styled after stats::kmeans so results look familiar to R users.
# =============================================================================

#' @export
print.clusta <- function(x, ...) {
  n <- nrow(x$data)
  cat(sprintf("clusta clustering  |  method: %s  |  k = %d requested, %d occupied  |  n = %d, p = %d\n",
              x$method, x$k, sum(x$size > 0L), n, x$p))
  cat(sprintf("Cluster sizes: %s\n\n", paste(x$size, collapse = ", ")))

  cat("Cluster centres:\n")
  cm <- x$centers
  colnames(cm) <- colnames(x$data) %||% paste0("V", seq_len(x$p))
  rownames(cm) <- paste0("C", seq_len(x$k))
  print(round(cm, 4))

  cat("\nWithin-cluster sum of squares by cluster:\n")
  print(round(x$withinss, 4))
  cat(sprintf(" (between_SS / total_SS = %5.1f %%)\n",
              100 * x$betweenss / x$totss))

  cat("\nModel diagnostics:")
  if (!is.na(x$bic)) cat(sprintf("  BIC = %.2f", x$bic))
  if (!is.na(x$avg.silwidth))
    cat(sprintf("   |   avg. silhouette width = %.3f", x$avg.silwidth))
  cat("\n")
  # certified optimality gap (guaranteed upper bound on distance from global)
  if (!is.null(x$gap_pct)) {
    if (x$gap_pct < 1e-6)
      cat("Optimality: certified global optimum (gap = 0%).\n")
    else
      cat(sprintf("Optimality: within %.2f%% of the global optimum (certified upper bound).\n",
                  x$gap_pct))
  }
  if (identical(x$method, "exact2d"))
    cat("Note: exact2d returns the certified global optimum for k = 2.\n")
  if (identical(x$method, "estvar"))
    cat(sprintf("Objective: %s  (value = %.4f).\n", x$objective, x$obj_value))
  if (identical(x$method, "parametric") && !is.na(x$distr))
    cat(sprintf("Fitted distribution: %s  (boundaries from model-based DP).\n",
                x$distr))
  if (identical(x$method, "spectral") && !is.na(x$distr))
    cat(sprintf("S-MPDP: spectral 1-D unfolding, then DP on a fitted %s distribution.\n",
                x$distr))
  if (!is.null(x$var_explained))
    cat(sprintf("Projection: PC1 (%.1f%% of variance).\n",
                100 * x$var_explained))

  cat("\nAvailable components:\n"); print(names(x))
  invisible(x)
}


#' @export
summary.clusta <- function(object, ...) {
  cavg <- rep(NA_real_, object$k)
  if (!is.null(object$silinfo))
    cavg[which(object$size > 0L)] <- object$silinfo$clus.avg.widths
  cm <- round(object$centers, 4)
  colnames(cm) <- colnames(object$data) %||% paste0("V", seq_len(object$p))
  tab <- data.frame(
    cluster   = seq_len(object$k),
    size      = object$size,
    prop      = round(object$size / sum(object$size), 4),
    withinss  = round(object$withinss, 4),
    sil.width = round(cavg, 3),
    stringsAsFactors = FALSE
  )
  tab <- cbind(tab, cm)
  cat(sprintf("clusta summary  |  method = %s  |  k = %d requested, %d occupied\n",
              object$method, object$k, sum(object$size > 0L)))
  cat(sprintf("Total within SS = %.4f   Between SS = %.4f   (R^2 = %.3f)\n",
              object$tot.withinss, object$betweenss,
              object$betweenss / object$totss))
  if (!is.na(object$bic)) cat(sprintf("BIC = %.2f", object$bic))
  if (!is.na(object$avg.silwidth))
    cat(sprintf("   avg. silhouette width = %.3f", object$avg.silwidth))
  if (!is.null(object$gap_pct))
    cat(sprintf("   optimality gap <= %.2f%%", object$gap_pct))
  cat("\n\n")
  print(tab, row.names = FALSE)
  invisible(tab)
}


#' @export
fitted.clusta <- function(object, ...) {
  # the centre of each observation's cluster (n x p), like fitted(kmeans_obj)
  object$centers[object$cluster, , drop = FALSE]
}


#' @export
predict.clusta <- function(object, newdata, ...) {
  if (missing(newdata) || is.null(newdata)) return(object$cluster)
  nd <- if (is.data.frame(newdata)) as.matrix(newdata) else newdata
  if (is.vector(nd)) nd <- matrix(nd, ncol = object$p)

  # exact2d: assign by which side of the separating line the point falls
  if (identical(object$method, "exact2d") && !is.null(object$line)) {
    s <- as.numeric(nd %*% object$line$normal) - object$line$offset
    # cluster 1 was the "left" (smaller projection) side
    return(as.integer(ifelse(s <= 0, 1L, 2L)))
  }

  # otherwise: nearest cluster centre (Euclidean), the standard rule
  d <- matrix(NA_real_, nrow = nrow(nd), ncol = object$k)
  for (h in seq_len(object$k))
    d[, h] <- rowSums(sweep(nd, 2, object$centers[h, ])^2)
  as.integer(max.col(-d, ties.method = "first"))
}
###############################################################################
