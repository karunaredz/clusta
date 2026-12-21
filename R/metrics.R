# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# metrics.R  -  quality diagnostics reported for every clustering, matching what
# established packages show (BIC as in mclust/Ckmeans.1d.dp, silhouette as in
# cluster/factoextra). Both work for one or many variables.
# =============================================================================

# Gaussian BIC (pooled spherical variance across all p columns). Lower = better.
.clusta_bic <- function(n, p, k, size, withinss) {
  rss    <- sum(withinss)
  sigma2 <- rss / (n * p)
  if (!is.finite(sigma2) || sigma2 <= 0) sigma2 <- .Machine$double.eps
  loglik <- 0
  for (h in seq_len(k)) {
    nh <- size[h]; if (nh == 0L) next
    pi_h   <- nh / n
    loglik <- loglik + nh * log(pi_h) -
      (nh * p / 2) * log(2 * pi * sigma2) - withinss[h] / (2 * sigma2)
  }
  # free parameters: k*p means + 1 pooled variance + (k-1) mixing proportions
  npar <- k * p + 1 + (k - 1)
  as.numeric(-2 * loglik + npar * log(n))
}


# Silhouette widths using Euclidean distances (works in any dimension).
# Returns NULL when there are fewer than two non-empty clusters.
.clusta_silhouette <- function(X, cluster) {
  labs <- sort(unique(cluster)); k <- length(labs); n <- nrow(X)
  if (k < 2L) return(NULL)
  D <- as.matrix(stats::dist(X))            # n x n Euclidean distances

  # Sum of distances from each row to every cluster, in one matrix product.
  Z <- outer(cluster, labs, "==") * 1
  S <- D %*% Z
  cnt <- colSums(Z)
  own <- match(cluster, labs)
  idx <- cbind(seq_len(n), own)
  a <- ifelse(cnt[own] > 1, S[idx] / (cnt[own] - 1), 0)
  M <- sweep(S, 2, cnt, "/")
  M[idx] <- Inf
  nbi <- max.col(-M, ties.method = "first")
  b <- M[cbind(seq_len(n), nbi)]
  nb <- labs[nbi]
  s <- ifelse(pmax(a, b) > 0, (b - a) / pmax(a, b), 0)
  list(widths = data.frame(cluster = cluster, neighbor = nb, sil_width = s),
       clus.avg.widths = as.numeric(tapply(s, cluster, mean)),
       avg.width = mean(s))
}


# Attach BIC + silhouette to an clusta result.
.clusta_finalize <- function(out, silhouette = TRUE) {
  n <- nrow(out$data); p <- out$p
  # The BIC below is a likelihood for unweighted rows, so it is not reported
  # for weighted fits.
  out$bic <- if (is.null(out$weights))
    .clusta_bic(n, p, out$k, out$size, out$withinss) else NA_real_
  sil <- if (isTRUE(silhouette))
    tryCatch(.clusta_silhouette(out$data, out$cluster), error = function(e) NULL)
  else NULL
  out$silinfo      <- sil
  out$avg.silwidth <- if (is.null(sil)) NA_real_ else sil$avg.width
  out
}


# Colour-blind-safe Okabe-Ito palette for cluster colours.
clusta_palette <- function(n) {
  ok <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
          "#D55E00", "#56B4E9", "#F0E442", "#000000")
  if (n <= length(ok)) ok[seq_len(n)] else grDevices::colorRampPalette(ok)(n)
}
###############################################################################
