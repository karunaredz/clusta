# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# cluster_metrics.R
# External and internal evaluation metrics for a clustering, and a small
# benchmark runner that compares S-MPDP against the standard baselines used in
# the paper. The metric formulas are implemented in base R so the core package
# needs no extra dependency. 'clue' (accuracy) and 'cluster' (silhouette) are
# used when available and otherwise return NA.
# =============================================================================


# Adjusted Rand Index (Hubert & Arabie), base-R implementation.
.ari_score <- function(a, b) {
  tab <- table(a, b)
  ni  <- rowSums(tab); nj <- colSums(tab); n <- sum(tab)
  comb2 <- function(x) sum(x * (x - 1) / 2)
  index    <- comb2(as.vector(tab))
  expected <- comb2(ni) * comb2(nj) / (n * (n - 1) / 2)         # C(n,2)
  maxidx   <- (comb2(ni) + comb2(nj)) / 2
  if (maxidx - expected == 0) return(1)
  (index - expected) / (maxidx - expected)
}

# Normalised Mutual Information (geometric-mean normalisation, natural log).
.nmi_score <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  pij <- tab / n; pi_ <- rowSums(pij); pj_ <- colSums(pij)
  H <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
  MI <- 0
  for (i in seq_len(nrow(tab))) for (j in seq_len(ncol(tab))) {
    if (pij[i, j] > 0) MI <- MI + pij[i, j] * log(pij[i, j] / (pi_[i] * pj_[j]))
  }
  denom <- sqrt(H(pi_) * H(pj_))
  if (denom == 0) return(NA_real_)
  MI / denom
}

# Purity: each predicted cluster is scored by its most common true class.
.purity_score <- function(true_lbl, pred_lbl) {
  tab <- table(pred_lbl, true_lbl)
  sum(apply(tab, 1, max)) / length(true_lbl)
}

# ---- internal validity indices ----------------------------------------------
# These three need no ground truth: they score a partition using the feature
# space alone, so they are the only comparable numbers available when the data
# are unlabelled. All are computed in base R.

# Calinski-Harabasz (variance ratio criterion). Between-cluster dispersion per
# degree of freedom over within-cluster dispersion per degree of freedom.
# Higher is better. The score is unbounded and should be read by comparison.
.ch_score <- function(X, cluster) {
  X <- as.matrix(X); n <- nrow(X)
  labs <- sort(unique(cluster)); k <- length(labs)
  if (k < 2L || n <= k) return(NA_real_)
  grand <- colMeans(X)
  ssb <- 0; ssw <- 0
  for (l in labs) {
    sub <- X[cluster == l, , drop = FALSE]
    mu  <- colMeans(sub)
    ssb <- ssb + nrow(sub) * sum((mu - grand)^2)
    ssw <- ssw + sum(sweep(sub, 2, mu)^2)
  }
  if (ssw <= 0) return(NA_real_)
  (ssb / (k - 1)) / (ssw / (n - k))
}

# Davies-Bouldin. For each cluster, the worst-case ratio of the two clusters'
# mean spread to the distance between their centres, averaged over clusters.
# LOWER is better (0 is the ideal), which is why the app highlights its minimum.
.db_score <- function(X, cluster) {
  X <- as.matrix(X)
  labs <- sort(unique(cluster)); k <- length(labs)
  if (k < 2L) return(NA_real_)
  cen <- t(vapply(labs, function(l) colMeans(X[cluster == l, , drop = FALSE]),
                  numeric(ncol(X))))
  spread <- vapply(seq_along(labs), function(i) {
    sub <- X[cluster == labs[i], , drop = FALSE]
    mean(sqrt(rowSums(sweep(sub, 2, cen[i, ])^2)))
  }, numeric(1))
  Dc <- as.matrix(stats::dist(cen))
  worst <- vapply(seq_along(labs), function(i) {
    j <- setdiff(seq_along(labs), i)
    d <- Dc[i, j]
    r <- (spread[i] + spread[j]) / ifelse(d > 0, d, NA_real_)
    if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)
  }, numeric(1))
  mean(worst, na.rm = TRUE)
}

# Dunn index. Smallest between-cluster separation (single linkage) divided by
# the largest cluster diameter. Higher is better. Sensitive to single points,
# so it is reported alongside, not instead of, the silhouette.
.dunn_score <- function(X, cluster) {
  X <- as.matrix(X)
  labs <- sort(unique(cluster)); k <- length(labs)
  if (k < 2L) return(NA_real_)
  D <- as.matrix(stats::dist(X))
  diam <- vapply(labs, function(l) {
    idx <- which(cluster == l)
    if (length(idx) < 2L) 0 else max(D[idx, idx])
  }, numeric(1))
  maxdiam <- max(diam)
  if (!is.finite(maxdiam) || maxdiam <= 0) return(NA_real_)
  sep <- Inf
  for (i in seq_len(k - 1L)) for (j in (i + 1L):k) {
    a <- which(cluster == labs[i]); b <- which(cluster == labs[j])
    sep <- min(sep, min(D[a, b]))
  }
  if (!is.finite(sep)) return(NA_real_)
  sep / maxdiam
}


# Clustering accuracy after optimal one-to-one label matching (Hungarian).
.accuracy_score <- function(true_lbl, pred_lbl) {
  if (!requireNamespace("clue", quietly = TRUE)) return(NA_real_)
  tab <- table(pred_lbl, true_lbl)
  nr <- nrow(tab); nc <- ncol(tab)
  if (nr != nc) {                                   # pad to a square matrix
    m <- max(nr, nc); sq <- matrix(0, m, m)
    sq[seq_len(nr), seq_len(nc)] <- tab; tab <- sq
  }
  asg <- clue::solve_LSAP(tab, maximum = TRUE)
  sum(tab[cbind(seq_len(nrow(tab)), as.integer(asg))]) / sum(tab)
}


#' Evaluate a clustering, with or without ground-truth labels
#'
#' Computes eight standard scores in one call. The five external metrics
#' reported in the paper compare the partition to known classes: Adjusted Rand
#' Index (ARI), Normalised Mutual Information (NMI), Purity and label-matched
#' Accuracy, plus the average Silhouette width. Three internal indices score
#' the partition from the feature space alone and so are still returned when no
#' labels are available: Calinski-Harabasz (\code{CH}), Davies-Bouldin
#' (\code{DB}) and the \code{Dunn} index.
#'
#' Direction of improvement differs: ARI, NMI, Silhouette, Purity, Accuracy, CH
#' and Dunn are better when \strong{large}. DB is better when \strong{small}.
#' ARI, NMI, Purity, CH, DB and Dunn are computed in base R. Silhouette uses
#' \pkg{cluster} and Accuracy uses \pkg{clue} when installed (otherwise
#' \code{NA}).
#'
#' @param X Numeric matrix or data.frame of features (used for Silhouette, CH,
#'   DB and Dunn).
#' @param true_labels Vector of ground-truth class labels, or \code{NULL} when
#'   none are available (the four external metrics are then \code{NA}).
#' @param pred_labels Vector of predicted cluster labels.
#' @param metrics Character vector naming the metrics to compute. The default
#'   computes all eight. Unselected entries remain \code{NA} in the returned
#'   vector, which preserves a stable result shape while avoiding unnecessary
#'   calculations. This is useful for large datasets because Silhouette and
#'   Dunn require pairwise distances.
#'
#' @return A named numeric vector: \code{ARI}, \code{NMI}, \code{Silhouette},
#'   \code{Purity}, \code{Accuracy}, \code{CH}, \code{DB}, \code{Dunn}. Every
#'   entry is \code{NA} when the prediction is missing or has fewer than two
#'   clusters.
#'
#' @examples
#' \dontrun{
#' res <- spectral_mpdp(iris[, 1:4], h = 3, k_neighbors = 50)
#' cluster_metrics(iris[, 1:4], iris$Species, res$cluster_results$cluster)
#'
#' # unlabelled data: the three internal indices are still returned
#' cluster_metrics(iris[, 1:4], NULL, res$cluster_results$cluster)
#' }
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
cluster_metrics <- function(X, true_labels, pred_labels,
                            metrics = c("ARI", "NMI", "Silhouette", "Purity",
                                        "Accuracy", "CH", "DB", "Dunn")) {

  empty <- c(ARI = NA_real_, NMI = NA_real_, Silhouette = NA_real_,
             Purity = NA_real_, Accuracy = NA_real_,
             CH = NA_real_, DB = NA_real_, Dunn = NA_real_)

  if (is.null(metrics) || !length(metrics))
    stop("'metrics' must contain at least one metric name")
  bad <- setdiff(metrics, names(empty))
  if (length(bad))
    stop("unknown metric(s): ", paste(bad, collapse = ", "))
  metrics <- unique(metrics)

  if (is.null(pred_labels) || any(is.na(pred_labels)) ||
      length(unique(pred_labels[!is.na(pred_labels)])) < 2) {
    return(empty)
  }

  pred_int <- as.integer(as.factor(pred_labels))
  Xm <- as.matrix(X)

  # ---- external metrics (need ground truth) --------------------------------
  ari <- nmi <- pur <- acc <- NA_real_
  if (!is.null(true_labels)) {
    true_int <- as.integer(as.factor(true_labels))
    if ("ARI" %in% metrics)
      ari <- tryCatch(.ari_score(true_int, pred_int), error = function(e) NA_real_)
    if ("NMI" %in% metrics)
      nmi <- tryCatch(.nmi_score(true_int, pred_int), error = function(e) NA_real_)
    if ("Purity" %in% metrics)
      pur <- tryCatch(.purity_score(true_int, pred_int), error = function(e) NA_real_)
    if ("Accuracy" %in% metrics)
      acc <- tryCatch(.accuracy_score(true_int, pred_int), error = function(e) NA_real_)
  }

  # ---- internal indices (feature space only) -------------------------------
  sil <- NA_real_
  if ("Silhouette" %in% metrics && requireNamespace("cluster", quietly = TRUE)) {
    sil <- tryCatch({
      so <- cluster::silhouette(pred_int, stats::dist(Xm))
      if (is.matrix(so) && ncol(so) >= 3) mean(so[, 3], na.rm = TRUE) else NA_real_
    }, error = function(e) NA_real_)
  }
  ch <- if ("CH" %in% metrics)
    tryCatch(.ch_score(Xm, pred_int), error = function(e) NA_real_) else NA_real_
  db <- if ("DB" %in% metrics)
    tryCatch(.db_score(Xm, pred_int), error = function(e) NA_real_) else NA_real_
  dn <- if ("Dunn" %in% metrics)
    tryCatch(.dunn_score(Xm, pred_int), error = function(e) NA_real_) else NA_real_

  rn <- function(v, digits = 3) {
    v <- unname(v); if (length(v) != 1L || is.na(v)) NA_real_ else round(v, digits)
  }
  c(ARI = rn(ari), NMI = rn(nmi), Silhouette = rn(sil),
    Purity = rn(pur), Accuracy = rn(acc),
    CH = rn(ch, 1), DB = rn(db), Dunn = rn(dn))
}


.extract_msc_labels <- function(x, n) {
  z <- if (is.list(x) && !is.null(x$cluster)) x$cluster else
    if (is.matrix(x) || is.data.frame(x)) x[, ncol(x)] else x
  if (is.factor(z)) z <- as.character(z)
  if (length(z) != n || any(is.na(z)))
    stop("MSC did not return one non-missing cluster label per observation")
  as.integer(as.factor(z))
}


#' Benchmark selected clustering methods
#'
#' Runs a selected set of algorithms on the same data and returns their cluster
#' labels: S-MPDP, k-means, normalised-cut spectral clustering, HDBSCAN,
#' agglomerative clustering, and multi-level spectral clustering (MSC).
#' HDBSCAN and MSC are skipped with a warning when their optional packages are
#' unavailable. MSC can return a final number of clusters different from
#' \code{L}, because its multi-level procedure does not treat \code{Kmax} as a
#' fixed final target. A warning reports this before the labels are returned.
#'
#' @param X Numeric matrix or data.frame of features.
#' @param L Integer number of clusters.
#' @param k_neb Neighbourhood size passed to S-MPDP (default 15).
#' @param mutual Logical. Use a mutual k-NN graph for S-MPDP when TRUE, or the
#'   union graph when FALSE (default TRUE).
#' @param seed Random seed for the methods that use one (default 12345).
#' @param methods Character vector selecting methods. Valid names are
#'   \code{"S-MPDP"}, \code{"K-Means"}, \code{"Spectral"},
#'   \code{"HDBSCAN"}, \code{"Agglomerative"}, and \code{"MSC"}.
#'
#' @return A named list of integer label vectors, one per method.
#' @examples
#' \dontrun{
#' preds <- run_clustering_benchmarks(iris[, 1:4], L = 3, k_neb = 50)
#' t(sapply(preds, function(p) cluster_metrics(iris[, 1:4], iris$Species, p)))
#' }
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
run_clustering_benchmarks <- function(X, L, k_neb = 15, mutual = TRUE,
                                      seed = 12345,
                                      methods = c("S-MPDP", "K-Means", "Spectral",
                                                  "HDBSCAN", "Agglomerative")) {
  X   <- as.data.frame(X)
  n   <- nrow(X)
  res <- list()

  valid <- c("S-MPDP", "K-Means", "Spectral", "HDBSCAN",
             "Agglomerative", "MSC")
  if (is.null(methods) || !length(methods))
    stop("'methods' must contain at least one method name")
  bad <- setdiff(methods, valid)
  if (length(bad)) stop("unknown method(s): ", paste(bad, collapse = ", "))
  methods <- unique(methods)

  # 1. S-MPDP (proposed)
  if ("S-MPDP" %in% methods) {
    set.seed(seed)
    res[["S-MPDP"]] <- spectral_mpdp(X, h = L, k_neighbors = k_neb,
                                      mutual = mutual)$cluster_results$cluster
  }

  # 2. k-means (25 restarts)
  if ("K-Means" %in% methods) {
    set.seed(seed)
    res[["K-Means"]] <- stats::kmeans(X, centers = L, nstart = 25)$cluster
  }

  # 3. normalised-cut spectral clustering (base R)
  if ("Spectral" %in% methods) {
    set.seed(seed)
    W <- as.matrix(stats::dist(X)); W <- exp(-W^2 / (2 * mean(W)^2)); diag(W) <- 0
    dinv <- 1 / sqrt(pmax(rowSums(W), 1e-10))
    Lsym <- diag(n) - (dinv %o% dinv) * W
    ev   <- eigen(Lsym, symmetric = TRUE)
    emb  <- ev$vectors[, (n - L + 1):n, drop = FALSE]
    emb  <- emb / sqrt(rowSums(emb^2) + 1e-10)
    res[["Spectral"]] <- stats::kmeans(emb, centers = L, nstart = 25)$cluster
  }

  # 4. HDBSCAN (density based)
  if ("HDBSCAN" %in% methods && requireNamespace("dbscan", quietly = TRUE)) {
    set.seed(seed)
    res[["HDBSCAN"]] <- dbscan::hdbscan(X, minPts = 4)$cluster
  } else if ("HDBSCAN" %in% methods) {
    warning("Package 'dbscan' not installed; skipping HDBSCAN.")
  }

  # 5. agglomerative clustering (Ward linkage, Euclidean)
  if ("Agglomerative" %in% methods)
    res[["Agglomerative"]] <- stats::cutree(
      stats::hclust(stats::dist(X), method = "ward.D2"), k = L)

  # 6. multi-level spectral clustering (optional sClust package)
  if ("MSC" %in% methods && requireNamespace("sClust", quietly = TRUE)) {
    set.seed(seed)
    msc <- tryCatch({
      utils::capture.output(
        fit <- sClust::MSC(X, levelMax = 4, silMin = 0.15, vois = 3,
                           flagDiagZero = TRUE, method = "default", Kmax = L,
                           tolerence = 0.99, threshold = 0.85, minPoint = 3,
                           verbose = FALSE)
      )
      .extract_msc_labels(fit, n)
    }, error = function(e) {
      warning("MSC failed and was skipped: ", conditionMessage(e), call. = FALSE)
      NULL
    })
    if (!is.null(msc)) {
      msc_k <- length(unique(msc))
      if (msc_k != L)
        warning(sprintf(paste("MSC returned %d clusters although L = %d;",
                              "its multi-level procedure does not fix the final",
                              "cluster count at Kmax."), msc_k, L), call. = FALSE)
      res[["MSC"]] <- msc
    }
  } else if ("MSC" %in% methods) {
    warning("Package 'sClust' not installed; skipping MSC.")
  }

  res
}
###############################################################################
