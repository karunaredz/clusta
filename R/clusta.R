# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.1-0
#
# clusta.R, the main public interface.
# clusta() picks a clustering strategy, runs it, then attaches comparable
# statistics (centres, WCSS, BIC, silhouette) and returns an "clusta" object.
# =============================================================================

#' Exact and structure-guided Dynamic-Programming clustering
#'
#' \code{clusta()} provides Dynamic Programming (DP) clustering methods. The
#' one-dimensional methods partition an ordered axis into contiguous segments.
#' A method can be selected automatically or supplied by the user.
#'
#' \describe{
#'   \item{\code{"wcss"}}{One variable. Exact, globally optimal 1-D clustering.}
#'   \item{\code{"projection"}}{Two or more variables. Project to a single score
#'     (first principal component by default, or your own \code{score} /
#'     \code{direction}) and run the exact 1-D DP on it. Exact on the projection
#'     axis. This is a fast approximation for the full-space objective.}
#'   \item{\code{"estvar"}}{Exact DP on the data using an estimation-variance
#'     criterion. \code{objective = "neyman"} (sum of
#'     Wh*Sh, the variance under Neyman allocation) has a global solution. It is
#'     the default. \code{"gaussian"} (a Gaussian negative log-likelihood) and
#'     \code{"wcss"} are also available. No distribution is fitted. Runs on one
#'     variable or on the PC1 score for several.}
#'   \item{\code{"parametric"}}{The model-fitting method: fits the
#'     best parametric distribution by AIC, then places boundaries by a DP on the
#'     fitted MODEL's Wh*Sh cost. The candidate families are fitted by
#'     \pkg{FitVerse} when it is installed and by \pkg{fitdistrplus}
#'     otherwise. See \code{fit_engine}.}
#'   \item{\code{"spectral"}}{The S-MPDP method, the main method of the package.
#'     Stage 1 unfolds the data to a single 1-D signal through a locally scaled
#'     k-nearest-neighbour graph and the normalised Laplacian. Stage 2 places
#'     the boundaries on that signal with a distribution-fitting DP. This is the
#'     method to reach for when the clusters are non-convex (rings, spirals,
#'     crescents). Tuned with \code{k_neighbors}. See
#'     \code{\link{spectral_mpdp}} for the full interface.}
#'   \item{\code{"exact2d"}}{Exactly two variables and \code{k = 2}. Enumerates
#'     all separating directions and returns the \strong{global} optimum in the
#'     full two-dimensional space.}
#'   \item{\code{"sweep"}}{Two variables, any \code{k}. Generalises
#'     \code{exact2d}. It is global for \code{k = 2}. For \code{k >= 3},
#'     it finds the best clustering that parallel lines can separate.}
#'   \item{\code{"sequence"}}{Ordered/sequential data (time, position, a
#'     trajectory). Exact multivariate segment DP along the given \code{order}.}
#'   \item{\code{"graph"}}{Contiguity-constrained clustering on a neighbourhood
#'     graph (minimum spanning tree plus SKATER-style greedy edge removal).
#'     This heuristic respects spatial or graph structure. It is not globally
#'     optimal.}
#' }
#'
#' @param data Numeric vector, matrix, or data.frame. Rows are observations,
#'   columns are variables. Rows with \code{NA}/\code{Inf} are dropped.
#' @param k Integer \eqn{\geq 1}. Number of clusters (user-specified).
#' @param method One of \code{"wcss"}, \code{"projection"}, \code{"estvar"},
#'   \code{"parametric"}, \code{"spectral"}, \code{"exact2d"}, \code{"sweep"},
#'   \code{"sequence"}, \code{"graph"}. Default: \code{"wcss"} for one variable,
#'   \code{"projection"} for more.
#' @param k_neighbors Integer neighbourhood size used by
#'   \code{method = "spectral"} (default 15). Other methods ignore it.
#' @param objective Objective for \code{method = "estvar"}:
#'   \code{"neyman"} (the default estimation-variance or Wh*Sh criterion),
#'   \code{"gaussian"}, or \code{"wcss"}.
#' @param score Optional numeric vector (one value per row) giving a custom
#'   1-D score for \code{"projection"}.
#' @param direction Optional numeric vector (length = number of variables)
#'   giving a custom projection direction for \code{"projection"}.
#' @param order Optional vector defining the row ordering for \code{"sequence"}
#'   (e.g. a time stamp). If omitted, the current row order is used.
#' @param scale Logical. Standardise columns before projection (default FALSE).
#'   Constant columns are given zero loading and omitted from the standardised
#'   PCA calculation because they contain no projection information.
#' @param fit_engine Which engine fits the candidate distributions in
#'   \code{method = "parametric"}. \code{"auto"} (default) uses
#'   \pkg{FitVerse} when it is installed and \pkg{fitdistrplus} otherwise, so
#'   the fitted family can depend on the installed packages. The returned
#'   \code{fit_engine} field records which one was used.
#'   \code{"fitverse"} searches the 52 continuous families of \pkg{FitVerse},
#'   or the families named in \code{fit_dists}. \code{"fitdistrplus"}
#'   searches five standard families (normal, log-normal, gamma, Weibull,
#'   exponential). \code{"best"} fits with both engines and keeps the
#'   boundaries with the lower \emph{empirical} sum of Wh*Sh, because a family
#'   that wins on AIC does not always place better boundaries.
#'   \code{"fitverse"} and \code{"best"} use \pkg{fitdistrplus} with a warning
#'   when \pkg{FitVerse} is not installed.
#'   For \code{method = "spectral"}, \code{"fitverse"} passes
#'   \code{fit_engine = "fitverse"} to \code{\link{spectral_mpdp}}. Any other
#'   value keeps the default \pkg{fitdistrplus} Stage 2 fit. Other methods
#'   ignore this argument.
#' @param weights Optional positive observation weights, one per row of
#'   \code{data}, for example survey design weights. Supported by
#'   \code{"wcss"}, \code{"projection"}, \code{"estvar"} and
#'   \code{"sequence"}. The dynamic program then minimises the weighted
#'   segment cost, the projection uses weighted principal components, and
#'   centres, sums of squares and the lower bound are weighted. The BIC is not
#'   defined for weighted fits and is returned as \code{NA}. The silhouette is
#'   computed from the unweighted distances.
#' @param silhouette Logical. Compute silhouette widths. The calculation
#'   stores an \eqn{n \times n} distance matrix, so the default skips it
#'   when there are more than 5000 rows.
#' @param fit_dists Families offered to \code{fit_engine = "fitverse"}: either
#'   \code{"all"} (default) or a character vector of \pkg{FitVerse}
#'   distribution keys (see \code{FitVerse::fitverse_distributions()}). The
#'   short names \code{"norm"}, \code{"lnorm"}, \code{"exp"}, \code{"unif"}
#'   and \code{"triangle"} are translated to their \pkg{FitVerse} keys.
#'
#' @return An object of class \code{"clusta"}: a list with \code{cluster},
#'   \code{centers}, \code{size}, \code{withinss}, \code{tot.withinss},
#'   \code{totss}, \code{betweenss}, \code{bic}, \code{avg.silwidth}, plus
#'   method-specific fields (\code{scores}, \code{boundaries}, \code{direction},
#'   \code{line}, \code{order}). Works with \code{print}, \code{summary},
#'   \code{plot}, \code{fitted}, \code{predict} and \code{\link{fviz_clusta}}.
#'
#' @examples
#' set.seed(1)
#' # one variable -> exact global
#' x  <- c(rnorm(60, 0), rnorm(60, 6), rnorm(60, 13))
#' print(clusta(x, k = 3))
#'
#' # two variables, k = 2 -> global optimum in full space
#' X  <- rbind(matrix(rnorm(100, 0), 50, 2), matrix(rnorm(100, 5), 50, 2))
#' cl <- clusta(X, k = 2, method = "exact2d")
#' plot(cl)
#'
#' # many variables -> projection to PC1, exact DP on the score
#' clusta(iris[, 1:4], k = 3, method = "projection")
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
clusta <- function(data, k, method = NULL, objective = c("neyman", "gaussian", "wcss"),
                      score = NULL, direction = NULL,
                      order = NULL, scale = FALSE,
                      k_neighbors = 15L,
                      fit_engine = c("auto", "fitverse", "fitdistrplus", "best"),
                      fit_dists = "all", weights = NULL,
                      silhouette = NULL) {

  objective  <- match.arg(objective)
  fit_engine <- match.arg(fit_engine)
  dm <- .as_data_matrix(data)
  X  <- dm$X
  n  <- nrow(X); p <- ncol(X)
  w  <- NULL
  if (!is.null(weights)) {
    if (length(weights) != length(dm$keep))
      stop("'weights' must have one value per row of 'data'")
    w <- as.numeric(weights)[dm$keep]
    if (any(!is.finite(w)) || any(w <= 0))
      stop("'weights' must be finite and positive")
  }
  if (n < 2L) stop("need at least 2 complete observations")
  if (length(k) != 1L || !is.finite(k) || k < 1L || k != as.integer(k))
    stop("'k' must be a single positive integer")
  k <- as.integer(k)

  if (is.null(method)) method <- if (p == 1L) "wcss" else "projection"
  method <- match.arg(method,
                      c("wcss", "projection", "estvar", "parametric",
                        "spectral", "exact2d", "sweep", "sequence", "graph"))
  if (!is.null(w) && !method %in% c("wcss", "projection", "estvar", "sequence"))
    stop('weights are supported for methods "wcss", "projection", ',
         '"estvar" and "sequence"', call. = FALSE)

  fit <- switch(method,
    wcss       = .fit_wcss(X, k, w = w),
    projection = .fit_projection(X, k, score = score, direction = direction,
                                 scale = scale, w = w),
    estvar     = .fit_distributional(X, k, objective = objective,
                                     score = score, direction = direction,
                                     scale = scale, w = w),
    parametric = .fit_distribution(X, k, score = score, direction = direction,
                                   scale = scale, fit_engine = fit_engine,
                                   fit_dists = fit_dists),
    spectral   = .fit_spectral(X, k, k_neighbors = k_neighbors,
                               fit_engine = if (fit_engine == "fitverse")
                                 "fitverse" else "fitdistrplus"),
    exact2d    = .fit_exact2d(X, k),
    sweep      = .fit_sweep(X, k),
    sequence   = .fit_sequence(X, k, order = order, w = w),
    graph      = .fit_graph(X, k)
  )

  # comparable full-space statistics for every method
  st <- .cluster_stats(X, fit$cluster, k, w = w)

  # The true optimum lies between lower_bound and tot.withinss. The reported
  # gap is an upper bound on how far this solution can be from the optimum.
  # A zero gap certifies the optimum. A nonzero gap may include a loose bound.
  # This gap applies only to WCSS methods, so it is not used for spectral or
  # parametric clustering.
  if (method %in% c("spectral", "parametric")) {
    lb <- NA_real_; gap <- NULL
  } else {
    # For one variable and the exact WCSS method the bound is the optimum
    # itself, so the second dynamic program is skipped.
    lb  <- if (p == 1L && method == "wcss") st$tot.withinss else
      .mssc_lower_bound(X, k, w = w)
    gap <- if (lb > 0) max(0, 100 * (st$tot.withinss - lb) / lb) else NULL
  }

  out <- list(
    cluster      = fit$cluster,
    centers      = st$centers,
    size         = st$size,
    withinss     = st$withinss,
    tot.withinss = st$tot.withinss,
    totss        = st$totss,
    betweenss    = st$betweenss,
    lower_bound  = lb,
    gap_pct      = gap,
    k            = k,
    k_occupied   = sum(st$size > 0L),
    p            = p,
    method       = method,
    objective    = fit$objective %||% "wcss",
    obj_value    = fit$obj_value %||% st$tot.withinss,
    distr        = fit$distr %||% NA_character_,
    fit_engine   = fit$fit_engine %||% NULL,
    fit_params   = fit$fit_params %||% NULL,
    fit_ranking  = fit$fit_ranking %||% NULL,
    fit_compared = fit$fit_compared %||% NULL,
    data         = X,
    weights      = w,
    # method-specific extras (NULL when not applicable)
    scores       = fit$scores %||% NULL,
    axis_label   = fit$axis_label %||% NULL,
    boundaries   = fit$boundaries %||% NULL,
    direction    = fit$direction %||% NULL,
    var_explained = fit$var_explained %||% NULL,
    line         = fit$line %||% NULL,
    order        = fit$order %||% NULL
  )

  if (is.null(silhouette)) silhouette <- n <= 5000L
  out <- .clusta_finalize(out, silhouette = silhouette)
  class(out) <- "clusta"
  out
}
###############################################################################


#' Compare clusta against k-means on the same data
#'
#' Runs \code{clusta()} with the chosen method and \code{stats::kmeans()} on
#' the same data and reports the total within-cluster sum of squares (WCSS) of
#' each, plus the gap. For \code{"wcss"}/\code{"exact2d"} the clusta value is
#' a certified optimum, so its WCSS is \eqn{\leq} k-means.
#'
#' @param data,k,method Passed to \code{\link{clusta}}.
#' @param nstart \code{nstart} for \code{kmeans()} (default 1).
#' @param seed Optional seed for reproducible k-means starts.
#' @param ... Further arguments passed to \code{\link{clusta}}, such as
#'   \code{objective}, \code{scale}, \code{k_neighbors}, or \code{fit_engine}.
#' @return A data frame with one row per method.
#' @examples
#' set.seed(1); x <- c(rnorm(50, 0), rnorm(50, 5), rnorm(50, 12))
#' clusta_compare(x, k = 3, seed = 1)
#' @author Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan
#' @export
clusta_compare <- function(data, k, method = NULL, nstart = 1L, seed = NULL, ...) {
  cl <- clusta(data, k, method = method, ...)
  X  <- cl$data
  if (!is.null(seed)) set.seed(seed)
  km <- stats::kmeans(X, centers = k, nstart = nstart)
  opt <- cl$tot.withinss
  data.frame(
    method         = c(sprintf("clusta (%s)", cl$method), "kmeans (Lloyd)"),
    tot.withinss   = c(opt, km$tot.withinss),
    gap_vs_clusta = c(0, km$tot.withinss - opt),
    row.names = NULL, stringsAsFactors = FALSE
  )
}
###############################################################################
