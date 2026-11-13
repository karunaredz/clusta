% Generated manually; keep in sync with the roxygen block in R/
\name{run_clustering_benchmarks}
\alias{run_clustering_benchmarks}
\title{Benchmark selected clustering methods}
\usage{
run_clustering_benchmarks(
  X,
  L,
  k_neb = 15,
  mutual = TRUE,
  seed = 12345,
  methods = c("S-MPDP", "K-Means", "Spectral", "HDBSCAN", "Agglomerative")
)
}
\arguments{
\item{X}{Numeric matrix or data.frame of features.}

\item{L}{Integer number of clusters.}

\item{k_neb}{Neighbourhood size passed to S-MPDP (default 15).}

\item{mutual}{Logical; use a mutual k-NN graph for S-MPDP when TRUE, or the
union graph when FALSE (default TRUE).}

\item{seed}{Random seed for the methods that use one (default 12345).}

\item{methods}{Character vector selecting methods. Valid names are
\code{"S-MPDP"}, \code{"K-Means"}, \code{"Spectral"}, \code{"HDBSCAN"},
\code{"Agglomerative"}, and \code{"MSC"}.}
}
\value{
A named list of integer label vectors, one per successfully fitted method.
}
\description{
Runs a selected set of algorithms on the same data and returns their cluster
labels: S-MPDP, k-means, normalised-cut spectral clustering, HDBSCAN,
agglomerative clustering, and multi-level spectral clustering (MSC). HDBSCAN
and MSC are skipped with a warning when their optional packages are
unavailable. MSC receives \code{L} through its \code{Kmax} argument, but may
return a different final number of groups because the algorithm splits clusters
over several levels. A warning reports the difference.
}
\examples{
\donttest{
preds <- run_clustering_benchmarks(iris[, 1:4], L = 3, k_neb = 50)
t(sapply(preds, function(p) cluster_metrics(iris[, 1:4], iris$Species, p)))
}
}
\author{Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan}
