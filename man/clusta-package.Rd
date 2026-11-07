\name{clusta-package}
\alias{clusta-package}
\docType{package}
\title{Spectral, Distribution-Aware and Dynamic-Programming Clustering}
\description{
\pkg{clusta} provides dynamic-programming clustering for one or more variables.
For one variable, it finds the globally optimal contiguous partition for the
stated objective. Multivariate methods use projection, geometry, sequence
order, graph structure, or spectral unfolding.
}
\section{The headline method}{
\code{\link{spectral_mpdp}} implements S-MPDP. Stage 1 unfolds multivariate data
into one ordered signal. It uses a locally scaled k-nearest-neighbour graph, the
normalised Laplacian, and PCA. Stage 2 fits candidate distributions and places
the boundaries with dynamic programming. The optimality statement applies to
the one-dimensional signal and fitted model.
}
\section{The dynamic-programming family}{
\code{\link{clusta}} provides the \code{"wcss"}, \code{"projection"},
\code{"estvar"}, \code{"parametric"}, \code{"spectral"},
\code{"exact2d"}, \code{"sweep"}, \code{"sequence"}, and \code{"graph"}
methods. WCSS results include an optimality gap when it is available.
}
\section{Diagnostics, evaluation and figures}{
\code{\link{suggest_k}} uses the spectral gap to suggest a cluster count.
\code{\link{cluster_stability}} runs a Jaccard bootstrap.
\code{\link{cluster_metrics}} returns external and internal scores.
\code{\link{run_clustering_benchmarks}} compares a selected set of clustering
methods, including optional multi-level spectral clustering.
\code{\link{friedman_ranks}} compares methods across datasets.
\code{\link{smpdp_sensitivity}} studies tuning sensitivity.
\code{\link{plot.smpdp}} draws six standard views.
}
\section{Data}{
Seven real benchmark datasets are included: \code{\link{glass}},
\code{\link{breast_cancer}}, \code{\link{raisin}}, \code{\link{rice}}, and
\code{\link{ceramic}}, plus \code{\link{image_segmentation}} and
\code{\link{waveform}}. The package also includes \code{\link{smpdp_toy}},
the \code{\link{v_shape}} and \code{\link{cassini}} benchmark data, and six
simulated-data generators.
}
\section{Vignettes}{
Use \code{vignette("smpdp", package = "clusta")} for S-MPDP.
Use \code{vignette("clusta", package = "clusta")} for the broader method
family.
}
\references{
Reddy, K. G., Bulivou, G. and Khan, M. G. M. Spectral Mathematical
Programming Dynamic Programming Clustering: A Distribution-Aware Multivariate
Clustering Algorithm with Optimal Boundary Selection.
}
\author{
Karuna G. Reddy (maintainer), Gabiriele Bulivou, M. G. M. Khan.
}
\keyword{package}
\keyword{cluster}
