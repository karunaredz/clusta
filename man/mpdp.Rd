% Generated manually; keep in sync with the roxygen block in R/
\name{mpdp}
\alias{mpdp}
\alias{print.mpdp}
\alias{summary.mpdp}
\title{Univariate distribution-aware dynamic-programming clustering (MP-DP)}
\usage{
mpdp(data, h, verbose = FALSE)

\method{print}{mpdp}(x, ...)

\method{summary}{mpdp}(object, ...)
}
\arguments{
\item{data}{Numeric vector to cluster (for example the 1-D signal produced by
Stage 1). Values should be non-negative for the positive-support families.}

\item{h}{Integer number of clusters.}

\item{verbose}{Logical; print a progress note and the boundary summary
(default \code{FALSE}).}

\item{x}{An object of class \code{"mpdp"}.}

\item{object}{An object of class \code{"mpdp"}.}

\item{...}{Further arguments (ignored).}
}
\value{
A list of class \code{"mpdp"} with, among others: \code{distr} (chosen
distribution), \code{OSB} (optimum cluster boundaries on the data scale),
\code{cluster_membership} (integer label per observation), \code{Wh},
\code{Vh}, \code{WhSh} per cluster, and \code{fit_percent} (the Akaike weight
of the winning distribution).
}
\description{
\code{mpdp()} clusters a single numeric variable by the Mathematical
Programming - Dynamic Programming method. It fits the best of ten candidate
distributions (by AIC), then uses the closed form of that distribution in a
dynamic-programming recurrence to place the cluster boundaries that minimise
the total weighted within-cluster spread, \eqn{\sum_h W_h \sigma_h}. On one
dimension the split is globally optimal for the fitted model. This is Stage 2
of \code{\link{spectral_mpdp}} and can also be used on its own.
}
\examples{
set.seed(1)
x <- c(rnorm(80, 5, 1), rnorm(80, 15, 1))
fit <- mpdp(x, h = 2)
fit$OSB
}
\seealso{\code{\link{spectral_mpdp}}}
\author{Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan}
