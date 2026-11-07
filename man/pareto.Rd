% Generated manually; keep in sync with the roxygen block in R/
\name{dpareto}
\alias{dpareto}
\alias{ppareto}
\alias{qpareto}
\title{Pareto Type II (Lomax) distribution}
\usage{
dpareto(x, shape, scale)

ppareto(q, shape, scale)

qpareto(p, shape, scale)
}
\arguments{
\item{x, q}{Vector of quantiles (\eqn{\geq 0}).}

\item{shape}{Shape parameter (\eqn{> 0}).}

\item{scale}{Scale parameter (\eqn{> 0}).}

\item{p}{Vector of probabilities.}
}
\value{
Density (\code{dpareto}), distribution function (\code{ppareto}) or quantiles
(\code{qpareto}).
}
\description{
Density, distribution and quantile functions for the Pareto Type II (Lomax)
distribution, parameterised so the survival function is
\eqn{S(x) = (scale / (x + scale))^{shape}}. Provided so that
\code{fitdistrplus::fitdist(., "pareto")} works as one of the S-MPDP candidate
families without requiring the \pkg{actuar} package.
}
\examples{
dpareto(0:3, shape = 2, scale = 1)
ppareto(0:3, shape = 2, scale = 1)
qpareto(c(0.25, 0.5, 0.75), shape = 2, scale = 1)
}
\author{Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan}
