% Generated manually; keep in sync with the roxygen block in R/
\name{clusta-datasets}
\alias{clusta-datasets}
\alias{glass}
\alias{breast_cancer}
\alias{raisin}
\alias{rice}
\alias{ceramic}
\alias{smpdp_toy}
\alias{image_segmentation}
\alias{waveform}
\alias{v_shape}
\alias{cassini}
\docType{data}
\title{Real and toy benchmark datasets used in the S-MPDP paper}
\description{
Data frames bundled for reproducing the clustering benchmarks. Each has numeric
feature columns and a factor \code{class} of ground-truth labels.
\describe{
  \item{\code{glass}}{Glass Identification. 214 observations, 9 chemical
    features (RI, Na, Mg, Al, Si, K, Ca, Ba, Fe) and \code{class} (6 glass
    types). Source: UCI Machine Learning Repository.}
  \item{\code{breast_cancer}}{Wisconsin Diagnostic Breast Cancer (WDBC). 569
    observations, 30 numeric features and \code{class} (M = malignant,
    B = benign). Source: UCI.}
  \item{\code{raisin}}{Raisin Grains. 900 observations, 7 morphological features
    and \code{class} (2 varieties). Source: UCI.}
  \item{\code{rice}}{Rice (Cammeo and Osmancik). 3810 observations, 7 features
    and \code{class} (2 varieties). Source: UCI.}
  \item{\code{ceramic}}{Chemical Composition of Ceramic Samples. 88
    observations, 17 oxide-composition features and \code{class} (2 body parts).
    Source: UCI.}
  \item{\code{smpdp_toy}}{The 8-point, two-crescent toy dataset from the paper's
    numerical example (columns \code{x1}, \code{x2}, \code{class}).}
  \item{\code{image_segmentation}}{Image Segmentation. 2310 observations,
    19 numeric image features and \code{class} (7 balanced image classes).}
  \item{\code{waveform}}{Waveform. 5000 observations, 21 numeric features and
    \code{class} (3 waveform classes).}
  \item{\code{v_shape}}{The 400-point, two-class V-shape simulated dataset used
    in the paper (columns \code{x}, \code{y}, \code{class}).}
  \item{\code{cassini}}{The 2000-point, three-class Cassini simulated dataset
    used in the paper (columns \code{x}, \code{y}, \code{class}).}
}
}
\usage{
data(glass)
data(breast_cancer)
data(raisin)
data(rice)
data(ceramic)
data(smpdp_toy)
data(image_segmentation)
data(waveform)
data(v_shape)
data(cassini)
}
\format{Data frames; the last column \code{class} is a factor of labels.}
\examples{
data(ceramic)
str(ceramic)
}
\keyword{datasets}
