# clusta <img src="man/figures/logo.png" align="right" height="139" alt="clusta logo" />

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/clusta)](https://CRAN.R-project.org/package=clusta)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/clusta)](https://CRAN.R-project.org/package=clusta)
[![License: GPL (>= 3)](https://img.shields.io/badge/license-GPL%20(%3E%3D%203)-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Spectral, distribution-aware and dynamic-programming clustering in R.**

clusta is a family of clustering methods built on dynamic programming. When the data can
be placed on an ordered axis, it finds the best contiguous partition for the stated
objective, not just a good one. For one variable, that answer is exact.

The main method, S-MPDP (Spectral Mathematical Programming Dynamic Programming), extends
this to several variables. It is built for groups with complex shapes, such as rings,
spirals and crescents, where methods based on centres fail.

<p align="center"><img src="man/figures/README-spirals.png" width="85%" alt="Three interleaved spirals: k-means mixes them up (ARI 0.03), while S-MPDP recovers each spiral (ARI 1.00)" /></p>

On three interleaved spirals (`gen_three_spirals()`), k-means cuts across the arms, while
S-MPDP recovers each spiral exactly.

## Installation

```r
# From CRAN
install.packages("clusta")

# Development version from GitHub
# install.packages("remotes")
remotes::install_github("karunaredz/clusta")
```

We also recommend [FitVerse](https://github.com/karunaredz/FitVerse). The fitted-distribution
method (`method = "parametric"`) uses it to search 52 families, and S-MPDP can use it with
`fit_engine = "fitverse"`.

```r
install.packages("FitVerse")
```

## Quick start

```r
library(clusta)

data(ceramic)                                   # 88 ceramic samples, 2 known groups
X <- ceramic[, setdiff(names(ceramic), "class")]

res <- spectral_mpdp(X, h = 2, k_neighbors = 41)
res
#> S-MPDP clustering  |  n = 88, p = 17  |  h = 2  |  k_neighbors = 41 (mutual k-NN)
#> Cluster sizes: 44, 44
#> Mean assignment confidence: 0.963

cluster_metrics(X, ceramic$class, res$cluster_results$cluster)[c("ARI", "NMI", "Purity")]
#>    ARI    NMI Purity
#>      1      1      1
```

For one variable, `clusta()` gives the exact optimal partition. Weights, such as survey
design weights, are optional:

```r
income <- state.x77[, "Income"]
pop    <- state.x77[, "Population"]

fit <- clusta(income, k = 3, method = "wcss", weights = pop)
fit$boundaries
#> [1] 3098.0 4056.5 4726.0 6315.0
```

Six standard figures are available in base graphics, with matching ggplot2 versions:

```r
plot(res, "clusters");  plot(res, "signal");      plot(res, "confidence")
plot(res, "eigengap");  plot(res, "similarity");  plot(res, "profile")
ggplot2::autoplot(res, "clusters")
```

## How S-MPDP works

1. **Unfold.** Build a locally scaled mutual k-nearest-neighbour graph, take the leading
   eigenvectors of its normalised Laplacian, and reduce them to one ordered signal.
2. **Cut.** Fit candidate distributions to that signal, choose one by AIC, and place the
   cluster boundaries by dynamic programming.

The optimality applies to the one-dimensional signal and the fitted model, not to the
original multivariate problem. The main setting is `k_neighbors`;
`smpdp_sensitivity()` checks a range of values, and S-MPDP reports graph connectivity
and isolated points so that a too-small neighbourhood is easy to spot.

## What is new in 1.1-0

* **Faster.** The exact dynamic programs now run in compiled C++. Exact WCSS clustering
  of one variable takes O(k n log n) time, and the S-MPDP boundary search is many times
  faster, with the same results.
* **Larger data.** A sparse engine, chosen automatically above 3,000 rows, lets S-MPDP
  handle large data sets.
* **Observation weights** for the `"wcss"`, `"projection"`, `"estvar"` and `"sequence"`
  methods.
* **FitVerse by default** for `method = "parametric"` when it is installed.

See [NEWS.md](NEWS.md) for the full list.

## Main tools

| Task | Function |
| --- | --- |
| Cluster one variable exactly | `clusta()`, `mpdp()` |
| Cluster complex shapes | `spectral_mpdp()` |
| Suggest the number of clusters | `suggest_k()`, `clusta_elbow()` |
| Measure bootstrap stability | `cluster_stability()` |
| Evaluate against known labels | `cluster_metrics()` |
| Compare methods | `clusta_compare()`, `run_clustering_benchmarks()`, `friedman_ranks()` |
| Study tuning sensitivity | `smpdp_sensitivity()` |

`clusta()` supports the `"wcss"`, `"projection"`, `"estvar"`, `"parametric"`,
`"spectral"`, `"exact2d"`, `"sweep"`, `"sequence"` and `"graph"` methods. WCSS results
include a lower bound and an optimality gap where these are available.

## Data

Seven real benchmark data sets: `glass`, `breast_cancer`, `raisin`, `rice`, `ceramic`,
`image_segmentation` and `waveform`, plus `v_shape`, `cassini` and `smpdp_toy`, a small
worked example. Generators make two moons, a V shape, concentric circles, a smiley, three
spirals and a Cassini shape.

## Shiny app

```r
shiny::runApp(system.file("app", package = "clusta"))
```

The app loads data, runs S-MPDP and the comparison methods, shows the diagnostics and
exports the results. It calls the package functions, so every analysis can be repeated at
the console. A label column chosen for evaluation is left out of the clustering, so the
answer never leaks into the fit.

## Learn more

* The vignettes: `vignette("smpdp", package = "clusta")` and
  `vignette("clusta", package = "clusta")`
* On the blog: [What is new in clusta 1.1-0](https://karunaredz.github.io/blog/posts/clusta-1.1-0/),
  and the full guide [clusta 1.0-1: from ordered data to non-convex clusters](https://karunaredz.github.io/blog/posts/clusta-1.0-1/)

## Part of strataVerse

| | Package | What it does |
|---|---|---|
| <img src="https://raw.githubusercontent.com/karunaredz/clusta/main/man/figures/logo.png" height="60" alt="" /> | **clusta** | Dynamic-programming clustering, including S-MPDP |
| <img src="https://raw.githubusercontent.com/karunaredz/stratifyR/main/man/figures/logo.png" height="60" alt="" /> | [stratifyR](https://github.com/karunaredz/stratifyR) | Optimum stratification of one variable |
| <img src="https://raw.githubusercontent.com/karunaredz/multistrata/main/man/figures/logo.png" height="60" alt="" /> | [multistrata](https://github.com/karunaredz/multistrata) | Boundaries and allocation for several variables at once |
| <img src="https://raw.githubusercontent.com/karunaredz/FitVerse/main/man/figures/logo.png" height="60" alt="" /> | [FitVerse](https://github.com/karunaredz/FitVerse) | Fitting and ranking 52 distribution families |

See [strataVerse](https://github.com/karunaredz/strataVerse) for the collection.

## Citation

```r
citation("clusta")
```

## Authors

Karuna G. Reddy ([ORCID](https://orcid.org/0000-0002-9467-4668)), Gabiriele Bulivou and
M. G. M. Khan. Bug reports and suggestions are welcome on the
[issue tracker](https://github.com/karunaredz/clusta/issues).

## Licence

GPL (>= 3)
