# clusta 1.1-0

## Faster dynamic programming

* The univariate dynamic program (methods `"wcss"`, `"projection"` and
  `"estvar"`) and the ordered multivariate segmentation (`"sequence"`) now
  run in compiled C++ code. Results are identical to version 1.0-1.
* For the WCSS cost the optimal split points are monotone in the segment end,
  so each layer of the recurrence is filled by divide and conquer. Exact
  univariate WCSS clustering now runs in O(k n log n) time.
* For one variable with `method = "wcss"` the lower bound equals the
  optimum, so the second dynamic program is no longer run. Rows with missing
  values are found without a row-wise loop.
* Silhouette widths are computed with one matrix product instead of a loop
  over rows. They agree with `cluster::silhouette()`.
* `clusta()` gains a `silhouette` argument. Silhouette widths need an n x n
  distance matrix, so they are skipped by default above 5000 rows.
* The distribution-aware boundary search in `mpdp()`, which is Stage 2 of
  S-MPDP, is 25 to 75 times faster in our tests. It now evaluates each grid row in one
  vectorised step and updates its memo tables in place. The boundaries are
  unchanged.

## Larger data sets for S-MPDP

* `spectral_mpdp()` and `suggest_k()` gain an `engine` argument. The new
  `"sparse"` engine uses a k-d tree neighbour search (RANN), a sparse affinity
  matrix (Matrix) and only the leading eigenpairs (RSpectra). The default
  `"auto"` keeps the dense engine up to 3000 rows, so earlier results are
  unchanged, and uses the sparse engine above that.
* The dense engine builds the neighbour graph with matrix operations instead
  of a double loop. The graph and the results are unchanged.

## FitVerse for distribution fitting

* `clusta(method = "parametric")` now uses FitVerse by default. The new
  default `fit_engine = "auto"` searches the 52 continuous families of
  FitVerse when it is installed and falls back quietly to the five
  fitdistrplus families otherwise. The returned `fit_engine` field records
  which engine was used. Use `fit_engine = "fitdistrplus"` to keep the
  earlier behaviour.
* `fit_dists` now accepts the short names `"norm"`, `"lnorm"`, `"exp"`,
  `"unif"` and `"triangle"` as well as FitVerse keys. Before, these names
  were rejected by FitVerse and the fit fell back to fitdistrplus.
* `mpdp()` and `spectral_mpdp()` gain a `fit_engine` argument. The default
  `"fitdistrplus"` reproduces earlier results. `"fitverse"` fits the eight
  standard S-MPDP candidates with FitVerse. The two triangular families are
  still fitted by clusta, because FitVerse places the mode of its right
  triangular family at the minimum. `clusta(method = "spectral",
  fit_engine = "fitverse")` passes the choice on.
* FitVerse stays in Suggests, so installing clusta stays light.

## Observation weights

* `clusta()` gains a `weights` argument for methods `"wcss"`, `"projection"`,
  `"estvar"` and `"sequence"`. The dynamic program minimises the weighted
  segment cost, the projection uses weighted principal components, and the
  centres, sums of squares and lower bound are weighted. The BIC is returned
  as `NA` for weighted fits.

## Other changes

* `mpdp()` results now include `all_aic`, the AIC of every candidate family.

* The unused `adjacency` argument of `clusta()` has been removed.

## Fixes since 1.0-1

* The Cauchy segment cost in `mpdp()` now uses the interval probability
  times the conditional standard deviation.
* Fitted objects and the Shiny app report both the requested and the
  occupied number of groups.
* Cluster summaries handle empty groups, and a zero lower bound is no longer
  treated as a certificate of optimality.

# clusta 1.0-1

This is the first release of `clusta`.

## Main methods

* `spectral_mpdp()` implements Spectral Mathematical Programming Dynamic
  Programming clustering, or S-MPDP. It unfolds multivariate data into a
  one-dimensional signal and finds cluster boundaries with dynamic programming.
* `mpdp()` applies the distribution-aware dynamic program to one variable.
* `clusta()` provides one interface for the `"wcss"`, `"projection"`,
  `"estvar"`, `"parametric"`, `"spectral"`, `"exact2d"`, `"sweep"`,
  `"sequence"`, and `"graph"` methods.
* The exact one-dimensional methods return globally optimal contiguous
  partitions for their stated objective.
* Multivariate WCSS results include a lower bound and an optimality gap when
  these quantities are available.

## S-MPDP results and diagnostics

* `spectral_mpdp()` returns an object of class `"smpdp"`.
* `print()` and `summary()` report the fitted distribution, boundaries,
  cluster sizes, graph connectivity, and assignment confidence.
* `plot()` and `autoplot()` provide cluster, signal, confidence, eigengap,
  similarity, and profile views.
* `suggest_k()` uses the Stage 1 eigengap as a guide to the number of clusters.
* `cluster_stability()` measures how consistently clusters reappear in
  bootstrap samples.
* `smpdp_sensitivity()` evaluates combinations of neighbourhood size and
  cluster count.
* `friedman_ranks()` compares methods across several datasets.

## Evaluation and comparison

* `cluster_metrics()` reports ARI, NMI, Silhouette, Purity, Accuracy,
  Calinski-Harabasz, Davies-Bouldin, and Dunn scores.
* `run_clustering_benchmarks()` compares a user-selected set of methods:
  S-MPDP, k-means, spectral clustering, HDBSCAN, agglomerative clustering,
  and, when `sClust` is installed, multi-level spectral clustering (MSC).
* `cluster_metrics()` can compute a selected subset of metrics. This avoids
  unnecessary distance calculations on large datasets.
* `clusta_elbow()` compares candidate cluster counts with WCSS, BIC,
  silhouette width, and the optimality gap.
* `clusta_compare()` provides a direct comparison with `kmeans()`.

## Distribution fitting

* `method = "parametric"` supports `fitdistrplus` and, when installed,
  `FitVerse`.
* `fit_engine = "best"` evaluates both engines and retains the result with the
  lower empirical weighted within-cluster spread.
* Fitting warnings no longer discard otherwise valid distribution fits.
* The selected family, fitted parameters, engine, and ranking table are stored
  in the result.

## Data and reproducibility

* The package includes the `glass`, `breast_cancer`, `raisin`, `rice`,
  `ceramic`, `image_segmentation`, `waveform`, `v_shape`, `cassini`, and
  `smpdp_toy` datasets.
* Generators are provided for two moons, a V-shape, concentric circles, a
  smiley shape, three spirals, and a Cassini shape.
* The test suite checks the exact dynamic-programming methods against exhaustive
  solutions on small examples.
* The bundled Shiny app uses package functions for its analyses and figures.
  Results shown in the app can also be reproduced from the R console.
* The app includes all six simulated benchmark datasets, the image
  segmentation and waveform data, method and metric selectors for benchmark
  comparisons, dataset-specific neighbourhood defaults, and cluster counts up
  to 50.
* The built-in Waveform dataset now starts with `k_neighbors = 50`.

## Reliability and safeguards

* S-MPDP checks whether the Stage 1 graph is disconnected or contains isolated
  observations.
* The Shiny app removes the selected label column from uploaded features. It
  rejects any overlap between labels and features. This prevents a numeric
  class column from leaking the known answer into the clustering.
* Standardised app analyses handle constant variables safely. PCA diagnostics
  omit zero-variance variables and name them in the interface. The analysis
  continues with the informative variables.
* Scaled projection clustering omits constant variables from PCA and gives
  them zero loadings in the returned full-length direction.
* Multivariate WCSS lower bounds now treat coordinates with fewer distinct
  values than clusters as zero-cost relaxed coordinates. Constant variables no
  longer interrupt otherwise valid fits.
* Bundled datasets are loaded in an isolated environment, so objects with the
  same name in a user's workspace cannot mask package data.
* Graph diagnostics are stored in each result and shown by its print method.
* Base and `ggplot2` plotting methods use the same result objects.
* Optional packages are used conditionally, so the core package remains light.
