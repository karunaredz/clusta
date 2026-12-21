# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# clusta  -  S-MPDP Explorer   (Shiny app bundled with the clusta package)
#
# Full clustering workflow in one place:
#   * load a built-in, simulated, or uploaded dataset
#   * run S-MPDP clustering (choose clusters and neighbourhood size)
#   * compare selected methods: k-means, spectral, HDBSCAN, agglomerative,
#       and optional multi-level spectral clustering (MSC)
#   * publication-quality plots with short written analysis under each:
#       cluster map (with optional ellipses), the 1-D signal, silhouette,
#       method-comparison chart, confusion matrix
#   * spectral diagnostics: assignment confidence, eigenvalue-gap plot and the
#       cluster-ordered similarity matrix (block-diagonal view)
#   * suggest the number of clusters (silhouette/ARI scan plus the spectral
#       gap), sensitivity sweep, bootstrap stability (per-cluster Jaccard),
#       PCA + variable importance, cluster profile heatmap
#   * eight metrics: ARI, NMI, Silhouette, Purity, Accuracy, CH, DB, Dunn,
#       and an overall ranking of the methods across them
#   * a Stage 1 graph-connectivity check on the Overview tab: the package warns
#       when the k-NN graph is disconnected, but Shiny discards warnings to the
#       console, and this is the one failure that returns a confident-looking
#       wrong answer, so the piece count is shown and escalated on screen
#   * the rest of the package on the same data: clusta() under its other eight
#       dynamic-programming strategies, clusta_compare() against k-means,
#       clusta_elbow() for choosing k, and mpdp() on a single variable, with a
#       selector for the parametric method's fitting engine (fitdistrplus,
#       FitVerse, or best-of-both scored on the data's own Wh*Sh)
#   * download plots (PNG, 300 dpi), labels and metrics
#
# The app adds no clustering logic of its own. Every number and every figure
# comes from a clusta function, so the "R code" tab can write out a script that
# reproduces the whole session from the console.
#
# Needs clusta (>= 1.0-1) for: the per-point confidence and the Stage 1
# affinity matrix and Laplacian eigenvalues returned by spectral_mpdp(). It
# also uses cluster_metrics(), suggest_k(), cluster_stability(),
# smpdp_sensitivity(), friedman_ranks(), and the plot methods.
#
# When installed, launch with:
#   shiny::runApp(system.file("app", package = "clusta"))
# For development from the package source tree:
#   shiny::runApp("inst/app")
# Needs:     shiny, bslib, ggplot2, clusta
# Optional:  DT, cluster, clue, dbscan, sClust
# =============================================================================

library(shiny)
library(bslib)
library(ggplot2)
library(clusta)

has_DT <- requireNamespace("DT", quietly = TRUE)
has_sClust <- requireNamespace("sClust", quietly = TRUE)

# Which clusta is actually installed? The app is developed alongside the
# package, so a library that is one build behind would otherwise fail at the
# call site with an opaque "unused argument" error. Probe the formals instead
# and degrade gracefully.
CLUSTA_VER        <- as.character(utils::packageVersion("clusta"))
CLUSTA_HAS_ENGINE <- "fit_engine" %in% names(formals(clusta))

# ---- house theme (light background) -----------------------------------------
clusta_theme <- bslib::bs_theme(
  version      = 5,
  bg           = "#eef3f9",
  fg           = "#0b2545",
  primary      = "#14427a",
  secondary    = "#64748b",
  success      = "#0f9d69",
  base_font    = bslib::font_google("Plus Jakarta Sans"),
  heading_font = bslib::font_google("Plus Jakarta Sans"),
  `navbar-bg`  = "#0b2545"
)

# colour-blind-safe cluster palette (Okabe-Ito)
CLUST_COLS <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
                "#D55E00", "#56B4E9", "#F0E442", "#000000",
                "#999999", "#44AA99")
clust_pal <- function(n) if (n <= length(CLUST_COLS)) CLUST_COLS[seq_len(n)] else
  grDevices::colorRampPalette(CLUST_COLS)(n)

# publication-quality ggplot theme
theme_pub <- function(base = 13) {
  theme_minimal(base_size = base) +
    theme(
      plot.title    = element_text(face = "bold", colour = "#0b2545"),
      plot.subtitle = element_text(colour = "#475569"),
      axis.title    = element_text(colour = "#334155"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e6ebf2"),
      legend.position  = "bottom",
      plot.margin = margin(12, 14, 10, 12)
    )
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Load package data into an isolated environment. This prevents an object with
# the same name in a user's global workspace from masking the bundled data.
load_clusta_data <- function(name) {
  e <- new.env(parent = emptyenv())
  utils::data(list = name, package = "clusta", envir = e)
  if (!exists(name, envir = e, inherits = FALSE))
    stop("Bundled dataset '", name, "' could not be loaded.")
  get(name, envir = e, inherits = FALSE)
}

# Keep true labels out of uploaded feature matrices. Numeric class columns are
# especially easy to include accidentally, which leaks the answer into the
# clustering and can make an uploaded file disagree with its bundled version.
prepare_uploaded_data <- function(df, features, label = "(none)") {
  labelled <- !is.null(label) && length(label) == 1L && label != "(none)"
  if (labelled && label %in% features)
    stop("The true-label column cannot also be used as a clustering feature.")
  if (!length(features)) stop("Select at least one numeric feature column.")
  X <- df[, features, drop = FALSE]
  if (!all(vapply(X, is.numeric, logical(1))))
    stop("All selected feature columns must be numeric.")
  list(X = X, truth = if (labelled) df[[label]] else NULL)
}

# Standardise safely for the app. A constant variable has no scale information,
# so centre it and represent it by zeros instead of creating NaN values.
standardise_features <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  centres <- colMeans(X)
  spreads <- apply(X, 2, stats::sd)
  if (any(!is.finite(centres)) || any(!is.finite(spreads)))
    stop("Features must contain finite numeric values before standardisation.")
  Z <- sweep(X, 2, centres, "-")
  variable <- spreads > sqrt(.Machine$double.eps)
  if (any(variable))
    Z[, variable] <- sweep(Z[, variable, drop = FALSE], 2,
                           spreads[variable], "/")
  if (any(!variable)) Z[, !variable] <- 0
  as.data.frame(Z, check.names = FALSE)
}

# Standardised PCA cannot divide a constant column by its zero standard
# deviation. Constant variables carry no PCA information, so omit them from
# this diagnostic only and report their names to the user.
pca_without_constant_columns <- function(X) {
  X <- as.matrix(X)
  s <- apply(X, 2, stats::sd)
  keep <- is.finite(s) & s > sqrt(.Machine$double.eps)
  if (sum(keep) < 2L)
    stop("PCA needs at least two non-constant numeric features.")
  list(
    fit = stats::prcomp(X[, keep, drop = FALSE], center = TRUE, scale. = TRUE),
    kept = colnames(X)[keep],
    omitted = colnames(X)[!keep]
  )
}

# Draw each ellipse around the dense centre of a cluster. A few distant points
# should not pull it away from most of the group.
cluster_ellipse <- function(x, y, level = 0.95, trim = 0.10, n = 90) {
  pts <- cbind(x, y)
  if (nrow(pts) < 4) return(NULL)
  ctr <- colMeans(pts); S <- stats::cov(pts)
  if (any(!is.finite(S)) || det(S) <= .Machine$double.eps) return(NULL)
  # drop the farthest points (outliers), then refit on the core
  md   <- stats::mahalanobis(pts, ctr, S)
  keep <- md <= stats::quantile(md, 1 - trim)
  if (sum(keep) >= 3) { core <- pts[keep, , drop = FALSE]
    ctr <- colMeans(core); S <- stats::cov(core) }
  if (any(!is.finite(S)) || det(S) <= .Machine$double.eps) return(NULL)
  ch    <- chol(S)
  r     <- sqrt(stats::qchisq(level, df = 2))
  theta <- seq(0, 2 * pi, length.out = n)
  ell   <- (cbind(cos(theta), sin(theta)) * r) %*% ch
  data.frame(A = ell[, 1] + ctr[1], B = ell[, 2] + ctr[2])
}

# short word grades for the analysis notes
grade_ari <- function(a) {
  if (is.na(a)) return("not available")
  if (a >= 0.90) "excellent" else if (a >= 0.70) "strong" else
    if (a >= 0.50) "fair" else "weak"
}

# custom CSS: coloured button-tabs, prominent sidebar, shorter value boxes,
# analysis note boxes.
app_css <- HTML("
:root { --bslib-value-box-min-height: 96px; }
body { background: #eef3f9; }
.navbar { box-shadow: 0 2px 10px rgba(11,37,69,.18); }

/* nav tabs styled as coloured buttons */
.nav-tabs, .nav.nav-underline { border-bottom: none !important; gap: 6px; padding: 6px 0 12px; flex-wrap: wrap; }
.nav-tabs .nav-link, .nav-underline .nav-link {
  border: 1px solid #d5e0ef !important; border-radius: 10px !important;
  background: #ffffff; color: #14427a !important; font-weight: 600;
  padding: 7px 13px; box-shadow: 0 1px 2px rgba(11,37,69,.06);
}
.nav-tabs .nav-link:hover, .nav-underline .nav-link:hover {
  background: #eaf1fb; border-color: #14427a !important;
}
.nav-tabs .nav-link.active, .nav-underline .nav-link.active {
  background: #14427a !important; color: #ffffff !important;
  border-color: #14427a !important; box-shadow: 0 3px 8px rgba(20,66,122,.35);
}

/* cards */
.card { border: 1px solid #e2e9f3; border-radius: 14px; box-shadow: 0 2px 10px rgba(11,37,69,.05); }
.card-header { background: #f7faff; font-weight: 700; color: #0b2545; }

/* value boxes: smaller boxes, smaller icon, prominent result below the label */
.bslib-value-box { min-height: 84px !important; }
.bslib-value-box .value-box-area { padding-top: .4rem !important; padding-bottom: .4rem !important; }
.bslib-value-box .value-box-title,
.bslib-value-box .value-box-area > :first-child {
  font-size: 1.02rem !important; font-weight: 700 !important;
  margin-bottom: 3px !important; opacity: .95 !important;
  line-height: 1.15 !important;
}
.bslib-value-box .value-box-value {
  font-size: 2.05rem !important; font-weight: 800 !important; line-height: 1.05 !important;
}
/* shrink the showcase icon so the box stays compact */
.bslib-value-box .value-box-showcase { padding: .2rem .4rem !important; max-width: 64px !important; }
.bslib-value-box .value-box-showcase .fa,
.bslib-value-box .value-box-showcase .fas,
.bslib-value-box .value-box-showcase i,
.bslib-value-box .value-box-showcase svg { font-size: 1.5rem !important; width: 1.5rem !important; height: 1.5rem !important; }

/* sidebar: prominent, colour-coded accordion headers */
.accordion-button { font-weight: 700 !important; color: #0b2545 !important; }
.accordion-item:nth-of-type(1) .accordion-button { background: #e3eefc !important; }
.accordion-item:nth-of-type(2) .accordion-button { background: #e2f7ee !important; }
.accordion-item:nth-of-type(3) .accordion-button { background: #fdf0dd !important; }
.accordion-item:nth-of-type(4) .accordion-button { background: #efe9fb !important; }
.accordion-button:not(.collapsed) { box-shadow: inset 0 -2px 0 rgba(20,66,122,.25); }

/* run button */
#run { background: #14427a; border: none; font-weight: 700; letter-spacing: .3px; }
#run:hover { background: #0b2545; }

/* thicker, easy-to-grab scrollbar in the left panel */
.sidebar, .sidebar-content, .bslib-sidebar-layout > .sidebar {
  scrollbar-width: auto !important; scrollbar-color: #14427a #dbe4f0 !important;
}
.sidebar::-webkit-scrollbar,
.sidebar-content::-webkit-scrollbar,
.bslib-sidebar-layout > .sidebar::-webkit-scrollbar { width: 16px !important; }
.sidebar::-webkit-scrollbar-track,
.sidebar-content::-webkit-scrollbar-track,
.bslib-sidebar-layout > .sidebar::-webkit-scrollbar-track { background: #dbe4f0; border-radius: 8px; }
.sidebar::-webkit-scrollbar-thumb,
.sidebar-content::-webkit-scrollbar-thumb,
.bslib-sidebar-layout > .sidebar::-webkit-scrollbar-thumb {
  background: #14427a; border-radius: 8px; border: 3px solid #dbe4f0; min-height: 40px;
}
.sidebar::-webkit-scrollbar-thumb:hover,
.sidebar-content::-webkit-scrollbar-thumb:hover,
.bslib-sidebar-layout > .sidebar::-webkit-scrollbar-thumb:hover { background: #0b2545; }

/* analysis + recommendation note */
.analysis-note {
  background: #f1f7ff; border-left: 4px solid #14427a; border-radius: 8px;
  padding: 10px 14px; margin: 12px 4px 2px; color: #243b53; font-size: .93rem; line-height: 1.45;
}
.analysis-note b { color: #0b2545; }
")

# built-in datasets: name -> loader returning list(X, truth, k, kn, scale)
builtin_loaders <- list(
  "Iris (150 x 4, 3 classes)" = function() list(X = iris[, 1:4], truth = iris$Species, k = 3, kn = 50, scale = FALSE),
  "Ceramic (88 x 17, 2 classes)" = function() { e <- load_clusta_data("ceramic")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 2, kn = 41, scale = FALSE) },
  "Glass (214 x 9, 6 classes)" = function() { e <- load_clusta_data("glass")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 6, kn = 9, scale = FALSE) },
  "Raisin (900 x 7, 2 classes)" = function() { e <- load_clusta_data("raisin")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 2, kn = 23, scale = FALSE) },
  "Breast cancer (569 x 30, 2 classes)" = function() { e <- load_clusta_data("breast_cancer")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 2, kn = 98, scale = FALSE) },
  "Rice (3810 x 7, 2 classes)" = function() { e <- load_clusta_data("rice")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 2, kn = 15, scale = TRUE) },
  "Image segmentation (2310 x 19, 7 classes)" = function() {
    e <- load_clusta_data("image_segmentation")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 7, kn = 47, scale = FALSE) },
  "Waveform (5000 x 21, 3 classes)" = function() {
    e <- load_clusta_data("waveform")
    list(X = e[, setdiff(names(e), "class")], truth = e$class, k = 3, kn = 50, scale = FALSE) },
  "Two moons (simulated)" = function() { d <- gen_two_moons(500)
    list(X = d[, c("x","y")], truth = d$class, k = 2, kn = 15, scale = FALSE) },
  "V-shape (simulated)" = function() { d <- load_clusta_data("v_shape")
    list(X = d[, c("x","y")], truth = d$class, k = 2, kn = 15, scale = FALSE) },
  "Concentric circles (simulated)" = function() { d <- gen_concentric_circles(1500)
    list(X = d[, c("x","y")], truth = d$class, k = 2, kn = 15, scale = FALSE) },
  "Three spirals (simulated)" = function() { d <- gen_three_spirals(900)
    list(X = d[, c("x","y")], truth = d$class, k = 3, kn = 13, scale = FALSE) },
  "Smiley shapes (simulated)" = function() { d <- gen_smiley()
    list(X = d[, c("x","y")], truth = d$class, k = 3, kn = 8, scale = FALSE) },
  "Cassini (simulated)" = function() { d <- load_clusta_data("cassini")
    list(X = d[, c("x","y")], truth = d$class, k = 3, kn = 10, scale = FALSE) }
)

benchmark_choices <- c("K-Means", "Spectral", "HDBSCAN", "Agglomerative", "MSC")
benchmark_default <- c("K-Means", "Spectral", "HDBSCAN", "Agglomerative",
                       if (has_sClust) "MSC")
metric_choices <- c("ARI", "NMI", "Silhouette", "Purity", "Accuracy",
                    "CH", "DB", "Dunn")
metric_default <- c("ARI", "NMI", "Silhouette", "Purity", "Accuracy")

note_ui <- function(id) uiOutput(id)

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- page_sidebar(
  title = tags$span(
    tags$img(src = "clusta_hex.svg", height = "46px", style = "vertical-align:middle;"),
    tags$span("S-MPDP Explorer",
              style = "color:#cbd5e1;font-weight:500;margin-left:12px;font-size:1rem;")),
  theme = clusta_theme,
  window_title = "clusta - S-MPDP Explorer",

  tags$head(tags$style(app_css)),

  sidebar = sidebar(
    width = 350,
    accordion(
      open = c("Data", "Clustering"),
      accordion_panel(
        "Data",
        radioButtons("src", "Data source",
                     c("Built-in / simulated" = "builtin", "Upload CSV" = "upload")),
        conditionalPanel("input.src == 'builtin'",
                         selectInput("builtin", "Dataset", choices = names(builtin_loaders))),
        conditionalPanel("input.src == 'upload'",
                         fileInput("file", "CSV file", accept = ".csv"),
                         uiOutput("feat_ui"), uiOutput("label_ui"),
                         helpText("The app removes the selected label column from the clustering features.")),
        checkboxInput("scale", "Standardise features (z-score)", FALSE)
      ),
      accordion_panel(
        "Clustering",
        numericInput("h", "Number of clusters (h)", 3, min = 2, max = 50, step = 1),
        sliderInput("kn", "Neighbourhood size (k_neighbors)", min = 2, max = 100, value = 15, step = 1),
        helpText("This is the main tuning setting. Larger values connect more of the graph. Smaller values keep the graph local."),
        selectInput("graph", "k-NN graph type",
                    c("Mutual (stricter, cleaner graph)" = "mutual",
                      "Union (looser, more connected)"   = "union")),
        checkboxInput("ellipse", "Draw cluster ellipses on the map", TRUE),
        checkboxInput("bench", "Compare against baseline methods", TRUE),
        helpText("Dense spectral methods can be slow on large datasets. The app turns off baseline comparisons for large built-in datasets. You can turn them on if needed."),
        actionButton("run", "Run clustering", class = "btn btn-primary w-100")
      ),
      accordion_panel(
        "Benchmark comparison",
        helpText("S-MPDP is always included. Click Run clustering to apply these choices. There is no separate benchmark button. Choose the methods and metrics for the comparison."),
        checkboxGroupInput("bench_methods", "Comparison methods",
                           choices = benchmark_choices,
                           selected = benchmark_default),
        helpText(if (has_sClust)
          "MSC is available through the optional sClust package."
          else "MSC requires the optional sClust package and will be skipped until it is installed."),
        checkboxGroupInput("rank_metrics", "Metrics to compute and rank",
                           choices = metric_choices,
                           selected = metric_default),
        helpText("Smaller DB values are better. Larger values are better for the other metrics. CH, DB, and Dunn are optional. They can change the average rank.")
      ),
      accordion_panel(
        "Suggest number of clusters",
        helpText("Runs S-MPDP for h = 2..max and scores each. Best h = highest silhouette (or ARI when labels exist)."),
        numericInput("kmax", "Maximum h to try", 8, min = 3, max = 50, step = 1),
        actionButton("run_ksearch", "Suggest h",
                     class = "btn btn-outline-primary w-100")
      ),
      accordion_panel(
        "Stability sweep",
        helpText("Sweeps k_neighbors x h and reports ARI. Can be slow on big data."),
        textInput("sweep_k", "k_neighbors grid", "5,10,15,20,30,40"),
        textInput("sweep_h", "h grid", "2,3,4"),
        actionButton("run_sweep", "Run sweep",
                     class = "btn btn-outline-primary w-100")
      ),
      accordion_panel(
        "Dynamic-programming methods",
        helpText("Run another clusta method on the selected dataset. These methods use the same dynamic-programming core."),
        selectInput("dp_method", "Method",
                    c("wcss - one variable, certified global"      = "wcss",
                      "projection - project to PC1, exact 1-D DP"  = "projection",
                      "estvar - estimation-variance objective"     = "estvar",
                      "parametric - fit a distribution, then DP"   = "parametric",
                      "spectral - S-MPDP through clusta()"         = "spectral",
                      "exact2d - global optimum, 2 vars, k = 2"    = "exact2d",
                      "sweep - direction sweep, 2 vars, any k"     = "sweep",
                      "sequence - ordered multivariate data"       = "sequence",
                      "graph - contiguity-constrained (MST)"       = "graph"),
                    selected = "projection"),
        numericInput("dp_k", "Number of clusters (k)", 3, min = 1, max = 50, step = 1),
        selectInput("dp_obj", "Objective (estvar only)",
                    c("neyman (Wh*Sh)" = "neyman", "gaussian" = "gaussian", "wcss" = "wcss")),
        checkboxInput("dp_scale", "Standardise before projecting", FALSE),
        selectInput("dp_engine", "Fitting engine (parametric only)",
                    c("fitdistrplus - 5 standard families"   = "fitdistrplus",
                      "FitVerse - 52 families"               = "fitverse",
                      "best of both, by empirical Wh*Sh"     = "best"),
                    selected = "fitdistrplus"),
        helpText(paste("The parametric method fits a distribution, then finds boundaries",
                       "on the fitted model. FitVerse provides more candidate families.",
                       "The 'best of both' choice runs both engines and keeps the",
                       "boundaries that score better on the data. This choice needs",
                       "FitVerse and a version of clusta that supports fit_engine.")),
        uiOutput("dp_var_ui"),
        numericInput("dp_cap", "Subsample cap for exact2d / sweep", 150,
                     min = 20, max = 1000, step = 10),
        helpText("exact2d and sweep test every separating direction. They can be slow on large data. The app runs them on a random sample of this size. Other methods use all rows."),
        actionButton("run_dp", "Run DP method",
                     class = "btn btn-outline-primary w-100")
      ),
      accordion_panel(
        "Bootstrap stability",
        helpText("Resample the data to see how often each cluster returns. Stability is measured with Jaccard overlap. This uses the current h and k_neighbors and may take a few minutes."),
        numericInput("boot_B", "Resamples (B)", 25, min = 5, max = 200, step = 5),
        actionButton("run_boot", "Run bootstrap",
                     class = "btn btn-outline-primary w-100")
      )
    ),
    tags$hr(),
    tags$small(tags$span(
      "clusta 1.0-1 | Karuna G. Reddy, Gabiriele Bulivou, M. G. M. Khan",
      style = "opacity:.6;"
    ))
  ),

  navset_card_tab(
    id = "tabs",
    nav_panel("Overview",
      layout_columns(fill = FALSE,
        value_box("Observations", textOutput("vb_n"), theme = "primary"),
        value_box("Groups (occupied / requested)", textOutput("vb_k"), theme = "secondary"),
        value_box("Best-fit distribution", textOutput("vb_dist"), theme = "success"),
        value_box("S-MPDP accuracy (ARI)", textOutput("vb_ari"), theme = "primary"),
        value_box("Graph pieces", textOutput("vb_comp"), theme = "secondary")),
      uiOutput("frag_alert"),
      card(card_header("Summary"), verbatimTextOutput("summary"))
    ),
    nav_panel("Method",
      card(full_screen = TRUE,
           card_header("What clusta does, step by step"),
           div(style = "padding:6px 16px 18px; max-width:900px; line-height:1.55;", HTML(
"<h4 style='color:#0b2545;'>In one line</h4>
<p>clusta finds groups in data. Its main method, S-MPDP, is designed for
non-convex shapes such as rings, spirals, and crescents.</p>

<h4 style='color:#0b2545;'>The idea in plain words</h4>
<p>Hard shapes are difficult to split in their original space. So clusta first
straightens the data out onto a single line, in a way that keeps points of the
same group close together. Then it makes the cuts on that line. Cutting on a
line is a problem we can solve exactly.</p>

<h4 style='color:#0b2545;'>Stage 1: unfold the data to a line</h4>
<ol>
  <li>Work out the distance between every pair of points.</li>
  <li>For each point, look at its nearest neighbours and build a graph that
      joins nearby points. This graph represents local structure in the data.</li>
  <li>Turn that graph into a form the maths can work with, the normalised
      Laplacian, and take its eigenvectors. This is the spectral step.</li>
  <li>Weight those eigenvectors by how much structure they carry, then reduce
      everything down to a single one dimensional signal with PCA.</li>
  <li>Points in the same natural group now sit close together on this line.</li>
</ol>

<h4 style='color:#0b2545;'>Stage 2: cut the line in the best place</h4>
<ol>
  <li>Fit a set of standard distributions to the 1D signal and keep the one
      that fits best, judged by AIC.</li>
  <li>Using that distribution, a dynamic program searches for the cut points
      that make the groups as tight as possible. It minimises the total
      weighted spread inside the clusters.</li>
  <li>On one dimension this search gives the best possible cuts for the fitted
      shape. Each point is then labelled by which section it falls in.</li>
</ol>
<p style='color:#475569;'>Note on wording: the cutting step is optimal for the
1D signal. It is not a claim that the whole multivariate problem is solved to
the global optimum.</p>

<p style='color:#475569;'>Why the best-fit distribution is often <b>UNIF</b>:
Stage 1 can place each group in a tight part of the range and leave little mass
between the groups. Standard bell-shaped or skewed curves may not describe
this pattern well. The uniform distribution makes no claim about where the
mass lies within the range. Its evenly spaced cuts can then fall in the gaps.
In this setting, a UNIF result is not by itself a fitting failure.</p>

<h4 style='color:#0b2545;'>How to use the app</h4>
<ol>
  <li>Pick a dataset on the left, or upload your own CSV and choose the feature
      columns and, if you have them, the true labels.</li>
  <li>Set the number of clusters and the neighbourhood size, then click Run
      clustering. Not sure how many clusters? Use the Suggest k tab.</li>
  <li>Read the Cluster map and the 1D signal to see the grouping.</li>
  <li>Check the Confidence tab to see which points sit near a boundary, and the
      Eigen gap and Similarity tabs for the spectral view of the structure.</li>
  <li>Choose the comparison methods and metrics in Benchmark comparison. The
      Accuracy tab can compare clusta against k-means, spectral, HDBSCAN,
      agglomerative and optional multi-level spectral clustering, then give an
      exploratory average rank across the metrics you selected.</li>
  <li>Use Silhouette, Confusion, PCA and variables, and Cluster profiles for a
      closer look. The Stability tab sweeps the settings. The Bootstrap tab
      resamples the data to measure how often each cluster returns.</li>
  <li>The DP methods tab runs the rest of the package on the same data: the
      other dynamic-programming strategies, a head-to-head against k-means, an
      elbow scan for k, and the one-variable MP-DP.</li>
  <li>Download any plot as a picture, and the labels or scores as a CSV.</li>
</ol>

<h4 style='color:#0b2545;'>Beyond S-MPDP</h4>
<p>S-MPDP is the main method, but the same dynamic-programming engine
solves several other problems, and they are all on the DP methods tab. With one
variable it returns the certified best possible clustering. With two variables
and two clusters it does the same in the full plane. For ordered data, for
spatial data on a neighbourhood graph, or for a survey-style
estimation-variance objective, there is a strategy for each.</p>
<p>Most of these methods report a <b>certified gap</b>. It bounds how far the
answer can be from the best WCSS value. A gap of zero certifies the optimum.
The gap is not reported for S-MPDP or the parametric method because they use a
different objective. For sweep with three or more clusters, the gap applies to
solutions separated by parallel lines. The two plane-exact methods test every
separating direction and can be slow. The app uses a sample by default. The
sample limit is in the sidebar, and the panel reports when it is used.</p>

<h4 style='color:#0b2545;'>The main setting</h4>
<p>Neighbourhood size, k_neighbors, is the main setting. A larger value joins the
graph more, a smaller value keeps it local. Fifteen is a sensible place to
start, but the useful value is data-dependent and the range is wide: the
benchmark runs use 8 for the smiley shapes and 98 for the breast-cancer data.
Sweep it on the Stability tab.</p>
<p>If the value is too small, the graph can break into <b>disconnected
pieces</b>. The resulting signal may then be misleading. One possible sign is
an extremely unbalanced result, with almost every point in one cluster. The
Overview tab reports the number of graph pieces and warns when there is more
than one. Raise k_neighbors until the graph is connected.</p>

<h4 style='color:#0b2545;'>The scores you see</h4>
<p>ARI, NMI, Purity and Accuracy compare your clusters to the true labels, so
higher is better. Silhouette measures how tight and separated the clusters are
using plain distance, so it can read low for curved shapes even when the
labels are right.</p>
<p>Three further internal scores need no labels and are in the Accuracy table
rather than the bar chart, because they are on their own scales.
Calinski-Harabasz (higher is better) and Dunn (higher is better) both
reward tight, well-separated clusters. <b>Davies-Bouldin is the exception:
lower is better.</b> The overall ranking across metrics takes care of that
inversion for you, but read the raw column with it in mind.</p>"
           ))
      )
    ),
    nav_panel("Cluster map",
      card(full_screen = TRUE,
           card_header("S-MPDP clusters",
                       downloadButton("dl_map", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_map", height = "520px"), note_ui("note_map"))
    ),
    nav_panel("1-D signal",
      card(full_screen = TRUE,
           card_header("Spectral 1-D signal with optimum boundaries",
                       downloadButton("dl_sig", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_signal", height = "480px"), note_ui("note_signal"))
    ),
    nav_panel("Confidence",
      card(full_screen = TRUE,
           card_header("Assignment confidence (distance to the nearest boundary)",
                       downloadButton("dl_conf", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_conf_map", height = "520px"), note_ui("note_conf_map"))
    ),
    nav_panel("Eigen gap",
      card(full_screen = TRUE,
           card_header("Eigenvalue spectrum and the spectral gap",
                       downloadButton("dl_eigen", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_eigen", height = "460px"), note_ui("note_eigen"))
    ),
    nav_panel("Similarity",
      card(full_screen = TRUE,
           card_header("Neighbourhood similarity matrix, ordered by cluster",
                       downloadButton("dl_affin", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_affin", height = "540px"), note_ui("note_affin"))
    ),
    nav_panel("Accuracy",
      layout_columns(col_widths = c(7, 5),
        card(full_screen = TRUE,
             card_header("Method comparison",
                         downloadButton("dl_metrics", "CSV", class = "btn-sm float-end")),
             if (has_DT) DT::DTOutput("tbl_metrics") else tableOutput("tbl_metrics2")),
        card(full_screen = TRUE,
             card_header("Metric comparison chart",
                         downloadButton("dl_bar", "PNG", class = "btn-sm float-end")),
             plotOutput("plot_bar", height = "440px"))),
      card(full_screen = TRUE,
           card_header("Overall ranking across the metrics",
                       downloadButton("dl_ranks", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_ranks", height = "320px"), note_ui("note_ranks"))
    ),
    nav_panel("Silhouette",
      card(full_screen = TRUE,
           card_header("Silhouette by cluster",
                       downloadButton("dl_sil", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_sil", height = "480px"), note_ui("note_sil"))
    ),
    nav_panel("Confusion",
      card(full_screen = TRUE,
           card_header("Predicted vs true classes"),
           plotOutput("plot_conf", height = "460px"), note_ui("note_conf"))
    ),
    nav_panel("Suggest k",
      layout_columns(fill = FALSE,
        value_box("Recommended clusters", textOutput("vb_bestk"), theme = "success"),
        value_box("Selection rule", textOutput("vb_krule"), theme = "secondary"),
        value_box("Spectral gap says", textOutput("vb_kgap"), theme = "primary")),
      card(full_screen = TRUE,
           card_header("Choosing the number of clusters",
                       downloadButton("dl_ksearch", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_ksearch", height = "440px"))
    ),
    nav_panel("Stability",
      card(full_screen = TRUE,
           card_header("Sensitivity across k_neighbors x h",
                       downloadButton("dl_sweep", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_sweep", height = "480px"), note_ui("note_sweep"))
    ),
    nav_panel("Bootstrap",
      layout_columns(fill = FALSE,
        value_box("Overall stability", textOutput("vb_boot"), theme = "success"),
        value_box("Resamples", textOutput("vb_bootB"), theme = "secondary")),
      card(full_screen = TRUE,
           card_header("Bootstrap cluster stability (per-cluster Jaccard)",
                       downloadButton("dl_boot", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_boot", height = "460px"), note_ui("note_boot")),
      card(card_header("Per-cluster bootstrap results"),
           tableOutput("boot_table"))
    ),
    nav_panel("PCA & variables",
      layout_columns(col_widths = c(6, 6),
        card(full_screen = TRUE,
             card_header("PCA biplot (clusters + variable loadings)",
                         downloadButton("dl_biplot", "PNG", class = "btn-sm float-end")),
             plotOutput("plot_biplot", height = "440px")),
        card(full_screen = TRUE, card_header("Variance explained (scree)"),
             plotOutput("plot_scree", height = "440px"))),
      uiOutput("note_pca"),
      card(full_screen = TRUE,
           card_header("Variable importance for the clusters",
                       downloadButton("dl_imp", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_imp", height = "400px"))
    ),
    nav_panel("Cluster profiles",
      card(full_screen = TRUE,
           card_header("What defines each cluster (standardised feature means)",
                       downloadButton("dl_profile", "PNG", class = "btn-sm float-end")),
           plotOutput("plot_profile", height = "540px"), note_ui("note_profile"))
    ),
    nav_panel("DP methods",
      layout_columns(fill = FALSE,
        value_box("Method", textOutput("vb_dp_method"), theme = "primary"),
        value_box("Total within-SS", textOutput("vb_dp_wss"), theme = "secondary"),
        value_box("Optimality gap", textOutput("vb_dp_gap"), theme = "success")),
      navset_card_tab(
        nav_panel("Clusters",
          card(full_screen = TRUE,
               card_header("Clustering from the DP engine",
                           downloadButton("dl_dp", "PNG", class = "btn-sm float-end")),
               plotOutput("plot_dp", height = "460px"), note_ui("note_dp"))),
        nav_panel("Result",
          card(card_header("Printed result"), verbatimTextOutput("dp_print"))),
        nav_panel("Against k-means",
          card(card_header("clusta_compare(): same data, same k"),
               tableOutput("dp_compare"), note_ui("note_dp_compare"))),
        nav_panel("Choosing k",
          card(full_screen = TRUE,
               card_header("clusta_elbow(): WCSS, BIC and silhouette across k",
                           downloadButton("dl_elbow", "PNG", class = "btn-sm float-end")),
               plotOutput("plot_elbow", height = "380px"),
               tableOutput("dp_elbow_tab"))),
        nav_panel("One variable (MP-DP)",
          card(full_screen = TRUE,
               card_header("mpdp(): distribution-aware DP on a single variable"),
               verbatimTextOutput("mpdp_print"),
               plotOutput("plot_mpdp", height = "360px"), note_ui("note_mpdp")))
      )
    ),
    nav_panel("Assignments",
      card(full_screen = TRUE,
           card_header("Cluster assignments",
                       downloadButton("dl_labels", "CSV", class = "btn-sm float-end")),
           if (has_DT) DT::DTOutput("tbl_labels") else tableOutput("tbl_labels2"))
    ),
    nav_panel("R code",
      card(card_header("Reproduce this run in R"), verbatimTextOutput("rcode"))
    )
  )
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {

  uploaded <- reactive({ req(input$src == "upload", input$file)
    read.csv(input$file$datapath, stringsAsFactors = TRUE) })

  output$feat_ui <- renderUI({
    df <- uploaded(); num <- names(df)[vapply(df, is.numeric, logical(1))]
    if (!is.null(input$label) && input$label != "(none)")
      num <- setdiff(num, input$label)
    old <- isolate(input$feat)
    selected <- if (is.null(old)) num else intersect(old, num)
    if (!length(selected)) selected <- num
    selectInput("feat", "Feature columns", choices = num, selected = selected,
                multiple = TRUE) })
  output$label_ui <- renderUI({
    df <- uploaded()
    selectInput("label", "True-label column (optional)", choices = c("(none)", names(df)), selected = "(none)") })

  observeEvent(input$builtin, {
    ld <- builtin_loaders[[input$builtin]]()
    updateNumericInput(session, "h", value = ld$k,
                       max = max(2, min(50, nrow(ld$X) - 1)))
    updateSliderInput(session, "kn", value = ld$kn, max = max(50, min(150, nrow(ld$X) - 1)))
    updateCheckboxInput(session, "scale", value = isTRUE(ld$scale))
    if (nrow(ld$X) >= 2500) {
      updateCheckboxInput(session, "bench", value = FALSE)
      updateCheckboxGroupInput(session, "rank_metrics",
                               selected = setdiff(metric_default, "Silhouette"))
      showNotification(
        "Baseline comparisons and pairwise-distance metrics are off for this large dataset. Dense spectral comparisons, Silhouette, and Dunn can use substantial memory. Turn them on only if your computer can support them.",
        type = "warning", duration = 10
      )
    } else {
      updateCheckboxGroupInput(session, "rank_metrics", selected = metric_default)
    }
  }, ignoreInit = FALSE)

  current_data <- reactive({
    if (input$src == "builtin") { ld <- builtin_loaders[[input$builtin]]()
      list(X = as.data.frame(ld$X), truth = ld$truth)
    } else {
      df <- uploaded(); req(input$feat)
      tryCatch(
        prepare_uploaded_data(df, input$feat, input$label),
        error = function(e) {
          validate(need(FALSE, conditionMessage(e)))
        }
      )
    }
  })

  results <- eventReactive(input$run, {
    dat <- current_data(); X <- dat$X
    if (isTRUE(input$scale)) X <- standardise_features(X)
    selected_metrics <- input$rank_metrics
    validate(need(ncol(X) >= 1, "Pick at least one feature."),
             need(input$kn < nrow(X), "k_neighbors must be smaller than n."),
             need(input$h < nrow(X), "the number of clusters must be smaller than n."),
             need(length(selected_metrics) >= 1, "Select at least one metric."))
    mut <- identical(input$graph, "mutual")
    withProgress(message = "Running S-MPDP...", value = 0.3, {
      set.seed(12345)
      sm <- spectral_mpdp(X, h = input$h, k_neighbors = input$kn, mutual = mut)
      pred <- sm$cluster_results$cluster; mp <- attr(sm, "mpdp")
      preds <- list("S-MPDP" = pred)
      if (isTRUE(input$bench) && length(input$bench_methods)) {
        incProgress(0.4, detail = "selected comparison methods")
        base_preds <- tryCatch(
          run_clustering_benchmarks(X, L = input$h, k_neb = input$kn,
                                    mutual = mut, methods = input$bench_methods),
          error = function(e) {
            showNotification(paste("Benchmark comparison failed:", conditionMessage(e)),
                             type = "error", duration = 10)
            list()
          })
        preds <- c(preds, base_preds)
      }
      incProgress(0.2, detail = "metrics")
      truth <- dat$truth
      metrics <- lapply(preds, function(p) {
        cluster_metrics(X, truth, p, metrics = selected_metrics)
      })
      list(X = X, truth = truth, pred = pred, mp = mp, signal = attr(sm, "signal"),
           settings = attr(sm, "settings"),   # carries n_components / n_isolated
           affinity = attr(sm, "affinity"), eigenvalues = attr(sm, "eigenvalues"),
           conf = sm$cluster_results$confidence,   # per-point confidence from the package
           preds = preds, metrics = do.call(rbind, metrics),
           selected_metrics = selected_metrics,
           k = input$h, kn = input$kn, mutual = mut)
    })
  })

  # ---- per-point assignment confidence (computed by the clusta package) ----
  # spectral_mpdp() now returns the confidence directly, so the app and the
  # package always agree. 0 = on a boundary (uncertain), 1 = cluster centre.
  confidence <- reactive({ list(conf = results()$conf) })

  map_coords <- reactive({
    r <- results(); X <- as.matrix(r$X)
    if (ncol(X) == 2) data.frame(A = X[, 1], B = X[, 2],
                                 ax = colnames(X)[1] %||% "x", bx = colnames(X)[2] %||% "y")
    else { pr <- stats::prcomp(X, center = TRUE, scale. = FALSE)
      ve <- round(100 * pr$sdev^2 / sum(pr$sdev^2), 1)
      data.frame(A = pr$x[, 1], B = pr$x[, 2],
                 ax = sprintf("PC1 (%.1f%%)", ve[1]), bx = sprintf("PC2 (%.1f%%)", ve[2])) }
  })

  # ---- Overview -----------------------------------------------------------
  output$vb_n    <- renderText({ nrow(results()$X) })
  output$vb_k    <- renderText({
    r <- results()
    sprintf("%d / %d", length(unique(r$pred)), r$k)
  })
  output$vb_dist <- renderText({ toupper(results()$mp$distr) })
  output$vb_ari  <- renderText({ a <- results()$metrics["S-MPDP", "ARI"]
    if (is.na(a)) "n/a (no labels)" else sprintf("%.3f", a) })

  # ---- Stage 1 graph connectivity ------------------------------------------
  # The package warns when the k-NN graph is disconnected, but a Shiny app
  # discards warnings to the console where nobody sees them. This is the one
  # failure mode that produces a confident-looking wrong answer: the unfolding
  # then describes whichever component dominates and the cuts can land
  # anywhere, so it is surfaced on screen instead.
  graph_health <- reactive({
    st <- results()$settings
    nc <- st$n_components %||% NA_integer_
    ni <- st$n_isolated   %||% NA_integer_
    k  <- results()$k
    # More pieces than clusters asked for is the case that actually breaks the
    # result: the unfolding cannot represent them all, so at least one piece
    # gets folded onto another and the cuts follow whichever dominates. A
    # handful of isolated points with the piece count still <= k is usually
    # absorbed harmlessly, so it is flagged but not raised to an error.
    list(nc = nc, ni = ni,
         bad = isTRUE(is.finite(nc) && nc > 1L),
         severe = isTRUE(is.finite(nc) && nc > k))
  })

  output$vb_comp <- renderText({
    g <- graph_health()
    if (!is.finite(g$nc)) return("n/a")
    sprintf("%d%s", g$nc, if (isTRUE(g$ni > 0L)) sprintf(" (%d isolated)", g$ni) else "")
  })

  output$frag_alert <- renderUI({
    g <- graph_health()
    if (!isTRUE(g$bad)) return(NULL)
    div(style = paste0("margin:0 0 14px; padding:12px 16px; border-radius:6px;",
                       "border-left:5px solid ",
                       if (g$severe) "#b91c1c;" else "#b45309;",
                       "background:", if (g$severe) "#fef2f2;" else "#fffbeb;",
                       " color:#1f2937; max-width:900px; line-height:1.5;"),
        HTML(sprintf(
          paste0("<b>The Stage 1 graph is not connected: %d separate pieces%s.</b> ",
                 "The 1-D unfolding then describes whichever piece dominates, so the ",
                 "cut points can land almost anywhere and the clustering below may be ",
                 "misleading even when it looks confident. A common sign is ",
                 "is one cluster holding nearly every point. %s"),
          g$nc,
          if (isTRUE(g$ni > 0L)) sprintf(", including %d isolated point(s)", g$ni) else "",
          if (g$severe)
            sprintf(paste0("There are more pieces than the %d clusters requested, so at ",
                           "least one piece has been folded onto another. Raise ",
                           "<b>k_neighbors</b> until this box reports one piece, or lower ",
                           "it if the pieces are the structure you want, before reading ",
                           "anything below."), results()$k)
          else
            sprintf(paste0("The count is still within the %d clusters requested, so this ",
                           "is usually absorbed harmlessly. Raise <b>k_neighbors</b> and ",
                           "check that the labels do not move."), results()$k))))
  })

  observeEvent(results(), {
    g <- graph_health()
    if (isTRUE(g$bad))
      showNotification(
        sprintf("Stage 1 graph has %d disconnected pieces - raise k_neighbors (see Overview).",
                g$nc),
        type = if (g$severe) "error" else "warning", duration = 12)
  })

  output$summary <- renderPrint({
    r <- results()
    cat("S-MPDP clustering\n")
    cat("  observations :", nrow(r$X), "  features:", ncol(r$X), "\n")
    cat("  clusters (h) :", r$k, "  k_neighbors:", r$kn,
        "  graph:", if (r$mutual) "mutual" else "union", "\n")
    g <- graph_health()
    if (is.finite(g$nc))
      cat("  graph pieces :", g$nc,
          if (isTRUE(g$ni > 0L)) sprintf(" (%d isolated point(s))", g$ni) else "",
          if (isTRUE(g$bad)) "  <-- raise k_neighbors" else "", "\n")
    cat("  best-fit dist:", r$mp$distr, sprintf("(Akaike weight %.1f%%)\n", r$mp$fit_percent))
    cat("  boundaries   :", paste(round(r$mp$OSB, 2), collapse = ", "), "\n\n")
    if (!is.null(r$truth)) { cat("Accuracy vs true labels (S-MPDP):\n")
      print(r$metrics["S-MPDP", , drop = FALSE])
    } else cat("No true labels supplied. Showing internal metrics only.\n")
  })

  # ---- Cluster map (with optional ellipses) -------------------------------
  plot_map <- reactive({
    r <- results(); co <- map_coords()
    df <- data.frame(co, cluster = factor(r$pred))
    p <- ggplot(df, aes(A, B, colour = cluster))
    if (isTRUE(input$ellipse)) {
      ells <- do.call(rbind, lapply(levels(df$cluster), function(cl) {
        sub <- df[df$cluster == cl, ]
        e <- cluster_ellipse(sub$A, sub$B)
        if (is.null(e)) NULL else { e$cluster <- factor(cl, levels = levels(df$cluster)); e }
      }))
      if (!is.null(ells) && nrow(ells) > 0)
        p <- p + geom_polygon(data = ells, aes(A, B, fill = cluster, colour = cluster),
                              alpha = 0.16, linewidth = 1, linetype = "solid",
                              show.legend = FALSE) +
          scale_fill_manual(values = clust_pal(nlevels(df$cluster)), guide = "none")
    }
    p <- p + geom_point(size = 2, alpha = 0.9)
    p + scale_colour_manual(values = clust_pal(nlevels(df$cluster))) +
      labs(title = "S-MPDP clusters", x = df$ax[1], y = df$bx[1], colour = "Cluster") +
      coord_equal() + theme_pub()
  })
  output$plot_map <- renderPlot(plot_map())

  output$note_map <- renderUI({
    r <- results(); sil <- r$metrics["S-MPDP", "Silhouette"]; ari <- r$metrics["S-MPDP", "ARI"]
    sep <- if (is.na(sil)) "of unknown compactness" else
      if (sil >= 0.5) "compact and well separated" else
        if (sil >= 0.25) "moderately separated" else
          "overlapping in plain Euclidean space, which is normal for non-convex shapes"
    txt <- sprintf("The %d clusters look <b>%s</b> (average silhouette %.2f).",
                   length(unique(r$pred)), sep, ifelse(is.na(sil), NA, sil))
    if (!is.na(ari))
      txt <- paste(txt, sprintf("Against the true labels, recovery is <b>%s</b> (ARI %.2f).",
                                grade_ari(ari), ari))
    rec <- if (!is.na(ari) && ari >= 0.7)
      "These settings work well. Keep this k_neighbors value, or confirm the cluster count on the Suggest k tab."
    else "Try other k_neighbors values on the Stability tab, or a different h on the Suggest k tab."
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- 1-D signal ---------------------------------------------------------
  plot_signal <- reactive({
    r <- results()
    df <- data.frame(signal = r$signal, cluster = factor(r$pred))
    bnds <- r$mp$OSB[-length(r$mp$OSB)]
    ggplot(df, aes(signal, fill = cluster)) +
      geom_histogram(bins = 40, colour = "white", alpha = 0.9) +
      geom_vline(xintercept = bnds, linetype = "dashed", colour = "#0b2545") +
      scale_fill_manual(values = clust_pal(nlevels(df$cluster))) +
      labs(title = "Spectral 1-D signal", subtitle = "dashed lines = optimum cluster boundaries",
           x = "1-D signal (0-100)", y = "count", fill = "Cluster") + theme_pub()
  })
  output$plot_signal <- renderPlot(plot_signal())

  output$note_signal <- renderUI({
    r <- results(); bnds <- round(r$mp$OSB[-length(r$mp$OSB)], 1)
    txt <- sprintf(paste("Stage 1 unfolds the data to a 1-D signal best described by a <b>%s</b>",
                         "distribution (Akaike weight %.0f%%). The dynamic program then places the",
                         "boundaries at <b>%s</b>."),
                   r$mp$distr, r$mp$fit_percent, paste(bnds, collapse = ", "))
    rec <- paste("Clear gaps on this line support a clean split.",
                 "Heavy overlap suggests that k_neighbors may need to change.")
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- Assignment confidence ----------------------------------------------
  # Cluster map where each point fades and shrinks the closer it sits to a
  # cluster boundary on the 1-D signal. Solid, full-size points are confident.
  plot_conf_map <- reactive({
    r <- results(); co <- map_coords(); cf <- confidence()
    df <- data.frame(co, cluster = factor(r$pred), conf = cf$conf)
    ggplot(df, aes(A, B, colour = cluster)) +
      geom_point(aes(alpha = conf, size = conf)) +
      scale_colour_manual(values = clust_pal(nlevels(df$cluster))) +
      scale_alpha(range = c(0.18, 0.95), guide = "none") +
      scale_size(range = c(1.1, 3.2), guide = "none") +
      labs(title = "Assignment confidence",
           subtitle = "faded, smaller points sit near a cluster boundary (less certain)",
           x = df$ax[1], y = df$bx[1], colour = "Cluster") +
      coord_equal() + theme_pub()
  })
  output$plot_conf_map <- renderPlot(plot_conf_map())

  output$note_conf_map <- renderUI({
    r <- results(); cf <- confidence()
    lowfrac <- mean(cf$conf < 0.2) * 100
    byc <- tapply(cf$conf, factor(r$pred), mean)
    weak <- names(which.min(byc))
    txt <- sprintf(paste("Each point's confidence is its distance, on the 1-D signal, to the nearest",
                         "cluster cut. Mean confidence is <b>%.2f</b> on a 0 to 1 scale, and <b>%.0f%%</b>",
                         "of points sit close to a boundary (confidence below 0.2). Cluster <b>%s</b>",
                         "holds the most borderline points."),
                   mean(cf$conf), lowfrac, weak)
    rec <- paste("Points near a boundary are more likely to switch when the settings change.",
                 "If there are many, try another k_neighbors value or check the Suggest k tab.",
                 "The confidence score is calculated from the 1-D signal.")
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- Eigenvalue spectrum and spectral gap -------------------------------
  eigen_info <- reactive({
    # Stage 1 ranks eigenvectors by DECREASING ABSOLUTE eigenvalue, so the gap
    # is read on that scale, exactly as clusta::suggest_k() does. Using signed
    # differences would report a negative "gap" wherever the spectrum turns
    # back upwards, and could pick the wrong k.
    r <- results(); ev <- abs(r$eigenvalues)
    m   <- min(length(ev) - 1, 15)                 # show up to 15 leading values
    top <- ev[seq_len(m + 1)]
    gaps <- -diff(top)                             # gap between value i and i+1
    gpos <- which.max(gaps)                        # eigengap heuristic: k = gpos
    list(top = top, m = m, gaps = gaps, gpos = gpos)
  })
  plot_eigen <- reactive({
    r <- results(); ei <- eigen_info()
    df <- data.frame(idx = seq_len(ei$m + 1), value = ei$top)
    ymid <- (ei$top[ei$gpos] + ei$top[ei$gpos + 1]) / 2
    ggplot(df, aes(idx, value)) +
      annotate("rect", xmin = ei$gpos, xmax = ei$gpos + 1, ymin = -Inf, ymax = Inf,
               fill = "#E69F00", alpha = 0.14) +
      annotate("segment", x = ei$gpos + 0.5, xend = ei$gpos + 0.5,
               y = ei$top[ei$gpos + 1], yend = ei$top[ei$gpos],
               colour = "#B8860B", linewidth = 1.1,
               arrow = arrow(ends = "both", length = unit(0.16, "cm"))) +
      annotate("text", x = ei$gpos + 0.6, y = ymid, hjust = 0,
               label = sprintf("largest gap\nk = %d", ei$gpos), size = 3.6, colour = "#8a6100") +
      geom_line(colour = "#14427a", linewidth = 0.9) +
      geom_point(size = 3, colour = "#14427a") +
      geom_vline(xintercept = r$k, linetype = "dashed", colour = "#0f9d69") +
      annotate("text", x = r$k, y = min(ei$top), label = sprintf("your h = %d", r$k),
               vjust = 1.4, hjust = if (r$k > ei$gpos) 1.1 else -0.1, size = 3.4, colour = "#0f9d69") +
      scale_x_continuous(breaks = df$idx) +
      labs(title = "Eigenvalue spectrum of the normalised Laplacian",
           subtitle = "a large drop after the k-th eigenvalue points to k clusters",
           x = "eigenvalue index", y = "|eigenvalue|") + theme_pub()
  })
  output$plot_eigen <- renderPlot(plot_eigen())

  output$note_eigen <- renderUI({
    r <- results(); ei <- eigen_info()
    agree <- if (ei$gpos == r$k) "This matches the number of clusters you are using."
      else sprintf("You are using h = %d, so the two differ. Worth a look on the Suggest k tab.", r$k)
    txt <- sprintf(paste("The eigenvalue gap, a standard spectral rule, is largest after eigenvalue",
                         "<b>%d</b>, which suggests <b>%d</b> clusters. %s"),
                   ei$gpos, ei$gpos, agree)
    rec <- paste("This spectral diagnostic is separate from silhouette and ARI.",
                 "A clear gap supports that number of groups.")
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- Similarity matrix, ordered by cluster ------------------------------
  affin_data <- reactive({
    r <- results(); A <- r$affinity
    ord <- order(r$pred, r$signal)                 # cluster first, then position on signal
    A <- A[ord, ord]; lab <- r$pred[ord]
    diag(A) <- max(A, na.rm = TRUE)                 # solid self-similarity (no white streak)
    n <- nrow(A); maxshow <- 600; sub <- FALSE
    if (n > maxshow) { sel <- round(seq(1, n, length.out = maxshow))
      A <- A[sel, sel]; lab <- lab[sel]; n <- length(sel); sub <- TRUE }
    list(A = A, lab = lab, n = n, sub = sub)
  })
  plot_affin <- reactive({
    ad <- affin_data(); n <- ad$n
    df <- expand.grid(i = seq_len(n), j = seq_len(n))
    df$w <- as.vector(ad$A)
    brk <- cumsum(rle(ad$lab)$lengths); brk <- brk[-length(brk)] + 0.5   # block edges
    ggplot(df, aes(i, j, fill = w)) +
      geom_raster() +
      { if (length(brk)) geom_vline(xintercept = brk, colour = "#0b2545", linewidth = 0.4) } +
      { if (length(brk)) geom_hline(yintercept = brk, colour = "#0b2545", linewidth = 0.4) } +
      scale_fill_gradient(low = "#ffffff", high = "#14427a", name = "similarity") +
      scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
      coord_equal() +
      labs(title = "Similarity matrix (ordered by cluster)",
           subtitle = "bright blocks on the diagonal mean the clusters are well separated",
           x = "observations (ordered by cluster)", y = "observations (ordered by cluster)") +
      theme_pub() +
      theme(axis.text = element_blank(), axis.ticks = element_blank(),
            panel.grid = element_blank())
  })
  output$plot_affin <- renderPlot(plot_affin())

  output$note_affin <- renderUI({
    ad <- affin_data(); r <- results()
    # within vs between average similarity
    lab <- ad$lab; A <- ad$A; n <- ad$n
    same <- outer(lab, lab, FUN = "==")
    diag(same) <- NA
    win <- mean(A[which(same)], na.rm = TRUE)
    bet <- mean(A[which(!same & !is.na(same))], na.rm = TRUE)
    ratio <- if (bet > 0) win / bet else Inf
    txt <- sprintf(paste("Rows and columns are ordered by cluster, so a clean result shows bright",
                         "square blocks down the diagonal. Average similarity is <b>%.3f</b> within",
                         "clusters and <b>%.3f</b> between clusters, about <b>%.1f times</b> stronger",
                         "inside."), win, bet, ratio)
    sub <- if (isTRUE(ad$sub)) " The matrix was thinned to 600 points for display; the blocks are unchanged." else ""
    rec <- paste("This is the graph built in Stage 1.",
                 "Clear blocks support the fitted grouping.",
                 "Faint blocks suggest weaker separation, so try another k_neighbors value.")
    div(class = "analysis-note", HTML(paste0(txt, sub, " ", rec)))
  })

  # ---- Accuracy table + chart --------------------------------------------
  metrics_df <- reactive({ r <- results()
    keep <- intersect(r$selected_metrics, colnames(r$metrics))
    m <- as.data.frame(r$metrics[, keep, drop = FALSE])
    m <- cbind(Method = rownames(m), m); rownames(m) <- NULL; m })
  if (has_DT) {
    output$tbl_metrics <- DT::renderDT({
      m <- metrics_df()
      dt <- DT::datatable(m, rownames = FALSE, options = list(dom = "t", ordering = FALSE), class = "compact stripe")
      num  <- setdiff(names(m), "Method")
      num3 <- setdiff(num, "CH")
      if (length(num3)) dt <- DT::formatRound(dt, num3, 3)
      if ("CH" %in% num) dt <- DT::formatRound(dt, "CH", 1)   # CH is on a large scale
      for (col in num) { vals <- m[[col]]; if (all(is.na(vals))) next
        # Smaller DB values are better. Larger values are better for other metrics.
        best <- if (col == "DB") min(vals, na.rm = TRUE) else max(vals, na.rm = TRUE)
        dt <- DT::formatStyle(dt, col, backgroundColor = DT::styleEqual(best, "#d1fae5"),
                              fontWeight = DT::styleEqual(best, "bold")) }
      dt })
  } else output$tbl_metrics2 <- renderTable(metrics_df(), digits = 3)

  plot_bar <- reactive({
    m <- metrics_df()
    # Only metrics on a 0 to 1 scale use the shared-axis bar chart.
    # CH, DB, and Dunn use different scales and stay in the table.
    bounded <- intersect(c("ARI", "NMI", "Silhouette", "Purity", "Accuracy"), names(m))
    validate(need(length(bounded) > 0,
                  "Select at least one of ARI, NMI, Silhouette, Purity or Accuracy for this chart."))
    long <- stats::reshape(m[, c("Method", bounded)], direction = "long", varying = bounded,
                           v.names = "value", timevar = "metric",
                           times = bounded, idvar = "Method")
    long <- long[!is.na(long$value), ]; long$Method <- factor(long$Method, levels = m$Method)
    ggplot(long, aes(metric, value, fill = Method)) +
      geom_col(position = position_dodge(0.8), width = 0.75) +
      scale_fill_manual(values = clust_pal(nrow(m))) +
      labs(title = "Clustering quality by method",
           subtitle = "external and silhouette scores (0-1). CH, DB and Dunn are in the table",
           x = NULL, y = "score") +
      ylim(0, 1) + theme_pub()
  })
  output$plot_bar <- renderPlot(plot_bar())

  # ---- Exploratory average ranking across selected metrics -----------------
  # One "block" per metric rather than per dataset: each metric ranks the
  # methods, and the average rank says which method does best across all of
  # them. DB is flipped first because it is the one metric where small wins.
  ranks_obj <- reactive({
    r <- results()
    selected <- intersect(r$selected_metrics, colnames(r$metrics))
    m <- r$metrics[, selected, drop = FALSE]
    validate(need(nrow(m) >= 2, "Switch on the baseline comparison to rank methods."))
    M <- m
    if ("DB" %in% colnames(M)) M[, "DB"] <- -M[, "DB"]
    usable <- apply(M, 2, function(v) all(is.finite(v)))
    varies <- apply(M, 2, function(v) all(is.finite(v)) && diff(range(v)) > 0)
    # distinguish "nothing to score on" from "the methods all agree", which on
    # clean, well-separated data is a result rather than a failure
    validate(need(sum(usable) >= 1, "No metric could be computed for every method."))
    validate(need(sum(varies) >= 2, paste(
      "Every method scored identically on these data, so there is nothing to rank.",
      "That usually means the clusters are clean enough that all selected methods",
      "found the same partition.")))
    friedman_ranks(t(M[, varies, drop = FALSE]))   # rows = metrics, cols = methods
  })
  plot_ranks <- reactive({
    fr <- ranks_obj()
    df <- data.frame(method = names(fr$avg_rank), rank = as.numeric(fr$avg_rank))
    df$method <- factor(df$method, levels = rev(df$method))
    ggplot(df, aes(rank, method)) +
      geom_col(fill = "#14427a", width = 0.68) +
      geom_text(aes(label = sprintf("%.2f", rank)), hjust = -0.18, size = 3.6, colour = "#0b2545") +
      xlim(0, fr$n_methods + 0.6) +
      labs(title = "Average rank across selected metrics",
           subtitle = sprintf("%d selected metrics. Rank 1 = best. Exploratory Friedman p = %.3g",
                              fr$n_datasets, fr$p.value),
           x = "average rank (1 = best)", y = NULL) + theme_pub()
  })
  output$plot_ranks <- renderPlot(plot_ranks())
  output$note_ranks <- renderUI({
    fr <- tryCatch(ranks_obj(), error = function(e) NULL)
    if (is.null(fr)) return(NULL)
    txt <- sprintf(paste("Each selected metric ranks the methods, and those ranks are averaged. On this",
                         "dataset <b>%s</b> has the best average rank (<b>%.2f</b> over %d metrics)."),
                   fr$best, fr$avg_rank[[1]], fr$n_datasets)
    sig <- if (is.finite(fr$p.value) && fr$p.value < 0.05)
      sprintf("The exploratory Friedman calculation is p = %.3g.", fr$p.value)
    else sprintf("The exploratory Friedman calculation is p = %.3g.", fr$p.value)
    rec <- paste("This is a descriptive summary for one dataset. Different metrics are not",
                 "independent replicate datasets, so do not interpret this p-value as the formal",
                 "cross-dataset Friedman test. Changing the selected metrics can change the order.")
    div(class = "analysis-note", HTML(paste(txt, sig, rec)))
  })

  # ---- Silhouette ---------------------------------------------------------
  sil_data <- reactive({
    r <- results()
    if (!requireNamespace("cluster", quietly = TRUE)) return(NULL)
    si <- cluster::silhouette(as.integer(factor(r$pred)), stats::dist(as.matrix(r$X)))
    if (!is.matrix(si)) return(NULL)
    si
  })
  plot_sil <- reactive({
    si <- sil_data()
    if (is.null(si)) return(ggplot() + annotate("text", 0, 0, label = "Install 'cluster' for silhouette") + theme_void())
    sdf <- data.frame(cluster = factor(si[, 1]), width = si[, 3])
    sdf <- sdf[order(sdf$cluster, sdf$width), ]; sdf$id <- seq_len(nrow(sdf)); avg <- mean(sdf$width)
    ggplot(sdf, aes(id, width, fill = cluster)) + geom_col(width = 1) +
      geom_hline(yintercept = avg, linetype = "dashed", colour = "#0b2545") +
      annotate("text", x = 1, y = avg, vjust = -0.6, hjust = 0,
               label = sprintf("avg = %.3f", avg), size = 3.5, colour = "#0b2545") +
      scale_fill_manual(values = clust_pal(nlevels(sdf$cluster))) + coord_flip() +
      labs(title = "Silhouette widths", x = "observations (sorted)", y = "silhouette width", fill = "Cluster") +
      theme_pub()
  })
  output$plot_sil <- renderPlot(plot_sil())

  output$note_sil <- renderUI({
    si <- sil_data(); if (is.null(si)) return(NULL)
    avg <- mean(si[, 3]); byc <- tapply(si[, 3], si[, 1], mean); weak <- names(which.min(byc))
    q <- if (avg >= 0.5) "good cohesion" else if (avg >= 0.25) "moderate cohesion" else "loose cohesion in Euclidean space"
    txt <- sprintf("Average silhouette width is <b>%.2f</b> (%s). Cluster <b>%s</b> is the least cohesive.",
                   avg, q, weak)
    rec <- paste("Silhouette uses straight-line distance and can be low for curved or nested clusters.",
                 "When reference labels are available, also review ARI and Purity on the Accuracy tab.")
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- Confusion matrix (white numbers on dark tiles) ---------------------
  conf_tab <- reactive({ r <- results(); if (is.null(r$truth)) return(NULL)
    as.data.frame(table(True = r$truth, Predicted = factor(r$pred))) })
  output$plot_conf <- renderPlot({
    tab <- conf_tab()
    if (is.null(tab)) return(ggplot() + annotate("text", 0, 0, label = "No true labels supplied") + theme_void())
    tab$txt <- ifelse(tab$Freq > max(tab$Freq) * 0.5, "#ffffff", "#0b2545")
    ggplot(tab, aes(Predicted, True, fill = Freq)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = Freq, colour = txt), fontface = "bold", size = 4.5) +
      scale_colour_identity() +
      scale_fill_gradient(low = "#eef3fb", high = "#14427a") +
      labs(title = "Confusion matrix", x = "Predicted cluster", y = "True class") + theme_pub()
  })
  output$note_conf <- renderUI({
    r <- results(); tab <- conf_tab(); if (is.null(tab)) return(NULL)
    n <- nrow(r$X); acc <- r$metrics["S-MPDP", "Accuracy"]
    mis <- if (is.na(acc)) NA else round((1 - acc) * n)
    # true class most split across predicted clusters
    tt <- table(r$truth, r$pred); worst <- rownames(tt)[which.min(apply(tt, 1, max) / rowSums(tt))]
    txt <- if (is.na(acc)) "No labels to compare against." else
      sprintf(paste("After matching clusters to classes, <b>%d of %d</b> points are misassigned",
                    "(accuracy %.2f). The class most split across clusters is <b>%s</b>."),
              mis, n, acc, worst)
    rec <- if (!is.na(acc) && acc >= 0.85)
      "The mapping is clear. Record these settings with the result."
    else "Try a higher or lower k_neighbors value, or check the Suggest k tab."
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- Suggest k ----------------------------------------------------------
  ksearch <- eventReactive(input$run_ksearch, {
    dat <- current_data(); X <- dat$X; if (isTRUE(input$scale)) X <- standardise_features(X)
    truth <- dat$truth; mut <- identical(input$graph, "mutual")
    ks <- 2:max(3, input$kmax); df <- data.frame(k = ks, Silhouette = NA_real_, ARI = NA_real_, NMI = NA_real_)
    D <- stats::dist(as.matrix(X))
    withProgress(message = "Searching h...", value = 0, {
      for (i in seq_along(ks)) { incProgress(1 / length(ks), detail = sprintf("h = %d", ks[i]))
        p <- tryCatch(spectral_mpdp(X, h = ks[i], k_neighbors = input$kn, mutual = mut)$cluster_results$cluster,
                      error = function(e) NULL)
        if (is.null(p) || length(unique(p)) < 2) next
        if (requireNamespace("cluster", quietly = TRUE)) {
          si <- tryCatch(cluster::silhouette(as.integer(factor(p)), D), error = function(e) NULL)
          if (!is.null(si)) df$Silhouette[i] <- mean(si[, 3]) }
        if (!is.null(truth)) { m <- suppressWarnings(cluster_metrics(X, truth, p))
          df$ARI[i] <- m["ARI"]; df$NMI[i] <- m["NMI"] } } })
    df
  })
  best_k <- reactive({ df <- ksearch()
    if (!all(is.na(df$ARI))) list(k = df$k[which.max(df$ARI)], rule = "max ARI")
    else if (!all(is.na(df$Silhouette))) list(k = df$k[which.max(df$Silhouette)], rule = "max silhouette")
    else list(k = NA, rule = "n/a") })
  output$vb_bestk <- renderText({ bk <- best_k(); if (is.na(bk$k)) "-" else as.character(bk$k) })
  output$vb_krule <- renderText({ best_k()$rule })
  # an independent, label-free second opinion straight from the Stage 1 spectrum
  output$vb_kgap <- renderText({
    dat <- current_data(); X <- dat$X; if (isTRUE(input$scale)) X <- standardise_features(X)
    sk <- tryCatch(suggest_k(X, k_neighbors = input$kn,
                             k_max = max(3, input$kmax),
                             mutual = identical(input$graph, "mutual")),
                   error = function(e) NULL)
    if (is.null(sk)) "-" else as.character(sk$k)
  })
  plot_ksearch <- reactive({
    df <- ksearch(); cols <- c("Silhouette", "ARI", "NMI")
    long <- do.call(rbind, lapply(cols, function(m) data.frame(k = df$k, metric = m, value = df[[m]])))
    long <- long[!is.na(long$value), ]; bk <- best_k()
    ggplot(long, aes(k, value, colour = metric)) + geom_line(linewidth = 1) + geom_point(size = 2.4) +
      { if (!is.na(bk$k)) geom_vline(xintercept = bk$k, linetype = "dashed", colour = "#0b2545") } +
      scale_colour_manual(values = c(Silhouette = "#14427a", ARI = "#E69F00", NMI = "#009E73")) +
      scale_x_continuous(breaks = df$k) +
      labs(title = "Choosing the number of clusters",
           subtitle = if (!is.na(bk$k)) sprintf("recommended h = %d (%s)", bk$k, bk$rule) else NULL,
           x = "number of clusters (h)", y = "score", colour = NULL) + theme_pub()
  })
  output$plot_ksearch <- renderPlot(plot_ksearch())

  # ---- Stability sweep (white numbers on dark tiles) ----------------------
  # The sweep is clusta::smpdp_sensitivity(), so the app and the console give
  # the same answer. Without true labels the grid is scored by silhouette.
  sweep_res <- eventReactive(input$run_sweep, {
    dat <- current_data(); X <- dat$X; if (isTRUE(input$scale)) X <- standardise_features(X)
    truth <- dat$truth; mut <- identical(input$graph, "mutual")
    kv <- as.integer(strsplit(input$sweep_k, "[,\\s]+")[[1]]); hv <- as.integer(strsplit(input$sweep_h, "[,\\s]+")[[1]])
    kv <- kv[!is.na(kv) & kv < nrow(X)]; hv <- hv[!is.na(hv) & hv >= 2]
    validate(need(length(kv) > 0, "Give at least one usable k_neighbors value."),
             need(length(hv) > 0, "Give at least one h value of 2 or more."))
    total <- length(kv) * length(hv)
    withProgress(message = "Sweeping k_neighbors x h...",
                 detail = sprintf("0 of %d settings", total), value = 0, {
      smpdp_sensitivity(X, truth = truth, k_grid = kv, h_grid = hv,
                        mutual = mut, seed = 12345,
                        progress = function(done, total, detail) {
                          incProgress(1 / total,
                                      detail = sprintf("%d of %d: %s",
                                                       done, total, detail))
                        })
    })
  })
  plot_sweep <- reactive({
    s <- sweep_res(); g <- s$grid
    metric <- if (isTRUE(s$labelled)) "ARI" else "Silhouette"
    g$val <- g[[metric]]
    validate(need(any(is.finite(g$val)), "No setting produced a usable clustering."))
    g$txt <- ifelse(is.na(g$val), "#0b2545", ifelse(g$val > 0.5, "#ffffff", "#0b2545"))
    ggplot(g, aes(factor(k_neighbors), factor(h), fill = val)) + geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(is.na(val), "", sprintf("%.2f", val)), colour = txt), size = 3.8, fontface = "bold") +
      scale_colour_identity() +
      scale_fill_gradient(low = "#eef3fb", high = "#14427a", na.value = "#f1f5f9", limits = c(0, 1),
                          name = metric) +
      labs(title = sprintf("S-MPDP stability (%s)", metric),
           subtitle = if (isTRUE(s$labelled)) "scored against the true labels" else
             "no labels supplied, so cells are scored by average silhouette width",
           x = "k_neighbors", y = "h (clusters)") + theme_pub()
  })
  output$plot_sweep <- renderPlot(plot_sweep())
  output$note_sweep <- renderUI({
    s <- sweep_res(); g <- s$grid
    metric <- if (isTRUE(s$labelled)) "ARI" else "Silhouette"
    v <- g[[metric]]; if (!any(is.finite(v))) return(NULL)
    b <- which.max(v)
    spread <- diff(range(v, na.rm = TRUE))
    txt <- sprintf(paste("The best setting on this grid is <b>k_neighbors = %d</b> with",
                         "<b>h = %d</b> (%s %.2f). Across the whole grid %s spans %.2f to %.2f."),
                   g$k_neighbors[b], g$h[b], metric, v[b], metric,
                   min(v, na.rm = TRUE), max(v, na.rm = TRUE))
    rec <- if (spread < 0.15)
      "The result changes little across these settings. Report the range you checked with the chosen value."
    else "The result changes with k_neighbors. Report the value you used and include this grid."
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # eventReactive() is lazy. Force the calculation from the button itself so
  # it also runs when the Stability tab is hidden, then reveal the result.
  observeEvent(input$run_sweep, {
    sweep_res()
    bslib::nav_select("tabs", "Stability", session = session)
  }, ignoreInit = TRUE)

  # ---- Bootstrap stability (clusta::cluster_stability) --------------------
  boot_res <- eventReactive(input$run_boot, {
    dat <- current_data(); X <- dat$X; if (isTRUE(input$scale)) X <- standardise_features(X)
    validate(need(input$kn < nrow(X), "k_neighbors must be smaller than n."))
    mut <- identical(input$graph, "mutual")
    withProgress(message = sprintf("Bootstrapping (%d resamples)...", input$boot_B),
                 detail = "preparing reference clustering", value = 0, {
      cluster_stability(X, h = input$h, k_neighbors = input$kn, B = input$boot_B,
                        mutual = mut, seed = 12345,
                        progress = function(done, total, detail) {
                          incProgress(1 / total,
                                      detail = sprintf("%d of %d: %s",
                                                       done, total, detail))
                        })
    })
  })
  output$vb_boot  <- renderText({ b <- boot_res()
    sprintf("%.2f (%s)", b$overall,
            if (b$overall >= 0.85) "highly stable" else if (b$overall >= 0.75) "stable"
            else if (b$overall >= 0.60) "doubtful" else "unstable") })
  output$vb_bootB <- renderText({ boot_res()$B })
  plot_boot <- reactive({
    b <- boot_res()
    J  <- b$jaccard
    df <- data.frame(cluster = factor(rep(seq_len(nrow(J)), times = ncol(J))),
                     jaccard = as.vector(J))
    df <- df[!is.na(df$jaccard), ]
    means <- data.frame(cluster = factor(seq_along(b$stability)), m = b$stability)
    ggplot(df, aes(cluster, jaccard, fill = cluster)) +
      geom_hline(yintercept = c(0.6, 0.85), linetype = "dashed", colour = "#94a3b8") +
      geom_boxplot(alpha = 0.65, outlier.size = 0.8, width = 0.6) +
      geom_point(data = means, aes(cluster, m), shape = 18, size = 3.6,
                 colour = "#0b2545", inherit.aes = FALSE) +
      scale_fill_manual(values = clust_pal(nlevels(df$cluster)), guide = "none") +
      ylim(0, 1) +
      labs(title = "Bootstrap cluster stability",
           subtitle = sprintf("%d resamples. Diamonds show mean Jaccard. Dashed lines are at 0.60 and 0.85", b$B),
           x = "cluster", y = "Jaccard overlap with resampled clusters") + theme_pub()
  })
  output$plot_boot <- renderPlot(plot_boot())
  output$note_boot <- renderUI({
    b <- boot_res(); stab <- b$stability
    lab <- function(v) if (v >= 0.85) "highly stable" else if (v >= 0.75) "stable" else if (v >= 0.60) "doubtful" else "unstable"
    weak <- which.min(stab)
    txt <- sprintf(paste("Across <b>%d</b> resamples, the clusters return with a mean Jaccard overlap",
                         "of <b>%.2f</b> overall. The least stable is cluster <b>%d</b> at <b>%.2f</b> (%s)."),
                   b$B, b$overall, weak, stab[weak], lab(stab[weak]))
    rec <- paste("As a guide, values above 0.85 are highly stable and values from 0.75 to 0.85 are stable.",
                 "Values from 0.60 to 0.75 need care. Values below 0.60 suggest instability.")
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })
  output$boot_table <- renderTable({
    b <- boot_res()
    grade <- function(v) if (is.na(v)) "not available" else if (v >= 0.85)
      "highly stable" else if (v >= 0.75) "stable" else if (v >= 0.60)
        "doubtful" else "unstable"
    data.frame(cluster = seq_along(b$stability),
               mean_Jaccard = round(b$stability, 3),
               interpretation = vapply(b$stability, grade, character(1)),
               check.names = FALSE)
  }, striped = TRUE, bordered = TRUE)

  # Run eagerly even while the Bootstrap tab is hidden and show the completed
  # chart, summary and per-cluster table as soon as the job finishes.
  observeEvent(input$run_boot, {
    boot_res()
    bslib::nav_select("tabs", "Bootstrap", session = session)
  }, ignoreInit = TRUE)

  # ---- The dynamic-programming method family ------------------------------
  # Everything the package offers besides S-MPDP: clusta() under its eight
  # other strategies, clusta_compare() against k-means, clusta_elbow() for
  # choosing k, and mpdp() on one variable.

  output$dp_var_ui <- renderUI({
    df <- tryCatch(current_data()$X, error = function(e) NULL)
    num <- if (is.null(df)) character(0) else names(df)[vapply(df, is.numeric, logical(1))]
    tagList(
      selectInput("dp_var", "Variable for the one-variable methods", choices = num,
                  selected = if (length(num)) num[1] else NULL),
      selectInput("dp_vars", "Variables for exact2d / sweep (choose 2)", choices = num,
                  selected = utils::head(num, 2), multiple = TRUE)
    )
  })

  observeEvent(input$dp_method, {
    if (identical(input$dp_method, "exact2d"))
      updateNumericInput(session, "dp_k", value = 2)
    else if (input$dp_method %in% c("parametric", "spectral") &&
             !is.null(input$dp_k) && input$dp_k < 2)
      updateNumericInput(session, "dp_k", value = 2)
  }, ignoreInit = TRUE)

  dp_data <- reactive({
    X <- current_data()$X
    if (isTRUE(input$scale)) X <- standardise_features(X)
    X
  })

  # exact2d and sweep enumerate every separating direction, so they cost about
  # n^3 and n^4 respectively. Left unguarded, picking one of them on a few
  # hundred rows would block the session for hours with no sign of progress, so
  # they are run on a random subsample and the fact is stated on screen.
  dp_input <- reactive({
    X <- dp_data(); m <- input$dp_method
    if (m == "wcss") {
      validate(need(!is.null(input$dp_var), "Choose a variable."))
      X <- X[, input$dp_var, drop = FALSE]
    } else if (m %in% c("exact2d", "sweep")) {
      validate(need(length(input$dp_vars) == 2L,
                    "Choose exactly two variables for exact2d / sweep."))
      X <- X[, input$dp_vars, drop = FALSE]
    }
    cap <- max(20L, as.integer(input$dp_cap %||% 150L))
    if (m %in% c("exact2d", "sweep") && nrow(X) > cap) {
      set.seed(12345)
      list(X = X[sort(sample.int(nrow(X), cap)), , drop = FALSE],
           subsampled = TRUE, n_full = nrow(X), n_used = cap)
    } else {
      list(X = X, subsampled = FALSE, n_full = nrow(X), n_used = nrow(X))
    }
  })

  dp_fit <- eventReactive(input$run_dp, {
    di <- dp_input(); m <- input$dp_method; k <- as.integer(input$dp_k)
    msg <- if (di$subsampled)
      sprintf("Running clusta(method = '%s') on a %d-row subsample...", m, di$n_used)
    else sprintf("Running clusta(method = '%s')...", m)
    withProgress(message = msg, detail = "preparing method inputs", value = 0, {
      incProgress(0.15, detail = "checking method inputs")
      eng  <- input$dp_engine %||% "fitdistrplus"
      args <- list(di$X, k = k, method = m, objective = input$dp_obj,
                   scale = isTRUE(input$dp_scale), k_neighbors = input$kn)
      if (CLUSTA_HAS_ENGINE) {
        if (eng != "fitdistrplus" && !requireNamespace("FitVerse", quietly = TRUE)) {
          showNotification("FitVerse is not installed; using fitdistrplus.",
                           type = "warning", duration = 8)
          eng <- "fitdistrplus"
        }
        args$fit_engine <- eng
      } else if (eng != "fitdistrplus") {
        showNotification(
          sprintf(paste("The installed clusta (%s) has no fit_engine argument, so the",
                        "engine choice is ignored. Reinstall the package to use it."),
                  CLUSTA_VER), type = "warning", duration = 10)
      }
      incProgress(0.10, detail = sprintf("fitting %s model", m))
      ans <- tryCatch(
        suppressWarnings(do.call(clusta, args)),
        error = function(e) structure(list(msg = conditionMessage(e)),
                                      class = "dp_error"))
      incProgress(0.70, detail = "preparing results")
      ans
    })
  })

  dp_ok <- reactive({ f <- dp_fit(); !inherits(f, "dp_error") })

  output$vb_dp_method <- renderText({ f <- dp_fit(); if (inherits(f, "dp_error")) "error" else f$method })
  output$vb_dp_wss <- renderText({ f <- dp_fit()
    if (inherits(f, "dp_error")) "-" else sprintf("%.2f", f$tot.withinss) })
  output$vb_dp_gap <- renderText({ f <- dp_fit()
    if (inherits(f, "dp_error") || is.null(f$gap_pct)) "n/a"
    else if (f$gap_pct < 1e-6) "0% (global)" else sprintf("<= %.2f%%", f$gap_pct) })

  # An error from clusta() can mean the data does not suit the method (the
  # common case) or that the app and the installed package have drifted apart
  # (the confusing case). Say which.
  dp_error_text <- function(msg) {
    if (grepl("unused argument|no applicable method|could not find function",
              msg, ignore.case = TRUE))
      sprintf(paste("The app and the installed clusta (%s) do not match: %s.",
                    "Reinstall the package from the folder above",
                    "(R CMD INSTALL) and restart the app."), CLUSTA_VER, msg)
    else
      sprintf("This method could not run on these data: %s", msg)
  }

  output$dp_print <- renderPrint({ f <- dp_fit()
    if (inherits(f, "dp_error")) cat(dp_error_text(f$msg), "\n")
    else { print(f); cat("\n"); invisible(summary(f)) } })

  plot_dp <- reactive({ f <- dp_fit()
    if (inherits(f, "dp_error"))
      validate(need(FALSE, dp_error_text(f$msg)))
    fviz_clusta(f) })
  output$plot_dp <- renderPlot(plot_dp())

  # Force the fit from the button while its tab is hidden, then take the user
  # directly to the DP result. This also makes input and package errors visible.
  observeEvent(input$run_dp, {
    dp_fit()
    bslib::nav_select("tabs", "DP methods", session = session)
  }, ignoreInit = TRUE)

  output$note_dp <- renderUI({
    f <- dp_fit(); if (inherits(f, "dp_error")) return(NULL)
    gap <- if (is.null(f$gap_pct)) NA else f$gap_pct
    cert <- if (is.na(gap))
      "This method optimises something other than within-cluster sum of squares, so no WCSS optimality gap is reported."
    else if (gap < 1e-6)
      "The gap is <b>0%</b>: this is the certified global optimum, not a local one."
    else sprintf(paste("The certified gap is <b>%.2f%%</b>, so the true optimum cannot be more than",
                       "that much better than this solution."), gap)
    txt <- sprintf(paste("<b>%s</b> split %d observations into %d clusters with a total",
                         "within-cluster sum of squares of <b>%.2f</b> (between/total = %.1f%%)."),
                   f$method, nrow(f$data), f$k, f$tot.withinss, 100 * f$betweenss / f$totss)
    di <- dp_input()
    sub <- if (isTRUE(di$subsampled))
      sprintf(paste("<b>Note:</b> this method enumerates every separating direction, so it was run",
                    "on a random subsample of <b>%d</b> of the <b>%d</b> rows. Raise the subsample",
                    "cap in the sidebar to use more, at a steeply rising cost."),
              di$n_used, di$n_full) else ""
    # what the parametric method fitted, and which engine chose it
    eng <- if (identical(f$method, "parametric") && !is.null(f$fit_engine)) {
      cmp <- f$fit_compared
      base <- sprintf(paste("The fitted family is <b>%s</b>, selected by",
                            "<b>%s</b>."), f$distr, f$fit_engine)
      if (!is.null(cmp) && length(cmp) == 2L)
        paste(base, sprintf(paste("Both engines were tried: the fitdistrplus cuts score",
                                  "<b>%.4f</b> on the data's own Wh*Sh and the FitVerse cuts",
                                  "<b>%.4f</b>, so the %s boundaries were kept (lower is",
                                  "better)."),
                            cmp[["fitdistrplus"]], cmp[["fitverse"]], f$fit_engine))
      else base
    } else ""
    div(class = "analysis-note", HTML(paste(txt, cert, eng, sub)))
  })

  dp_compare_tab <- reactive({
    validate(need(dp_ok(), "Run a DP method that succeeds first."))
    dat <- dp_input()$X; m <- input$dp_method
    tryCatch(suppressWarnings(
               clusta_compare(dat, k = as.integer(input$dp_k), method = m,
                              nstart = 25, seed = 12345,
                              objective = input$dp_obj,
                              scale = isTRUE(input$dp_scale),
                              k_neighbors = input$kn,
                              fit_engine = input$dp_engine %||% "fitdistrplus")),
             error = function(e) data.frame(method = "comparison failed",
                                            tot.withinss = NA, gap_vs_clusta = NA))
  })
  output$dp_compare <- renderTable(dp_compare_tab(), digits = 3)
  output$note_dp_compare <- renderUI({
    tb <- dp_compare_tab(); if (nrow(tb) < 2 || any(is.na(tb$tot.withinss))) return(NULL)
    d <- tb$tot.withinss[2] - tb$tot.withinss[1]
    txt <- if (d > 1e-8)
      sprintf(paste("k-means leaves <b>%.2f</b> more within-cluster sum of squares than clusta on",
                    "the same data and the same k, so the DP solution is the tighter one."), d)
    else if (d < -1e-8)
      sprintf(paste("k-means reaches a lower within-cluster sum of squares here (by %.2f). That is",
                    "expected for the projection-based methods, which are exact on their axis rather",
                    "than in the full space."), -d)
    else "Both methods land on the same partition."
    rec <- paste("k-means depends on random starting points, so repeated runs can differ.",
                 "The DP result is fixed for the same data and settings.")
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  dp_elbow <- reactive({
    dat <- dp_input()$X; m <- input$dp_method
    # the elbow refits at every k, so the direction-enumeration methods get a
    # tighter subsample again: seven sweep fits at n = 150 would take a quarter
    # of an hour, and the elbow only needs the shape of the curve
    if (m %in% c("exact2d", "sweep") && nrow(dat) > 80L) {
      set.seed(12345); dat <- dat[sort(sample.int(nrow(dat), 80L)), , drop = FALSE]
    }
    kr <- if (identical(m, "exact2d")) 2L else 2:min(8L, nrow(dat) - 1L)
    withProgress(message = "Scanning k...", value = NULL, {
      tryCatch(suppressWarnings(
                 clusta_elbow(dat, k_range = kr, method = m,
                              objective = input$dp_obj, plot = FALSE,
                              scale = isTRUE(input$dp_scale),
                              k_neighbors = input$kn,
                              fit_engine = input$dp_engine %||% "fitdistrplus")),
               error = function(e) NULL)
    })
  })
  plot_elbow <- reactive({
    tab <- dp_elbow()
    validate(need(!is.null(tab) && nrow(tab) >= 1, "Could not scan k for this method."))
    long <- do.call(rbind, lapply(c("tot.withinss", "bic", "avg.silwidth"), function(v)
      data.frame(k = tab$k, metric = v, value = tab[[v]])))
    long <- long[is.finite(long$value), ]
    labs_map <- c(tot.withinss = "total within-SS (elbow)", bic = "BIC (lower better)",
                  avg.silwidth = "avg silhouette (higher better)")
    long$metric <- factor(labs_map[long$metric], levels = labs_map)
    ggplot(long, aes(k, value)) +
      geom_line(colour = "#14427a", linewidth = 0.9) +
      geom_point(colour = "#14427a", size = 2.4) +
      facet_wrap(~ metric, scales = "free_y") +
      scale_x_continuous(breaks = tab$k) +
      labs(title = "Choosing k for the DP methods", x = "number of clusters (k)", y = NULL) +
      theme_pub()
  })
  output$plot_elbow <- renderPlot(plot_elbow())
  output$dp_elbow_tab <- renderTable({ tab <- dp_elbow(); validate(need(!is.null(tab), "")); tab },
                                     digits = 3)

  mpdp_fit <- eventReactive(input$run_dp, {
    X <- dp_data(); validate(need(!is.null(input$dp_var), "Choose a variable."))
    v <- X[[input$dp_var]]
    validate(need(is.numeric(v) && length(unique(v)) > as.integer(input$dp_k),
                  "Pick a numeric variable with more distinct values than clusters."))
    # mpdp() scales internally by the maximum, so it needs strictly positive data
    if (min(v) <= 0) v <- v - min(v) + 1e-6
    withProgress(message = "Running mpdp() on one variable...", value = NULL,
                 tryCatch(mpdp(v, h = as.integer(input$dp_k)),
                          error = function(e) structure(list(msg = conditionMessage(e)),
                                                        class = "dp_error")))
  })
  output$mpdp_print <- renderPrint({ f <- mpdp_fit()
    if (inherits(f, "dp_error")) cat("mpdp() could not run on this variable:\n  ", f$msg, "\n")
    else invisible(summary(f)) })
  output$plot_mpdp <- renderPlot({
    f <- mpdp_fit()
    validate(need(!inherits(f, "dp_error"), "mpdp() could not run on this variable."))
    X <- dp_data(); v <- X[[input$dp_var]]; if (min(v) <= 0) v <- v - min(v) + 1e-6
    df <- data.frame(value = v, cluster = factor(f$cluster_membership))
    ggplot(df, aes(value, fill = cluster)) +
      geom_histogram(bins = 40, colour = "white", alpha = 0.9) +
      geom_vline(xintercept = f$OSB[-length(f$OSB)], linetype = "dashed", colour = "#0b2545") +
      scale_fill_manual(values = clust_pal(nlevels(df$cluster))) +
      labs(title = sprintf("mpdp() on %s", input$dp_var),
           subtitle = sprintf("best-fit distribution: %s. Dashed lines show optimum boundaries", f$distr),
           x = input$dp_var, y = "count", fill = "Cluster") + theme_pub()
  })
  output$note_mpdp <- renderUI({
    f <- mpdp_fit(); if (inherits(f, "dp_error")) return(NULL)
    txt <- sprintf(paste("On <b>%s</b> alone, the best-fitting distribution is <b>%s</b>",
                         "(Akaike weight %.0f%%), and the dynamic program puts the cluster",
                         "boundaries at <b>%s</b> for a total Wh*Sh of <b>%.3f</b>."),
                   input$dp_var, f$distr, f$fit_percent,
                   paste(round(f$OSB[-length(f$OSB)], 2), collapse = ", "), f$WhShTot)
    rec <- "This is Stage 2 of S-MPDP working on its own. It fits a distribution and places the boundaries with dynamic programming."
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- PCA + variable importance -----------------------------------------
  pca_obj <- reactive({
    r <- results(); X <- as.matrix(r$X)
    validate(need(ncol(X) >= 2, "PCA needs at least two features."))
    tryCatch(
      pca_without_constant_columns(X),
      error = function(e) validate(need(FALSE, conditionMessage(e)))
    )
  })
  output$note_pca <- renderUI({
    p <- pca_obj()
    if (!length(p$omitted)) return(NULL)
    div(class = "analysis-note", HTML(sprintf(
      paste("PCA omitted the constant feature%s <b>%s</b> because a zero-variance",
            "column cannot be standardised. The feature remains available in",
            "the clustering data and receives variable importance zero."),
      if (length(p$omitted) == 1L) "" else "s",
      paste(p$omitted, collapse = ", ")
    )))
  })
  plot_scree <- reactive({ pr <- pca_obj()$fit; ve <- 100 * pr$sdev^2 / sum(pr$sdev^2)
    df <- data.frame(PC = factor(paste0("PC", seq_along(ve)), levels = paste0("PC", seq_along(ve))), var = ve)
    df <- df[seq_len(min(10, nrow(df))), ]
    ggplot(df, aes(PC, var)) + geom_col(fill = "#14427a", width = 0.7) +
      geom_text(aes(label = sprintf("%.1f%%", var)), vjust = -0.4, size = 3.4, colour = "#0b2545") +
      labs(title = "Variance explained", x = NULL, y = "% of variance") + theme_pub() })
  output$plot_scree <- renderPlot(plot_scree())
  plot_biplot <- reactive({ r <- results(); pr <- pca_obj()$fit; ve <- round(100 * pr$sdev^2 / sum(pr$sdev^2), 1)
    scores <- data.frame(PC1 = pr$x[, 1], PC2 = pr$x[, 2], cluster = factor(r$pred))
    ld <- as.data.frame(pr$rotation[, 1:2]); ld$var <- rownames(ld)
    sc <- 0.9 * max(abs(scores$PC1), abs(scores$PC2)) / max(abs(ld$PC1), abs(ld$PC2))
    ggplot(scores, aes(PC1, PC2)) + geom_point(aes(colour = cluster), size = 1.9, alpha = 0.8) +
      geom_segment(data = ld, aes(x = 0, y = 0, xend = PC1 * sc, yend = PC2 * sc),
                   arrow = arrow(length = unit(0.18, "cm")), colour = "#0b2545", alpha = 0.7) +
      geom_text(data = ld, aes(PC1 * sc, PC2 * sc, label = var), colour = "#0b2545", size = 3, vjust = -0.4) +
      scale_colour_manual(values = clust_pal(nlevels(scores$cluster))) +
      labs(title = "PCA biplot", x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), colour = "Cluster") +
      theme_pub() })
  output$plot_biplot <- renderPlot(plot_biplot())
  plot_imp <- reactive({ r <- results(); X <- as.matrix(r$X); g <- factor(r$pred)
    eta2 <- apply(X, 2, function(x) { grand <- mean(x)
      ssb <- sum(tapply(x, g, function(v) length(v) * (mean(v) - grand)^2)); sst <- sum((x - grand)^2)
      if (sst <= 0) 0 else ssb / sst })
    df <- data.frame(var = names(eta2), imp = as.numeric(eta2)); df <- df[order(df$imp), ]
    df$var <- factor(df$var, levels = df$var)
    ggplot(df, aes(imp, var)) + geom_col(fill = "#E69F00", width = 0.7) +
      geom_text(aes(label = sprintf("%.2f", imp)), hjust = -0.15, size = 3.3, colour = "#0b2545") +
      xlim(0, min(1, max(df$imp) * 1.15)) +
      labs(title = "Variable importance (cluster separation)",
           subtitle = "eta-squared: fraction of each variable's spread explained by the clusters",
           x = "eta-squared (0-1)", y = NULL) + theme_pub() })
  output$plot_imp <- renderPlot(plot_imp())

  # ---- Cluster profile heatmap --------------------------------------------
  # Standardised feature means per cluster (z-scores across the whole sample),
  # rows ordered by how strongly each feature separates the clusters.
  profile_data <- reactive({
    r <- results(); X <- as.matrix(r$X); g <- factor(r$pred)
    Z <- as.matrix(standardise_features(X))                # safe z-scores
    prof <- t(sapply(colnames(X), function(v) tapply(Z[, v], g, mean)))
    colnames(prof) <- levels(g)
    eta2 <- apply(X, 2, function(x) { grand <- mean(x)
      ssb <- sum(tapply(x, g, function(v) length(v) * (mean(v) - grand)^2)); sst <- sum((x - grand)^2)
      if (sst <= 0) 0 else ssb / sst })
    ord <- order(eta2)                                     # least to most important (y goes up)
    long <- expand.grid(feature = rownames(prof), cluster = colnames(prof),
                        stringsAsFactors = FALSE)
    long$z <- as.vector(prof)
    long$feature <- factor(long$feature, levels = rownames(prof)[ord])
    long$cluster <- factor(long$cluster, levels = colnames(prof))
    list(long = long, lim = max(abs(prof)))
  })
  plot_profile <- reactive({
    pd <- profile_data(); lim <- pd$lim
    ggplot(pd$long, aes(cluster, feature, fill = z)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = sprintf("%+.2f", z),
                    colour = ifelse(abs(z) > lim * 0.6, "#ffffff", "#0b2545")),
                size = 3.6, fontface = "bold") +
      scale_colour_identity() +
      scale_fill_gradient2(low = "#B2182B", mid = "#f7f7f7", high = "#14427a",
                           midpoint = 0, limits = c(-lim, lim), name = "z-score") +
      labs(title = "Cluster profiles",
           subtitle = "standardised mean of each feature per cluster (blue high, red low)",
           x = "cluster", y = NULL) + theme_pub() +
      theme(panel.grid = element_blank())
  })
  output$plot_profile <- renderPlot(plot_profile())

  output$note_profile <- renderUI({
    pd <- profile_data(); long <- pd$long
    # Find the feature with the largest absolute z-score in each cluster.
    lines <- vapply(levels(long$cluster), function(cl) {
      sub <- long[long$cluster == cl, ]; k <- which.max(abs(sub$z))
      dir <- if (sub$z[k] >= 0) "high" else "low"
      sprintf("cluster %s stands out for %s <b>%s</b>", cl, dir, as.character(sub$feature[k]))
    }, character(1))
    txt <- paste0("Each cell shows a cluster average in standard-deviation units. ",
                  "Blue is above the overall average and red is below. ",
                  "Reading down a column describes that cluster. In short, ",
                  paste(lines, collapse = "; "), ".")
    rec <- "This is the quickest way to describe the clusters in plain terms for a report or a talk."
    div(class = "analysis-note", HTML(paste(txt, rec)))
  })

  # ---- Assignments + R code ----------------------------------------------
  labels_df <- reactive({ r <- results(); out <- data.frame(r$X, signal = round(r$signal, 1), cluster = r$pred)
    if (!is.null(r$truth)) out$true_class <- r$truth; out })
  if (has_DT) output$tbl_labels <- DT::renderDT(
    DT::datatable(labels_df(), rownames = FALSE, class = "compact stripe", options = list(pageLength = 15)))
  else output$tbl_labels2 <- renderTable(head(labels_df(), 50))

  # data-loading snippet that matches the sidebar choice
  data_code <- reactive({
    if (input$src == "builtin") {
      switch(input$builtin,
        "Iris (150 x 4, 3 classes)" =
          "data(iris)\nX     <- iris[, 1:4]\ntruth <- iris$Species",
        "Ceramic (88 x 17, 2 classes)" =
          "data(ceramic)\nX     <- ceramic[, setdiff(names(ceramic), \"class\")]\ntruth <- ceramic$class",
        "Glass (214 x 9, 6 classes)" =
          "data(glass)\nX     <- glass[, setdiff(names(glass), \"class\")]\ntruth <- glass$class",
        "Raisin (900 x 7, 2 classes)" =
          "data(raisin)\nX     <- raisin[, setdiff(names(raisin), \"class\")]\ntruth <- raisin$class",
        "Breast cancer (569 x 30, 2 classes)" =
          "data(breast_cancer)\nX     <- breast_cancer[, setdiff(names(breast_cancer), \"class\")]\ntruth <- breast_cancer$class",
        "Rice (3810 x 7, 2 classes)" =
          "data(rice)\nX     <- rice[, setdiff(names(rice), \"class\")]\ntruth <- rice$class",
        "Image segmentation (2310 x 19, 7 classes)" =
          "data(image_segmentation)\nX     <- image_segmentation[, setdiff(names(image_segmentation), \"class\")]\ntruth <- image_segmentation$class",
        "Waveform (5000 x 21, 3 classes)" =
          "data(waveform)\nX     <- waveform[, setdiff(names(waveform), \"class\")]\ntruth <- waveform$class",
        "Two moons (simulated)" =
          "d     <- gen_two_moons(500)\nX     <- d[, c(\"x\", \"y\")]\ntruth <- d$class",
        "V-shape (simulated)" =
          "data(v_shape)\nX     <- v_shape[, c(\"x\", \"y\")]\ntruth <- v_shape$class",
        "Concentric circles (simulated)" =
          "d     <- gen_concentric_circles(1500)\nX     <- d[, c(\"x\", \"y\")]\ntruth <- d$class",
        "Three spirals (simulated)" =
          "d     <- gen_three_spirals(900)\nX     <- d[, c(\"x\", \"y\")]\ntruth <- d$class",
        "Smiley shapes (simulated)" =
          "d     <- gen_smiley()\nX     <- d[, c(\"x\", \"y\")]\ntruth <- d$class",
        "Cassini (simulated)" =
          "data(cassini)\nX     <- cassini[, c(\"x\", \"y\")]\ntruth <- cassini$class",
        "# X <- <your feature columns>\n# truth <- <your label column, or NULL>")
    } else {
      feats <- if (!is.null(input$feat)) paste(sprintf('"%s"', input$feat), collapse = ", ") else "..."
      lbl <- if (!is.null(input$label) && input$label != "(none)")
        sprintf("truth <- df[[\"%s\"]]", input$label) else "truth <- NULL"
      paste0("df       <- read.csv(\"your_file.csv\", stringsAsFactors = TRUE)\n",
             sprintf("features <- c(%s)\n", feats),
             if (!is.null(input$label) && input$label != "(none)")
               sprintf("features <- setdiff(features, \"%s\")  # remove the reference label\n", input$label)
             else "",
             "X        <- df[, features, drop = FALSE]\n", lbl)
    }
  })

  output$rcode <- renderText({
    mut  <- ifelse(identical(input$graph, "mutual"), "TRUE", "FALSE")
    h    <- input$h; kn <- input$kn
    kmax <- input$kmax
    sk   <- input$sweep_k; sh <- input$sweep_h
    metric_code <- paste(sprintf('"%s"', input$rank_metrics), collapse = ", ")
    method_code <- paste(sprintf('"%s"', input$bench_methods), collapse = ", ")

    paste0(
"# ============================================================================\n",
"# clusta - full workflow for this session\n",
"# Reproduces every step the app runs. Requires: clusta, ggplot2, cluster.\n",
"# ============================================================================\n",
"library(clusta)\nlibrary(ggplot2)\n\n",

"# ---- 1. data ---------------------------------------------------------------\n",
data_code(), "\n",
if (isTRUE(input$scale))
paste0(
"# Safe z-scores: constant columns become zero instead of NaN.\n",
"centres <- colMeans(X)\n",
"spreads <- vapply(X, sd, numeric(1))\n",
"variable <- is.finite(spreads) & spreads > sqrt(.Machine$double.eps)\n",
"X <- sweep(as.matrix(X), 2, centres, \"-\")\n",
"if (any(variable)) X[, variable] <- sweep(X[, variable, drop = FALSE], 2, spreads[variable], \"/\")\n",
"if (any(!variable)) X[, !variable] <- 0\n",
"X <- as.data.frame(X, check.names = FALSE)\n") else
"# (features left on their original scale)\n",
"\n",

"# ---- 2. S-MPDP clustering --------------------------------------------------\n",
"set.seed(12345)\n",
sprintf("res  <- spectral_mpdp(X, h = %d, k_neighbors = %d, mutual = %s)\n", h, kn, mut),
"pred <- res$cluster_results$cluster\n",
"mp   <- attr(res, \"mpdp\")     # best-fit distribution, boundaries, signal\n",
"sig  <- attr(res, \"signal\")   # the 1-D spectral signal\n",
"cat(\"best-fit distribution:\", mp$distr, \"\\n\")\n",
"cat(\"cluster boundaries    :\", paste(round(mp$OSB, 2), collapse = \", \"), \"\\n\")\n",
"res$cluster_results$confidence   # per-point assignment confidence (0 = on a boundary)\n\n",

"# ---- 2b. figures and helpers straight from the clusta package -------------\n",
"# Each figure below can be regenerated with one call. autoplot() returns the\n",
"# ggplot so you can theme or save it.\n",
"plot(res, \"clusters\")     # cluster map with ellipses\n",
"plot(res, \"signal\")       # 1-D signal with boundaries\n",
"plot(res, \"confidence\")   # cluster map faded by assignment confidence\n",
"plot(res, \"eigengap\")     # eigenvalue gap (a spectral guide to k)\n",
"plot(res, \"similarity\")   # neighbourhood matrix ordered by cluster\n",
"plot(res, \"profile\")      # standardised feature means per cluster\n",
sprintf("suggest_k(X, k_neighbors = %d)                 # eigen-gap suggestion for k\n", kn),
sprintf("cluster_stability(X, h = %d, k_neighbors = %d, B = 50, seed = 12345)  # bootstrap Jaccard\n\n", h, kn),

"# ---- 3. accuracy vs true labels -------------------------------------------\n",
sprintf("selected_metrics <- c(%s)\n", metric_code),
"cluster_metrics(X, truth, pred, metrics = selected_metrics)\n\n",

if (isTRUE(input$bench) && length(input$bench_methods)) paste0(
"# ---- 4. compare against baseline methods ----------------------------------\n",
sprintf("selected_methods <- c(%s)\n", method_code),
sprintf("preds <- c(list(`S-MPDP` = pred), run_clustering_benchmarks(X, L = %d, k_neb = %d, mutual = %s, methods = selected_methods))\n", h, kn, mut),
"metrics <- t(sapply(preds, function(p) cluster_metrics(X, truth, p, metrics = selected_metrics)))\n",
"round(metrics, 3)\n",
"# which method does best all round? rank them within each metric and average.\n",
"# DB is flipped first because it is the one metric where small wins.\n",
"M <- metrics[, selected_metrics, drop = FALSE]\n",
"if (\"DB\" %in% colnames(M)) M[, \"DB\"] <- -M[, \"DB\"]\n",
"keep <- apply(M, 2, function(v) all(is.finite(v)) && diff(range(v)) > 0)\n",
"friedman_ranks(t(M[, keep]))\n\n") else
"# (baseline comparison switched off, or no comparison methods selected)\n\n",

"# ---- 5. cluster map -------------------------------------------------------\n",
"# Two features are plotted directly. More features are shown on PC1 and PC2.\n",
"if (ncol(X) == 2) {\n",
"  co <- data.frame(A = X[[1]], B = X[[2]])\n",
"} else {\n",
"  pr <- prcomp(as.matrix(X)); co <- data.frame(A = pr$x[, 1], B = pr$x[, 2])\n",
"}\n",
"map_df <- data.frame(co, cluster = factor(pred))\n",
"p_map  <- ggplot(map_df, aes(A, B, colour = cluster)) +\n",
"  geom_point(size = 2, alpha = 0.85) +\n",
if (isTRUE(input$ellipse))
"  stat_ellipse(type = \"norm\", level = 0.9) +\n" else "",
"  coord_equal() + labs(title = \"S-MPDP clusters\") + theme_minimal()\n",
"print(p_map)\n\n",

"# ---- 6. the 1-D signal with boundaries ------------------------------------\n",
"sig_df <- data.frame(signal = sig, cluster = factor(pred))\n",
"bnds   <- mp$OSB[-length(mp$OSB)]\n",
"p_sig  <- ggplot(sig_df, aes(signal, fill = cluster)) +\n",
"  geom_histogram(bins = 40, colour = \"white\") +\n",
"  geom_vline(xintercept = bnds, linetype = \"dashed\") +\n",
"  labs(title = \"Spectral 1-D signal\", x = \"1-D signal (0-100)\") + theme_minimal()\n",
"print(p_sig)\n\n",

"# ---- 7. silhouette --------------------------------------------------------\n",
"library(cluster)\n",
"si <- silhouette(as.integer(factor(pred)), dist(as.matrix(X)))\n",
"cat(\"average silhouette width:\", round(mean(si[, 3]), 3), \"\\n\")\n",
"plot(si)\n\n",

"# ---- 8. confusion matrix --------------------------------------------------\n",
"table(True = truth, Predicted = pred)\n\n",

"# ---- 9. suggest the number of clusters ------------------------------------\n",
sprintf("ks   <- 2:%d\n", max(3, kmax)),
"scan <- data.frame(k = ks, Silhouette = NA, ARI = NA)\n",
"D    <- dist(as.matrix(X))\n",
"for (i in seq_along(ks)) {\n",
sprintf("  p <- spectral_mpdp(X, h = ks[i], k_neighbors = %d, mutual = %s)$cluster_results$cluster\n", kn, mut),
"  if (length(unique(p)) < 2) next\n",
"  scan$Silhouette[i] <- mean(silhouette(as.integer(factor(p)), D)[, 3])\n",
"  if (!is.null(truth)) scan$ARI[i] <- cluster_metrics(X, truth, p)[\"ARI\"]\n",
"}\n",
"scan   # best k = highest ARI (with labels) or highest silhouette\n\n",

"# ---- 10. sensitivity sweep (k_neighbors x h) ------------------------------\n",
"# how much does the answer depend on the one setting you have to choose?\n",
sprintf("sens <- smpdp_sensitivity(X, truth = truth, k_grid = c(%s), h_grid = c(%s),\n",
        gsub("[^0-9,]", "", sk), gsub("[^0-9,]", "", sh)),
sprintf("                          mutual = %s, seed = 12345)\n", mut),
"sens          # the best cell, and the range of scores over the grid\n",
"plot(sens)    # the grid as a heatmap\n\n",

"# ---- 11. PCA and variable importance --------------------------------------\n",
"Xmat <- as.matrix(X)\n",
"nonconstant <- apply(Xmat, 2, sd) > sqrt(.Machine$double.eps)\n",
"if (sum(nonconstant) < 2) stop(\"PCA needs at least two non-constant features.\")\n",
"if (any(!nonconstant)) message(\"PCA omitted constant feature(s): \",\n",
"                               paste(colnames(Xmat)[!nonconstant], collapse = \", \"))\n",
"pr <- prcomp(Xmat[, nonconstant, drop = FALSE], center = TRUE, scale. = TRUE)\n",
"round(100 * pr$sdev^2 / sum(pr$sdev^2), 1)   # variance explained (scree)\n",
"# eta-squared: fraction of each variable's spread explained by the clusters\n",
"g    <- factor(pred)\n",
"eta2 <- apply(as.matrix(X), 2, function(x) {\n",
"  grand <- mean(x)\n",
"  ssb   <- sum(tapply(x, g, function(v) length(v) * (mean(v) - grand)^2))\n",
"  sst   <- sum((x - grand)^2)\n",
"  if (sst <= 0) 0 else ssb / sst\n",
"})\n",
"sort(eta2, decreasing = TRUE)\n\n",

"# ---- 12. spectral diagnostics (from Stage 1) ------------------------------\n",
"ev  <- attr(res, \"eigenvalues\")   # spectrum of the normalised Laplacian\n",
"W   <- attr(res, \"affinity\")      # locally scaled k-NN affinity matrix\n",
"# eigenvalue gap: the largest drop suggests the number of clusters\n",
"# Stage 1 ranks eigenvectors by |eigenvalue|, so read the gap on that scale\n",
"top  <- abs(ev)[1:min(length(ev), 16)]\n",
"gaps <- -diff(top)\n",
"cat(\"eigen-gap suggests k =\", which.max(gaps), \"\\n\")\n",
sprintf("suggest_k(X, k_neighbors = %d)   # the same answer, straight from the package\n", kn),
"plot(seq_along(top), top, type = \"b\", xlab = \"eigenvalue index\", ylab = \"|eigenvalue|\")\n",
"# similarity matrix ordered by cluster shows block-diagonal structure\n",
"ord <- order(pred, sig)\n",
"image(W[ord, rev(ord)], xaxt = \"n\", yaxt = \"n\", col = hcl.colors(20, \"Blues\", rev = TRUE))\n\n",

"# ---- 13. assignment confidence (distance to nearest boundary) -------------\n",
"cuts   <- mp$OSB[-length(mp$OSB)]\n",
"margin <- sapply(sig, function(v) min(abs(v - cuts)))\n",
"conf   <- margin / max(margin)     # 0 = on a boundary, 1 = most confident\n",
"summary(conf)\n\n",

"# ---- 14. cluster profiles (standardised feature means) --------------------\n",
"Z    <- scale(as.matrix(X))\n",
"Z[!is.finite(Z)] <- 0  # constant features carry no profile information\n",
"prof <- t(sapply(colnames(X), function(v) tapply(Z[, v], g, mean)))\n",
"round(prof, 2)   # blue/high, red/low when drawn as a heatmap\n\n",

"# ---- 15. the rest of the package: the DP method family --------------------\n",
"# clusta() drives the same contiguous-segment engine under other strategies.\n",
"# Most results carry a certified gap: 0% means the global optimum. It is not\n",
"# reported for \"spectral\" or \"parametric\", whose objective is not WCSS.\n",
if (identical(input$dp_method, "wcss"))
  sprintf("X_dp <- X[, \"%s\", drop = FALSE]   # one-variable method\n", input$dp_var)
else if (input$dp_method %in% c("exact2d", "sweep"))
  sprintf("X_dp <- X[, c(%s), drop = FALSE]   # these methods require two variables\n",
          paste(sprintf('"%s"', input$dp_vars), collapse = ", "))
else "X_dp <- X\n",
sprintf("cl <- clusta(X_dp, k = %d, method = \"%s\", objective = \"%s\", scale = %s, k_neighbors = %d, fit_engine = \"%s\")\n",
        input$dp_k, input$dp_method, input$dp_obj,
        ifelse(isTRUE(input$dp_scale), "TRUE", "FALSE"), kn,
        input$dp_engine %||% "fitdistrplus"),
"cl                                  # sizes, centres, WCSS, BIC, silhouette, gap\n",
"fviz_clusta(cl)                     # ggplot2 figure of the clustering\n",
"plot(cl, which = \"silhouette\")      # base-graphics silhouette\n",
sprintf("clusta_compare(X_dp, k = %d, method = \"%s\", nstart = 25, seed = 12345, objective = \"%s\", scale = %s, k_neighbors = %d, fit_engine = \"%s\")\n",
        input$dp_k, input$dp_method, input$dp_obj,
        ifelse(isTRUE(input$dp_scale), "TRUE", "FALSE"), kn,
        input$dp_engine %||% "fitdistrplus"),
sprintf("clusta_elbow(X_dp, k_range = %s, method = \"%s\", objective = \"%s\", scale = %s, k_neighbors = %d, fit_engine = \"%s\")   # WCSS, BIC, silhouette, gap\n\n",
        if (identical(input$dp_method, "exact2d")) "2" else "2:8",
        input$dp_method, input$dp_obj,
        ifelse(isTRUE(input$dp_scale), "TRUE", "FALSE"), kn,
        input$dp_engine %||% "fitdistrplus"),
sprintf("# Stage 2 on its own: the distribution-aware DP for a single variable\n"),
sprintf("fit1 <- mpdp(X[[\"%s\"]], h = %d)\n", input$dp_var %||% "your_variable", input$dp_k),
"summary(fit1)                       # fitted distribution and optimum boundaries\n\n",

"# ---- 16. save the assignments and a plot ----------------------------------\n",
"out <- data.frame(X, signal = round(sig, 1), cluster = pred)\n",
"if (!is.null(truth)) out$true_class <- truth\n",
"write.csv(out, \"clusta_assignments.csv\", row.names = FALSE)\n",
"ggsave(\"clusta_cluster_map.png\", p_map, width = 8, height = 6, dpi = 300, bg = \"white\")\n")
  })

  # ---- downloads ----------------------------------------------------------
  save_plot <- function(p, name) downloadHandler(
    filename = function() paste0(name, ".png"),
    content  = function(f) ggsave(f, p(), width = 8, height = 6, dpi = 300, bg = "white"))
  output$dl_map     <- save_plot(plot_map,     "clusta_cluster_map")
  output$dl_sig     <- save_plot(plot_signal,  "clusta_signal")
  output$dl_conf    <- save_plot(plot_conf_map, "clusta_confidence")
  output$dl_eigen   <- save_plot(plot_eigen,   "clusta_eigen_gap")
  output$dl_affin   <- save_plot(plot_affin,   "clusta_similarity_matrix")
  output$dl_bar     <- save_plot(plot_bar,     "clusta_metrics")
  output$dl_sil     <- save_plot(plot_sil,     "clusta_silhouette")
  output$dl_ksearch <- save_plot(plot_ksearch, "clusta_choose_k")
  output$dl_biplot  <- save_plot(plot_biplot,  "clusta_pca_biplot")
  output$dl_imp     <- save_plot(plot_imp,     "clusta_variable_importance")
  output$dl_profile <- save_plot(plot_profile, "clusta_cluster_profiles")
  output$dl_boot    <- save_plot(plot_boot,    "clusta_bootstrap_stability")
  output$dl_ranks   <- save_plot(plot_ranks,   "clusta_method_ranks")
  output$dl_dp      <- save_plot(plot_dp,      "clusta_dp_clusters")
  output$dl_sweep   <- save_plot(plot_sweep,   "clusta_sensitivity")
  output$dl_elbow   <- downloadHandler(filename = function() "clusta_choose_k_dp.png",
    content = function(f) ggsave(f, plot_elbow(), width = 10, height = 4, dpi = 300, bg = "white"))
  output$dl_metrics <- downloadHandler(filename = function() "clusta_metrics.csv",
    content = function(f) write.csv(metrics_df(), f, row.names = FALSE))
  output$dl_labels  <- downloadHandler(filename = function() "clusta_assignments.csv",
    content = function(f) write.csv(labels_df(), f, row.names = FALSE))
}

shinyApp(ui, server)
