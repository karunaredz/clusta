# =============================================================================
# Authors:
#   Karuna G. Reddy <karuna.reddy@auckland.ac.nz>
#   Gabiriele Bulivou <gabiriele.bulivou@usp.ac.fj>
#   M. G. M. Khan <mgm.khan@usp.ac.fj>
# Package version: 1.0-1
#
# zzz.R  -  load-time hooks.
#
# ggplot2 is optional. Register autoplot.smpdp only when ggplot2 is available.
# Users without ggplot2 can still use the base plot() method.
# =============================================================================

.onLoad <- function(libname, pkgname) {
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    registerS3method("autoplot", "smpdp", autoplot.smpdp,
                     envir = asNamespace("ggplot2"))
  }
  invisible()
}
###############################################################################
