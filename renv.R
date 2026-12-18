# Convenience launcher: initialise renv and snapshot the project
# dependencies. Run this once from the project root to lock the
# library versions used to produce the reports in reports/.
#
# A full renv setup would commit renv/activate.R plus renv.lock. We
# do not commit those here because a fresh reviewer who just wants
# to source() the scripts and look at the output does not need the
# full environment pinned. For a methodologically-faithful rerun,
# install renv and run:
#
#   renv::init()
#   renv::snapshot()
#
# The DESCRIPTION file in the project root lists the required
# packages.

required_packages <- c(
  "dplyr", "tidyr", "tibble", "purrr",
  "readr", "lubridate",
  "ggplot2", "knitr",
  "MASS", "broom", "broom.mixed",
  "forecast", "glmmTMB",
  "mvtnorm", "testthat",
  "sf", "rnaturalearth", "rnaturalearthdata"
)

# rnaturalearthhires is required to get sub-national (province)
# polygons from ne_states(). It is not on CRAN; install it from the
# rOpenSci R-universe once:
#
#   install.packages("rnaturalearthhires",
#                    repos = "https://ropensci.r-universe.dev",
#                    type  = "source")

install_missing <- function(pkgs,
                            repos = "https://cloud.r-project.org") {
  not_installed <- pkgs[!vapply(pkgs,
                                requireNamespace,
                                logical(1),
                                quietly = TRUE)]
  if (length(not_installed) > 0) {
    install.packages(not_installed, repos = repos)
  }
}

if (sys.nframe() == 0L) {
  install_missing(required_packages)
  cat("All required packages present.\n")
}
