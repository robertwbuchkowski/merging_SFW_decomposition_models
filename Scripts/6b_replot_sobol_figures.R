#------------------------------------------------------------------------#
# 6b. Redraw the Sobol' index figures from saved results ----
#------------------------------------------------------------------------#
# Redraws the Sobol' index figures of Scripts/6 from its saved tables,
# without re-running the analysis. Run from the project root after Scripts/6.
#
# Inputs (Results/):  sobol_indices.csv, sobol_summary.csv
# Outputs (Results/figures/):
#   sobol_indices.png             primary output (sobol_primary)
#   sobol_indices_<output>.png    the other outputs (pct, rank, abs)
# Parameter labels carry their units (param_units in R/sensitivity_settings.R).
library(pacman); p_load(tidyverse)
source("R/setup.R")                 # rename_scenarios()
source("R/compare_functions.R")     # scenario order and labels
source("R/sensitivity_settings.R")  # param_labels, param_units
source("R/sensitivity_helpers.R")   # pretty_param(), pretty_param_units()
source("R/sobol_variance.R")        # plot_sobol_indices()

sobol_primary <- "pct"   # as in Scripts/6: output of the main figure ("pct", "rank" or "abs")
res_dir <- res_dir_default
fig_dir <- file.path(res_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

indices <- read_csv(file.path(res_dir, "sobol_indices.csv"), show_col_types = FALSE)
summ    <- read_csv(file.path(res_dir, "sobol_summary.csv"), show_col_types = FALSE)

ggsave(file.path(fig_dir, "sobol_indices.png"), plot_sobol_indices(indices, summ, sobol_primary),
       width = 13, height = 9, dpi = 150, bg = "white")
for (other in setdiff(c("pct", "rank", "abs"), sobol_primary))
  if (any(indices$output == other))
    ggsave(file.path(fig_dir, paste0("sobol_indices_", other, ".png")),
           plot_sobol_indices(indices, summ, other), width = 13, height = 9, dpi = 150, bg = "white")
cat("Redrew the Sobol' index figures in", fig_dir, "\n")
