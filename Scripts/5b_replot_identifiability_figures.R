#------------------------------------------------------------------------#
# 5b. Redraw the identifiability figures from saved results ----
#------------------------------------------------------------------------#
# Redraws the figures of Scripts/5 from its saved tables, without re-running
# the analysis. Run from the project root after Scripts/5.
#
# Inputs (Results/):  identifiability_summary.csv, identifiability_parameters.csv
# Outputs (Results/figures/):
#   identifiability_summary.png
#   identifiability_animal_params.png, identifiability_all_params.png
# Parameter labels carry their units (param_units in R/setup.R).
library(pacman); p_load(tidyverse)
source("R/setup.R")                 # rename_scenarios(), param_unit()
source("R/compare_functions.R")     # scenario order and labels
source("R/sensitivity_settings.R")  # param_labels
source("R/sensitivity_helpers.R")   # pretty_param(), pretty_param_units()
source("R/identifiability.R")       # plot_ident_summary(), plot_ident_params()

res_dir <- res_dir_default
fig_dir <- file.path(res_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

summ <- read_csv(file.path(res_dir, "identifiability_summary.csv"), show_col_types = FALSE)
prm  <- read_csv(file.path(res_dir, "identifiability_parameters.csv"), show_col_types = FALSE)
design_levels <- unique(prm$design)   # in the order of the designs in Scripts/5

ggsave(file.path(fig_dir, "identifiability_summary.png"), plot_ident_summary(summ, design_levels),
       width = 13, height = 7, dpi = 150, bg = "white")
ggsave(file.path(fig_dir, "identifiability_animal_params.png"),
       plot_ident_params(prm, design_levels, set = "animal"), width = 11, height = 7, dpi = 150, bg = "white")
ggsave(file.path(fig_dir, "identifiability_all_params.png"),
       plot_ident_params(prm, design_levels, set = "all"), width = 13, height = 14, dpi = 150, bg = "white")
cat("Redrew the identifiability figures in", fig_dir, "\n")
