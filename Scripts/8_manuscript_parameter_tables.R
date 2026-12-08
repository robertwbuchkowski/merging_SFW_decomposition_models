#------------------------------------------------------------------------#
# 8. Manuscript parameter tables ----
#------------------------------------------------------------------------#
# Clean tables of the scenario inputs with values and sources, to be copied
# from Excel into Word:
#   Table 1  scenario structure and animal biomass
#   Table 2  site conditions (environment and productivity)
#   Table 3  animal parameters (fitted values from Scripts/1 where used)
#   Table 4  intercept and slope ranges of the non-trophic effects (fitted by Scripts/1)
# Reads Data/scenario_parameters.csv, Data/state_variables_value.csv,
# Data/state_variable_include.csv, Results/fitted_animal_params.csv and
# Results/fitted_intercept_slope_ranges.csv.
#
# Outputs:
#   Results/tables/manuscript_parameter_tables.xlsx  one sheet per table
#   Results/tables/Table_<n>_<name>.csv              the same as CSV
# Run from the project root (after Scripts/1 so fitted values are current).
library(pacman); p_load(openxlsx)
# the tables use superscripts, ±, × and en dashes: make sure R handles text as
# UTF-8 (already the case on current Windows, macOS and Linux set-ups)
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (loc in c("C.UTF-8", "en_US.UTF-8", "English_United States.utf8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
source("R/setup.R"); source("R/compare_functions.R")
source("R/sensitivity_settings.R"); source("R/sensitivity_helpers.R")
source("R/manuscript_tables.R")

tabs <- manuscript_parameter_tables("Data", fitted_file = "Results/fitted_animal_params.csv")
out  <- write_manuscript_tables(tabs, out_dir = "Results/tables")
for (nm in names(tabs)) { cat("\n====", nm, "====\n"); print(tabs[[nm]], right = FALSE) }
cat("\nSaved", out, "\n")
