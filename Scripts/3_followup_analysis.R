#------------------------------------------------------------------------#
# 3. Seasonal spin-up and animal follow-up (invasion) ----
#------------------------------------------------------------------------#
# The only script that simulates the seasonal dynamics. With the fitted
# animal parameters from Scripts/1, for every scenario:
#   SPIN-UP    the soil without animals is brought to its seasonal limit cycle
#              (Newton shooting, warm-started from the constant-forcing
#              equilibrium) and saved to Data/spinup/. Set do_spinup <- FALSE
#              to reuse the saved states.
#   FOLLOW-UP  from that limit cycle, n_years of
#                add                the animals introduced
#                continue_baseline  the same soil continued without animals
#              saved to Data/followup/, so the figures can be redrawn later
#              without re-running the simulations.
#
# Outputs:
#   Data/spinup/millennial_<scenario>_baseline.rds
#   Data/followup/millennial_<scenario>_add.rds / _continue_baseline.rds
#   Results/figures/followup_trajectories.pdf   every pool, added vs continued
#   Results/figures/followup_added_with_equilibrium.png
#     change in C through time (added - continued) stacked by pool, with the
#     equilibrium effect from Scripts/2 (Results/animal_eq_effect.csv) as a bar
library(pacman); p_load(deSolve, rootSolve, tidyverse)
source("R/climate_forcing.R"); source("R/millennial_model.R")
source("R/setup.R");           source("R/spinup.R")
source("R/compare_functions.R"); source("R/fit_animals.R")
source("R/followup.R");        source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

scen          <- read_scenarios("Data")
fitted_params <- load_fitted_params("Results/fitted_animal_params.csv")

do_spinup <- TRUE   # FALSE = reuse the saved Data/spinup/ states
n_years   <- 50     # length of every follow-up run
by        <- 1      # output interval (days)

spinup_file <- function(scenario)
  sprintf("Data/spinup/%s_%s_baseline.rds", model_name, scenario)

#------------------------------------------------------------------------#
# Spin-up: seasonal limit cycle without animals ----
#------------------------------------------------------------------------#
if (do_spinup) {
  for (scenario in names(scen)) {
    cat("\n==== SPIN-UP:", scenario, "====\n")
    pair <- setup_scenario_pair(scen, scenario)
    # fitted values in both arms (the soil without animals depends on the
    # fitted non-trophic slopes when nontrophic_ref_frac > 0)
    pair <- apply_fitted_params(pair, fitted_params, scenario)

    # constant-forcing equilibrium: warm start for the seasonal spin-up
    pair$baseline <- spinup_equilibrium(pair$baseline)
    dyn_b <- dynamic_spinup_newton(pair$baseline)
    cat("baseline converged:", dyn_b$converged, "\n")
    save_spinup(pair$baseline, dyn_b$final_state, scenario, "baseline")
  }
  cat("\nStable states saved under Data/spinup/.\n")
}

#------------------------------------------------------------------------#
# Follow-up: animals added vs baseline continued ----
#------------------------------------------------------------------------#
for (scenario in names(scen)) {
  if (!file.exists(spinup_file(scenario))) {
    message("skip (no saved spin-up): ", scenario)
    next
  }
  cat("\n==== ADD + continue-baseline:", scenario, "====\n")
  base_saved <- load_spinup(spinup_file(scenario))

  treatment_setup <- setup_scenario(scen, scenario, animals = TRUE)
  baseline_setup  <- setup_scenario(scen, scenario, animals = FALSE)
  baseline_setup$parms  <- base_saved$parms
  treatment_setup$parms <- base_saved$parms
  baseline_setup  <- apply_fitted_params(baseline_setup,  fitted_params, scenario)
  treatment_setup <- apply_fitted_params(treatment_setup, fitted_params, scenario)

  add     <- followup_add_animals(base_saved, treatment_setup, n_years = n_years, by = by)
  control <- followup_continue_baseline(base_saved, baseline_setup, n_years = n_years, by = by)
  save_followup(scenario, "add", add)
  save_followup(scenario, "continue_baseline", control)

  cat("Add-animals effect (end - baseline limit cycle), shared pools:\n")
  print(compare_vectors(final_state(add$out), base_saved$state))
}

#------------------------------------------------------------------------#
# Figures (from the saved Data/followup/ files) ----
#------------------------------------------------------------------------#
dir.create("Results/figures", showWarnings = FALSE, recursive = TRUE)
pdf("Results/figures/followup_trajectories.pdf", width = 8, height = 8)
for (scenario in intersect(names(scen), followup_scenarios()))
  print(plot_followup_add(scenario, by = 365))
dev.off()

p_combined <- plot_followup_with_eq(names(scen), by = 365,
                                    eq_csv = "Results/animal_eq_effect.csv",
                                    eq_type = "total")
ggsave("Results/figures/followup_added_with_equilibrium.png", p_combined,
       width = 11, height = 7, dpi = 300, bg = "white")
