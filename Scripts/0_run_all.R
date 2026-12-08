#------------------------------------------------------------------------#
# 0. Run all: regenerate every result ----
#------------------------------------------------------------------------#
# Runs Scripts/1-8 in order. Run from the project root:
#   source("Scripts/0_run_all.R")
# See README.md for an overview of the project.
#
# Steps (later steps need the outputs of earlier ones):
#   1 fit_all_animals             fitted animal parameters and the ranges of the
#                                 non-trophic intercepts and slopes
#                                 -> Results/fitted_animal_params.csv,
#                                    Results/fitted_intercept_slope_*.csv
#   2 animal_equilibrium_effect   equilibrium animal effects and carbon flux networks
#                                 -> Results/animal_eq_effect.csv,
#                                    Results/animal_effect_summary.csv,
#                                    Results/figures/flux_network_*.png
#   3 followup_analysis           seasonal spin-up of the soil without animals,
#                                 then ~50-yr animal invasion runs
#                                 -> Data/spinup/, Data/followup/,
#                                    Results/figures/followup_*
#   4 uncertainty_animal_effect   Latin-hypercube uncertainty of the headline effect
#                                 -> Results/animal_effect_table.csv (paper table),
#                                    Results/animal_effect_uncertainty_*.csv
#   5 parameter_identifiability   which parameters artificial data can identify (FME)
#                                 -> Results/identifiability_*
#   6 sobol_variance_partition    Sobol' indices of every parameter
#                                 -> Results/sobol_*
#   7 multistability_test         diagnostic: alternative stable states (off by default)
#                                 -> Results/multistability_*
#   8 manuscript_parameter_tables scenario inputs with values and sources
#                                 -> Results/tables/
#
# Forcing: steps 1, 2 and 4-7 use the equilibrium under constant mean climate
# forcing; only step 3 simulates the seasonal dynamics.
# Run time: steps 1-3 take ~10 min in total; steps 4 and 6 are the long ones
# (step 6 ~5-6 CPU-hours per scenario at N = 1000; see its header).
#
# Each script is self-contained (it sources the R/ files it needs). This
# wrapper runs each in the global environment, as if run by hand, optionally
# clearing it first so every step starts fresh.
# Step-through debugging: debug_functions <- TRUE flags every function a script
# sources with debugonce(), so the browser opens the first time each is
# called; model evaluations then run serially so the debugger can reach them.

stopifnot(file.exists("R/setup.R"))         # guard: must be run from project root
source("R/run_utils.R")                     # run_one(), debugonce_functions()

debug_functions         <- FALSE  # TRUE = debugonce() on every function loaded by each script
clean_env_between_steps <- TRUE   # TRUE = clear the global environment before each step

run_step1 <- TRUE    # fit animal parameters (constant-forcing equilibrium)
run_step2 <- TRUE    # equilibrium animal effects + flux networks (constant forcing)
run_step3 <- TRUE    # seasonal spin-up + animal invasion trajectories
run_step4 <- TRUE    # uncertainty of the headline animal effect (Latin hypercube)
run_step5 <- TRUE    # parameter identifiability with artificial data (FME)
run_step6 <- TRUE    # Sobol' variance partition (all parameters)
run_step7 <- FALSE   # multiple-stable-states test (diagnostic; off by default)
run_step8 <- TRUE    # manuscript parameter tables

steps <- c(
  "1" = "Scripts/1_fit_all_animals.R",
  "2" = "Scripts/2_animal_equilibrium_effect.R",
  "3" = "Scripts/3_followup_analysis.R",
  "4" = "Scripts/4_uncertainty_animal_effect.R",
  "5" = "Scripts/5_parameter_identifiability.R",
  "6" = "Scripts/6_sobol_variance_partition.R",
  "7" = "Scripts/7_multistability_test.R",
  "8" = "Scripts/8_manuscript_parameter_tables.R")
run <- c(run_step1, run_step2, run_step3, run_step4, run_step5, run_step6,
         run_step7, run_step8)

options(sfw.debugonce = debug_functions)   # read by debugonce_functions() in each script
keep_objs <- c("run_one", "debugonce_functions", "steps", "run", "i", "t_all",
               "debug_functions", "clean_env_between_steps", "keep_objs",
               paste0("run_step", 1:8))

t_all <- Sys.time()
for (i in seq_along(steps)) if (run[i]) run_one(steps[[i]], clean = clean_env_between_steps,
                                                keep = keep_objs)
message(sprintf("\nAll requested steps finished in %.1f min.",
                as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
