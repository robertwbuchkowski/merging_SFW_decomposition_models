#------------------------------------------------------------------------#
# 7. Test for multiple stable states (constant forcing) ----
#------------------------------------------------------------------------#
# Microbial-explicit soil models can have more than one stable equilibrium
# (e.g. an active state and a microbial-collapse state). For each scenario the
# constant-forcing steady-state solver is run from many diverse initial
# conditions and the converged states are clustered.
#
# spinup_equilibrium() (rootSolve::runsteady) finds a steady state by forward
# integration, so it only lands on stable equilibria. Clustering the results
# from widely spread starts therefore counts the stable states and their
# basins of attraction. This does not prove uniqueness (a basin never seeded
# is missed), but single-state convergence from wide, extreme starts is
# strong evidence of a single stable state; >= 2 distinct states is proof of
# multistability. The test uses the soil without animals (use_treatment) at
# the parameter values in config/ and Data/ (no fitted animal parameters).
#
# Outputs (Results/):
#   multistability_summary.csv  one row per scenario
#   multistability_states.csv   every distinct state found
#   figures/multistability_states.png
# Helper functions: R/multistability.R.
library(pacman); p_load(deSolve, rootSolve, tidyverse)
source("R/climate_forcing.R"); source("R/millennial_model.R")
source("R/setup.R");           source("R/spinup.R")
source("R/compare_functions.R"); source("R/multistability.R")
source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

set.seed(1)                                   # reproducible initial-condition draws
scen      <- read_scenarios("Data")
scenarios <- names(scen)

fig_dir <- "Results/figures"; dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
res_dir <- "Results";         dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

#------------------------------------------------------------------------#
# Test settings ----
#------------------------------------------------------------------------#
n_starts   <- 60        # random initial conditions per scenario (+ fixed corners)
span_dec    <- 2        # random scaling spans +/- this many orders of magnitude
rel_tol     <- 1e-2     # two equilibria are "the same" if max relative diff < this
abs_floor   <- 1e-6     # ignore pools below this when comparing (numerical dust)
use_treatment <- FALSE  # FALSE = soil without animals; TRUE = with animals

#------------------------------------------------------------------------#
# Run all scenarios ----
#------------------------------------------------------------------------#
all_summary <- list(); all_states <- list()
for (sc in scenarios) {
  cat("\n=== multistability test:", sc, "===\n")
  r <- test_scenario(sc)
  print(r$summary)
  all_summary[[sc]] <- r$summary
  all_states[[sc]]  <- r$states
}
summary_tbl <- bind_rows(all_summary)
states_tbl  <- bind_rows(all_states)
write_csv(summary_tbl, file.path(res_dir, "multistability_summary.csv"))
write_csv(states_tbl,  file.path(res_dir, "multistability_states.csv"))

cat("\n================= RESULT =================\n")
print(as.data.frame(summary_tbl), row.names = FALSE)
if (any(summary_tbl$multistable)) {
  cat("\nALTERNATIVE STABLE STATES found in:",
      paste(summary_tbl$scenario[summary_tbl$multistable], collapse = ", "), "\n")
} else {
  cat("\nNo multistability detected: every scenario converged to a single stable",
      "state from all", unique(summary_tbl$n_tested), "seeds.\n")
}

#------------------------------------------------------------------------#
# Figure: total soil + root C of each distinct stable state ----
#------------------------------------------------------------------------#
# Point size = number of starts that fell into the state (basin share).
# More than one point in a column = multiple stable states.
p <- ggplot(states_tbl, aes(scenario, total_soil_C, size = n_starts)) +
  scale_x_discrete(labels = pretty_scenario) +
  geom_point(alpha = 0.7, colour = "#2166ac") +
  scale_size_area(max_size = 10, name = "Starts in basin") +
  labs(title = "Distinct stable states per scenario (constant forcing)",
       subtitle = "Each point = one converged stable state; >1 point in a column = alternative stable states",
       x = NULL, y = expression("Total soil + root C at equilibrium (g C m"^-2*")")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(fig_dir, "multistability_states.png"), p, width = 9, height = 6, dpi = 150)

cat("\nWrote:\n  ", file.path(res_dir, "multistability_summary.csv"),
    "\n  ", file.path(res_dir, "multistability_states.csv"),
    "\n  ", file.path(fig_dir, "multistability_states.png"), "\n")
