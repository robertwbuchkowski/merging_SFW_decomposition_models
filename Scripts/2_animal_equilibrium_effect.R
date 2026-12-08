#------------------------------------------------------------------------#
# 2. Animal effects at equilibrium ----
#------------------------------------------------------------------------#
# For every scenario, under constant mean climate forcing and with the fitted
# animal parameters from Scripts/1:
#   1. equilibrium without animals (baseline)
#   2. equilibrium with animals (treatment, all pathways on)
#   3. equilibrium with animals but the non-trophic effects switched off
# Effects per pool, relative to the baseline:
#   total        all pathways on (2 - 1)
#   trophic      non-trophic effects off (3 - 1)
#   nontrophic   total - trophic
# Then the carbon flux network at both equilibria and its change.
#
# Outputs (Results/):
#   animal_eq_effect.csv               effects per pool and scenario
#   animal_effect_summary.csv          effects on total soil + root C per scenario
#   flux_network_mass_balance.csv      mass balance of every flux network
#   figures/flux_network_<scenario>.png (+ .csv)  fluxes with and without
#                                      animals, and the change
#   figures/flux_network_change_all_scenarios.png  change panels of all scenarios
#   figures/flux_network_change_summary_portrait.png / _landscape.png
#                                      simplified change figure: model structure
#                                      with NPP inputs, a key, one panel per scenario
#   figures/flux_network_wiring.png    how the model is wired (no values)
library(pacman); p_load(deSolve, rootSolve, tidyverse, patchwork)
source("R/climate_forcing.R"); source("R/millennial_model.R")
source("R/setup.R");           source("R/spinup.R")
source("R/compare_functions.R"); source("R/fit_animals.R")
source("R/flux_network.R");    source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

scen          <- read_scenarios("Data")
fitted_params <- load_fitted_params("Results/fitted_animal_params.csv")

animal_eq_effect <- list()
flux_nets <- list()       # flux network of every scenario
for (scenario in names(scen)) {
  pair <- setup_scenario_pair(scen, scenario)
  # fitted values go into both arms: the soil without animals depends on the
  # fitted non-trophic slopes when nontrophic_ref_frac > 0
  pair <- apply_fitted_params(pair, fitted_params, scenario)

  pair$baseline  <- spinup_equilibrium(pair$baseline)
  pair$treatment <- spinup_equilibrium(pair$treatment,
                                       warm_start = pair$baseline$init_state_spin)
  eq_b <- pair$baseline$init_state_spin
  eq_t <- pair$treatment$init_state_spin
  animals <- intersect(c("Earthworm", "Detritivore", "RootHerb"), names(eq_t))
  cat("\nEquilibrium animal biomass (", model_name, "/", scenario, "):\n", sep = "")
  print(round(eq_t[animals], 4))

  # non-trophic effects switched off: the animal acts through feeding only
  pair_trophic <- zero_nontrophic_effects(pair)
  eq_trophic <- spinup_equilibrium(pair_trophic$treatment,
                                   warm_start = pair_trophic$baseline$init_state_spin)$init_state_spin

  eff_total   <- compare_vectors(eq_t,       eq_b)
  eff_trophic <- compare_vectors(eq_trophic, eq_b)
  stopifnot(identical(eff_total$name, eff_trophic$name))
  eff_nontrophic <- eff_total
  eff_nontrophic$treatment      <- NA_real_   # a difference of effects, not a state
  eff_nontrophic$difference     <- eff_total$difference - eff_trophic$difference
  eff_nontrophic$percent_change <- 100 * eff_nontrophic$difference / eff_total$baseline
  animal_eq_effect[[length(animal_eq_effect) + 1]] <- rbind(
    cbind(eff_total,      model = model_name, scenario = scenario, type = "total"),
    cbind(eff_nontrophic, model = model_name, scenario = scenario, type = "nontrophic"),
    cbind(eff_trophic,    model = model_name, scenario = scenario, type = "trophic"))

  # carbon flux network at both equilibria and the change
  net <- flux_network_scenario(scenario, scen, pair = pair)
  save_flux_network(net, sprintf("Results/figures/flux_network_%s.png", scenario))
  flux_nets[[scenario]] <- net
}
animal_eq_effect <- do.call("rbind", animal_eq_effect)

#------------------------------------------------------------------------#
# Flux network figures and mass balance ----
#------------------------------------------------------------------------#
save_flux_network_deltas(flux_nets, "Results/figures/flux_network_change_all_scenarios.png")
save_flux_network_summary(flux_nets, "Results/figures/flux_network_change_summary_portrait.png",
                          layout = "portrait")
save_flux_network_summary(flux_nets, "Results/figures/flux_network_change_summary_landscape.png",
                          layout = "landscape")

# mass balance: inflow - outflow per pool (~0 at equilibrium), the model's own
# d/dt, and NPP in vs CO2 + leaching out, with and without animals
flux_balance <- do.call(rbind, lapply(flux_nets, `[[`, "balance"))
write_csv(flux_balance, "Results/flux_network_mass_balance.csv")
cat(sprintf("\nFlux network mass balance: %d of %d checks balanced (largest |net| %.2g g C m-2 yr-1)\n",
            sum(flux_balance$balanced), nrow(flux_balance), max(abs(flux_balance$net))))
print(flux_balance[grepl("^SYSTEM", flux_balance$pool),
                   c("scenario", "arm", "inflow", "outflow", "net", "balanced")], row.names = FALSE)

# how the model is wired (every flux, no values), with dashed lines from each
# animal to the flux its non-trophic effect acts on
save_flux_network_wiring("Results/figures/flux_network_wiring.png")
write_csv(animal_eq_effect, "Results/animal_eq_effect.csv")

#------------------------------------------------------------------------#
# Summary: effects on total soil + root C, one row per scenario ----
#------------------------------------------------------------------------#
# Summed over the pools shared by both arms (animal pools have no baseline and
# are excluded). pct_nontrophic_of_total is the non-trophic share of the total.
animal_effect_summary <- animal_eq_effect %>%
  filter(!is.na(difference)) %>%
  group_by(model, scenario, type) %>%
  summarise(effect = sum(difference),
            baseline = sum(baseline), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = effect) %>%
  transmute(model, scenario,
            total_effect_gCm2       = signif(total, 2),
            nontrophic_effect_gCm2  = signif(nontrophic, 2),
            pct_nontrophic_of_total = signif(100 * nontrophic / total, 2),
            trophic_effect_gCm2     = signif(trophic, 2),
            pct_total_of_baseline   = signif(100 * total / baseline, 2))

write_csv(animal_effect_summary, "Results/animal_effect_summary.csv")
cat("\nAnimal effect on total soil + root C (g C m-2), by scenario:\n")
print(as.data.frame(animal_effect_summary), row.names = FALSE)
