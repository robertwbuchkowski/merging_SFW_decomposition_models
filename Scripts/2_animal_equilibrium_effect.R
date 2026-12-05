#------------------------------------------------------------------------#
# Animal effects at equilibrium ----
#------------------------------------------------------------------------#
# EQUILIBRIUM ANIMAL EFFECTS at the default parameter values, per scenario,
# under constant mean climate forcing (the same steady state the animals are
# fitted at in Scripts/1):
#   baseline equilibrium (no animals) -> apply the fitted animal parameters ->
#   treatment equilibrium (with animals) -> treatment equilibrium with the
#   non-trophic effects switched off -> effects per pool:
#     total        all pathways on
#     nontrophic   NON-TROPHIC effect = total - trophic
#     trophic      TROPHIC effect: non-trophic effects switched off
#   -> carbon flux networks with and without animals.
# The seasonal spin-up used by the invasion runs is in Scripts/3.
#
# Outputs:
#   Results/animal_eq_effect.csv       effects per pool and scenario
#   Results/animal_effect_summary.csv  effects on total soil + root C, per scenario
#   Results/figures/flux_network_<scenario>.png (+ .csv)  carbon fluxes with and
#     without animals, and the change
#   Results/figures/flux_network_change_all_scenarios.png  the change panel of
#     every scenario in one figure
#   Results/figures/flux_network_wiring.png  how the model is wired (no values)
#   Results/figures/flux_network_change_summary_portrait.png / _landscape.png
#     simplified change figure: model structure with NPP inputs, a key, and one
#     panel per scenario (one arrow-width scale, values on changes >= 10% of
#     the panel's largest, % change in every pool box)
#   Results/flux_network_mass_balance.csv  mass balance of every flux network
#     (per pool and for the whole system, with and without animals)
# Run from the project root. Requires Results/fitted_animal_params.csv from
# Scripts/1_fit_all_animals.R when use_fitted_params = TRUE.
library(pacman); p_load(deSolve, rootSolve, tidyverse, patchwork)
source("R/climate_forcing.R"); source("R/spinup.R"); source("R/plot_ode_output.R")
source("R/setup.R");           source("R/compare_functions.R")
source("R/fit_animals.R");     source("R/dynamic_spinup.R")
source("R/millennial_model.R"); source("R/derive_millennial_parms.R")
source("R/flux_network.R")
source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

scen   <- read_scenarios("Data")
models <- c("millennial")

#------------------------------------------------------------------------#
# toggles ----
#------------------------------------------------------------------------#
use_fitted_params <- TRUE    # apply saved fitted params (from fit_all_animals.R)

# fitted animal parameters, keyed by model x scenario x param
fitted_params <- if (use_fitted_params)
  load_fitted_params("Results/fitted_animal_params.csv") else NULL

animal_eq_effect <- list()
flux_nets <- list()       # flux networks of every scenario, for the combined figure
for (model in models) {
  for (scenario in names(scen)) {

    pair <- setup_scenario_pair(model, scen, scenario)

    # apply the calibrated animal feeding/effect parameters to both arms (the
    # no-animal soil depends on the fitted non-trophic slopes when
    # nontrophic_ref_frac > 0; feeding rates have no effect without animals)
    if (use_fitted_params) {
      pair <- apply_fitted_params(pair, fitted_params, model, scenario)
    }

    # baseline equilibrium: the no-animal reference every effect is measured against
    pair$baseline <- spinup_equilibrium(pair$baseline)

    # treatment equilibrium + a quick print of the animal biomass reached
    if (is.null(pair$treatment$init_state_spin))
      pair$treatment <- spinup_equilibrium(pair$treatment,
                                           warm_start = pair$baseline$init_state_spin)
    eq_t    <- pair$treatment$init_state_spin
    animals <- intersect(c("Earthworm", "Detritivore", "RootHerb"),
                         names(eq_t))
    cat("\nEquilibrium animal biomass (", model, "/", scenario, "):\n", sep = "")
    print(round(eq_t[animals], 4))

    # re-equilibrate with the non-trophic effects switched off
    # (_pint / exudate slopes zeroed): the animal then acts through its
    # trophic effects only ("trophic")
    pair2     <- zero_nontrophic_effects(pair)
    eq_trophic <- spinup_equilibrium(pair2$treatment,
                                    warm_start = pair2$baseline$init_state_spin)$init_state_spin

    # effects vs the baseline equilibrium, per pool:
    #   total        all pathways on
    #   trophic      non-trophic effects off
    #   nontrophic   NON-TROPHIC effect = total - trophic
    eff_total  <- compare_vectors(eq_t,      pair$baseline$init_state_spin)
    eff_trophic     <- compare_vectors(eq_trophic, pair$baseline$init_state_spin)
    eff_nontrophic   <- eff_total
    stopifnot(identical(eff_total$name, eff_trophic$name))
    eff_nontrophic$treatment  <- NA_real_          # a difference of effects, not a state
    eff_nontrophic$difference <- eff_total$difference - eff_trophic$difference
    eff_nontrophic$percent_change <- 100 * eff_nontrophic$difference / eff_total$baseline
    animal_eq_effect[[length(animal_eq_effect) + 1]] <- rbind(
      cbind(eff_total, model = model, scenario = scenario, type = "total"),
      cbind(eff_nontrophic,  model = model, scenario = scenario, type = "nontrophic"),
      cbind(eff_trophic,    model = model, scenario = scenario, type = "trophic"))
    rm(pair2, eq_trophic, eff_total, eff_trophic, eff_nontrophic)

    # carbon flux network at both equilibria + the change
    # (Results/figures/flux_network_*.png, flux table alongside as .csv)
    net <- flux_network_scenario(model, scenario, scen, pair = pair)
    save_flux_network(net, sprintf("Results/figures/flux_network_%s.png", scenario))
    flux_nets[[scenario]] <- net
    rm(net)
  }
}

animal_eq_effect <- do.call("rbind", animal_eq_effect)

# change in carbon fluxes (with - without animals) of every scenario in one
# figure, one panel per scenario
save_flux_network_deltas(flux_nets, "Results/figures/flux_network_change_all_scenarios.png")

# simplified change figure (portrait for the page, landscape for slides):
# structure with NPP inputs, key, one panel per scenario
save_flux_network_summary(flux_nets, "Results/figures/flux_network_change_summary_portrait.png",
                          layout = "portrait")
save_flux_network_summary(flux_nets, "Results/figures/flux_network_change_summary_landscape.png",
                          layout = "landscape")

# mass balance of every flux network: inflow - outflow per pool (~0 at
# equilibrium), the model's own d/dt, and NPP in vs CO2 + leaching out
flux_balance <- do.call(rbind, lapply(flux_nets, `[[`, "balance"))
write_csv(flux_balance, "Results/flux_network_mass_balance.csv")
cat(sprintf("\nFlux network mass balance: %d of %d checks balanced (largest |net| %.2g g C m-2 yr-1)\n",
            sum(flux_balance$balanced), nrow(flux_balance), max(abs(flux_balance$net))))
print(flux_balance[grepl("^SYSTEM", flux_balance$pool),
                   c("scenario", "arm", "inflow", "outflow", "net", "balanced")], row.names = FALSE)

# introductory figure: how the model is wired (every flux, no values), with
# dashed lines from each animal to the flux its non-trophic
# effect acts on
save_flux_network_wiring("Results/figures/flux_network_wiring.png")
write_csv(animal_eq_effect, "Results/animal_eq_effect.csv")

#------------------------------------------------------------------------#
# summary table: total and non-trophic effect, one row per scenario ----
#------------------------------------------------------------------------#
# For each scenario the animal effect on TOTAL soil + root C is the net change
# summed over the shared pools (difference = treatment - baseline; animal
# biomass pools have no baseline so are NA and excluded). "trophic" repeats
# this with the non-trophic effects (_pint / exudate slopes)
# switched off: the trophic effects. The
# non-trophic effect (nontrophic) is total - trophic; pct_nontrophic is its
# share of the total effect.
animal_effect_summary <- animal_eq_effect %>%
  filter(!is.na(difference)) %>%                       # shared soil/root pools only
  group_by(model, scenario, type) %>%
  summarise(effect = sum(difference),
            baseline = sum(baseline), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = effect) %>%
  transmute(model, scenario,
            total_effect_gCm2       = signif(total, 2),
            nontrophic_effect_gCm2        = signif(nontrophic, 2),
            pct_nontrophic_of_total       = signif(100 * nontrophic / total, 2),
            trophic_effect_gCm2 = signif(trophic, 2),
            pct_total_of_baseline = signif(100 * total / baseline, 2))

write_csv(animal_effect_summary, "Results/animal_effect_summary.csv")
cat("\nAnimal effect on total soil + root C (g C m-2), by scenario:\n")
print(as.data.frame(animal_effect_summary), row.names = FALSE)
