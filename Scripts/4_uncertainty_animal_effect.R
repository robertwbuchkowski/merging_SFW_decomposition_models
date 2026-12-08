#------------------------------------------------------------------------#
# 4. Uncertainty of the headline animal effect (Latin hypercube) ----
#------------------------------------------------------------------------#
# Propagates parameter uncertainty to the headline result: the equilibrium
# animal effect on total soil + root C, per scenario:
#   total       all pathways on (treatment - baseline)
#   nontrophic  NON-TROPHIC effect = total minus the effect with the
#               non-trophic effects switched off (the TROPHIC effect,
#               "trophic" in the outputs).
# All parameters of the scenario (param_set_for(): general, scenario-specific
# and animal; the same set as the Sobol' analysis, Scripts/6) are sampled
# JOINTLY by Latin hypercube; every sample is solved to its equilibrium
# (baseline, treatment, treatment with non-trophic effects off).
# EQUILIBRIUM under constant mean climate forcing (~1 s per sample: 3
#   equilibria; 2000 samples x 4 scenarios ~2 CPU-hours, divided by n_cores).
#
# SAMPLING: each parameter is drawn from a normal distribution centred on its
#   model value, with SD = the SD reported in scenario_parameters.csv, else a CV of
#   cv_default (0.25: SD = a quarter of the value), reduced when a reported Min/Max implies less spread
#   (labelled SD / CV-MinMax / CV-default). It is truncated at +/- 2 SD, at the
#   reported Min/Max and at the physical bounds (proportions in [0, 1]
#   including p_a and p_b, sign kept, pH, clay+silt). Parameters reaching a bound are
#   listed in animal_effect_uncertainty_inputs.csv (bound_hit). Same rule as
#   the Sobol' analysis (Scripts/6); shared settings are in R/sensitivity_settings.R.
#   Samples whose mean moisture >= porosity (impossible soils) are skipped
#   without solving.
#
# RAREFACTION: all scenarios are then summarised over the same number of
#   samples (up_rarefy_n / up_rarefy_step below), drawn at random. Done twice:
#   for the ACCEPTED samples (main table) and for ALL CONVERGED samples, i.e.
#   the same subsetting as the Sobol' analysis (impossible soils and
#   unconverged runs removed, no realism filter; supplementary table).
#
# BASELINE REALISM FILTER: a sample is ACCEPTED only if its no-animal
#   equilibrium (a) keeps EVERY pool positive and non-zero
#   (> up_pool_floor) and
#   (b) stays within target ranges for the listed pools (defaults: each
#   scenario's all-default baseline, reference / factor .. x factor; editable
#   in Data/baseline_targets.csv).
#
# Outputs (Results/):
#   animal_effect_table.csv                   manuscript table: total and
#        non-trophic effects (g C m-2) and the total effect as % change in
#        soil C excluding roots and in all C (incl. roots and animal
#        biomass), at default values and as median
#        (95% interval) over the rarefied ACCEPTED samples, N and % accepted,
#        two significant figures
#   animal_effect_table_supplement.csv        the same over the rarefied ALL
#        CONVERGED samples (Sobol' subsetting), N and % converged
#   animal_effect_uncertainty_summary.csv     all subsets (all converged,
#        unflagged, accepted, and both rarefied subsets), with n and % kept
#   animal_effect_uncertainty_diagnostics.csv / _samples.csv / _inputs.csv,
#   baseline_targets_used.csv, figures/animal_effect_uncertainty.png
#
# Needs Results/fitted_animal_params.csv and fitted_intercept_slope_ranges.csv
# from Scripts/1. Helper functions: R/sensitivity_helpers.R,
# R/sensitivity_uncertainty.R.
library(pacman); p_load(deSolve, rootSolve, tidyverse)
source("R/climate_forcing.R"); source("R/millennial_model.R")
source("R/setup.R");           source("R/spinup.R")
source("R/compare_functions.R"); source("R/fit_animals.R")
source("R/scenario_uncertainty.R"); source("R/parallel_cluster.R")
source("R/sensitivity_settings.R")    # shared: parameter list, SD rule, bounds, solver
source("R/sensitivity_helpers.R")     # parameter sets, SD rule, model evaluation
source("R/sensitivity_uncertainty.R") # sampling, headline effects, realism filter
source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

scen      <- read_scenarios("Data")
scenarios <- names(scen)
res_dir <- res_dir_default;               dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
fig_dir <- file.path(res_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
fitted_params <- load_fitted_params(file.path(res_dir, "fitted_animal_params.csv"))

#------------------------------------------------------------------------#
# Sampling and filter settings ----
#------------------------------------------------------------------------#
up_n        <- 2000       # Latin-hypercube samples per scenario (3 equilibria each);
                          # ~10-30% pass the realism filter, so keep this large
up_seed     <- 20260827
# RAREFACTION: the quantiles of every scenario are computed from the SAME
# number of accepted samples, drawn at random from each scenario's accepted
# samples (subset "accepted (rarefied)" in the summary). NULL = automatic: the
# largest multiple of up_rarefy_step (1000, 1500, 2000, ...) not exceeding the
# smallest number of accepted samples of any scenario. Or set a number.
up_rarefy_n    <- NULL
up_rarefy_step <- 500

# The baseline realism filter (up_filter_pools, up_filter_factor, ...,
# up_targets_file) is set in R/sensitivity_settings.R.

#------------------------------------------------------------------------#
# Parallel execution ----
#------------------------------------------------------------------------#
n_cores <- max(1, parallel::detectCores(logical = FALSE) - 1)
if (isTRUE(getOption("sfw.debugonce", FALSE))) n_cores <- 1   # debugger cannot reach workers

#------------------------------------------------------------------------#
# Reported parameter uncertainty and parameter classes ----
#------------------------------------------------------------------------#
unc_all      <- read_param_uncertainty("Data/scenario_parameters.csv")
animal_unc   <- unc_all[unc_all$category %in% c("Animal", "Effect"), , drop = FALSE]
scenspec_unc <- unc_all[unc_all$category %in% c("Environment", "Productivity"), , drop = FALSE]

#------------------------------------------------------------------------#
# Start the worker pool ----
#------------------------------------------------------------------------#
cl <- model_cluster(
  n_cores,
  source_files = c("R/climate_forcing.R", "R/millennial_model.R", "R/setup.R",
                   "R/spinup.R", "R/compare_functions.R", "R/fit_animals.R",
                   "R/sensitivity_settings.R", "R/sensitivity_helpers.R",
                   "R/sensitivity_uncertainty.R"))
if (!is.null(cl)) cat("Running model evaluations on", length(cl), "worker processes.\n")

#------------------------------------------------------------------------#
# Run the uncertainty propagation ----
#------------------------------------------------------------------------#
up <- run_uncertainty_propagation_fn()
write_csv(up$samples,     file.path(res_dir, "animal_effect_uncertainty_samples.csv"))
write_csv(up$summary,     file.path(res_dir, "animal_effect_uncertainty_summary.csv"))
write_csv(up$diagnostics, file.path(res_dir, "animal_effect_uncertainty_diagnostics.csv"))
write_csv(up$inputs,      file.path(res_dir, "animal_effect_uncertainty_inputs.csv"))
# (columns sd_unwidened, fitted_range_lo/hi: the check against the intercept /
#  slope ranges fitted by Scripts/1)
write_csv(up$targets,     file.path(res_dir, "baseline_targets_used.csv"))

# manuscript tables: default + median (95% interval), two significant figures
#   main:          accepted samples (converged + baseline realism filter)
#   supplementary: all converged samples (the subsetting of the Sobol' analysis)
paper_tab <- animal_effect_paper_table(up$summary, "accepted")
supp_tab  <- animal_effect_paper_table(up$summary, "all converged")
write_csv(paper_tab, file.path(res_dir, "animal_effect_table.csv"))
write_csv(supp_tab,  file.path(res_dir, "animal_effect_table_supplement.csv"))
cat("\nManuscript table (Results/animal_effect_table.csv):\n")
print(paper_tab, row.names = FALSE)
cat("\nSupplementary table, Sobol' subsetting (Results/animal_effect_table_supplement.csv):\n")
print(supp_tab, row.names = FALSE)

# parameters whose sampling range is cut by a bound (proportions, sign, Min/Max)
hits <- up$inputs %>% filter(nzchar(bound_hit))
if (nrow(hits)) {
  cat("\nParameters whose sampling range reaches a bound:\n")
  print(hits %>% transmute(scenario, parameter, sd_source, cv = round(cv, 3),
                           lo = signif(lo, 4), hi = signif(hi, 4), bound_hit),
        row.names = FALSE)
}

cat("\nHeadline animal effect with propagated parameter uncertainty (g C m-2),",
    "accepted samples rarefied to", up$n_rarefied, "per scenario:\n")
print(up$summary %>% filter(subset == "accepted (rarefied)") %>%
        transmute(scenario, n, pct_accepted = round(pct_accepted_of_draws),
                  total  = sprintf("%.1f (%.1f to %.1f)", total_median, total_q025, total_q975),
                  nontrophic   = sprintf("%.1f (%.1f to %.1f)", nontrophic_median, nontrophic_q025, nontrophic_q975),
                  p_sign_as_default = round(p_sign_as_default, 3)),
      row.names = FALSE)

# FIGURE: rarefied accepted samples (filled) vs rarefied all-converged
# samples (dashed outline, the Sobol' subsetting); solid line = all-default
# effect; shaded band = central 95% of the rarefied accepted samples (the same
# numbers as the manuscript table).
eff_lab <- c(total = "Total", nontrophic = "Non-trophic")
long <- up$samples %>% filter(converged == 1) %>%
  select(scenario, rarefied, rarefied_converged, total, nontrophic) %>%
  pivot_longer(c(total, nontrophic), names_to = "effect", values_to = "value")
long_acc <- long %>% filter(rarefied)
long_all <- long %>% filter(rarefied_converged)
bands <- up$summary %>% filter(subset == "accepted (rarefied)") %>%
  transmute(scenario,
            total_lo = total_q025, total_hi = total_q975, total_def = total_default,
            nontrophic_lo = nontrophic_q025, nontrophic_hi = nontrophic_q975, nontrophic_def = nontrophic_default) %>%
  pivot_longer(-scenario, names_to = c("effect", ".value"), names_sep = "_")
acc_txt <- up$diagnostics %>%
  transmute(scenario, lab = sprintf("accepted %d of %d draws (%.0f%%); %d used",
                                    n_accepted, n_samples, pct_accepted_of_draws, n_rarefied)) %>%
  tidyr::crossing(effect = c("total", "nontrophic"))
# total effect first, non-trophic effect second
fix_eff  <- function(d) mutate(d, effect = factor(unname(eff_lab[effect]), levels = unname(eff_lab)))
long_acc <- fix_eff(long_acc); long_all <- fix_eff(long_all)
bands    <- fix_eff(bands);    acc_txt  <- fix_eff(acc_txt)
eff_col  <- setNames(c("#1b7837", "#762a83"), unname(eff_lab))
p_up <- ggplot(long_acc, aes(value, fill = effect, colour = effect)) +
  geom_rect(data = bands, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = effect),
            inherit.aes = FALSE, alpha = 0.12) +
  geom_density(alpha = 0.35) +
  geom_density(data = long_all, fill = NA, linetype = "dashed", linewidth = 0.4) +
  geom_vline(data = bands, aes(xintercept = def, colour = effect), linewidth = 0.7) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
  geom_text(data = acc_txt, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.5, size = 2.8, colour = "grey30") +
  facet_wrap(vars(scenario = order_scenarios(scenario), effect), scales = "free", ncol = 2,
             labeller = scenario_labeller) +
  scale_fill_manual(values = eff_col, name = "Effect") +
  scale_colour_manual(values = eff_col, name = "Effect") +
  labs(x = expression("Animal effect on total soil + root C (g C m"^-2*")"),
       y = "Density",
       caption = paste("Filled = samples passing the baseline realism filter; dashed = all converged samples",
                       "(Sobol' subsetting); both rarefied to the same number per scenario.\nSolid line = all-default effect;",
                       "shaded band = central 95% of the rarefied accepted samples; dotted = no effect.")) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "animal_effect_uncertainty.png"), p_up,
       width = 10, height = 2.6 * length(unique(long_acc$scenario)) + 1.2, dpi = 150)
cat("Wrote uncertainty outputs to", res_dir, "and", file.path(fig_dir, "animal_effect_uncertainty.png"), "\n")

# shut down the worker pool
if (!is.null(cl)) parallel::stopCluster(cl)
