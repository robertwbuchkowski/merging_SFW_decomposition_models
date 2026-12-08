#------------------------------------------------------------------------#
# 1. Fit the animal parameters ----
#------------------------------------------------------------------------#
# For every scenario, at the constant-forcing equilibrium:
#   - the animal's feeding-rate multiplier (adj_*) is fitted so that its
#     equilibrium biomass matches Data/state_variables_value.csv;
#   - its non-trophic slope is fitted to the effect in Data/effect_targets.csv
#     (earthworms: +56% aggregate C; woodlice: -8.4% litter C;
#     microarthropods: -33% litter C). Herbivorous nematodes have no effect
#     target; their exudation slope comes from Data/scenario_parameters.csv.
#
# Intercepts and slopes of the non-trophic effects. k_b (aggregate
# breakdown) and k_frag_litter (litter fragmentation) apply with the animal
# at the reference biomass f0 x its equilibrium biomass R (nontrophic_ref_frac
# = f0 in config/millennial_parameters.csv). Which biomass the default rates
# really belong to is unknown, so the effect is refitted with the default
# rates applying at reference biomasses f of 0-100% (ref_fracs below), and
# each fit is rewritten in the model's own form (reference f0; see
# R/reference_biomass.R):
#     intercept k_d = k (1 - s (f - f0) R),   slope s_d = s / (1 - s (f - f0) R)
# All of these reproduce the same effect. Their range is the uncertainty of
# the intercept and slope; Scripts/4 and 6 widen these parameters' spread
# where needed to cover it. Reference biomasses at which the target cannot be
# reached are reported as infeasible.
#
# Outputs (Results/):
#   fitted_animal_params.csv            fitted values, read by Scripts/2-8
#   animal_fit_summary_long.csv         fitted values with defaults, targets
#                                       and checks, and the % change in the
#                                       animal's non-trophic rate (e.g. k_b) at
#                                       its equilibrium biomass relative to the
#                                       same soil without the animal
#   fitted_intercept_slope_refits.csv   one row per scenario x reference biomass
#   fitted_intercept_slope_ranges.csv   default and range of each intercept and
#                                       slope (read by Scripts/4 and 6)
#   figures/fitted_intercept_slope_ranges.png
library(pacman); p_load(deSolve, rootSolve, tidyverse)
source("R/climate_forcing.R"); source("R/millennial_model.R")
source("R/setup.R");           source("R/spinup.R")
source("R/compare_functions.R"); source("R/fit_animals.R")
source("R/reference_biomass.R"); source("R/parallel_cluster.R")
source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

scen    <- read_scenarios("Data")
res_dir <- "Results"
ref_fracs <- c(0, 0.25, 0.5, 0.75, 1)   # reference biomass / equilibrium biomass
effect_spec <- load_effect_targets("Data/effect_targets.csv")

animals_order <- c("Earthworm", "Detritivore", "RootHerb")
tol_biomass   <- 0.02

#------------------------------------------------------------------------#
# Fit every scenario ----
#------------------------------------------------------------------------#
rows <- list()
for (scenario in names(scen)) {
  pair <- setup_scenario_pair(scen, scenario)
  pair$baseline <- spinup_equilibrium(pair$baseline, verbose = FALSE)

  animals <- animals_order[animals_order %in% pair$treatment$active]
  for (a in animals) {
    es <- get_effect_target(effect_spec, scenario, a)
    bp <- animal_feeding_param[[a]]
    bp_default <- pair$treatment$parms[[bp]]
    ep_default <- if (!is.null(es$param)) pair$treatment$parms[[es$param]] else NA

    fit <- tryCatch(
      fit_animal_params(pair$treatment, pair$baseline, animal = a,
                        effect_pool       = es$pool,
                        target_effect_pct = es$pct,
                        effect_param      = es$param,
                        verbose = FALSE),
      error = function(e) { message("fit failed ", scenario, "/", a, ": ",
                                    conditionMessage(e)); NULL })
    if (is.null(fit)) next
    pair$treatment <- fit
    f <- fit$fit
    # % change in the non-trophic rate at the equilibrium biomass vs no animal
    rc <- nontrophic_rate_change(fit$parms, a, f$achieved_biomass)

    # feeding-rate multiplier
    rows[[length(rows) + 1]] <- data.frame(
      model = model_name, scenario = scenario, animal = a,
      param = bp, role = "biomass (feeding rate)",
      baseline = bp_default, fitted = f$fitted_biomass_param,
      ratio = f$fitted_biomass_param / bp_default,
      target = f$target_biomass, achieved = f$achieved_biomass,
      converged = abs(f$achieved_biomass - f$target_biomass) /
                  max(abs(f$target_biomass), 1e-8) < tol_biomass,
      solver_converged   = isTRUE(f$solver_converged),
      microbes_collapsed = if (is.null(f$microbes_collapsed)) "" else f$microbes_collapsed,
      nontrophic_rate = rc$rate, rate_change_pct_at_eq = rc$pct,
      stringsAsFactors = FALSE)

    # non-trophic slope (when an effect was fitted)
    if (!is.na(f$effect_param) && !is.null(f$effect_pool) && !is.na(f$target_effect_pct)) {
      rows[[length(rows) + 1]] <- data.frame(
        model = model_name, scenario = scenario, animal = a,
        param = f$effect_param, role = paste0("effect on ", f$effect_pool),
        baseline = ep_default, fitted = f$fitted_effect_param,
        ratio = if (is.na(ep_default) || ep_default == 0) NA
                else f$fitted_effect_param / ep_default,
        target = f$target_effect_pct, achieved = f$achieved_effect_pct,
        converged = is.finite(f$achieved_effect_pct) &&
                    abs(f$achieved_effect_pct - f$target_effect_pct) < 1,
        solver_converged   = isTRUE(f$solver_converged),
        microbes_collapsed = if (is.null(f$microbes_collapsed)) "" else f$microbes_collapsed,
        nontrophic_rate = rc$rate, rate_change_pct_at_eq = rc$pct,
        stringsAsFactors = FALSE)
    }
  }
  cat("Done", scenario, "\n")
}

if (!length(rows)) stop("No fits succeeded - check the scenario setup.")
summary_long <- do.call(rbind, rows)
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(summary_long, file.path(res_dir, "animal_fit_summary_long.csv"), row.names = FALSE)

# calibration check: fits that missed a target, did not converge, or
# collapsed the microbes must not be used
bad_fit <- summary_long[!summary_long$converged | !summary_long$solver_converged |
                        nzchar(summary_long$microbes_collapsed), , drop = FALSE]
if (nrow(bad_fit)) {
  warning("Calibration problems (check before using ", file.path(res_dir, "fitted_animal_params.csv"), "):\n",
          paste(sprintf("  %s / %s / %s: target %.4g, achieved %.4g%s", bad_fit$scenario,
                        bad_fit$animal, bad_fit$param, bad_fit$target, bad_fit$achieved,
                        ifelse(nzchar(bad_fit$microbes_collapsed),
                               paste0(", collapsed: ", bad_fit$microbes_collapsed), "")),
                collapse = "\n"))
} else cat("\nCalibration check: every fit hit its target with healthy microbial pools.\n")

save_fitted_params(summary_long, file.path(res_dir, "fitted_animal_params.csv"))
cat("\n================= FITTED ANIMAL PARAMETERS =================\n")
print(summary_long, digits = 4)

#------------------------------------------------------------------------#
# Intercepts and slopes of the non-trophic effects ----
#------------------------------------------------------------------------#
# Refit at every reference biomass in ref_fracs (scenarios in parallel; the
# model's own reference fraction keeps the fit above).
fitted_now <- load_fitted_params(file.path(res_dir, "fitted_animal_params.csv"))
ref_scen <- intersect(names(scen), unique(effect_spec$scenario[
              effect_spec$param %in% names(ref_effect_spec)]))
cat("\nIntercept / slope ranges for:", paste(ref_scen, collapse = ", "), "\n")
n_cores <- min(length(ref_scen), max(1, parallel::detectCores(logical = FALSE) - 1))
if (isTRUE(getOption("sfw.debugonce", FALSE))) n_cores <- 1   # debugger cannot reach workers
cl <- model_cluster(n_cores,
  source_files = c("R/climate_forcing.R", "R/millennial_model.R", "R/setup.R",
                   "R/spinup.R", "R/compare_functions.R", "R/fit_animals.R",
                   "R/reference_biomass.R"))
run1 <- function(s) fit_reference_series(s, ref_fracs, scen, fitted_now, effect_spec)
ref_fits <- if (is.null(cl)) lapply(ref_scen, run1) else {
  parallel::clusterExport(cl, c("ref_fracs", "scen", "fitted_now", "effect_spec"))
  parallel::parLapply(cl, ref_scen, run1)
}
if (!is.null(cl)) parallel::stopCluster(cl)
ref_fits   <- cbind(model = model_name, do.call(rbind, ref_fits))
ref_ranges <- cbind(model = model_name, reference_ranges(ref_fits))
write.csv(ref_fits,   file.path(res_dir, "fitted_intercept_slope_refits.csv"), row.names = FALSE)
write.csv(ref_ranges, file.path(res_dir, "fitted_intercept_slope_ranges.csv"), row.names = FALSE)
dir.create(file.path(res_dir, "figures"), showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(res_dir, "figures", "fitted_intercept_slope_ranges.png"),
       plot_reference_series(ref_fits), width = 6.5, height = 2.2 * length(ref_scen), dpi = 300)

cat("\n========= Refits per reference biomass (fraction of equilibrium) =========\n")
print(ref_fits[, c("scenario", "ref_frac", "status", "achieved_pct", "max_possible_pct",
                   "intercept_at_default", "slope_at_default")], digits = 4, row.names = FALSE)
cat("\n========= Intercept and slope: default and range (used by Scripts/4, 6) =========\n")
print(ref_ranges[, c("scenario", "parameter", "role", "default", "lo", "hi",
                     "ref_frac_max")], digits = 4, row.names = FALSE)
