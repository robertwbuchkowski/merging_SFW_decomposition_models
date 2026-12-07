#------------------------------------------------------------------------#
# Fit animal parameters for all models x scenarios ----
#------------------------------------------------------------------------#
# Fit animal parameters for ALL models x ALL scenarios and summarise how the
# fitted parameters differ across models (with the baseline/default value for
# reference). Run from project root.
#
# Each animal's feeding rate (adj_*) is fitted so that its EQUILIBRIUM
# biomass under constant mean climate forcing matches the target (its input
# value); optionally an effect parameter is fitted to a target pool effect.
# The seasonal dynamics are simulated afterwards with these values
# (Scripts/3: seasonal spin-up and animal invasion).
#
# INTERCEPTS AND SLOPES OF THE NON-TROPHIC EFFECTS (earthworms -> aggregate
# breakdown k_b; detritivores -> litter fragmentation k_frag_litter). The
# default fit treats the model's k_b / k_frag_litter as the rate with the
# animal at the reference biomass f0 x its equilibrium biomass R
# (nontrophic_ref_frac = f0 in config/millennial_parameters.csv, default 0.5).
# Which biomass that rate really belongs to is unknown, so the effect is then
# refitted with the default rate applying at reference biomasses f of 0-100%
# of the equilibrium biomass (ref_fracs below), and each fit is rewritten as
# an intercept and slope in the model's own form, reference f0 (see
# R/reference_biomass.R):
#     intercept k_d = k (1 - s (f - f0) R),   slope s_d = s / (1 - s (f - f0) R)
# All of these give the same fitted effect. Their range is the uncertainty of
# the intercept and slope: Scripts/4 (uncertainty) and Scripts/6 (Sobol')
# widen these parameters' SD where needed so their sampled range covers it
# (effect_range_file in R/sensitivity_settings.R).
# Reference biomasses at which the target effect cannot be reached are
# reported as infeasible.
#
# Outputs:
#   Results/fitted_animal_params.csv          default fitted values (+ summary tables)
#   Results/fitted_intercept_slope_refits.csv one row per scenario x reference biomass
#   Results/fitted_intercept_slope_ranges.csv default and range per scenario x
#                                             intercept / slope (read by Scripts/4, 6)
#   Results/figures/fitted_intercept_slope_ranges.png
library(pacman); p_load(deSolve, rootSolve, tidyverse)
source("R/climate_forcing.R"); source("R/spinup.R"); source("R/plot_ode_output.R")
source("R/setup.R");           source("R/compare_functions.R")
source("R/fit_animals.R");     source("R/dynamic_spinup.R")
source("R/millennial_model.R"); source("R/derive_millennial_parms.R")
source("R/reference_biomass.R"); source("R/parallel_cluster.R")
source("R/run_utils.R")
debugonce_functions()   # only active when options(sfw.debugonce = TRUE); see Scripts/0_run_all.R

scen   <- read_scenarios("Data")
models <- c("millennial")
do_effect_fitting = TRUE
res_dir <- "Results"

# intercept / slope ranges of the non-trophic effects (needs do_effect_fitting)
do_intercept_slope_ranges <- TRUE
ref_fracs <- c(0, 0.25, 0.5, 0.75, 1)   # reference biomass / equilibrium biomass

#------------------------------------------------------------------------#
# EFFECT fitting -- OPT-IN and EXPLICIT ----
#------------------------------------------------------------------------#
# EFFECT fitting -- OPT-IN and EXPLICIT. Nothing happens in the background:
# an effect is fit ONLY for animals that `effect_spec` gives a pool AND a
# target size for. Pick ONE of:
#
#   effect_spec <- list()                    # biomass-only fitting (fast, robust)
#   effect_spec <- load_effect_targets()     # ALSO fit effects, reading the saved
#                                            #   sizes from config/effect_targets.csv
#
# The CSV has one row per model x scenario x animal (model, scenario, animal,
# pool, pct, param) -- edit it to change which pool and how big an effect to
# fit. Blank/NA pool or pct = no effect fit for that animal. To (re)generate
# the file from the built-in defaults, run once:  save_effect_targets()
if(do_effect_fitting){
  effect_spec <- load_effect_targets("Data/effect_targets.csv")
}else{
  effect_spec <- list()
}

animals_order <- c("Earthworm", "Detritivore", "RootHerb")
tol_biomass   <- 0.02

rows <- list()
for (model in models) {
  for (scenario in names(scen)) {

    pair <- tryCatch(setup_scenario_pair(model, scen, scenario),
                     error = function(e) { message("setup failed ", model, "/", scenario,
                                                    ": ", conditionMessage(e)); NULL })
    if (is.null(pair)) next

    pair$baseline <- spinup_equilibrium(pair$baseline, verbose = FALSE)  # effect reference

    animals <- animals_order[animals_order %in% pair$treatment$active]
    if (!length(animals)) next

    # capture DEFAULT (baseline) parameter values up front, before any fitting.
    # effect_param is resolved per model x scenario (animal_fit_spec).
    defaults <- lapply(animals, function(a) {
      sp <- animal_fit_spec(a, model, scenario)
      bp <- sp$biomass_param
      ep <- sp$effect_param
      list(bp = bp, bp_default = if (!is.na(bp)) pair$treatment$parms[[bp]] else NA,
           ep = ep, ep_default = if (!is.na(ep) && ep %in% names(pair$treatment$parms))
                                  pair$treatment$parms[[ep]] else NA)
    })
    names(defaults) <- animals

    for (a in animals) {
      # Effect target for THIS model x scenario x animal, straight from
      # effect_spec. NULL (e.g. effect_spec <- list()) => biomass-only fit.
      es  <- get_effect_target(effect_spec, model, scenario, a)
      fit <- tryCatch(
        fit_animal_params(pair$treatment, pair$baseline, animal = a, scenario = scenario,
                          effect_pool       = es$pool,
                          target_effect_pct = es$pct,
                          effect_param      = es$param,
                          verbose = FALSE),
        error = function(e) { message("fit failed ", model, "/", scenario, "/", a,
                                      ": ", conditionMessage(e)); NULL })
      if (is.null(fit)) next
      pair$treatment <- fit                      # carry forward for later animals
      f <- fit$fit; d <- defaults[[a]]

      # biomass (feeding-rate) parameter row
      rows[[length(rows) + 1]] <- data.frame(
        model = model, scenario = scenario, animal = a,
        param = d$bp, role = "biomass (feeding rate)",
        baseline = d$bp_default, fitted = f$fitted_biomass_param,
        ratio = f$fitted_biomass_param / d$bp_default,
        target = f$target_biomass, achieved = f$achieved_biomass,
        converged = abs(f$achieved_biomass - f$target_biomass) /
                    max(abs(f$target_biomass), 1e-8) < tol_biomass,
        solver_converged   = isTRUE(f$solver_converged),
        microbes_collapsed = if (is.null(f$microbes_collapsed)) "" else f$microbes_collapsed,
        stringsAsFactors = FALSE)

      # effect parameter row -- written whenever an effect was actually fit
      # (pool + target resolved for this model x scenario x animal).
      did_effect <- !is.na(f$effect_param) && !is.null(f$effect_pool) &&
                    !is.na(f$target_effect_pct)
      if (did_effect) {
        rows[[length(rows) + 1]] <- data.frame(
          model = model, scenario = scenario, animal = a,
          param = f$effect_param, role = paste0("effect on ", f$effect_pool),
          baseline = d$ep_default, fitted = f$fitted_effect_param,
          ratio = if (is.na(d$ep_default) || d$ep_default == 0) NA
                  else f$fitted_effect_param / d$ep_default,
          target = f$target_effect_pct, achieved = f$achieved_effect_pct,
          converged = is.finite(f$achieved_effect_pct) &&
                      abs(f$achieved_effect_pct - f$target_effect_pct) < 1,
          solver_converged   = isTRUE(f$solver_converged),
          microbes_collapsed = if (is.null(f$microbes_collapsed)) "" else f$microbes_collapsed,
          stringsAsFactors = FALSE)
      }
    }
    cat("Done", scenario, "for", model, "\n")
  }
}

if (!length(rows)) stop("No fits succeeded - check the model/scenario setup.")
summary_long <- do.call(rbind, rows)
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(summary_long, file.path(res_dir, "animal_fit_summary_long.csv"), row.names = FALSE)

# Calibration check: list any fit that missed its target, did not converge, or
# collapsed the microbial pools. Such rows are NOT safe to use downstream.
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

# Save the fitted parameters (keyed by MODEL x scenario x param) for reuse in
# Scripts/2 and 3 -- so they read them instead of re-fitting.
save_fitted_params(summary_long, file.path(res_dir, "fitted_animal_params.csv"))

cat("\n================= FITTED ANIMAL PARAMETERS (long) =================\n")
print(summary_long, digits = 4)

#------------------------------------------------------------------------#
# Wide view: fitted feeding rate by MODEL ----
#------------------------------------------------------------------------#
# Wide view: fitted feeding rate by MODEL (baseline shown once), so you can
# read across a row to see how different the models are.
bm <- summary_long[summary_long$role == "biomass (feeding rate)", ]
wide <- reshape(
  bm[, c("scenario", "animal", "param", "baseline", "model", "fitted")],
  idvar = c("scenario", "animal", "param", "baseline"),
  timevar = "model", direction = "wide")
names(wide) <- sub("^fitted\\.", "fitted_", names(wide))
write.csv(wide, file.path(res_dir, "animal_fit_feeding_rate_by_model.csv"), row.names = FALSE)

cat("\n========= FITTED FEEDING RATE BY MODEL (baseline = default) =========\n")
print(wide, digits = 4)

cat("\nSaved animal_fit_summary_long.csv and animal_fit_feeding_rate_by_model.csv in", res_dir, "\n")

#------------------------------------------------------------------------#
# Intercepts and slopes of the non-trophic effects ----
#------------------------------------------------------------------------#
# Refit the non-trophic effects at every reference biomass in ref_fracs
# (scenarios in parallel; fraction 0 keeps the fit above) and save the
# default and range of each intercept and slope.
if (do_effect_fitting && do_intercept_slope_ranges) {
  fitted_now <- load_fitted_params(file.path(res_dir, "fitted_animal_params.csv"))
  ref_scen <- intersect(names(scen), unique(effect_spec$scenario[
                effect_spec$param %in% names(ref_effect_spec)]))
  cat("\nIntercept / slope ranges for:", paste(ref_scen, collapse = ", "), "\n")
  n_cores <- min(length(ref_scen), max(1, parallel::detectCores(logical = FALSE) - 1))
  if (isTRUE(getOption("sfw.debugonce", FALSE))) n_cores <- 1   # debugger cannot reach workers
  cl <- model_cluster(n_cores,
    source_files = c("R/climate_forcing.R", "R/spinup.R", "R/setup.R",
                     "R/compare_functions.R", "R/fit_animals.R",
                     "R/millennial_model.R", "R/derive_millennial_parms.R",
                     "R/reference_biomass.R"))
  ref_fits <- list()
  for (model in models) {
    run1 <- function(s) fit_reference_series(s, ref_fracs, scen, fitted_now, effect_spec, model)
    ref_fits[[model]] <- if (is.null(cl)) lapply(ref_scen, run1) else {
      parallel::clusterExport(cl, c("ref_fracs", "scen", "fitted_now", "effect_spec", "model"))
      parallel::parLapply(cl, ref_scen, run1)
    }
    ref_fits[[model]] <- cbind(model = model, do.call(rbind, ref_fits[[model]]))
  }
  if (!is.null(cl)) parallel::stopCluster(cl)
  ref_fits   <- do.call(rbind, ref_fits)
  ref_ranges <- do.call(rbind, lapply(split(ref_fits, ref_fits$model), function(d)
    cbind(model = d$model[1], reference_ranges(d))))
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
}

#------------------------------------------------------------------------#
# Interactive single scan + plot (run by hand while tuning) ----
#------------------------------------------------------------------------#
# Interactive single scan + plot (run by hand while tuning). scan_animal_param
# returns an object plot_animal_scan() understands directly; the batch loop
# above just flattens many such scans into one CSV.
if (FALSE) {
  model <- "millennial"; scenario <- "HerbivorousNematodes"; a <- "RootHerb"
  pair <- setup_scenario_pair(model, scen, scenario)
  pair$baseline <- spinup_equilibrium(pair$baseline, verbose = FALSE)
  spec <- animal_fit_spec(a, model, scenario)
  grid <- fit_param_grid(pair$treatment$parms[[spec$biomass_param]], buffer = 2, n = 15)
  sc <- scan_animal_param(pair$treatment, param = spec$biomass_param, values = grid,
                          animal = a, baseline = pair$baseline,
                          effect_pool = spec$effect_pool)
  plot_animal_scan(sc, target_biomass = pair$treatment$working_state[a], log_x = TRUE)
  
  # Add in the fitted parameter:
  pair <- apply_fitted_params(pair, load_fitted_params(file.path(res_dir, "fitted_animal_params.csv")), model, scenario)
  
  grid <- fit_param_grid(pair$treatment$parms[[spec$effect_param]], buffer = 2, n = 15, scale = "linear")
  
  grid <- seq(0, 1.3e-05, length = 10)
  sc <- scan_animal_param(pair$treatment, param = spec$effect_param, values = grid,
                          animal = a, baseline = pair$baseline,
                          effect_pool = spec$effect_pool)
  plot_animal_scan(sc, target_biomass = pair$treatment$working_state[a], log_x = TRUE)
  
  sc <- scan_animal_param(pair$treatment, param = spec$effect_param, values = grid,
                          animal = a, baseline = pair$baseline,
                          effect_pool = "C_root_herb")
  plot_animal_scan(sc, target_biomass = pair$treatment$working_state[a], log_x = TRUE)
}
