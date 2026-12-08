#------------------------------------------------------------------------#
# Fitting the animal parameters ----
#------------------------------------------------------------------------#
# Used by Scripts/1_fit_all_animals.R (and R/reference_biomass.R).
#
# fit_animal_params() calibrates one animal in a scenario, at the
# constant-forcing equilibrium:
#   (1) biomass: its feeding-rate multiplier (adj_*) so that its equilibrium
#       biomass matches its value in Data/state_variables_value.csv;
#   (2) effect (when a target is given in Data/effect_targets.csv): its
#       non-trophic slope so that it changes a chosen pool by a target %
#       relative to the no-animal equilibrium.
# Both responses are monotonic, so each is a one-dimensional root search
# (stats::uniroot in an expanding bracket); the two alternate until both hit
# their targets.
#
# Also: saving, loading and applying the fitted values, and reading the
# effect targets.

# feeding-rate multiplier fitted for each animal; it scales all of that
# animal's feeding coefficients (see millennial_model_wplant())
animal_feeding_param <- c(Earthworm   = "adj_earthworm",
                          Detritivore = "adj_detritivores",
                          RootHerb    = "adj_rootherb")

#------------------------------------------------------------------------#
# nontrophic_rate_change() ----
#------------------------------------------------------------------------#
# Used in: Scripts/1_fit_all_animals.R
# The process rate each animal changes non-trophically, and its % change at
# animal biomass D relative to the same soil without the animal (D = 0):
#   Earthworm    aggregate breakdown   k_b x max(0.001, 1 + k_b_slope_pint x (D - ref))
#   Detritivore  litter fragmentation  k_frag_litter x max(0.001, 1 + slope x (D - ref))
#   RootHerb     herb root exudation   k_exudate_intercept + k_exudate_slope x D
# with ref = nontrophic_ref_frac x ref_biomass_<animal> (as in the model).
nontrophic_rate_change <- function(parms, animal, D) {
  g <- function(nm) if (is.null(parms[[nm]])) 0 else parms[[nm]]
  lin <- function(rate, slope, ref_nm) {
    ref <- g("nontrophic_ref_frac") * g(ref_nm)
    m0  <- max(0.001, 1 + g(slope) * (0 - ref))
    mD  <- max(0.001, 1 + g(slope) * (D - ref))
    list(rate = rate, pct = 100 * (mD / m0 - 1))
  }
  switch(animal,
    Earthworm   = lin("k_b (aggregate breakdown)", "k_b_slope_pint", "ref_biomass_Earthworm"),
    Detritivore = lin("k_frag_litter (litter fragmentation)", "slope_pint_det_k_frag_litter",
                      "ref_biomass_Detritivore"),
    RootHerb    = list(rate = "k_exudate (herb root exudation)",
                       pct = 100 * g("k_exudate_slope") * D / g("k_exudate_intercept")),
    list(rate = NA_character_, pct = NA_real_))
}

# scenario names compared ignoring case and punctuation
.norm_scen <- function(x) tolower(gsub("[^[:alnum:]]+", "", trimws(as.character(x))))

# .bracket_root(): expand around x0 until f changes sign; c(lo, hi) or NULL
# if there is no sign change within reach (target not achievable). The
# bracket is always between x0 and the first point past the sign change, so
# it never ends in a region where the solver failed.
.bracket_root <- function(f, x0, step, max_expand = 40) {
  f0 <- f(x0); if (!is.finite(f0)) return(NULL)
  if (f0 == 0) return(c(x0, x0))
  lo <- x0; hi <- x0
  for (k in seq_len(max_expand)) {
    lo <- lo - step; flo <- f(lo)
    if (is.finite(flo) && flo * f0 <= 0) return(c(lo, x0))
    hi <- hi + step; fhi <- f(hi)
    if (is.finite(fhi) && fhi * f0 <= 0) return(c(x0, hi))
  }
  NULL
}

#------------------------------------------------------------------------#
# fit_animal_params() ----
#------------------------------------------------------------------------#
#   treatment, baseline  setup objects of the scenario (with / without animals)
#   animal               "Earthworm", "Detritivore" or "RootHerb"
#   target_biomass       default: the animal's value in the treatment setup
#   effect_pool, target_effect_pct, effect_param
#                        the effect to fit (all NULL = biomass only)
#   tol_biomass          relative tolerance on the biomass
#   tol_effect           tolerance on the effect, in percentage points
# Returns the treatment object with the fitted parameters, its equilibrium
# (init_state_spin) and a $fit summary (targets, achieved values, checks and
# the iteration history).
fit_animal_params <- function(treatment, baseline, animal,
                              target_biomass    = NULL,
                              effect_pool       = NULL,
                              target_effect_pct = NULL,
                              effect_param      = NULL,
                              tol_biomass = 0.02,
                              tol_effect  = 1.0,
                              max_outer   = 6,
                              max_time = 1e7, stol = 1e-8,
                              verbose = TRUE) {
  scenario      <- treatment$scenario
  biomass_param <- animal_feeding_param[[animal]]
  if (is.null(target_biomass)) target_biomass <- unname(treatment$working_state[animal])

  do_effect <- !is.null(effect_pool) && !is.null(target_effect_pct) &&
               !all(is.na(effect_pool)) && !all(is.na(target_effect_pct))
  if (do_effect && (is.null(effect_param) || is.na(effect_param)))
    stop("Effect fitting requested but no effect_param for ", animal, ".")

  # No-animal equilibrium. Feeding rates do not change it, but the
  # non-trophic slope does when the reference biomass is above 0: the soil
  # without the animal then runs at k x (1 - slope x reference). In that case
  # the baseline is solved again at every trial slope.
  ref_bio <- c(k_b_slope_pint = "ref_biomass_Earthworm",
               slope_pint_det_k_frag_litter = "ref_biomass_Detritivore")
  num0 <- function(x) if (is.null(x)) 0 else x
  baseline_moves <- do_effect && effect_param %in% names(ref_bio) &&
    num0(treatment$parms$nontrophic_ref_frac) *
      num0(treatment$parms[[ ref_bio[[effect_param]] ]]) != 0
  if (baseline_moves) {
    baseline$parms[[effect_param]] <- treatment$parms[[effect_param]]
    baseline$init_state_spin <- NULL
  }
  if (is.null(baseline$init_state_spin))
    baseline <- spinup_equilibrium(baseline, max_time = max_time, stol = stol, verbose = FALSE)
  base_eq  <- baseline$init_state_spin
  base_eq0 <- base_eq
  base_at  <- function(val) {               # baseline equilibrium at slope `val`
    if (!baseline_moves) return(base_eq)
    b <- baseline; b$parms[[effect_param]] <- val
    spinup_equilibrium(b, warm_start = base_eq0, max_time = max_time,
                       stol = stol, verbose = FALSE)$init_state_spin
  }

  # Treatment equilibrium. Every evaluation starts from the same state: the
  # baseline equilibrium plus the animal at its input value (as in Scripts/2
  # and 4). Starting from the previous trial instead can carry a false
  # "microbe-free" state from a trial with a very high feeding rate into the
  # next trials.
  start_from <- function(beq) {
    rs <- treatment$working_state
    sh <- intersect(names(rs), names(beq))
    rs[sh] <- beq[sh]
    rs
  }
  last_conv <- TRUE
  eq_now <- function() {
    sp <- spinup_equilibrium(treatment, warm_start = start_from(base_eq),
                             max_time = max_time, stol = stol, verbose = FALSE)
    last_conv <<- isTRUE(sp$spin_info$converged)
    sp$init_state_spin
  }
  effect_of <- function(eq) 100 * (eq[effect_pool] - base_eq[effect_pool]) /
                            max(abs(base_eq[effect_pool]), 1e-8)

  history <- list()
  for (outer in seq_len(max_outer)) {

    # (1) biomass via the feeding-rate multiplier (log10 scale)
    fb <- function(logc) {
      treatment$parms[[biomass_param]] <<- 10^logc
      unname(eq_now()[animal]) - target_biomass
    }
    x0 <- log10(treatment$parms[[biomass_param]])
    br <- .bracket_root(fb, x0, step = 0.4)
    if (is.null(br)) {
      warning("Could not bracket a feeding rate for target biomass ", target_biomass,
              " (target may be outside the achievable range).")
    } else {
      root <- tryCatch(stats::uniroot(fb, lower = br[1], upper = br[2], tol = 1e-4)$root,
                       error = function(e) { warning("biomass uniroot failed: ",
                                                     conditionMessage(e)); NA_real_ })
      if (is.finite(root)) treatment$parms[[biomass_param]] <- 10^root
    }

    # (2) effect via the non-trophic slope (linear scale)
    if (do_effect) {
      fe <- function(val) {
        treatment$parms[[effect_param]] <<- val
        base_eq <<- base_at(val)
        unname(effect_of(eq_now())) - target_effect_pct
      }
      e0 <- treatment$parms[[effect_param]]
      step_e <- max(abs(e0), 0.1) * 0.5
      bre <- .bracket_root(fe, e0, step = step_e)
      if (is.null(bre)) {
        warning("Target effect ", target_effect_pct, "% on ", effect_pool,
                " not achievable (the parameter saturates or the target is too large).")
      } else {
        roote <- tryCatch(stats::uniroot(fe, lower = bre[1], upper = bre[2], tol = 1e-6)$root,
                          error = function(e) { warning("effect uniroot failed: ",
                                                        conditionMessage(e)); NA_real_ })
        if (is.finite(roote)) treatment$parms[[effect_param]] <- roote
      }
      base_eq <- base_at(treatment$parms[[effect_param]])
    }

    eq  <- eq_now()
    B   <- unname(eq[animal])
    eff <- if (do_effect) unname(effect_of(eq)) else NA_real_
    history[[outer]] <- data.frame(
      outer = outer,
      biomass_param = treatment$parms[[biomass_param]],
      biomass = B,
      effect_param = if (do_effect) treatment$parms[[effect_param]] else NA_real_,
      effect_pct = eff
    )
    if (verbose) {
      msg <- sprintf("outer %d: %s = %.4g -> biomass = %.4g (target %.4g)",
                     outer, biomass_param, treatment$parms[[biomass_param]], B, target_biomass)
      if (do_effect)
        msg <- paste0(msg, sprintf(" | %s = %.4g -> %s %+.1f%% (target %+.1f%%)",
                                   effect_param, treatment$parms[[effect_param]],
                                   effect_pool, eff, target_effect_pct))
      message(msg)
    }
    ok_b <- abs(B - target_biomass) / max(abs(target_biomass), 1e-8) < tol_biomass
    ok_e <- !do_effect || abs(eff - target_effect_pct) < tol_effect
    if (ok_b && ok_e) break
  }

  eq_fin <- eq_now()
  treatment$init_state_spin <- eq_fin

  # checks: target hit, microbes not collapsed, solver converged
  B_fin   <- unname(eq_fin[animal])
  hit_target <- is.finite(B_fin) &&
    abs(B_fin - target_biomass) / max(abs(target_biomass), 1e-8) < tol_biomass
  if (!hit_target)
    warning(sprintf("fit_animal_params(%s / %s): biomass %.4g misses target %.4g (%+.0f%%) -- do NOT use this fit.",
                    scenario, animal, B_fin, target_biomass,
                    100 * (B_fin / target_biomass - 1)))
  mic_pools <- intersect("B", intersect(names(eq_fin), names(base_eq)))
  collapsed <- mic_pools[is.finite(eq_fin[mic_pools]) &
                         eq_fin[mic_pools] < 1e-6 * pmax(base_eq[mic_pools], 1e-12)]
  if (length(collapsed))
    warning(sprintf("fit_animal_params(%s / %s): microbial pool(s) %s collapsed to ~0 at the fitted rate.",
                    scenario, animal, paste(collapsed, collapse = ", ")))
  if (!last_conv)
    warning(sprintf("fit_animal_params(%s / %s): final equilibrium did not converge.", scenario, animal))

  treatment$fit <- list(
    animal = animal,
    solver_converged = last_conv,
    hit_target = hit_target,
    microbes_collapsed = paste(collapsed, collapse = " "),
    biomass_param = biomass_param, fitted_biomass_param = treatment$parms[[biomass_param]],
    target_biomass = target_biomass, achieved_biomass = unname(eq_fin[animal]),
    effect_param = if (do_effect) effect_param else NA,
    fitted_effect_param = if (do_effect) treatment$parms[[effect_param]] else NA,
    effect_pool = effect_pool, target_effect_pct = target_effect_pct,
    achieved_effect_pct = if (do_effect) unname(effect_of(eq_fin)) else NA,
    history = do.call(rbind, history)
  )
  treatment
}

#------------------------------------------------------------------------#
# Fitted parameters: save, load, apply ----
#------------------------------------------------------------------------#
# save_fitted_params(): one row per scenario x fitted parameter
# (Results/fitted_animal_params.csv: model, scenario, animal, param, value, role)
save_fitted_params <- function(summary_long,
                               file = "Results/fitted_animal_params.csv") {
  need <- c("model", "scenario", "animal", "param", "fitted", "role")
  if (!all(need %in% names(summary_long)))
    stop("save_fitted_params(): summary_long needs columns ", paste(need, collapse = ", "))
  keep <- summary_long[, need]
  names(keep)[names(keep) == "fitted"] <- "value"
  keep <- keep[!is.na(keep$param) & is.finite(keep$value), , drop = FALSE]
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(keep, file, row.names = FALSE)
  message("saved fitted parameters -> ", file, " (", nrow(keep), " rows)")
  invisible(file)
}

load_fitted_params <- function(file = "Results/fitted_animal_params.csv") {
  if (!file.exists(file))
    stop("No fitted-parameter file ", file, " -- run Scripts/1_fit_all_animals.R first.")
  d <- utils::read.csv(file, stringsAsFactors = FALSE)
  d$scenario <- rename_scenarios(d$scenario)
  d
}

# apply_fitted_params(): set the fitted values of `scenario` in a setup
# object, or in both arms of a scenario pair. The baseline needs them too:
# with a reference biomass above 0 the no-animal soil depends on the fitted
# non-trophic slopes (the feeding rates have no effect without animals).
apply_fitted_params <- function(obj, fitted, scenario, verbose = TRUE) {
  if (!is.null(obj$treatment) && !is.null(obj$baseline)) {   # a scenario pair
    obj$treatment <- apply_fitted_params(obj$treatment, fitted, scenario, verbose)
    obj$baseline  <- apply_fitted_params(obj$baseline,  fitted, scenario, verbose = FALSE)
    return(obj)
  }
  sub <- fitted[fitted$scenario == scenario, , drop = FALSE]
  sub <- sub[!is.na(sub$param) & is.finite(sub$value), , drop = FALSE]
  if (!nrow(sub)) {
    if (verbose) message("  no saved fit for ", scenario, " -- parms unchanged")
    return(obj)
  }
  for (i in seq_len(nrow(sub))) obj$parms[[ sub$param[i] ]] <- sub$value[i]
  if (verbose)
    cat(sprintf("  applied %d fitted param(s) for %s / %s: %s\n",
                nrow(sub), model_name, scenario,
                paste(sub$param, signif(sub$value, 4), sep = "=", collapse = ", ")))
  obj
}

#------------------------------------------------------------------------#
# Effect targets (Data/effect_targets.csv) ----
#------------------------------------------------------------------------#
# One row per scenario x animal: scenario, animal, pool, pct, param, notes
#   pool   the pool the effect is measured on
#   pct    target % change of that pool at equilibrium vs the no-animal soil
#   param  the non-trophic slope that is fitted
#   notes  documentation only
# A blank pool or pct means no effect is fitted for that animal.
load_effect_targets <- function(file = "Data/effect_targets.csv") {
  if (!file.exists(file)) stop("Effect-target file not found: ", file)
  d <- utils::read.csv(file, stringsAsFactors = FALSE)
  need <- c("scenario", "animal", "pool", "pct", "param")
  if (!all(need %in% names(d)))
    stop("effect-target file needs columns: ", paste(need, collapse = ", "))
  d$scenario <- rename_scenarios(d$scenario)
  message("effect targets loaded from ", file, " (", nrow(d), " rows)")
  d
}

# get_effect_target(): list(pool, pct, param) for one scenario and animal,
# or NULL when no effect is fitted
get_effect_target <- function(targets, scenario, animal) {
  if (is.null(targets) || !nrow(targets)) return(NULL)
  sub <- targets[.norm_scen(targets$scenario) == .norm_scen(scenario) &
                 .norm_scen(targets$animal)   == .norm_scen(animal), , drop = FALSE]
  if (!nrow(sub)) return(NULL)
  r <- sub[1, ]
  if (is.na(r$pool) || !nzchar(as.character(r$pool)) || is.na(r$pct)) return(NULL)
  list(pool  = as.character(r$pool),
       pct   = as.numeric(r$pct),
       param = if (!is.na(r$param) && nzchar(as.character(r$param)))
                 as.character(r$param) else NULL)
}
