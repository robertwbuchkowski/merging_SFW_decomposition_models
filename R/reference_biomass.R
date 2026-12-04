#------------------------------------------------------------------------#
# Reference biomass of the non-trophic effects: intercept and slope ranges ----
#------------------------------------------------------------------------#
# Used in: Scripts/1_fit_all_animals.R (section: intercepts and slopes of the
#   non-trophic effects)
#
# The non-trophic effects are linear in animal biomass D:
#   earthworms    k_b_cur          = k_b           * (1 + k_b_slope_pint               * (D - ref))
#   detritivores  frag. rate / Litter = k_frag_litter * (1 + slope_pint_det_k_frag_litter * (D - ref))
# with ref = nontrophic_ref_frac x the animal biomass in
# Data/state_variables_value.csv. The main analyses use ref = 0: the default
# k_b / k_frag_litter is the rate WITHOUT the animal (the intercept), and the
# slope is fitted (Scripts/1) to the observed effect. Whether the default rate
# belongs to the soil without the animal (ref = 0) or with it (ref = 1) is not
# known, so this analysis refits the slope at several reference fractions and
# rewrites each fit in the ref = 0 form used everywhere else:
#   k (1 + s (D - fR)) = k0 (1 + s0 D)  with  k0 = k (1 - s f R),  s0 = s / (1 - s f R)
# Every (k0, s0) pair gives the same fitted effect. Their range across the
# reference fractions is the uncertainty in the intercept and slope: Scripts/4
# and 6 widen these parameters' SD where needed so the sampled range covers it
# (Results/fitted_intercept_slope_ranges.csv; effect_range_file in
# R/sensitivity_settings.R).
#
# A detritivore fit is impossible when even a no-animal soil with no litter
# fragmentation (multiplier at the model's 0.001 floor) cannot give the target
# effect; such reference fractions are recorded as infeasible, not fitted.

# the intercept, reference biomass and floor of each non-trophic slope
ref_effect_spec <- list(
  k_b_slope_pint               = list(intercept = "k_b",           ref = "ref_biomass_Earthworm"),
  slope_pint_det_k_frag_litter = list(intercept = "k_frag_litter", ref = "ref_biomass_Detritivore"))
ref_floor <- 0.001     # same floor as in R/millennial_model.R

# set_ref_frac(): the reference fraction in both arms of a scenario pair
set_ref_frac <- function(pair, f) {
  pair$treatment$parms$nontrophic_ref_frac <- f
  pair$baseline$parms$nontrophic_ref_frac  <- f
  pair$baseline$init_state_spin <- NULL
  pair
}

# effect_at_slope(): % effect on `pool` at a given slope (both arms), plus the
# animal biomass reached
effect_at_slope <- function(pair, param, s, pool, animal) {
  pair$treatment$parms[[param]] <- s; pair$baseline$parms[[param]] <- s
  b <- spinup_equilibrium(pair$baseline, verbose = FALSE)$init_state_spin
  t <- spinup_equilibrium(pair$treatment, warm_start = b, verbose = FALSE)$init_state_spin
  c(effect = unname(100 * (t[pool] - b[pool]) / abs(b[pool])), biomass = unname(t[animal]))
}

# fit_reference_series(): refit one scenario at every reference fraction in
# `fracs` (in increasing order, each fit starting from the previous one).
# Returns one row per fraction.
fit_reference_series <- function(scenario, fracs, scen, fitted, effect_spec,
                                 model = "millennial") {
  pair0 <- setup_scenario_pair(model, scen, scenario)
  pair0 <- apply_fitted_params(pair0, fitted, model, scenario, verbose = FALSE)
  animal <- intersect(c("Earthworm", "Detritivore"), pair0$treatment$active)
  if (!length(animal)) return(NULL)
  animal <- animal[1]
  es <- get_effect_target(effect_spec, model, scenario, animal)
  if (is.null(es) || is.null(es$param) || !es$param %in% names(ref_effect_spec)) return(NULL)
  spec <- ref_effect_spec[[es$param]]
  bp   <- animal_fit_spec(animal, model, scenario)$biomass_param
  R    <- pair0$treatment$parms[[spec$ref]]
  k    <- pair0$treatment$parms[[spec$intercept]]

  rows <- list(); start <- pair0$treatment$parms[c(bp, es$param)]
  for (f in fracs) {
    t0 <- Sys.time()
    pair <- set_ref_frac(pair0, f)
    pair$treatment$parms[names(start)] <- start
    pair$baseline$parms[[es$param]]    <- start[[es$param]]
    status <- "fitted"; e_cap <- NA_real_
    # feasibility (slopes that lower the no-animal rate): the largest effect
    # possible is reached when the no-animal multiplier hits the floor
    if (f > 0 && start[[es$param]] > 0) {
      s_cap <- (1 - ref_floor) / (f * R)
      e_cap <- effect_at_slope(pair, es$param, s_cap, es$pool, animal)[["effect"]]
      if (!is.finite(e_cap) || abs(e_cap) < abs(es$pct) - 0.5) status <- "infeasible"
    }
    fit <- NULL
    if (f == 0 && !is.null(fitted)) {
      # fraction 0 is the main model: keep the Scripts/1 fit as it is
      ea  <- effect_at_slope(pair, es$param, start[[es$param]], es$pool, animal)
      fit <- list(fitted_effect_param = unname(start[[es$param]]),
                  fitted_biomass_param = unname(start[[bp]]),
                  achieved_effect_pct = ea[["effect"]], hit_target = TRUE)
      status <- "Scripts/1 fit"
    } else if (status == "fitted") {
      pair$baseline <- spinup_equilibrium(pair$baseline, verbose = FALSE)
      fit <- tryCatch(suppressWarnings(
        fit_animal_params(pair$treatment, pair$baseline, animal = animal, scenario = scenario,
                          effect_pool = es$pool, target_effect_pct = es$pct,
                          effect_param = es$param, verbose = FALSE)$fit),
        error = function(e) NULL)
      if (is.null(fit) || !isTRUE(fit$hit_target) ||
          !is.finite(fit$achieved_effect_pct) || abs(fit$achieved_effect_pct - es$pct) > 1)
        status <- "fit failed"
    }
    ok  <- status %in% c("fitted", "Scripts/1 fit")
    s   <- if (ok) fit$fitted_effect_param else NA_real_
    adj <- if (ok) fit$fitted_biomass_param else NA_real_
    m0  <- if (ok) 1 - s * f * R else NA_real_
    rows[[length(rows) + 1]] <- data.frame(
      scenario = scenario, animal = animal, ref_frac = f, ref_biomass = R,
      status = status, effect_pool = es$pool, target_pct = es$pct,
      achieved_pct = if (ok) fit$achieved_effect_pct else NA_real_,
      max_possible_pct = e_cap,   # infeasibility check (detritivores, f > 0)
      biomass_param = bp, biomass_param_value = adj,
      slope_param = es$param, slope_fitted = s,
      intercept_param = spec$intercept, intercept_default = k,
      no_animal_multiplier = m0,
      # the same fit written in the ref = 0 form (what Scripts/4 and 6 vary)
      intercept_ref0 = if (ok) k * max(ref_floor, m0) else NA_real_,
      slope_ref0     = if (ok) s / max(ref_floor, m0) else NA_real_,
      minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
      stringsAsFactors = FALSE)
    if (ok) start <- setNames(c(adj, s), c(bp, es$param))
  }
  do.call(rbind, rows)
}

# reference_ranges(): range of each intercept and slope (ref = 0 form)
# over the feasible reference fractions, one row per scenario x parameter
reference_ranges <- function(fits) {
  ok <- fits[fits$status %in% c("fitted", "Scripts/1 fit"), , drop = FALSE]
  do.call(rbind, lapply(split(ok, ok$scenario), function(d) {
    rbind(
      data.frame(scenario = d$scenario[1], parameter = d$intercept_param[1],
                 role = "intercept (rate without the animal)",
                 default = d$intercept_default[1],
                 lo = min(d$intercept_ref0), hi = max(d$intercept_ref0)),
      data.frame(scenario = d$scenario[1], parameter = d$slope_param[1],
                 role = "slope (non-trophic effect)",
                 default = d$slope_ref0[d$ref_frac == 0][1],
                 lo = min(d$slope_ref0), hi = max(d$slope_ref0))) |>
      transform(ref_frac_min = min(d$ref_frac), ref_frac_max = max(d$ref_frac),
                n_fits = nrow(d))
  }))
}

# plot_reference_series(): intercept and slope (ref = 0 form) against the
# reference fraction, one panel per scenario x role
plot_reference_series <- function(fits) {
  d <- fits[fits$status %in% c("fitted", "Scripts/1 fit"), , drop = FALSE]
  long <- rbind(
    data.frame(scenario = d$scenario, ref_frac = d$ref_frac, role = "Intercept (no-animal rate)",
               value = d$intercept_ref0),
    data.frame(scenario = d$scenario, ref_frac = d$ref_frac, role = "Slope",
               value = d$slope_ref0))
  long$scenario <- order_scenarios(long$scenario)
  ggplot2::ggplot(long, ggplot2::aes(ref_frac, value)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(ggplot2::vars(scenario, role), scales = "free_y", ncol = 2,
                        labeller = ggplot2::labeller(scenario = function(x) pretty_scenario(x))) +
    ggplot2::scale_x_continuous("Reference biomass (fraction of equilibrium biomass)",
                                limits = c(0, 1)) +
    ggplot2::labs(y = NULL) +
    ggplot2::theme_bw()
}
