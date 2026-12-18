#------------------------------------------------------------------------#
# Shared sensitivity / uncertainty settings ----
#------------------------------------------------------------------------#
# Settings shared by Scripts/4_uncertainty_animal_effect.R (Latin hypercube),
# Scripts/5_parameter_identifiability.R (FME) and
# Scripts/6_sobol_variance_partition.R (Sobol'), so all analyses use the same
# parameters, the same standard-deviation rule and the same bounds.
# Edit here; the scripts source this file.

#------------------------------------------------------------------------#
# Standard-deviation rule ----
#------------------------------------------------------------------------#
# Every parameter gets a standard deviation (see param_sd_info() in
# R/sensitivity_helpers.R):
#   reported SD in scenario_parameters.csv                     -> that SD      ("SD")
#   otherwise CV = cv_default (SD = cv_default*|value|)          ("CV-default")
#   ... reduced when a reported Min/Max implies less: SD = (Max-Min)/4 ("CV-MinMax")
# The analysed range is value +/- 2 SD, cut to the reported Min/Max and to the
# physical bounds below. Every cut is recorded (bound_hit) in the outputs.
cv_default <- 0.25  # CV = 0.25: the SD is a quarter of the model value
                    # (range = value +/- 50%, before any cut)

#------------------------------------------------------------------------#
# Physical bounds ----
#------------------------------------------------------------------------#
# Proportions are bounded to [0, 1]: all a_* and p_* efficiencies, plus the
# names below. The soil coefficients p_a, p_b, p_c are not efficiencies, so the
# prefix rule skips them; p_a and p_b are partition fractions (aggregate
# breakdown to POC vs MAOC; necromass to MAOC vs LMWC) and are bounded to
# [0, 1] in the table, while p_c (a Qmax scaling factor) is not bounded.
bound_exempt_prefix <- c("p_a", "p_b", "p_c")
param_bound_table <- list(
  p_a = c(0, 1), p_b = c(0, 1),
  a_root_herb = c(0, 1),
  prop_feaces_earthworm_LMWC = c(0, 1), winter_root_act_prop = c(0, 1),
  MAtheta = c(0, 1),
  pct_claysilt = c(0, 100),
  pH = c(1, 14))
# All other parameters keep their sign: a positive value cannot go below
# positive_floor_frac x value (a rate of exactly 0 has no equilibrium), a
# negative value cannot exceed 0. Parameters listed in sign_free_params may
# change sign.
positive_floor_frac <- 0.01
sign_free_params    <- c("MAT")
# Non-trophic slopes with a reference biomass above 0 (nontrophic_ref_frac):
# the soil WITHOUT the animal runs at k x (1 - slope x ref), with ref =
# nontrophic_ref_frac x the animal's reference biomass. A positive slope above
# (1 - nontrophic_slope_margin) / ref would push that multiplier to the
# model's 0.001 floor (no fragmentation / aggregate breakdown at all without
# the animal), so it is capped there ("upper:no-animal floor").
nontrophic_slope_ref <- c(k_b_slope_pint = "ref_biomass_Earthworm",
                          slope_pint_det_k_frag_litter = "ref_biomass_Detritivore")
nontrophic_slope_margin <- 0.05   # cap where the no-animal multiplier is 0.05

#------------------------------------------------------------------------#
# GENERAL model parameters to include ----
#------------------------------------------------------------------------#
# GENERAL model parameters (scenario-specific and animal parameters are added
# per scenario from scenario_parameters.csv). Only those present in a scenario's parms
# are used.
sweep_params <- c("k_frag_litter", "k_frag_CWD", "k_l", "k_b", "k_pa", "k_ma",
                  "k_bd", "a_root_herb", "k_exudate_tree",
                  "p_c", "psi_matric", "lambda_mat", "k_a_min",
                  "alpha_pl", "alpha_lb", "K_pl", "K_lb", "p1", "p2", "K_ld",
                  "CUE_T", "p_a", "p_b", "k_mort_root_tree", "k_mort_root_herb")
# Parameters drawn from a UNIFORM distribution on a fixed range (same for all
# scenarios) instead of the SD rule, as list(name = c(lo, hi)). None at present.
uniform_params <- list()

# INTERCEPT AND SLOPE OF THE NON-TROPHIC EFFECTS. The default k_b /
# k_frag_litter is the rate with the animal at nontrophic_ref_frac x its
# equilibrium biomass; which biomass it really belongs to is unknown, so
# Scripts/1_fit_all_animals.R also refits the effect for reference biomasses
# of 0-100% of the equilibrium biomass and writes the resulting range of the intercept (k_b, k_frag_litter) and slope
# (k_b_slope_pint, slope_pint_det_k_frag_litter) per scenario. When that file
# exists, these parameters are still drawn from the usual SD rule (reported SD,
# else CV = cv_default), but the analysed range (+/- 2 SD) is CHECKED against
# the fitted range: if it does not cover it, the SD is increased until it does
# (up_distribution() / param_sd_info()), so the analyses are not too certain.
# The model itself always uses one reference fraction (nontrophic_ref_frac in
# config/millennial_parameters.csv); the ranges are written in that form.
effect_range_file <- "Results/fitted_intercept_slope_ranges.csv"
effect_ranges <- if (file.exists(effect_range_file))
  utils::read.csv(effect_range_file, stringsAsFactors = FALSE) else NULL

# rho_p (particle density) is deliberately NOT varied: it is close to constant
# for mineral soils, and with porosity = 1 - BD / rho_p a wide range produces
# impossible soils. Porosity uncertainty enters through bulk density (BD).

#------------------------------------------------------------------------#
# Pretty display names ----
#------------------------------------------------------------------------#
# Pretty display names (code -> label); pretty_param() falls back to the code.
param_labels <- c(
  k_frag_litter = "Litter fragmentation",
  nontrophic_ref_frac = "Reference biomass for non-trophic effects", k_frag_CWD = "CWD fragmentation",
  k_l = "LMWC leaching", k_b = "Aggregate breakdown", k_pa = "POC -> aggregate",
  k_ma = "MAOC -> aggregate",
  k_bd = "Microbial turnover", k_a_min = "Min. aeration factor",
  k_exudate_tree = "Tree root exudation",
  pct_claysilt = "Clay + silt (%)",
  a_root_herb = "Herb root allocation", MAT = "Mean annual temperature",
  MAtheta = "Mean annual soil moisture", NPP_herb = "Herbaceous NPP", NPP_tree = "Tree NPP",
  BD = "Bulk density", rho_p = "Particle density", pH = "Soil pH",
  psi_matric = "Matric potential", lambda_mat = "Matric sensitivity",
  CUE_T = "CUE temperature slope",
  K_pl = "Depolymerization half-saturation (POC, litter, CWD)",
  K_lb = "LMWC->microbe half-saturation", K_ld = "LMWC->MAOC max sorption",
  alpha_pl = "Depolymerization pre-exponential (POC, litter, CWD)",
  alpha_lb = "LMWC->microbe pre-exponential",
  p1 = "pH sorption coef. 1", p2 = "pH sorption coef. 2",
  p_a = "Aggregate->POC partition", p_b = "Necromass->MAOC partition",
  p_c = "Clay+silt protection coef.",
  k_mort_root_tree = "Tree root mortality", k_mort_root_herb = "Herb. root mortality",
  T_amp = "Temperature amplitude", theta_amp = "Moisture amplitude",
  # animal parameters
  k_b_slope_pint = "Earthworm effect on aggregate stability (proportion)",
  adj_earthworm = "Earthworm feeding-rate multiplier",
  adj_detritivores = "Detritivore feeding-rate multiplier",
  adj_rootherb = "Root herbivore feeding-rate multiplier",
  c_earthworm_soil = "Earthworm soil consumption", p_earthworm = "Earthworm production efficiency",
  d_earthworm = "Earthworm mortality", prop_feaces_earthworm_LMWC = "Earthworm feces to LMWC fraction",
  a_earthworm_soil = "Earthworm soil assimilation", c_earthworm_litter = "Earthworm litter consumption",
  a_earthworm = "Earthworm litter assimilation efficiency",
  d_detritivores = "Detritivore mortality",
  c_detritivores = "Detritivore consumption", p_detritivores = "Detritivore production efficiency",
  a_detritivores = "Detritivore assimilation efficiency",
  slope_pint_det_k_frag_litter = "Detritivore litter fragmentation response",
  a_rootherb = "Root herbivore assimilation efficiency",
  p_rootherb = "Root herbivore production efficiency", c_rootherb = "Root herbivore consumption",
  k_exudate_intercept = "Root exudation intercept",
  k_exudate_slope = "Root herbivore effect on exudation", d_rootherb = "Root herbivore mortality")

# Units of each parameter as the model uses them (pools g C m-2, time in days;
# NPP per year), shown in figure labels by pretty_param_units(). Written with
# \u escapes so the code stays ASCII: \u00b2 = superscript 2,
# \u207b\u00b9 = superscript -1, \u00b0 = degree. Parameters not listed
# (efficiencies, partition fractions, pH, ...) are dimensionless ("\u2013").
.u_d     <- "d\u207b\u00b9"                                  # d-1
.u_gm2   <- "g C m\u207b\u00b2"                              # g C m-2
.u_m2gC  <- "m\u00b2 (g C)\u207b\u00b9"                     # per g C m-2
.u_m2gCd <- paste(.u_m2gC, .u_d)                              # m2 (g C)-1 d-1
param_units <- c(
  # first-order rate constants
  k_frag_litter = .u_d, k_frag_CWD = .u_d, k_l = .u_d, k_b = .u_d, k_pa = .u_d,
  k_ma = .u_d, k_mort_root_tree = .u_d, k_mort_root_herb = .u_d,
  k_exudate_tree = .u_d, k_exudate_intercept = .u_d, K_ld = .u_d,
  alpha_pl = .u_d, alpha_lb = .u_d,
  # density-dependent rates (per g C m-2 of the consumer or of microbes)
  k_bd = .u_m2gCd, k_exudate_slope = .u_m2gCd,
  c_earthworm_soil = .u_m2gCd, c_earthworm_litter = .u_m2gCd, d_earthworm = .u_m2gCd,
  c_detritivores = .u_m2gCd, d_detritivores = .u_m2gCd,
  c_rootherb = .u_m2gCd, d_rootherb = .u_m2gCd,
  # non-trophic slopes: relative change in the rate per g C m-2 of animal
  k_b_slope_pint = .u_m2gC, slope_pint_det_k_frag_litter = .u_m2gC,
  # half-saturation constants
  K_pl = .u_gm2, K_lb = .u_gm2,
  # sorption capacity: Qmax (g C m-2) = depth x BD x clay+silt (%) x p_c
  p_c = "g C kg\u207b\u00b9 %\u207b\u00b9",
  # moisture and temperature
  psi_matric = "kPa", lambda_mat = "kPa\u207b\u00b9", CUE_T = "\u00b0C\u207b\u00b9",
  MAT = "\u00b0C", T_amp = "\u00b0C", MAtheta = "m\u00b3 m\u207b\u00b3",
  theta_amp = "m\u00b3 m\u207b\u00b3",
  # site
  BD = "kg m\u207b\u00b3", rho_p = "kg m\u207b\u00b3", pct_claysilt = "%",
  NPP_herb = "g C m\u207b\u00b2 yr\u207b\u00b9", NPP_tree = "g C m\u207b\u00b2 yr\u207b\u00b9")

#------------------------------------------------------------------------#
# Model evaluation: pools, regime flags, solver horizon ----
#------------------------------------------------------------------------#
animal_pools <- c("Earthworm", "Detritivore", "RootHerb")
root_pools   <- c("C_root_herb", "C_root_tree")   # left out of "soil C excluding roots"

# Animal names per scenario, used in parameter labels (pretty_param()): the
# generic word in param_labels (name) is replaced by the scenario's animal.
scenario_animal_names <- list(
  Earthworms           = c(Earthworm = "Earthworm"),
  Woodlice             = c(Detritivore = "Woodlouse"),
  Microarthropods      = c(Detritivore = "Microarthropod"),
  HerbivorousNematodes = c(`Root herbivore` = "Herbivorous nematode"))
#   microbe_collapse : B in the treatment below collapse_rel x baseline
#   kb_floor         : aggregate breakdown k_b*(1 + Earthworm*k_b_slope_pint) at
#                      or below the model's 0.001 floor (breakdown switched off)
collapse_rel <- 1e-6
kb_floor     <- 0.001
# Parameter sets near microbial collapse approach equilibrium very slowly
# (> 1e7 d); the solver stops as soon as it is steady, so a long horizon only
# costs time where it is needed.
eq_max_time <- 1e9

#------------------------------------------------------------------------#
# Steady state and results folder (Scripts/1, 4, 5, 6, 7) ----
#------------------------------------------------------------------------#
# These analyses use the EQUILIBRIUM under constant mean climate forcing
# (rootSolve::runsteady via spinup_equilibrium()). The seasonal dynamics are
# simulated only by Scripts/3 (seasonal spin-up and animal invasion
# trajectories).
res_dir_default <- "Results"

# Parameters that only shape the SEASONAL forcing. Under constant mean
# forcing they have no effect, so they are left out of every sensitivity,
# uncertainty and identifiability analysis even when scenario_parameters.csv lists them.
seasonal_only_params <- c("T_amp", "theta_amp", "N_theta_peaks", "litter_peak_doy",
                          "litter_width_d", "leaf_litter_summer_frac")

# Parameters that decide whether a soil is physically possible (porosity
# 1 - BD / rho_p must exceed the mean soil moisture MAtheta). Sobol' rows
# with an impossible soil are redrawn before any simulation; Latin-hypercube
# samples are skipped without solving.
soil_feasibility_params <- c("BD", "rho_p", "MAtheta")

#------------------------------------------------------------------------#
# Baseline realism filter (Scripts/4 and 6) ----
#------------------------------------------------------------------------#
# A parameter sample is "realistic" when its no-animal equilibrium keeps every pool positive (> up_pool_floor) and the pools
# listed here inside a target range. Defaults: each scenario's all-default
# baseline, accepted range = reference / factor .. x factor; rows in
# up_targets_file (columns scenario, pool, lower, upper) override them.
up_filter_pools  <- c("TotalC", "P", "M", "B")   # TotalC = all non-animal pools
up_filter_factor <- 2                 # default accepted range: reference / 2 .. x 2
up_filter_factor_by_pool <- c()       # per-pool overrides, e.g. c(B = 5) for / 5 .. x 5
up_targets_file  <- "Data/baseline_targets.csv"   # optional; overrides the defaults
up_pool_floor    <- 1e-9  # every baseline pool must also be above this (g C m-2):
                          # positive and non-zero (1e-9 = numerically zero)
