#------------------------------------------------------------------------#
# Model and scenario setup ----
#------------------------------------------------------------------------#
# Builds the objects every analysis works with.
#
#   read_model_parameters()  default parameter values (config/millennial_parameters.csv)
#   read_scenarios()         the scenario definitions (three CSV files in Data/)
#   setup_model()            one model run: parameters + initial state, with
#                            chosen pools switched off
#   setup_scenario()         one arm of a scenario: with animals (treatment)
#                            or without them (baseline)
#   setup_scenario_pair()    both arms of a scenario
#   zero_nontrophic_effects() switch the animals' non-trophic effects off
#
# A setup object is a list with
#   model          "millennial" (used in file names of saved runs)
#   model_fn       the derivative function, millennial_model_wplant()
#   parms          parameter list (defaults + scenario values + derived values
#                  + climate forcing)
#   init_state     every pool, inactive pools at 0
#   working_state  the active pools only: the state that is integrated
#   active         names of the active pools
# Equilibria computed later are stored in init_state_spin (see R/spinup.R).
#
# Each scenario is compared with its own baseline: the same plants, climate
# and site parameters, but no animals.

model_name <- "millennial"
model_parameter_file <- "config/millennial_parameters.csv"

#------------------------------------------------------------------------#
# read_model_parameters() ----
#------------------------------------------------------------------------#
# Default parameter values: a CSV with columns parameter, value, group, note
# (group and note are documentation only). Returns a named list of numbers.
# Per-scenario values in Data/scenario_parameters.csv override these.
read_model_parameters <- function(file = model_parameter_file) {
  d <- utils::read.csv(file, stringsAsFactors = FALSE, strip.white = TRUE)
  if (!all(c("parameter", "value") %in% names(d)))
    stop(file, " needs columns 'parameter' and 'value'")
  d <- d[nzchar(d$parameter), , drop = FALSE]
  v <- suppressWarnings(as.numeric(d$value))
  if (anyNA(v))
    stop(file, ": non-numeric value(s) for ", paste(d$parameter[is.na(v)], collapse = ", "))
  dup <- unique(d$parameter[duplicated(d$parameter)])
  if (length(dup)) stop(file, ": duplicated parameter(s) ", paste(dup, collapse = ", "))
  as.list(setNames(v, d$parameter))
}

# The pools each inclusion flag (Data/state_variable_include.csv) controls.
# Switching a plant group off removes its root pool (and, for trees, CWD),
# which also removes its litter input.
flag_pools <- list(
  Tree        = c("C_root_tree", "CWD"),
  Herb        = c("C_root_herb"),
  earthworm   = "Earthworm",
  RootHerb    = "RootHerb",
  Detritivore = "Detritivore"
)
animal_flags <- c("earthworm", "RootHerb", "Detritivore")

# .apply_overrides(): set parameter values from the scenario file. A name the
# model does not have is skipped and reported once per session.
.apply_overrides <- function(parms, overrides) {
  if (!length(overrides)) return(parms)
  unknown <- character(0)
  for (nm in names(overrides)) {
    if (!(nm %in% names(parms))) { unknown <- c(unknown, nm); next }
    parms[[nm]] <- overrides[[nm]]
  }
  new <- setdiff(unknown, getOption("sfw.unknown_params_reported", character(0)))
  if (length(new)) {
    message("Ignored parameter(s) not used by the model: ", paste(new, collapse = ", "))
    options(sfw.unknown_params_reported =
              c(getOption("sfw.unknown_params_reported", character(0)), new))
  }
  parms
}

#------------------------------------------------------------------------#
# setup_model() ----
#------------------------------------------------------------------------#
# setup_model(): parameters and initial state for one model run.
#   off              pools to switch off (set to 0 and left out of the state)
#   param_overrides  named parameter values (applied before the derived
#                    parameters and the climate forcing are computed)
#   init_overrides   initial pool values (Data/state_variables_value.csv).
#                    Every pool that is not an animal and not switched off
#                    needs one.
# The model function reads a pool that is not in the state as 0, so only the
# active pools are integrated.
setup_model <- function(off = character(0), param_overrides = list(),
                        init_overrides = list()) {
  parms <- read_model_parameters()
  parms <- .apply_overrides(parms, param_overrides)
  parms <- derive_millennial_parms(parms)
  parms$climate_forcing <- make_climate_forcing(parms)

  pools      <- .POOLS_MILLENNIAL
  init_state <- setNames(rep(0, length(pools)), pools)
  iv <- unlist(init_overrides)
  iv <- iv[names(iv) %in% pools & is.finite(iv)]
  init_state[names(iv)] <- iv
  missing <- setdiff(pools[!pools %in% names(iv)], c("Earthworm", "Detritivore", "RootHerb", off))
  if (length(missing))
    stop("No initial value in Data/state_variables_value.csv for: ",
         paste(missing, collapse = ", "))
  bad <- setdiff(off, names(init_state))
  if (length(bad)) {
    warning("These 'off' names are not model pools and are ignored: ",
            paste(bad, collapse = ", "))
    off <- off[off %in% names(init_state)]
  }

  # Reference biomass of the non-trophic effects (see nontrophic_ref_frac in
  # config/millennial_parameters.csv): the animal biomass given in
  # Data/state_variables_value.csv, which is also the target of the biomass
  # fitting; 0 if the file gives none.
  for (a in c("Earthworm", "Detritivore"))
    parms[[paste0("ref_biomass_", a)]] <- if (a %in% names(iv)) unname(iv[[a]]) else 0

  init_state[off] <- 0
  active        <- names(init_state)[init_state > 0]
  working_state <- init_state[active]
  if (!any(c("C_root_herb", "C_root_tree") %in% active))
    warning("No plant pools active -> no litter input; soil will decay to ~0.")

  list(model = model_name, model_fn = millennial_model_wplant, parms = parms,
       init_state = init_state, working_state = working_state, active = active)
}

#------------------------------------------------------------------------#
# Scenario names ----
#------------------------------------------------------------------------#
# The scenario files use the names in the Data/ CSVs; the code and the
# outputs use the names on the right. Figures show the labels in
# scenario_labels (R/compare_functions.R). Matching ignores case, spaces and
# punctuation; names not listed pass through unchanged.
scenario_name_map <- c(
  Earthworm      = "Earthworms",
  Isopod         = "Woodlice",
  Microarthropod = "Microarthropods",
  RootHerbivore  = "HerbivorousNematodes")

rename_scenarios <- function(x) {
  key <- function(s) tolower(gsub("[^[:alnum:]]+", "", trimws(as.character(s))))
  x   <- trimws(as.character(x))
  i   <- match(key(x), key(names(scenario_name_map)))
  ifelse(is.na(i), x, unname(scenario_name_map[i]))
}

#------------------------------------------------------------------------#
# read_scenarios() ----
#------------------------------------------------------------------------#
# read_scenarios(): read the scenario definitions from three CSV files in
# `dir` (made from Data/scenarios.xlsx):
#   scenario_parameters.csv     per-scenario parameter values: Parameter,
#                               Scenario, Value (Units, Category, SD, Min and
#                               Max are used by the uncertainty analyses;
#                               Reference and Notes are documentation only)
#   state_variable_include.csv  inclusion flags (1/0) per StateVariable
#                               (Tree, Herb, earthworm, RootHerb, Detritivore)
#                               and Scenario
#   state_variables_value.csv   initial pool values: Model, Scenario,
#                               StateVariable, InitialEq. Scenario "All"
#                               applies to every scenario; a specific
#                               scenario's value takes precedence.
# Returns a named list, one element per scenario (in the order of
# scenario_parameters.csv):
#   list(flags = c(Tree=, Herb=, earthworm=, RootHerb=, Detritivore=),
#        params = named parameter values, init = named initial values)

# read_scenario_csv(): one scenario CSV as text columns (blank -> NA)
read_scenario_csv <- function(file) {
  if (!file.exists(file)) stop("Scenario file not found: ", file)
  utils::read.csv(file, colClasses = "character", na.strings = "",
                  check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8", strip.white = TRUE)
}

read_scenarios <- function(dir = "Data") {
  nrm <- function(x) tolower(gsub("[^[:alnum:]]+", "", trimws(as.character(x))))
  need_cols <- function(d, need, file)
    if (!all(need %in% names(d)))
      stop("File '", file, "' needs columns: ", paste(need, collapse = ", "))

  # parameters
  pr <- read_scenario_csv(file.path(dir, "scenario_parameters.csv"))
  need_cols(pr, c("Parameter", "Scenario", "Value"), "scenario_parameters.csv")
  pr$Parameter <- trimws(as.character(pr$Parameter))
  pr$Scenario  <- rename_scenarios(pr$Scenario)
  pr$Value     <- suppressWarnings(as.numeric(as.character(pr$Value)))
  pr <- pr[nzchar(pr$Parameter) & !is.na(pr$Parameter) &
           nzchar(pr$Scenario)  & !is.na(pr$Scenario), , drop = FALSE]

  # inclusion flags
  inc <- read_scenario_csv(file.path(dir, "state_variable_include.csv"))
  need_cols(inc, c("StateVariable", "Scenario", "Inclusion"), "state_variable_include.csv")
  inc$sv  <- trimws(as.character(inc$StateVariable))
  inc$key <- nrm(rename_scenarios(inc$Scenario))

  # initial values
  iv <- read_scenario_csv(file.path(dir, "state_variables_value.csv"))
  need_cols(iv, c("Model", "Scenario", "StateVariable", "InitialEq"), "state_variables_value.csv")
  iv$sv        <- trimws(as.character(iv$StateVariable))
  iv$key       <- nrm(rename_scenarios(iv$Scenario))
  iv$InitialEq <- suppressWarnings(as.numeric(as.character(iv$InitialEq)))

  flag_names <- names(flag_pools)
  scen       <- unique(pr$Scenario)

  out <- lapply(scen, function(s) {
    skey <- nrm(s)
    sub  <- pr[pr$Scenario == s, , drop = FALSE]
    dup  <- unique(sub$Parameter[duplicated(sub$Parameter)])
    if (length(dup))
      warning("Scenario '", s, "': duplicate parameter rows (last value used): ",
              paste(dup, collapse = ", "))
    keep   <- !duplicated(sub$Parameter, fromLast = TRUE)
    params <- setNames(sub$Value[keep], sub$Parameter[keep])
    params <- params[!is.na(params)]

    # flags (absent -> 0)
    fsub  <- inc[inc$key == skey, , drop = FALSE]
    fi    <- match(tolower(flag_names), tolower(fsub$sv))
    flags <- setNames(ifelse(is.na(fi), 0L, as.integer(fsub$Inclusion[fi])), flag_names)

    # initial values: "All" rows first, then this scenario's rows (which win)
    isub <- iv[iv$key %in% c(nrm("All"), skey), , drop = FALSE]
    isub <- isub[order(isub$key == skey), , drop = FALSE]
    isub <- isub[!is.na(isub$InitialEq), , drop = FALSE]
    init <- setNames(isub$InitialEq, isub$sv)
    init <- init[!duplicated(names(init), fromLast = TRUE)]

    list(flags = flags, params = params, init = init)
  })
  setNames(out, scen)
}

#------------------------------------------------------------------------#
# setup_scenario() / setup_scenario_pair() ----
#------------------------------------------------------------------------#
# setup_scenario(): one arm of a scenario.
#   animals = TRUE   treatment: animals as flagged for the scenario
#   animals = FALSE  baseline: no animals; same plants, climate and site
setup_scenario <- function(scenarios, scenario, animals = TRUE) {
  sc <- scenarios[[scenario]]
  if (is.null(sc))
    stop("Unknown scenario '", scenario, "'. Available: ",
         paste(names(scenarios), collapse = ", "))

  flags <- sc$flags
  if (!animals) flags[animal_flags] <- 0L
  off <- unlist(flag_pools[names(flags)[flags == 0L]], use.names = FALSE)

  # every pool switched on must have an initial value
  on_pools <- unlist(flag_pools[names(sc$flags)[sc$flags == 1L]], use.names = FALSE)
  no_val   <- setdiff(on_pools, names(sc$init)[is.finite(sc$init)])
  if (length(no_val))
    stop("Scenario '", scenario, "': pool(s) switched on in state_variable_include but ",
         "without a value in state_variables_value: ", paste(no_val, collapse = ", "))

  s <- setup_model(off = off, param_overrides = sc$params,
                   init_overrides = if (is.null(sc$init)) list() else sc$init)
  # the reference biomass only exists for animals that are part of the
  # scenario (and is the same in the treatment and the baseline)
  for (a in c("Earthworm", "Detritivore")) {
    fl <- names(flag_pools)[vapply(flag_pools, function(p) a %in% p, logical(1))]
    if (!length(fl) || !isTRUE(sc$flags[[fl]] == 1L)) s$parms[[paste0("ref_biomass_", a)]] <- 0
  }
  s$scenario <- scenario
  s$arm      <- if (animals) "treatment" else "baseline"
  s
}

# setup_scenario_pair(): list(treatment =, baseline =) for one scenario
setup_scenario_pair <- function(scenarios, scenario) {
  list(treatment = setup_scenario(scenarios, scenario, animals = TRUE),
       baseline  = setup_scenario(scenarios, scenario, animals = FALSE))
}

#------------------------------------------------------------------------#
# Non-trophic effects ----
#------------------------------------------------------------------------#
# Animals affect the soil in two ways:
#   trophic      their feeding, faeces and carcasses
#   non-trophic  they change rate parameters of the soil model, through these
#                slopes:
#                  slope_pint_det_k_frag_litter  detritivores -> litter fragmentation
#                  k_b_slope_pint                earthworms   -> aggregate breakdown
#                  k_exudate_slope               root herbivores -> root exudation
nontrophic_effect_params <- c("slope_pint_det_k_frag_litter",
                              "k_b_slope_pint",
                              "k_exudate_slope")

# zero_nontrophic_effects(): a copy of a setup object (or of the treatment
# of a scenario pair) with the non-trophic effects switched off, so the
# animals act only through their trophic effects. k_b and k_frag_litter apply
# at the reference biomass (nontrophic_ref_frac x the animal's reference
# biomass), so before the slopes are set to 0 these rates are fixed at their
# no-animal values; the treatment then differs from the no-animal baseline
# only through the animals' feeding.
zero_nontrophic_effects <- function(obj, params = nontrophic_effect_params, verbose = TRUE) {
  if (!is.null(obj$treatment) && !is.null(obj$baseline)) {   # a scenario pair
    obj$treatment <- zero_nontrophic_effects(obj$treatment, params, verbose)
    return(obj)
  }
  p   <- obj$parms
  num <- function(x) if (is.null(x)) 0 else x
  frac <- num(p$nontrophic_ref_frac)
  if ("k_b_slope_pint" %in% params && !is.null(p$k_b))
    obj$parms$k_b <- p$k_b * max(0.001,
      1 - num(p$k_b_slope_pint) * frac * num(p$ref_biomass_Earthworm))
  if ("slope_pint_det_k_frag_litter" %in% params && !is.null(p$k_frag_litter))
    obj$parms$k_frag_litter <- p$k_frag_litter * max(0.001,
      1 - num(p$slope_pint_det_k_frag_litter) * frac * num(p$ref_biomass_Detritivore))
  present <- intersect(params, names(obj$parms))
  for (pp in present) obj$parms[[pp]] <- 0
  if (verbose)
    message("non-trophic effects OFF: set ", paste(present, collapse = ", "), " = 0",
            if (frac > 0) " (k_b / k_frag_litter held at their no-animal values)" else "")
  obj
}

#------------------------------------------------------------------------#
# Parameter units ----
#------------------------------------------------------------------------#
# Units of each parameter as the model uses them (pools g C m-2, time in days;
# NPP per year). Used for the units in the Sobol' and identifiability figure
# labels (pretty_param_units()) and the manuscript tables (Scripts/8). Written with \u escapes so the code stays ASCII: \u00b2 = superscript 2,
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
  k_exudate_tree = .u_d, k_exudate_intercept = .u_d,
  K_ld = paste(.u_gm2, .u_d),   # g C m-2 d-1
  # pre-exponential factors: g C m-2 of substrate per g C m-2 of substrate per day
  alpha_pl = "g C m\u207b\u00b2 (g C m\u207b\u00b2)\u207b\u00b9 d\u207b\u00b9",
  alpha_lb = "g C m\u207b\u00b2 (g C m\u207b\u00b2)\u207b\u00b9 d\u207b\u00b9",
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

# param_unit(): the units of each parameter in x ("\u2013" if dimensionless)
param_unit <- function(x)
  unname(ifelse(x %in% names(param_units), param_units[x], "\u2013"))

