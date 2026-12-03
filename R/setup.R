#------------------------------------------------------------------------#
# setup.R - switch models, scenarios, and site parameters easily ----
#------------------------------------------------------------------------#
# Functions:
#   make_model_wrapper()   integrate only the ACTIVE (non-zero) pools
#   setup_model()          pick a model + turn groups off + override params
#   read_scenarios()       read the scenario definitions (3 CSV files in Data/)
#   setup_scenario()       build ONE arm of a scenario (treatment or baseline)
#   setup_scenario_pair()  build treatment + matched no-animal baseline
#
# Scenarios live in three CSV files in Data/ (see read_scenarios() for the
# layout): scenario_parameters.csv of per-scenario PARAMETER overrides,
# state_variable_include.csv of on/off FLAGS (Tree, Herb, earthworm,
# RootHerb, Detritivore), and state_variables_value.csv of
# initial pool values. There is a single Detritivore pool; isopod vs mite
# scenarios turn it on and supply different detritivore parameters. Parameter
# and pool names are matched case-insensitively; parameters or pools used by
# only one model are harmless extras elsewhere.
#
# Each scenario is compared to its OWN baseline: same plants + same climate,
# but ALL animals off.
#
# Assumes working dir = project root and that R/climate_forcing.R, R/spinup.R,
# R/plot_ode_output.R are sourced in your run script.

#------------------------------------------------------------------------#
# model registry: one entry per model ----
#------------------------------------------------------------------------#
model_table <- list(
  millennial = list(
    src    = c("R/millennial_model.R", "R/derive_millennial_parms.R"),
    fn     = "millennial_model_wplant",
    params = "config/millennial_parameters.csv",   # default parameter values
    pools  = ".POOLS_MILLENNIAL",                   # state pools, in model order
    derive = "derive_millennial_parms")
)

#------------------------------------------------------------------------#
# read_model_parameters() ----
#------------------------------------------------------------------------#
# Default parameter values: a plain CSV with columns parameter, value, group,
# note (group and note are documentation only). Returns a named list of
# numbers, the form the model expects. Per-scenario values in
# Data/scenario_parameters.csv override these.
read_model_parameters <- function(file) {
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

# which state pools each flag controls
flag_pools <- list(
  Tree        = c("C_root_tree", "CWD"),        # aboveground tissue is flow-through
  Herb        = c("C_root_herb"),               # aboveground tissue is flow-through
  earthworm   = "Earthworm",
  RootHerb    = "RootHerb",
  Detritivore = "Detritivore"
)
animal_flags <- c("earthworm", "RootHerb", "Detritivore")

#------------------------------------------------------------------------#
# make_model_wrapper() ----
#------------------------------------------------------------------------#
# make_model_wrapper(): run the model on the reduced (active) state.
make_model_wrapper <- function(model_fun, full_names, state_groups) {
  function(time, y, parms) {
    full <- setNames(numeric(length(full_names)), full_names)
    full[names(y)] <- y                        # active states; rest stay 0
    d    <- model_fun(time, full, parms)
    dvec <- d[[1]]; names(dvec) <- full_names
    if (length(d) >= 2)
      list(dvec[names(y)], mass_balance_check = unname(d[[2]]))
    else
      list(dvec[names(y)])
  }
}

# .apply_overrides(): set parameter values from the scenario workbook
# (case-sensitive names). A name the model does not have (e.g. a parameter of
# a removed pool still listed in scenario_parameters.csv) is SKIPPED and reported once
# per session, unless addkey = TRUE, which adds it as a new key.
.apply_overrides <- function(parms, overrides, addkey = FALSE) {
  if (!length(overrides)) return(parms)
  unknown <- character(0)
  for (nm in names(overrides)) {
    if (!(nm %in% names(parms)) && !addkey) { unknown <- c(unknown, nm); next }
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
# setup_model(): pick a model, turn groups off, override parameters.
#   off              character vector of state pools to zero
#   param_overrides  named list/vector of parameter values (applied BEFORE
#                    derive and before climate forcing is built)
#   mode             "scenario" (default) or "wrapper" -- selects what
#                    obj$wrapped_model points to (see note below).
#
# The model function (millennial_model_wplant) reads any pool it is missing as
# 0, so the SAME function works two ways:
#   - obj$model_scenario  call it directly on the reduced `working_state`
#                         (only the active pools) -- fastest; no wrapper
#                         indirection or full-state reconstruction.
#   - obj$model_wrapper   make_model_wrapper(...) reconstructs the FULL state
#                         (inactive pools = 0) every call, then subsets the
#                         derivative back down -- use when you want the model
#                         called on the full pool set.
# obj$wrapped_model points to whichever `mode` you choose, so code that calls
# obj$wrapped_model (spinup_equilibrium, dynamic_spinup,
# run_followup, deSolve/rootSolve calls) picks up the chosen mode with no
# changes at the call site. Both modes give IDENTICAL numerical results.
setup_model <- function(model, off = character(0), param_overrides = list(),
                        init_overrides = list(), source_files = TRUE,
                        mode = c("scenario", "wrapper")) {

  mode <- match.arg(mode)
  m <- model_table[[model]]
  if (is.null(m))
    stop("Unknown model '", model, "'. Choose: ",
         paste(names(model_table), collapse = ", "))
  # Re-sourcing replaces the model functions; skip it while step-through
  # debugging is on (option sfw.debugonce), so their debug flags survive.
  if (source_files && !(isTRUE(getOption("sfw.debugonce", FALSE)) &&
                        exists(m$fn, mode = "function")))
    invisible(lapply(m$src, source))

  model_fn  <- match.fun(m$fn)
  derive_fn <- match.fun(m$derive)

  # parameters: defaults (config CSV) + scenario overrides, THEN derive
  parms <- read_model_parameters(m$params)
  parms <- .apply_overrides(parms, param_overrides)
  parms <- derive_fn(parms)
  
  # Add in the climate forcing:
  parms$climate_forcing <- make_climate_forcing(parms)
  
  # initial state: ONLY from Data/state_variables_value.csv
  # (init_overrides, matched by pool name). Animal pools
  # without a value are absent (0); any other pool without a value is an error.
  pools      <- get(m$pools)
  init_state <- setNames(rep(0, length(pools)), pools)
  iv <- unlist(init_overrides)
  iv <- iv[names(iv) %in% pools & is.finite(iv)]
  init_state[names(iv)] <- iv
  animals_all <- c("Earthworm", "Detritivore", "RootHerb")
  missing <- setdiff(pools[!pools %in% names(iv)], c(animals_all, off))
  if (length(missing))
    stop("No initial value in Data/state_variables_value.csv for: ",
         paste(missing, collapse = ", "))
  bad <- setdiff(off, names(init_state))
  if (length(bad)){
    warning("These 'off' names are not state variables of ", model, "  and will be dropped: ",
            paste(bad, collapse = ", "))
    
    off = off[off %in% names(init_state)]
  }
    
  # reference biomass for the non-trophic effects (see nontrophic_ref_frac in
  # config/millennial_parameters.csv): the animal biomass given in the
  # Data/state_variables_value.csv (= the target of the
  # biomass fitting), 0 if the file gives none. Set before any group is
  # switched off, so both arms of a scenario share it.
  for (a in c("Earthworm", "Detritivore"))
    parms[[paste0("ref_biomass_", a)]] <- if (a %in% names(iv)) unname(iv[[a]]) else 0

  init_state[off] <- 0

  full_names    <- names(init_state)
  active        <- names(init_state)[init_state > 0]
  working_state <- init_state[active]

  if (!any(c("C_root_herb","C_root_tree") %in% active))
    warning("No plant pools active -> no litter input; soil will decay to ~0.")

  # scenario mode: call model_fn directly on the reduced working_state (pools
  # it doesn't receive read as 0 inside the model itself -- see the models).
  model_scenario <- model_fn
  # wrapper mode: reconstruct the FULL state every call, then subset back down.
  model_wrapper  <- make_model_wrapper(model_fn, full_names, active)

  list(model = model, model_fn = model_fn, parms = parms,
       init_state = init_state, working_state = working_state,
       full_names = full_names, active = active,
       model_scenario = model_scenario, model_wrapper = model_wrapper,
       wrapped_model = if (mode == "scenario") model_scenario else model_wrapper)
}

#------------------------------------------------------------------------#
# read_scenarios() ----
#------------------------------------------------------------------------#
# read_scenarios(): read the scenario definitions from three CSV files in
# `dir` (default Data/). Plain text, so changes can be tracked line by line.
#
#   scenario_parameters.csv  long-form PARAMETER overrides:
#                            Parameter, Scenario, Value (the columns Units,
#                            Category, SD, Min, Max are used by the uncertainty
#                            code; Reference and Notes are NOT read by the code).
#   state_variable_include.csv inclusion FLAGS (1/0) per StateVariable x Scenario,
#                            StateVariable being a flag group (Tree, Herb,
#                            earthworm, RootHerb, Detritivore). Other
#                            StateVariable rows are ignored.
#   state_variables_value.csv INITIAL pool values: Model, Scenario, StateVariable,
#                            InitialEq. Model is "All" (plants/animals) or a
#                            model name (its soil pools); Scenario is "All" or a
#                            specific one. These are the ONLY source of
#                            initial values (and of the animal reference
#                            biomass); a blank InitialEq is ignored.
#                            (Reference and Notes are not read.)
#
# Values must be numbers: Data/scenarios.xlsx computed some of them with
# formulas; the CSVs hold the results and the Notes column records the formula.
# Scenario names are matched across files ignoring case and punctuation, so
# "Earthworm - Temperate" and "Earthworm-Temperate" refer to the same scenario.
#
# Returns a named list (one per scenario, in scenario_parameters.csv order) of:
#   list(flags  = c(Tree=, Herb=, earthworm=, RootHerb=, Detritivore=),
#        params = named numeric parameter overrides,
#        init   = named numeric initial pool values)
#------------------------------------------------------------------------#
# Scenario names (file -> code) ----
#------------------------------------------------------------------------#
# SCENARIO NAMES. The scenario CSVs keep the original names; on read-in they are
# mapped to the names used throughout the code (single words, no spaces).
# Display labels for figures live in R/compare_functions.R (pretty_scenario()).
# Matching ignores case, spaces and punctuation. Unlisted names pass through.
scenario_name_map <- c(
  Earthworm      = "Earthworms",
  Isopod         = "Woodlice",
  Woodlouse      = "Woodlice",
  Microarthropod = "Microarthropods",
  Mite           = "Microarthropods",
  RootHerbivore  = "HerbivorousNematodes",
  HerbivorousNematode = "HerbivorousNematodes",
  # earlier code names (outputs saved before the rename)
  Macrofauna     = "Woodlice",
  Mesofauna      = "Microarthropods")

rename_scenarios <- function(x) {
  key <- function(s) tolower(gsub("[^[:alnum:]]+", "", trimws(as.character(s))))
  x   <- trimws(as.character(x))
  i   <- match(key(x), key(names(scenario_name_map)))
  ifelse(is.na(i), x, unname(scenario_name_map[i]))
}

# read_scenario_csv(): read one scenario CSV as text columns (blank -> NA);
# numbers are converted where they are used.
read_scenario_csv <- function(file) {
  if (!file.exists(file)) stop("Scenario file not found: ", file)
  utils::read.csv(file, colClasses = "character", na.strings = "",
                  check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8", strip.white = TRUE)
}

read_scenarios <- function(dir = "Data",
                           file_params  = file.path(dir, "scenario_parameters.csv"),
                           file_include = file.path(dir, "state_variable_include.csv"),
                           file_init    = file.path(dir, "state_variables_value.csv")) {
  if (grepl("\\.xlsx?$", dir, ignore.case = TRUE))
    stop("read_scenarios() now reads CSV files: pass the folder that holds ",
         "scenario_parameters.csv, state_variable_include.csv and ",
         "state_variables_value.csv (e.g. read_scenarios(\"Data\")).")
  rd <- read_scenario_csv
  sheet_params <- basename(file_params); sheet_include <- basename(file_include)
  sheet_init   <- basename(file_init)
  files <- c(params = file_params, include = file_include, init = file_init)
  nrm <- function(x) tolower(gsub("[^[:alnum:]]+", "", trimws(as.character(x))))

  #------------------------------------------------------------------------#
  # parameters ----
  #------------------------------------------------------------------------#
  pr <- rd(files[["params"]])
  need <- c("Parameter", "Scenario", "Value")
  if (!all(need %in% names(pr)))
    stop("File '", sheet_params, "' needs columns: ", paste(need, collapse = ", "))
  pr$Parameter <- trimws(as.character(pr$Parameter))
  pr$Scenario  <- rename_scenarios(pr$Scenario)      # file name -> code name
  pr$Value     <- suppressWarnings(as.numeric(as.character(pr$Value)))
  pr <- pr[nzchar(pr$Parameter) & !is.na(pr$Parameter) &
           nzchar(pr$Scenario)  & !is.na(pr$Scenario), , drop = FALSE]

  #------------------------------------------------------------------------#
  # inclusion flags ----
  #------------------------------------------------------------------------#
  inc <- rd(files[["include"]])
  need <- c("StateVariable", "Scenario", "Inclusion")
  if (!all(need %in% names(inc)))
    stop("File '", sheet_include, "' needs columns: ", paste(need, collapse = ", "))
  inc$sv  <- trimws(as.character(inc$StateVariable))
  inc$key <- nrm(rename_scenarios(inc$Scenario))

  #------------------------------------------------------------------------#
  # initial values ----
  #------------------------------------------------------------------------#
  iv <- rd(files[["init"]])
  need <- c("Model", "Scenario", "StateVariable", "InitialEq")
  if (!all(need %in% names(iv)))
    stop("File '", sheet_init, "' needs columns: ", paste(need, collapse = ", "))
  iv$sv        <- trimws(as.character(iv$StateVariable))
  iv$key       <- nrm(rename_scenarios(iv$Scenario))
  iv$InitialEq <- suppressWarnings(as.numeric(as.character(iv$InitialEq)))

  flag_names <- names(flag_pools)
  scen       <- unique(pr$Scenario)                 # canonical names + order

  out <- lapply(scen, function(s) {
    skey <- nrm(s)
    sub  <- pr[pr$Scenario == s, , drop = FALSE]

    dup <- unique(sub$Parameter[duplicated(sub$Parameter)])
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

    # initial values: "All" scenario first, this scenario overrides; drop blanks
    isub  <- iv[iv$key %in% c(nrm("All"), skey), , drop = FALSE]
    isub  <- isub[order(isub$key == skey), , drop = FALSE]   # specific rows last
    isub  <- isub[!is.na(isub$InitialEq), , drop = FALSE]
    init  <- setNames(isub$InitialEq, isub$sv)
    init  <- init[!duplicated(names(init), fromLast = TRUE)]

    list(flags = flags, params = params, init = init)
  })
  setNames(out, scen)
}

#------------------------------------------------------------------------#
# setup_scenario() ----
#------------------------------------------------------------------------#
# setup_scenario(): build one arm of a scenario.
#   animals = TRUE  -> treatment (animals per the CSV flags)
#   animals = FALSE -> baseline  (all animals off; same plants + climate)
setup_scenario <- function(model, scenarios, scenario, animals = TRUE,
                           source_files = TRUE, mode = c("scenario", "wrapper")) {
  mode <- match.arg(mode)
  sc <- scenarios[[scenario]]
  if (is.null(sc))
    stop("Unknown scenario '", scenario, "'. Available: ",
         paste(names(scenarios), collapse = ", "))

  flags <- sc$flags
  if (!animals) flags[animal_flags] <- 0L          # baseline: remove all fauna

  off <- unlist(flag_pools[names(flags)[flags == 0L]], use.names = FALSE)
  # every pool switched on must have an initial value in the workbook
  on_pools <- unlist(flag_pools[names(sc$flags)[sc$flags == 1L]], use.names = FALSE)
  no_val   <- setdiff(on_pools, names(sc$init)[is.finite(sc$init)])
  if (length(no_val))
    stop("Scenario '", scenario, "': pool(s) switched on in state_variable_include but ",
         "without a value in state_variables_value: ", paste(no_val, collapse = ", "))

  s <- setup_model(model, off = off, param_overrides = sc$params,
                   init_overrides = if (is.null(sc$init)) list() else sc$init,
                   source_files = source_files, mode = mode)
  # the non-trophic reference biomass only exists for animals that are part of
  # the scenario (same value in the treatment and the no-animal baseline)
  for (a in c("Earthworm", "Detritivore")) {
    fl <- names(flag_pools)[vapply(flag_pools, function(p) a %in% p, logical(1))]
    if (!length(fl) || !isTRUE(sc$flags[[fl]] == 1L)) s$parms[[paste0("ref_biomass_", a)]] <- 0
  }
  s$scenario <- scenario
  s$arm      <- if (animals) "treatment" else "baseline"
  s
}

#------------------------------------------------------------------------#
# setup_scenario_pair() ----
#------------------------------------------------------------------------#
# setup_scenario_pair(): treatment + matched no-animal baseline.
# Same plants and same climate/site parameters; baseline has no animals.
setup_scenario_pair <- function(model, scenarios, scenario, source_files = TRUE,
                                mode = c("scenario", "wrapper")) {
  mode <- match.arg(mode)
  list(
    treatment = setup_scenario(model, scenarios, scenario, animals = TRUE,
                               source_files = source_files, mode = mode),
    baseline  = setup_scenario(model, scenarios, scenario, animals = FALSE,
                               source_files = FALSE, mode = mode)
  )
}

#------------------------------------------------------------------------#
# Non-trophic effect parameters ----
#------------------------------------------------------------------------#
# NON-TROPHIC effect parameters. The animals affect soil pools in two ways
#   (a) TROPHIC     -- feeding fluxes (Fed_*), faeces and carcasses, always on.
#   (b) NON-TROPHIC -- animals modify RATE parameters of the soil model. These
#       are the animal-effect slopes zeroed by zero_nontrophic_effects():
#         slope_pint_det_k_frag_litter    detritivores -> litter fragmentation
#         k_b_slope_pint                  earthworms   -> aggregate (k_b) loss
#         k_exudate_slope                 root herbivores -> root exudation
#       Setting all three to 0 leaves animals acting ONLY through trophic effects.
nontrophic_effect_params <- c("slope_pint_det_k_frag_litter",
                            "k_b_slope_pint",
                            "k_exudate_slope")

# zero_nontrophic_effects(): return a copy of a setup object (or a scenario pair)
# with all non-trophic effect parameters (the _pint slopes + k_exudate_slope)
# set to 0, so animals act ONLY through their trophic fluxes. Works on a
# single setup object OR on a list(treatment=, baseline=) pair.
# When nontrophic_ref_frac > 0 the default k_b / k_frag_litter apply at the
# reference biomass, so the soil WITHOUT the animal has a different rate. With
# the slope switched off, the rate is first fixed at that no-animal value
# (folded into k_b / k_frag_litter), so the treatment differs from the
# no-animal baseline only through feeding. For a pair only the treatment is
# changed: the baseline is the real no-animal soil. With nontrophic_ref_frac = 0
# this is the same as simply setting the slopes to 0.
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
# old names, kept so earlier scripts still run
zero_indirect_effects  <- zero_nontrophic_effects
indirect_effect_params <- nontrophic_effect_params
