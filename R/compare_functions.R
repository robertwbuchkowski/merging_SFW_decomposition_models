#------------------------------------------------------------------------#
# Comparing equilibria; pool and scenario labels ----
#------------------------------------------------------------------------#

# compare_vectors(): per-pool difference and % change of `treatment` vs
# `baseline` (named state vectors). Pools present in only one of them get NA.
compare_vectors <- function(treatment, baseline) {
  all_names <- union(names(treatment), names(baseline))
  treatmenta <- treatment[all_names]
  baselinea  <- baseline[all_names]
  common <- intersect(names(treatment), names(baseline))

  diff <- treatmenta - baselinea
  pct  <- (diff / baselinea) * 100
  diff[!all_names %in% common] <- NA
  pct[!all_names %in% common]  <- NA

  data.frame(
    name = all_names,
    treatment = treatmenta,
    baseline = baselinea,
    difference = diff,
    percent_change = pct,
    row.names = NULL
  )
}

#------------------------------------------------------------------------#
# Pool labels ----
#------------------------------------------------------------------------#
# Display label of every pool; the order is also the display order in figures.
pool_names <- c(
  C_root_herb = "Herbaceous Root C",
  C_root_tree = "Tree Root C",
  Earthworm   = "Earthworms",
  Litter      = "Litter",
  CWD         = "Coarse Woody Debris",
  P           = "Particulate Organic C",
  L           = "Low Molecular Weight C",
  A           = "Aggregate C",
  M           = "Mineral Associated Organic C",
  B           = "Microbial Biomass",
  Detritivore = "Detritivores",
  RootHerb    = "Root Herbivores",
  TotalC      = "Total C"
)

# the animal biomass pools
animal_pool_names <- c("Earthworm", "Detritivore", "RootHerb")

# pool codes -> display labels (unknown codes unchanged)
relabel_pools <- function(x)
  ifelse(x %in% names(pool_names), pool_names[x], x)

# display labels in display order
pool_order <- unname(pool_names)

#------------------------------------------------------------------------#
# Scenario labels ----
#------------------------------------------------------------------------#
#   pretty_scenario(x)   scenario code name -> figure label
#   order_scenarios(x)   scenarios as a factor in the order of scenario_labels
#   scenario_labeller    for facet_wrap(..., labeller = scenario_labeller)
scenario_labels <- c(
  Earthworms           = "Earthworms",
  Woodlice             = "Woodlice",
  Microarthropods      = "Microarthropods",
  HerbivorousNematodes = "Herbivorous nematodes")

pretty_scenario <- function(x)
  ifelse(as.character(x) %in% names(scenario_labels),
         scenario_labels[as.character(x)], as.character(x))

order_scenarios <- function(x) {
  x <- as.character(x); u <- unique(x)
  factor(x, levels = c(intersect(names(scenario_labels), u), setdiff(u, names(scenario_labels))))
}

scenario_labeller <- function(labels) {
  lapply(labels, function(v) unname(pretty_scenario(v)))
}
class(scenario_labeller) <- c("function", "labeller")
