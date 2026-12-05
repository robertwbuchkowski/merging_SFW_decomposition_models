#------------------------------------------------------------------------#
# Carbon flux network at equilibrium ----
#------------------------------------------------------------------------#
# Draws the soil food-web / Millennial carbon network as a diagram: one box
# per pool and one arrow per flux, with the flux value written on the arrow.
# Three panels (choose with `panels`):
#   "baseline"  fluxes at the no-animal equilibrium
#   "animal"    fluxes at the equilibrium with the scenario's animals
#   "delta"     with - without animals (blue = flux increased, red = decreased)
# Arrow width scales with sqrt(flux); every flux value is written on its
# arrow, and labels are slid along their arrows to avoid boxes, other labels
# and other arrows. All pools are always drawn (empty ones faded).
# Inputs (NPP) and losses (respiration, leaching) are drawn as short stub
# arrows on the pool they enter or leave, so the diagram has no long arrows
# running to a shared "CO2" box.
#
# All fluxes are at the CONSTANT-FORCING equilibrium (the same steady state
# the animals are fitted at, see spinup_equilibrium()), in g C m-2 yr-1.
# Stocks are in g C m-2.
#
# Main functions
#   millennial_fluxes(state, parms)       -> edge table for one state
#   flux_network_scenario(model, scenario, scen, fitted)
#                                         -> both equilibria + flux table
#   plot_flux_network(net)                -> ggplot (one or more panels)
#   save_flux_network(net, file)          -> PNG sized for the panels (+ .csv)
#   plot_flux_network_wiring() / save_flux_network_wiring(file)
#                                         -> how the model is wired: every flux,
#                                            no values, non-trophic links dashed
#   plot_flux_network_deltas(nets) / save_flux_network_deltas(nets, file)
#                                         -> change panels of several scenarios,
#                                            one panel per scenario
#   check_flux_layout()                   -> arrows passing under a box (should
#                                            be empty after editing the layout)
#
# Example (from the project root, after Scripts/1_fit_all_animals.R):
#   source("R/flux_network.R")             # plus the usual R/ helpers
#   scen <- read_scenarios("Data")
#   fit  <- load_fitted_params("Results/fitted_animal_params.csv")
#   net  <- flux_network_scenario("millennial", "HerbivorousNematodes", scen, fit)
#   save_flux_network(net, "Results/figures/flux_network_HerbivorousNematodes.png")
#   plot_flux_network(net, panels = "delta")          # change only

#------------------------------------------------------------------------#
# Flux definitions ----
#------------------------------------------------------------------------#
# One row per flux. `expr` is evaluated in the model's local environment, so
# it can use any variable defined inside millennial_model_wplant(). from/to
# "IN" = external input, "CO2" = respiration, "LEACH" = leaching loss.
# Every term of every derivative in the model appears exactly once here; the
# mass-balance check in millennial_fluxes() confirms this.
.flux_defs <- data.frame(
  from = c(
    "IN", "IN", "IN", "IN",
    "C_root_herb", "C_root_herb", "C_root_herb",
    "C_root_tree", "C_root_tree",
    "Litter", "Litter", "Litter", "Litter",
    "CWD", "CWD",
    "P", "P", "P", "P",
    "A", "A", "A",
    "M", "M", "M",
    "L", "L", "L", "L",
    "B", "B", "B", "B",
    "Earthworm", "Earthworm", "Earthworm", "Earthworm",
    "Detritivore", "Detritivore",
    "RootHerb", "RootHerb"),
  to = c(
    "Litter", "CWD", "C_root_herb", "C_root_tree",
    "P", "L", "RootHerb",
    "P", "L",
    "P", "L", "Earthworm", "Detritivore",
    "P", "L",
    "A", "L", "Earthworm", "Detritivore",
    "P", "M", "Earthworm",
    "A", "L", "Earthworm",
    "M", "B", "LEACH", "Earthworm",
    "M", "L", "CO2", "Detritivore",
    "L", "A", "P", "CO2",
    "P", "CO2",
    "P", "CO2"),
  expr = c(
    "leaf_litter_input", "cwd_input", "root_growth_herb", "root_growth_tree",
    "root_mortality_herb", "exudates_herb", "Fed_rootherb_herb",
    "root_mortality_tree", "exudates_tree",
    "fragmentation_litter", "F_Litter_L", "Fed_earthworm_litter", "Fed_det_lit",
    "fragmentation_CWD", "F_CWD_L",
    "F_pa", "F_pl", "Fed_earthworm_P", "Fed_det_P",
    "p_a * F_a", "(1 - p_a) * F_a", "Fed_earthworm_A",
    "F_ma", "F_ld", "Fed_earthworm_M",
    "F_lm", "F_lb", "F_l", "Fed_earthworm_L",
    "p_b * F_bm", "(1 - p_b) * F_bm", "F_mr", "Fed_det_mic",
    "Waste_earthworm_L", "Waste_earthworm_A", "Carcass_earthworm_P", "Respiration_earthworm",
    "Waste_det_P + Carcass_det_P", "Respiration_detritivore",
    "Waste_rootherb_P + Carcass_rootherb_P", "Respiration_rootherb"),
  stringsAsFactors = FALSE)

#------------------------------------------------------------------------#
# Node layout and labels ----
#------------------------------------------------------------------------#
# Fixed positions chosen so that no arrow passes under a box it does not
# start or end at (check_flux_layout() tests this). POC sits in the middle
# because almost every pool exchanges C with it. Rows from top to bottom:
# plant inputs (roots, litter, CWD); fauna, POC and LMWC; earthworms and
# microbes; aggregates and MAOC.
.flux_nodes <- data.frame(
  pool  = c("C_root_herb", "C_root_tree", "Litter", "CWD",
            "RootHerb", "Detritivore", "P", "L",
            "Earthworm", "B", "A", "M"),
  label = c("Herb roots", "Tree roots", "Litter", "CWD",
            "Root herbivores", "Detritivores", "POC", "LMWC",
            "Earthworms", "Microbes", "Aggregates", "MAOC"),
  group = c("plant", "plant", "detritus", "detritus",
            "animal", "animal", "soil", "soil",
            "animal", "microbe", "soil", "soil"),
  x     = c(-1.0,  3.5,  8.0, 12.5,
            -4.2, -1.6,  4.2, 13.2,
             7.7, 15.5,  0.0,  9.8),
  y     = c(10.0, 10.0, 10.0, 10.0,
             7.8,  6.1,  6.5,  6.5,
             4.0,  3.0,  0.4, -0.8),
  stringsAsFactors = FALSE)

# stub direction for inputs (pointing into the box) and losses (out of it)
.flux_stubs <- data.frame(
  pool = c("Litter", "CWD", "C_root_herb", "C_root_tree",
           "B", "Earthworm", "Detritivore", "RootHerb", "L"),
  kind = c("IN", "IN", "IN", "IN",
           "CO2", "CO2", "CO2", "CO2", "LEACH"),
  dx   = c(0, 0, 0, 0,  1, 0,  0, -1,  1),
  dy   = c(1, 1, 1, 1,  0, -1, -1,  0,  0),
  stringsAsFactors = FALSE)

# the node table with its vertical positions multiplied by y_scale (< 1
# packs the rows closer, e.g. for the page-width multi-scenario figure). In
# a packed layout the earthworm box moves down a little more, to keep the
# microbe -> detritivore arrow clear of both it and POC.
.nodes_at <- function(y_scale = 1) {
  n <- .flux_nodes; n$y <- n$y * y_scale
  if (y_scale < 1) n$y[n$pool == "Earthworm"] <- n$y[n$pool == "Earthworm"] - 0.35
  n
}

# animal box labels per scenario (the generic "Detritivores" / "Root
# herbivores" become the scenario's animal)
.scenario_node_labels <- list(
  Woodlice             = c(Detritivore = "Woodlice"),
  Microarthropods      = c(Detritivore = "Microarthropods"),
  HerbivorousNematodes = c(RootHerb    = "Herb. nematodes"))
.relabel_nodes <- function(nodes, scenario) {
  m <- if (is.null(scenario)) NULL else .scenario_node_labels[[scenario]]
  for (p in names(m)) nodes$label[nodes$pool == p] <- m[[p]]
  nodes
}

.flux_node_fill <- c(plant = "#d9ead3", detritus = "#f4e3c1", animal = "#fbd5b5",
                     soil = "#e6dccf", microbe = "#d6e4f0")

#------------------------------------------------------------------------#
# millennial_fluxes() ----
#------------------------------------------------------------------------#
# Every flux of millennial_model_wplant() for one state, as an edge table
# (from, to, flux) in g C m-2 yr-1. The model is evaluated once with its
# last line replaced so it returns all of its local variables; the fluxes are
# then read from those. forcing defaults to the constant mean climate (the
# same forcing spinup_equilibrium() uses), with daily weights of 1/365, so
# daily fluxes are multiplied by 365.
# Stops if the fluxes in the table do not reproduce every derivative (i.e.
# the model gained a flux that .flux_defs does not list).
millennial_fluxes <- function(state, parms, time = 0,
                              forcing = make_climate_forcing_equilibrium(parms),
                              per_year = 365, tol = 1e-8) {
  fl <- millennial_model_wplant
  body(fl)[[length(body(fl))]] <- quote(return(environment()))
  parms$climate_forcing <- forcing
  env <- fl(time, state, parms)

  flux <- vapply(.flux_defs$expr, function(e) {
    v <- eval(parse(text = e), envir = env)
    as.numeric(unname(v))[1]
  }, numeric(1))
  edges <- data.frame(.flux_defs[, c("from", "to")], flux = per_year * unname(flux),
                      stringsAsFactors = FALSE)

  # mass balance: inflow - outflow of each pool must equal the derivative
  dvec <- per_year * unlist(lapply(.POOLS_MILLENNIAL, function(p)
    as.numeric(unname(get(paste0("d", p), envir = env)))[1]))
  names(dvec) <- .POOLS_MILLENNIAL
  net <- vapply(.POOLS_MILLENNIAL, function(p)
    sum(edges$flux[edges$to == p]) - sum(edges$flux[edges$from == p]), numeric(1))
  err <- abs(net - dvec)
  if (any(err > tol * pmax(1, abs(dvec), sum(abs(edges$flux)))))
    stop("flux table does not close the budget of: ",
         paste(names(err)[err > tol * pmax(1, abs(dvec))], collapse = ", "),
         " -- update .flux_defs in R/flux_network.R to match the model.")

  stocks <- setNames(rep(0, length(.POOLS_MILLENNIAL)), .POOLS_MILLENNIAL)
  shared <- intersect(names(state), .POOLS_MILLENNIAL)
  stocks[shared] <- state[shared]
  list(edges = edges, stocks = stocks, ddt = dvec)
}

#------------------------------------------------------------------------#
# flux_network_scenario() ----
#------------------------------------------------------------------------#
# Equilibria with and without the scenario's animals (same steps as
# Scripts/2_animal_equilibrium_effect.R: baseline equilibrium, apply fitted feeding
# rates, treatment equilibrium warm-started from the baseline), then the flux
# table for both and their difference.
# Returns list(edges, stocks, model, scenario) where
#   edges : from, to, baseline, animal, delta   (g C m-2 yr-1)
#   stocks: pool, baseline, animal, delta        (g C m-2)
# `pair` can be supplied to skip the setup (a setup_scenario_pair() list,
# with equilibria already in init_state_spin, or not).
flux_network_scenario <- function(model, scenario, scen, fitted = NULL,
                                  pair = NULL, verbose = FALSE) {
  if (model != "millennial") stop("flux_network_scenario() supports the millennial model only")
  if (is.null(pair)) pair <- setup_scenario_pair(model, scen, scenario)
  # fitted values go into both arms BEFORE the baseline equilibrium: with
  # nontrophic_ref_frac > 0 the no-animal soil depends on the fitted slopes
  if (!is.null(fitted))
    pair <- apply_fitted_params(pair, fitted, model, scenario, verbose = verbose)
  if (is.null(pair$baseline$init_state_spin))
    pair$baseline <- spinup_equilibrium(pair$baseline, verbose = verbose)
  if (is.null(pair$treatment$init_state_spin))
    pair$treatment <- spinup_equilibrium(pair$treatment,
                                         warm_start = pair$baseline$init_state_spin,
                                         verbose = verbose)
  if (!isTRUE(pair$baseline$spin_info$converged) ||
      !isTRUE(pair$treatment$spin_info$converged))
    warning("equilibrium not converged for ", scenario, " (fluxes are not balanced)")

  fb <- millennial_fluxes(pair$baseline$init_state_spin,  pair$baseline$parms)
  ft <- millennial_fluxes(pair$treatment$init_state_spin, pair$treatment$parms)

  edges <- data.frame(fb$edges[, c("from", "to")],
                      baseline = fb$edges$flux, animal = ft$edges$flux)
  edges$delta <- edges$animal - edges$baseline
  stocks <- data.frame(pool = .POOLS_MILLENNIAL,
                       baseline = unname(fb$stocks), animal = unname(ft$stocks))
  stocks$delta <- stocks$animal - stocks$baseline
  net <- list(edges = edges, stocks = stocks, model = model, scenario = scenario)
  # mass balance of both networks (see flux_mass_balance(); warns if off)
  net$balance <- flux_mass_balance(net, pair)
  net
}

#------------------------------------------------------------------------#
# Drawing helpers ----
#------------------------------------------------------------------------#
# number format: 3 significant figures, thousands separator, no sci notation
.fmt_flux <- function(x, signed = FALSE) {
  s <- formatC(signif(x, 3), format = "fg", digits = 3, big.mark = ",",
               flag = if (signed) "+" else "")
  s <- sub("\\.$", "", trimws(s))
  s[abs(x) < 5e-4] <- "0"
  s
}

# quadratic Bezier from (x0,y0) to (x1,y1) bowed sideways by `curv` x length
# (positive = to the left of the direction of travel), trimmed where it
# enters the start and end boxes (half sizes hw, hh) plus a gap.
.edge_path <- function(x0, y0, x1, y1, curv, hw, hh, gap = 0.12, n = 160) {
  dx <- x1 - x0; dy <- y1 - y0
  cx <- (x0 + x1) / 2 - curv * dy
  cy <- (y0 + y1) / 2 + curv * dx
  t  <- seq(0, 1, length.out = n)
  px <- (1 - t)^2 * x0 + 2 * (1 - t) * t * cx + t^2 * x1
  py <- (1 - t)^2 * y0 + 2 * (1 - t) * t * cy + t^2 * y1
  inside <- function(xc, yc) abs(px - xc) <= hw + gap & abs(py - yc) <= hh + gap
  keep <- which(!inside(x0, y0) & !inside(x1, y1))
  if (length(keep) < 2) keep <- c(1, n)
  idx <- min(keep):max(keep)
  list(x = px[idx], y = py[idx])
}

# Curvature of every pool-to-pool arrow. Two-way pairs bow apart so both
# arrows and both labels are visible; a few single arrows are bent to keep
# them clear of boxes they would otherwise run under.
.edge_curvature <- function(from, to, y_scale = 1) {
  key  <- paste(from, to)
  curv <- ifelse(paste(to, from) %in% key, 0.20, 0)
  bend <- c("B Detritivore" = -0.07, "C_root_herb L" = -0.06,
            "Litter Earthworm" = 0, "RootHerb P" = 0.05, "B M" = -0.12,
            # aggregate <-> MAOC: long two-way pair, flatter so it passes
            # under the earthworm box and its CO2 label
            "A M" = 0.09, "M A" = 0.09)
  hit <- key %in% names(bend)
  curv[hit] <- bend[key[hit]]
  if (y_scale < 1) curv[key == "B Detritivore"] <- -0.035  # packed layout
  curv
}

# all pool-to-pool arrows of the model with their drawn paths
.network_paths <- function(hw, hh, y_scale = 1) {
  nodes <- .nodes_at(y_scale)
  e <- unique(.flux_defs[.flux_defs$from %in% nodes$pool &
                         .flux_defs$to %in% nodes$pool, c("from", "to")])
  e$curv <- .edge_curvature(e$from, e$to, y_scale)
  a <- match(e$from, nodes$pool); b <- match(e$to, nodes$pool)
  e$path <- lapply(seq_len(nrow(e)), function(i)
    .edge_path(nodes$x[a[i]], nodes$y[a[i]], nodes$x[b[i]], nodes$y[b[i]],
               e$curv[i], hw, hh))
  e
}

#------------------------------------------------------------------------#
# check_flux_layout() ----
#------------------------------------------------------------------------#
# Checks the fixed layout: lists every arrow that passes under a box other
# than its own two ends (with `margin` of clearance). An empty result means
# the layout is clean. Run after editing .flux_nodes or .edge_curvature().
check_flux_layout <- function(hw = 1.45, hh = 0.5, margin = 0.1, y_scale = 1) {
  nodes <- .nodes_at(y_scale)
  e <- .network_paths(hw, hh, y_scale)
  out <- list()
  for (i in seq_len(nrow(e))) {
    p <- e$path[[i]]
    for (k in seq_len(nrow(nodes))) {
      if (nodes$pool[k] %in% c(e$from[i], e$to[i])) next
      if (any(abs(p$x - nodes$x[k]) < hw + margin & abs(p$y - nodes$y[k]) < hh + margin))
        out[[length(out) + 1]] <- data.frame(from = e$from[i], to = e$to[i],
                                             passes_under = nodes$pool[k])
    }
  }
  if (length(out)) do.call(rbind, out)
  else data.frame(from = character(0), to = character(0), passes_under = character(0))
}

# rectangle overlap (rectangles as c(xmin, xmax, ymin, ymax))
.rect_overlap <- function(r, R) {
  if (!length(R)) return(0)
  R <- matrix(R, ncol = 4, byrow = FALSE)
  sum(r[1] < R[, 2] & r[2] > R[, 1] & r[3] < R[, 4] & r[4] > R[, 3])
}

# Greedy label placement: each label slides along its own arrow (12-88% of
# its length) to the spot with the fewest clashes with boxes, other labels
# and other arrows. Arrows with the least room are placed first.
.place_labels <- function(lab, paths, box_rects, fixed_rects, char_w, line_h) {
  placed <- fixed_rects
  lab$x <- NA_real_; lab$y <- NA_real_
  ord <- order(vapply(paths, function(p) length(p$x), 1))
  other_pts <- function(i) {
    o <- paths[-i]
    list(x = unlist(lapply(o, `[[`, "x")), y = unlist(lapply(o, `[[`, "y")),
         id = rep(seq_along(o), vapply(o, function(p) length(p$x), 1)))
  }
  for (i in ord) {
    p  <- paths[[i]]; n <- length(p$x)
    w  <- nchar(lab$label[i]) * char_w + 0.18
    h  <- line_h
    op <- other_pts(i)
    best <- Inf
    for (f in seq(0.12, 0.88, by = 0.02)) {
      j <- max(1, min(n, round(f * n)))
      r <- c(p$x[j] - w / 2, p$x[j] + w / 2, p$y[j] - h / 2, p$y[j] + h / 2)
      hits_box <- .rect_overlap(r, box_rects)
      hits_lab <- .rect_overlap(r, placed)
      inb <- op$x > r[1] & op$x < r[2] & op$y > r[3] & op$y < r[4]
      n_cross <- length(unique(op$id[inb]))
      score <- 100 * hits_box + 100 * hits_lab + 4 * n_cross + 3 * abs(f - 0.5)
      if (score < best) { best <- score; lab$x[i] <- p$x[j]; lab$y[i] <- p$y[j]; rb <- r }
    }
    placed <- rbind(placed, rb)
  }
  lab
}

#------------------------------------------------------------------------#
# plot_flux_network() ----
#------------------------------------------------------------------------#
# net     : output of flux_network_scenario()
# panels  : any of "baseline", "animal", "delta"
# ncol    : panels per row (default 1: panels stacked, the most readable)
# width   : width of ONE panel in inches as it will be saved (used to size
#           the label boxes so labels do not overlap; save_flux_network()
#           passes it through)
# min_width / max_width : arrow line widths (mm) for the smallest / largest
#           flux; width scales with sqrt(flux) so small fluxes stay visible.
#           "No animals" and "With animals" share one scale; "Change" has its own.
# label_size, node_size : text sizes (mm) of flux values and box text
# Arrows with zero flux in a panel (feeding by absent animals) are not drawn;
# pools that are empty in a panel are drawn faded with a dashed border.
plot_flux_network <- function(net, panels = c("baseline", "animal", "delta"),
                              ncol = 1, width = 13,
                              min_width = 0.35, max_width = 4.5,
                              label_size = 3.4, node_size = 3.6,
                              hw = 1.45, hh = 0.5, stub_len = 1.1,
                              title = NULL) {
  L <- .flux_network_layers(net, panels, width, min_width, max_width,
                            label_size, node_size, hw, hh, stub_len)
  if (is.null(title))
    title <- sprintf("Carbon fluxes at equilibrium: %s",
                     if (exists("pretty_scenario")) pretty_scenario(net$scenario) else net$scenario)
  subtitle <- paste0("Arrows: fluxes (g C m\u207b\u00b2 yr\u207b\u00b9). Boxes: stocks ",
                     "(g C m\u207b\u00b2). Equilibrium under constant mean climate.",
                     if ("delta" %in% panels)
                       "\nChange panel: blue = larger with animals, red = smaller."
                     else "")
  .flux_network_ggplot(L, ncol, hw, hh, label_size, title, subtitle)
}

# .flux_network_layers(): the drawing data (arrow paths, value labels, boxes,
# stub texts) for the requested panels of one scenario. panel_names renames
# panels, e.g. c(delta = "Earthworms") for the multi-scenario figure.
.flux_network_layers <- function(net, panels, width, min_width, max_width,
                                 label_size, node_size, hw, hh, stub_len,
                                 panel_names = NULL, drop_zero = FALSE,
                                 drop_inputs = FALSE, y_scale = 1,
                                 uniform_text = FALSE) {
  panels <- intersect(c("baseline", "animal", "delta"), panels)
  panel_lab <- c(baseline = "Without animals", animal = "With animals",
                 delta = "Change (with \u2212 without animals)")
  if (!is.null(panel_names)) panel_lab[names(panel_names)] <- panel_names
  nodes <- .relabel_nodes(.nodes_at(y_scale), net$scenario)
  lim <- .flux_limits(hw, hh, stub_len, drop_inputs, y_scale)
  units_per_mm <- diff(lim$x) / (width * 25.4 * 0.94)
  char_w <- 0.66 * label_size * units_per_mm      # bold digits ~0.6 em + margin
  line_h <- 1.55 * label_size * units_per_mm

  geo <- .network_paths(hw, hh, y_scale)
  key_geo <- paste(geo$from, geo$to)
  is_pool <- net$edges$from %in% nodes$pool & net$edges$to %in% nodes$pool
  pool_edges <- net$edges[is_pool, ]
  stub_edges <- net$edges[!is_pool, ]
  pool_edges$g <- match(paste(pool_edges$from, pool_edges$to), key_geo)

  ref_max <- max(abs(unlist(net$edges[, c("baseline", "animal")])), 1e-12)
  del_max <- max(abs(net$edges$delta), 1e-12)
  width_of <- function(v, pn)
    min_width + (max_width - min_width) * sqrt(abs(v) / if (pn == "delta") del_max else ref_max)
  col_of <- function(v, pn) {
    if (pn != "delta") return(rep("#3d3d3d", length(v)))
    ifelse(abs(v) < 5e-4, "#a0a0a0", ifelse(v > 0, "#2166ac", "#b2182b"))
  }
  box_rects <- cbind(nodes$x - hw, nodes$x + hw, nodes$y - hh, nodes$y + hh)

  paths <- list(); labs <- list(); boxes <- list(); stub_txt <- list()
  for (pn in panels) {
    plab <- panel_lab[[pn]]
    signed <- pn == "delta"

    # stubs first (their text is fixed; labels on arrows avoid it)
    fixed <- matrix(numeric(0), ncol = 4)
    for (j in seq_len(nrow(.flux_stubs))) {
      s <- .flux_stubs[j, ]
      rows <- if (s$kind == "IN") stub_edges$from == "IN" & stub_edges$to == s$pool
              else stub_edges$from == s$pool & stub_edges$to == s$kind
      v   <- sum(stub_edges[[pn]][rows])
      ref <- sum(pmax(abs(stub_edges$baseline[rows]), abs(stub_edges$animal[rows])))
      if (ref == 0 || (pn != "delta" && v == 0)) next
      if (drop_inputs && s$kind == "IN") next                   # NPP stubs left out
      if (drop_zero && abs(v) < 5e-4) next                      # no change: not drawn
      k  <- match(s$pool, nodes$pool)
      ex <- nodes$x[k] + s$dx * (hw + 0.12); ey <- nodes$y[k] + s$dy * (hh + 0.12)
      fx <- ex + s$dx * stub_len;            fy <- ey + s$dy * stub_len
      xs <- if (s$kind == "IN") c(fx, ex) else c(ex, fx)
      ys <- if (s$kind == "IN") c(fy, ey) else c(ey, fy)
      id <- paste(pn, "stub", j)
      paths[[id]] <- data.frame(panel = plab, id = id, x = xs, y = ys,
                                lw = width_of(v, pn), col = col_of(v, pn))
      word <- c(IN = "NPP", CO2 = "CO\u2082", LEACH = "Leached")[[s$kind]]
      txt  <- paste(word, .fmt_flux(v, signed))
      tx <- fx + s$dx * 0.15; ty <- fy + s$dy * 0.15
      hj <- if (s$dx > 0) 0 else if (s$dx < 0) 1 else 0.5
      vj <- if (s$dy > 0) 0 else if (s$dy < 0) 1 else 0.5
      stub_txt[[id]] <- data.frame(panel = plab, x = tx, y = ty, label = txt,
                                   hjust = hj, vjust = vj, col = col_of(v, pn))
      tw <- nchar(txt) * char_w
      fixed <- rbind(fixed, c(tx - hj * tw, tx + (1 - hj) * tw,
                              ty - vj * line_h, ty + (1 - vj) * line_h))
    }

    # arrows between pools
    v_all <- pool_edges[[pn]]
    ref   <- pmax(abs(pool_edges$baseline), abs(pool_edges$animal))
    draw  <- which(if (pn == "delta") ref > 0 & (!drop_zero | abs(v_all) >= 5e-4)
                   else abs(v_all) > 0)
    plist <- lapply(draw, function(i) geo$path[[pool_edges$g[i]]])
    lab <- data.frame(label = .fmt_flux(v_all[draw], signed), col = col_of(v_all[draw], pn))
    lab <- .place_labels(lab, plist, box_rects, fixed, char_w, line_h)
    for (m in seq_along(draw)) {
      i <- draw[m]; id <- paste(pn, i)
      paths[[id]] <- data.frame(panel = plab, id = id, x = plist[[m]]$x, y = plist[[m]]$y,
                                lw = width_of(v_all[i], pn), col = col_of(v_all[i], pn))
    }
    labs[[pn]] <- data.frame(panel = plab, lab)

    # boxes: pool name + stock (or change in stock)
    st <- net$stocks[match(nodes$pool, net$stocks$pool), ]
    active <- if (pn == "delta") st$baseline > 0 | st$animal > 0 else st[[pn]] > 0
    stock_txt <- if (pn == "delta") {
      pct <- ifelse(st$baseline > 0, 100 * st$delta / st$baseline, NA)
      pct_txt <- ifelse(abs(pct) >= 0.1, sprintf("%+.1f%%", pct),
                        ifelse(abs(pct) < 0.001, "<0.001%", sprintf("%+.1g%%", pct)))
      paste0(.fmt_flux(st$delta, TRUE),
             ifelse(is.na(pct), " (new)",
                    ifelse(st$delta == 0, "", paste0(" (", pct_txt, ")"))))
    } else .fmt_flux(st[[pn]])
    text <- ifelse(active, paste0(nodes$label, "\n", stock_txt),
                   paste0(nodes$label, "\n(absent)"))
    # shrink the text of any box whose longest line would not fit
    longest <- vapply(strsplit(text, "\n"), function(z) max(nchar(z)), 1)
    fits    <- (2 * hw - 0.2) / (0.62 * node_size * units_per_mm)
    boxes[[pn]] <- data.frame(panel = plab, nodes, active = active, text = text,
                              tsize = if (uniform_text) node_size * min(1, fits / longest)
                                      else node_size * pmin(1, fits / longest))
  }
  paths    <- do.call(rbind, paths)
  labs     <- do.call(rbind, labs)
  boxes    <- do.call(rbind, boxes)
  stub_txt <- do.call(rbind, stub_txt)
  lev <- unname(panel_lab[panels])
  paths$panel <- factor(paths$panel, lev); labs$panel <- factor(labs$panel, lev)
  boxes$panel <- factor(boxes$panel, lev); stub_txt$panel <- factor(stub_txt$panel, lev)
  boxes$fill  <- ifelse(boxes$active, .flux_node_fill[boxes$group], "#f4f4f4")
  boxes$lty   <- ifelse(boxes$active, "solid", "22")
  boxes$tcol  <- ifelse(boxes$active, "black", "grey60")

  list(paths = paths, labs = labs, boxes = boxes, stub_txt = stub_txt, lim = lim)
}

# .flux_network_ggplot(): draw layers from .flux_network_layers() (one facet
# per panel).
.flux_network_ggplot <- function(L, ncol, hw, hh, label_size, title, subtitle, scale = 1,
                                 panel_tag = FALSE) {
  paths <- L$paths; labs <- L$labs; boxes <- L$boxes; stub_txt <- L$stub_txt; lim <- L$lim

  ggplot2::ggplot() +
    ggplot2::geom_path(data = paths,
      ggplot2::aes(x, y, group = id, linewidth = lw, colour = col),
      lineend = "butt", linejoin = "mitre",
      arrow = grid::arrow(length = grid::unit(0.22 * max(scale, 0.6), "cm"), type = "closed")) +
    ggplot2::geom_rect(data = boxes,
      ggplot2::aes(xmin = x - hw, xmax = x + hw, ymin = y - hh, ymax = y + hh,
                   fill = fill, linetype = lty),
      colour = "grey35", linewidth = 0.35 * max(scale, 0.6)) +
    ggplot2::geom_text(data = boxes,
      ggplot2::aes(x, y, label = text, colour = tcol, size = tsize),
      lineheight = 0.9) +
    ggplot2::scale_size_identity() +
    ggplot2::geom_label(data = labs,
      ggplot2::aes(x, y, label = label, colour = col),
      size = label_size, fill = "white", label.size = 0,
      label.padding = grid::unit(0.06, "lines"), fontface = "bold") +
    ggplot2::geom_label(data = stub_txt,
      ggplot2::aes(x, y, label = label, hjust = hjust, vjust = vjust, colour = col),
      size = label_size, fontface = "bold", fill = "white", label.size = 0,
      label.padding = grid::unit(0.04, "lines")) +
    ggplot2::scale_linewidth_identity() +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_linetype_identity() +
    (if (panel_tag)       # scenario name inside the panel, top left (no strip)
      ggplot2::geom_text(data = data.frame(panel = factor(levels(boxes$panel), levels(boxes$panel))),
        ggplot2::aes(x = lim$x[1], y = lim$y[2], label = panel), hjust = 0, vjust = 1,
        fontface = "bold", size = 4.2 * scale / 1.35 * 1.6, colour = "black")) +
    ggplot2::facet_wrap(~ panel, ncol = ncol) +
    ggplot2::coord_fixed(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void(base_size = 12 * scale) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold", size = 14 * scale,
                                                      hjust = if (scale < 1) 0 else 0.5,
                                                      margin = ggplot2::margin(8 * scale, 0, 4 * scale, 0)),
                   plot.title = ggplot2::element_text(face = "bold", size = 15 * scale),
                   plot.subtitle = ggplot2::element_text(size = 11 * scale,
                                                         margin = ggplot2::margin(0, 0, 6 * scale, 0)),
                   plot.margin = ggplot2::margin(12 * scale, 12 * scale, 12 * scale, 12 * scale),
                   panel.spacing = grid::unit(if (panel_tag) 0.6 else 1.5 * scale, "lines"),
                   strip.text.x = if (panel_tag) ggplot2::element_blank()
                                  else ggplot2::element_text(face = "bold", size = 14 * scale,
                                         margin = ggplot2::margin(8 * scale, 0, 4 * scale, 0)))
}

# plotting window that holds every box, stub and stub label
.flux_limits <- function(hw = 1.45, hh = 0.5, stub_len = 1.1, drop_inputs = FALSE,
                         y_scale = 1) {
  n <- .nodes_at(y_scale)
  top <- if (drop_inputs) max(n$y) + hh + 0.85 else max(n$y) + hh + stub_len + 0.8
  list(x = c(min(n$x) - hw - stub_len - 2.6, max(n$x) + hw + stub_len + 3.0),
       y = c(min(n$y) - hh - if (drop_inputs) 0.25 else 0.5, top))
}
#------------------------------------------------------------------------#
# save_flux_network() ----
#------------------------------------------------------------------------#
# Writes plot_flux_network() to a PNG. `width` is the width of one panel in
# inches; the height follows from the layout's aspect ratio. Also writes the
# flux table next to it (same name, .csv) unless csv = FALSE.
save_flux_network <- function(net, file, panels = c("baseline", "animal", "delta"),
                              ncol = 1, width = 13, dpi = 200, csv = TRUE,
                              hw = 1.45, hh = 0.5, stub_len = 1.1, ...) {
  panels <- match.arg(panels, several.ok = TRUE)
  p <- plot_flux_network(net, panels = panels, ncol = ncol, width = width,
                         hw = hw, hh = hh, stub_len = stub_len, ...)
  lim  <- .flux_limits(hw, hh, stub_len)
  ph   <- width * 0.94 * diff(lim$y) / diff(lim$x)        # one panel's height
  nrow <- ceiling(length(panels) / ncol)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file, p, width = width * ncol, height = 1.1 + (ph + 0.55) * nrow,
                  dpi = dpi, bg = "white", limitsize = FALSE)
  if (csv) {
    out <- data.frame(scenario = net$scenario, net$edges)
    utils::write.csv(out, sub("\\.png$", ".csv", file), row.names = FALSE)
  }
  invisible(p)
}

#------------------------------------------------------------------------#
# plot_flux_network_deltas() / save_flux_network_deltas() ----
#------------------------------------------------------------------------#
# One figure with the CHANGE panel (with - without animals) of several
# scenarios, one panel per scenario labelled with its name, STACKED
# VERTICALLY and sized for a portrait page (default 6.5 in wide, i.e. a
# Letter/A4 page with 1-in margins), with text of ~6 pt at that size.
#   nets  named or unnamed list of flux_network_scenario() outputs
# To keep four panels legible at page width the figure leaves out what does
# not change: arrows and stubs whose change rounds to 0, and the NPP input
# stubs (NPP is a fixed input, identical with and without animals). All pools
# are still drawn. Arrow widths are scaled within each panel (the changes
# differ by orders of magnitude between scenarios), so compare widths within
# a panel and read the values across panels.
#   width       figure width in inches (as placed in the document)
#   label_size, node_size  text sizes in mm (2.1 mm ~ 6 pt)
#   ncol        panels per row (1 = vertical stack)
plot_flux_network_deltas <- function(nets, ncol = 1, width = 6.5,
                                     min_width = 0.25, max_width = 2.6,
                                     label_size = 2.1, node_size = 2.2,
                                     hw = 1.45, hh = 0.5, stub_len = 1.1, y_scale = 0.8,
                                     general = TRUE, letters = TRUE,
                                     general_name = "Model structure",
                                     title = NULL,
                                     subtitle = paste0("Change with minus without animals. Arrows: g C m\u207b\u00b2 yr\u207b\u00b9; ",
                                                       "boxes: g C m\u207b\u00b2 (% of no-animal stock).\n",
                                                       "Blue = larger with animals, red = smaller; ",
                                                       "arrow widths scaled within each panel.")) {
  # unname(): script 2 passes a NAMED list; named labels would turn
  # c(delta = scen_lab[i]) into "delta.<scenario>" and every panel would
  # fall into one unlabelled facet
  scen_lab <- unname(vapply(nets, function(n)
    if (exists("pretty_scenario")) unname(pretty_scenario(n$scenario)) else n$scenario, ""))
  all_lab <- c(if (general) general_name, scen_lab)
  if (letters) all_lab <- paste0("(", base::letters[seq_along(all_lab)], ") ", all_lab)
  scen_lab <- if (general) all_lab[-1] else all_lab
  panel_w <- width / ncol
  Ls <- lapply(seq_along(nets), function(i)
    .flux_network_layers(nets[[i]], "delta", panel_w, min_width, max_width,
                         label_size, node_size, hw, hh, stub_len,
                         panel_names = setNames(scen_lab[i], "delta"),
                         drop_zero = TRUE, drop_inputs = TRUE, y_scale = y_scale))
  if (general)
    Ls <- c(list(.flux_general_layers(all_lab[1], panel_w, label_size, node_size,
                                      hw, hh, stub_len, y_scale)), Ls)
  L <- list(lim = Ls[[length(Ls)]]$lim)
  for (nm in c("paths", "labs", "boxes", "stub_txt")) {
    d <- do.call(rbind, lapply(Ls, function(x) { v <- x[[nm]]; v$panel <- as.character(v$panel); v }))
    d$panel <- factor(d$panel, levels = all_lab)
    if (nm == "paths") d$id <- paste(d$panel, d$id)   # ids unique across scenarios
    L[[nm]] <- d
  }
  .flux_network_ggplot(L, ncol, hw, hh, label_size, title, subtitle,
                       scale = min(1, panel_w / 13) * 1.35, panel_tag = TRUE)
}

# .flux_general_layers(): the "model structure" panel of the multi-scenario
# change figure: every pool and every carbon flux of the model, in the same
# packed layout, with NO values (it applies to all scenarios), so the change
# panels can be compared against the full network. Grey: fluxes among soil
# and plant pools; orange: feeding, faeces and carcasses of the animals.
.flux_general_layers <- function(panel, width, label_size, node_size,
                                 hw, hh, stub_len, y_scale) {
  nodes <- .nodes_at(y_scale)
  lim   <- .flux_limits(hw, hh, stub_len, TRUE, y_scale)
  units_per_mm <- diff(lim$x) / (width * 25.4 * 0.94)
  geo   <- .network_paths(hw, hh, y_scale)
  animals <- nodes$pool[nodes$group == "animal"]
  lw <- 0.45
  paths <- do.call(rbind, lapply(seq_len(nrow(geo)), function(i) {
    p <- geo$path[[i]]
    data.frame(panel = panel, id = paste("g", geo$from[i], geo$to[i]), x = p$x, y = p$y,
               lw = lw, col = if (geo$from[i] %in% animals || geo$to[i] %in% animals)
                                "#d9822b" else "#5a5a5a")
  }))
  st <- .flux_stubs[.flux_stubs$kind != "IN", ]
  stub_paths <- list(); stub_txt <- list()
  for (j in seq_len(nrow(st))) {
    s  <- st[j, ]; k <- match(s$pool, nodes$pool)
    ex <- nodes$x[k] + s$dx * (hw + 0.12); ey <- nodes$y[k] + s$dy * (hh + 0.12)
    fx <- ex + s$dx * stub_len;            fy <- ey + s$dy * stub_len
    stub_paths[[j]] <- data.frame(panel = panel, id = paste("g stub", j), x = c(ex, fx),
                                  y = c(ey, fy), lw = lw, col = "#5a5a5a")
    stub_txt[[j]] <- data.frame(panel = panel, x = fx + s$dx * 0.15, y = fy + s$dy * 0.15,
      label = c(CO2 = "CO\u2082", LEACH = "Leached")[[s$kind]],
      hjust = if (s$dx > 0) 0 else if (s$dx < 0) 1 else 0.5,
      vjust = if (s$dy > 0) 0 else if (s$dy < 0) 1 else 0.5, col = "#5a5a5a")
  }
  paths <- rbind(paths, do.call(rbind, stub_paths))
  fits  <- (2 * hw - 0.2) / (0.62 * node_size * units_per_mm)
  boxes <- data.frame(panel = panel, nodes, active = TRUE, text = nodes$label,
                      tsize = node_size * pmin(1, fits / nchar(nodes$label)))
  boxes$fill <- .flux_node_fill[boxes$group]
  boxes$lty  <- "solid"; boxes$tcol <- "black"
  labs <- data.frame(panel = character(0), label = character(0), col = character(0),
                     x = numeric(0), y = numeric(0))
  list(paths = paths, labs = labs, boxes = boxes, stub_txt = do.call(rbind, stub_txt), lim = lim)
}

# save_flux_network_deltas(): write plot_flux_network_deltas() to a PNG.
# `width` is the WHOLE figure width in inches (default 6.5 = page width); the
# height follows from the layout (about 2 in per panel when stacked, so four
# panels fit a portrait page).
save_flux_network_deltas <- function(nets, file, ncol = 1, width = 6.5, dpi = 300,
                                     hw = 1.45, hh = 0.5, stub_len = 1.1, y_scale = 0.8, ...) {
  p <- plot_flux_network_deltas(nets, ncol = ncol, width = width,
                                hw = hw, hh = hh, stub_len = stub_len, y_scale = y_scale, ...)
  lim  <- .flux_limits(hw, hh, stub_len, drop_inputs = TRUE, y_scale = y_scale)
  pw   <- width / ncol
  ph   <- pw * 0.94 * diff(lim$y) / diff(lim$x)
  n_panels <- length(nets) + if (isFALSE(list(...)$general)) 0 else 1
  nrow <- ceiling(n_panels / ncol)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file, p, width = width, height = 0.45 + (ph + 0.1) * nrow,
                  dpi = dpi, bg = "white", limitsize = FALSE)
  invisible(p)
}

#------------------------------------------------------------------------#
# plot_flux_network_wiring() / save_flux_network_wiring() ----
#------------------------------------------------------------------------#
# Introductory figure: how the model is wired. One panel with every pool and
# every carbon flux of the model (no values), in the same layout and style as
# the flux-network figures, plus a DASHED line from each animal group to the
# flux its non-trophic effect acts on:
#   detritivores    -> litter fragmentation (Litter -> POC)
#   earthworms      -> aggregate breakdown (Aggregates -> POC and -> MAOC)
#   root herbivores -> herbaceous root exudation (Herb roots -> LMWC)
# Solid grey arrows: fluxes among soil and plant pools; orange: fluxes into
# and out of the animals (feeding, faeces, carcasses). Sized for page width
# (6.5 in), text ~6.5 pt. Needs no model output.
.nontrophic_links <- data.frame(
  animal = c("Detritivore", "Earthworm", "Earthworm", "RootHerb"),
  from   = c("Litter", "A", "A", "C_root_herb"),
  to     = c("P", "P", "M", "L"),
  at     = c(0.62, 0.45, 0.35, 0.20),     # where along the target flux the line ends
  curv   = c(0.18, -0.12, 0.15, 0.10),    # bend of the dashed line
  label  = c("fragmentation", "aggregate\nbreakdown", "", "exudation"),
  stringsAsFactors = FALSE)

plot_flux_network_wiring <- function(width = 6.5, label_size = 2.3, node_size = 2.2,
                                     hw = 1.45, hh = 0.5, stub_len = 1.1,
                                     title = NULL,
                                     subtitle = paste0("Solid arrows: carbon fluxes (orange: feeding, faeces and ",
                                                       "carcasses of the animals).\nDashed: non-trophic ",
                                                       "effects of the animals on soil processes.")) {
  nodes <- .nodes_at(1)
  lim   <- .flux_limits(hw, hh, stub_len)
  scale <- min(1, width / 13) * 1.35
  geo   <- .network_paths(hw, hh, 1)
  animals <- nodes$pool[nodes$group == "animal"]
  col_flux <- "#5a5a5a"; col_anim <- "#d9822b"; col_nontrophic <- "#a6501a"

  # carbon fluxes between pools
  paths <- do.call(rbind, lapply(seq_len(nrow(geo)), function(i) {
    p <- geo$path[[i]]
    data.frame(id = paste(geo$from[i], geo$to[i]), x = p$x, y = p$y,
               col = if (geo$from[i] %in% animals || geo$to[i] %in% animals) col_anim else col_flux)
  }))

  # inputs and losses (stubs, words only)
  stubs <- list(); stub_txt <- list()
  for (j in seq_len(nrow(.flux_stubs))) {
    s  <- .flux_stubs[j, ]; k <- match(s$pool, nodes$pool)
    ex <- nodes$x[k] + s$dx * (hw + 0.12); ey <- nodes$y[k] + s$dy * (hh + 0.12)
    fx <- ex + s$dx * stub_len;            fy <- ey + s$dy * stub_len
    xs <- if (s$kind == "IN") c(fx, ex) else c(ex, fx)
    ys <- if (s$kind == "IN") c(fy, ey) else c(ey, fy)
    stubs[[j]] <- data.frame(id = paste("stub", j), x = xs, y = ys)
    stub_txt[[j]] <- data.frame(
      x = fx + s$dx * 0.15, y = fy + s$dy * 0.15,
      label = c(IN = "NPP", CO2 = "CO\u2082", LEACH = "Leached")[[s$kind]],
      hjust = if (s$dx > 0) 0 else if (s$dx < 0) 1 else 0.5,
      vjust = if (s$dy > 0) 0 else if (s$dy < 0) 1 else 0.5)
  }
  stubs <- do.call(rbind, stubs); stub_txt <- do.call(rbind, stub_txt)

  # dashed non-trophic links: animal box -> a point on the affected flux
  tm <- list(); tm_txt <- list()
  for (j in seq_len(nrow(.nontrophic_links))) {
    L  <- .nontrophic_links[j, ]
    g  <- geo$path[[which(geo$from == L$from & geo$to == L$to)]]
    m  <- max(1, round(L$at * length(g$x)))
    tx <- g$x[m]; ty <- g$y[m]
    k  <- match(L$animal, nodes$pool); x0 <- nodes$x[k]; y0 <- nodes$y[k]
    dx <- tx - x0; dy <- ty - y0
    cx <- (x0 + tx) / 2 - L$curv * dy; cy <- (y0 + ty) / 2 + L$curv * dx
    t  <- seq(0, 1, length.out = 120)
    px <- (1 - t)^2 * x0 + 2 * (1 - t) * t * cx + t^2 * tx
    py <- (1 - t)^2 * y0 + 2 * (1 - t) * t * cy + t^2 * ty
    out <- !(abs(px - x0) <= hw + 0.08 & abs(py - y0) <= hh + 0.08)
    px <- px[out]; py <- py[out]
    tm[[j]] <- data.frame(id = paste("nontrophic", j), x = px, y = py)
    if (nzchar(L$label)) {
      h <- ceiling(length(px) * 0.5)
      tm_txt[[length(tm_txt) + 1]] <- data.frame(x = px[h], y = py[h], label = L$label)
    }
  }
  tm <- do.call(rbind, tm); tm_txt <- do.call(rbind, tm_txt)
  ends <- do.call(rbind, lapply(split(tm, tm$id), function(d) d[nrow(d), ]))

  boxes <- nodes
  boxes$fill <- .flux_node_fill[boxes$group]
  boxes$label[boxes$pool == "RootHerb"] <- "Root\nherbivores"   # fits the box

  ggplot2::ggplot() +
    ggplot2::geom_path(data = paths, ggplot2::aes(x, y, group = id, colour = col),
      linewidth = 0.55 * scale, lineend = "butt", linejoin = "mitre",
      arrow = grid::arrow(length = grid::unit(0.16 * scale, "cm"), type = "closed")) +
    ggplot2::geom_path(data = stubs, ggplot2::aes(x, y, group = id),
      colour = col_flux, linewidth = 0.55 * scale,
      arrow = grid::arrow(length = grid::unit(0.16 * scale, "cm"), type = "closed")) +
    ggplot2::geom_path(data = tm, ggplot2::aes(x, y, group = id), colour = col_nontrophic,
      linewidth = 0.6 * scale, linetype = "22") +
    ggplot2::geom_point(data = ends, ggplot2::aes(x, y), colour = col_nontrophic,
      fill = "white", shape = 21, size = 1.6 * scale, stroke = 0.7 * scale) +
    ggplot2::geom_rect(data = boxes,
      ggplot2::aes(xmin = x - hw, xmax = x + hw, ymin = y - hh, ymax = y + hh, fill = fill),
      colour = "grey35", linewidth = 0.35 * max(scale, 0.6)) +
    ggplot2::geom_text(data = boxes, ggplot2::aes(x, y, label = label),
      size = node_size, colour = "black") +
    ggplot2::geom_label(data = tm_txt, ggplot2::aes(x, y, label = label),
      size = label_size * 0.9, colour = col_nontrophic, fontface = "italic", fill = "white",
      label.size = 0, label.padding = grid::unit(0.05, "lines"), lineheight = 0.85) +
    ggplot2::geom_text(data = stub_txt,
      ggplot2::aes(x, y, label = label, hjust = hjust, vjust = vjust),
      size = label_size, fontface = "bold", colour = col_flux) +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::coord_fixed(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void(base_size = 12 * scale) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.subtitle = ggplot2::element_text(size = 11 * scale,
                                                         margin = ggplot2::margin(0, 0, 6 * scale, 0)),
                   plot.margin = ggplot2::margin(12 * scale, 12 * scale, 12 * scale, 12 * scale))
}

# save_flux_network_wiring(): write plot_flux_network_wiring() to a PNG;
# `width` in inches (default 6.5 = page width), height from the layout.
save_flux_network_wiring <- function(file, width = 6.5, dpi = 300,
                                     hw = 1.45, hh = 0.5, stub_len = 1.1, ...) {
  p   <- plot_flux_network_wiring(width = width, hw = hw, hh = hh, stub_len = stub_len, ...)
  lim <- .flux_limits(hw, hh, stub_len)
  ph  <- width * 0.94 * diff(lim$y) / diff(lim$x)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file, p, width = width, height = ph + 0.55, dpi = dpi, bg = "white")
  invisible(p)
}

#========================================================================#
# MASS BALANCE CHECK ----
#========================================================================#
# flux_mass_balance(): checks that a flux network is complete and balanced,
# separately for the soil without animals (baseline) and with them (animal):
#   per pool    inflow - outflow from the network edges. At equilibrium this
#               is ~0; if `pair` is given, the model's own d(pool)/dt at the
#               same state is also reported, and accounting_error = network
#               net - model d/dt shows a flux missing from the network (it is
#               ~0 whether or not the state is an equilibrium).
#   system      NPP inputs vs CO2 + leaching losses (+ the change in storage).
# All in g C m-2 yr-1. `tol` is relative to the pool's (or system's)
# throughput. Returns a data frame; warns for rows that fail.
flux_mass_balance <- function(net, pair = NULL, tol = 1e-4, per_year = 365, warn = TRUE) {
  e <- net$edges; pools <- net$stocks$pool
  model_dydt <- function(obj) {
    if (is.null(obj) || is.null(obj$init_state_spin)) return(NULL)
    p <- obj$parms; p$climate_forcing <- make_climate_forcing_equilibrium(p)
    d <- obj$wrapped_model(0, obj$init_state_spin, p)[[1]]
    per_year * d
  }
  arms <- list(baseline = if (!is.null(pair)) pair$baseline else NULL,
               animal   = if (!is.null(pair)) pair$treatment else NULL)
  out <- list()
  for (arm in names(arms)) {
    v <- e[[arm]]; dd <- model_dydt(arms[[arm]])
    rows <- lapply(pools, function(p) {
      inflow <- sum(v[e$to == p]); outflow <- sum(v[e$from == p])
      md <- if (!is.null(dd) && p %in% names(dd)) unname(dd[[p]]) else NA_real_
      data.frame(scenario = net$scenario, arm = arm, pool = p,
                 inflow = inflow, outflow = outflow, net = inflow - outflow,
                 model_dydt = md, accounting_error = inflow - outflow - md,
                 throughput = max(inflow, outflow))
    })
    sys_in  <- sum(v[e$from == "IN"])
    sys_out <- sum(v[e$to %in% c("CO2", "LEACH")])
    sys_md  <- if (!is.null(dd)) sum(dd[intersect(pools, names(dd))]) else NA_real_
    rows[[length(rows) + 1]] <- data.frame(
      scenario = net$scenario, arm = arm, pool = "SYSTEM (NPP in, CO2 + leaching out)",
      inflow = sys_in, outflow = sys_out, net = sys_in - sys_out,
      model_dydt = sys_md, accounting_error = sys_in - sys_out - sys_md,
      throughput = max(sys_in, sys_out))
    out[[arm]] <- do.call(rbind, rows)
  }
  b <- do.call(rbind, out); rownames(b) <- NULL
  lim <- tol * pmax(b$throughput, 1e-12)
  b$balanced <- abs(b$net) <= lim &
                (is.na(b$accounting_error) | abs(b$accounting_error) <= lim)
  if (warn && any(!b$balanced)) {
    bad <- b[!b$balanced, ]
    warning(sprintf("flux network %s: mass balance off for %s", net$scenario,
                    paste0(bad$arm, ":", bad$pool, " (net ", signif(bad$net, 3),
                           ", accounting error ", signif(bad$accounting_error, 3), ")",
                           collapse = "; ")), call. = FALSE)
  }
  b
}

#========================================================================#
# SUMMARY FIGURE OF THE CHANGE IN FLUXES (all scenarios) ----
#========================================================================#
# plot_flux_network_summary(): the simplified multi-scenario figure.
#   (a) model structure: every flux, no values; NPP box feeding the plant
#       litter / root / CWD pools; animal links in orange
#   key: arrow widths, arrow colours, the pool % colour scale, animal symbol
#   one panel per scenario, each showing the change (with - without animals):
#     numbers  ABSOLUTE change with sign: pools in g C m-2 (every pool box;
#              not the added animal), fluxes in g C m-2 yr-1 (on changes >=
#              sig_frac of the panel's largest, 2 significant digits)
#     arrows   coloured by direction: large change blue (larger) / red
#              (smaller), number in the same colour; small change grey; no
#              change (|change| < zero_tol) faint dashed
#     boxes    fill = % change of the stock on a red-grey-blue square-root
#              scale (clamped at +/- pct_clamp); the added animal in the
#              animal colour
#     widths   absolute change, one (sqrt) scale for ALL scenario panels
#     pools absent from the scenario are not drawn
#     NPP      box with the input arrows (inputs are fixed, so they show as no
#              change unless a scenario changes them)
# layout "portrait": one column (structure, key, scenarios), page height;
#        "landscape": structure + key on top, scenarios 2 x 2 below.
# Returns list(plot, width, height) in inches. Needs the patchwork package.
plot_flux_network_summary <- function(nets, layout = c("portrait", "landscape"),
                                      sig_frac = 0.10, zero_tol = 5e-4, pct_clamp = 50,
                                      titles = NULL) {
  layout <- match.arg(layout)
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("plot_flux_network_summary() needs the 'patchwork' package.")
  U <- list(minus = "\u2212", co2 = "CO\u2082", le = "\u2264", ge = "\u2265",
            units = "g C m\u207b\u00b2 yr\u207b\u00b9")
  red <- "#b2182b"; blue <- "#2166ac"; mid_col <- "#d9d9d9"; grey <- "grey60"; faint <- "grey80"
  animal_fill <- "#fbd5b5"; npp_fill <- "#d9ead3"

  # geometry: y_scale 0.75 / hh 0.55 is the most compact layout that
  # check_flux_layout() passes; landscape keeps the earlier, roomier one
  stub_len <- 1.0; hw <- 1.45
  ys      <- if (layout == "portrait") 0.75 else 0.8
  hh      <- if (layout == "portrait") 0.55 else 0.62
  panel_w <- if (layout == "portrait") 4.8 else 4.9          # inches
  nodes0  <- .nodes_at(ys)
  top_row <- max(nodes0$y)
  npp_y   <- top_row + 2 * hh + 0.9                           # NPP box centre
  npp_x   <- range(nodes0$x[nodes0$y == top_row]) + c(-hw, hw)
  lim     <- .flux_limits(hw, hh, stub_len, drop_inputs = TRUE, y_scale = ys)
  lim$y[2] <- npp_y + hh + 0.35
  upm     <- diff(lim$x) / (panel_w * 25.4 * 0.94)            # plot units per mm
  tscale  <- panel_w / 4.9
  lab_size <- 2.5 * max(tscale, 0.85)
  char_w  <- 0.66 * lab_size * upm; line_h <- 1.55 * lab_size * upm
  box_tsize <- min(2.4, (2 * hw - 0.25) / (0.6 * 11 * upm),  # 11 characters wide
                   (2 * hh - 0.08) / (2 * upm))               # two lines high
  geo <- .network_paths(hw, hh, ys); key_geo <- paste(geo$from, geo$to)
  # herb roots -> root herbivores: bent outwards so its number clears the arrow
  k_rh <- match("C_root_herb RootHerb", key_geo)
  if (!is.na(k_rh)) {
    a <- match(c("C_root_herb", "RootHerb"), nodes0$pool)
    geo$path[[k_rh]] <- .edge_path(nodes0$x[a[1]], nodes0$y[a[1]], nodes0$x[a[2]], nodes0$y[a[2]],
                                   -0.75, hw, hh)
  }
  ahead <- function(f = 1) grid::arrow(length = grid::unit(0.12 * f * max(tscale, 0.8), "cm"),
                                       type = "closed")
  title_theme <- ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 10 * max(tscale, 0.85),
                                       margin = ggplot2::margin(0, 0, 2, 0)),
    plot.margin = ggplot2::margin(3, 5, 3, 5))

  # box names (<= 11 characters per line)
  base_names <- c(RootHerb = "Root\nherbivores", Detritivore = "Detritivores")
  scen_names <- list(Woodlice = c(Detritivore = "Woodlice"),
                     Microarthropods = c(Detritivore = "Micro-\narthropods"),
                     HerbivorousNematodes = c(RootHerb = "Herbivorous\nnematodes"))
  box_label <- function(nodes, scenario = NULL) {
    nodes$label[match(names(base_names), nodes$pool)] <- base_names
    m <- if (is.null(scenario)) NULL else scen_names[[scenario]]
    for (p in names(m)) nodes$label[nodes$pool == p] <- m[[p]]
    nodes
  }
  # signed absolute change, 2 significant digits ("0" below 0.005)
  fmt_signed <- function(x) {
    vapply(x, function(v) {
      if (!is.finite(v) || abs(v) < 0.005) return("0")
      s <- formatC(signif(abs(v), 2), format = "fg", digits = 2, big.mark = ",")
      s <- sub("\\.$", "", trimws(s))
      paste0(if (v > 0) "+" else U$minus, s)
    }, "")
  }
  # % change of the no-animal value (new with animals = +Inf), and its colour
  # on ONE diverging scale for pools and fluxes: red (smaller) - light grey
  # (unchanged) - blue (larger), clamped at +/- pct_clamp. The middle is grey,
  # not white, so small changes stay visible as arrows on a white page. The
  # scale is square-root (pct_pos()), so changes of a few % are visibly tinted.
  pct_of  <- function(d, b) ifelse(abs(b) > 0, 100 * d / abs(b), ifelse(d > 0, Inf, -Inf))
  pct_pos <- function(p) sign(p) * sqrt(pmin(1, abs(p) / pct_clamp))    # -1 .. 1
  pal     <- grDevices::colorRampPalette(c(red, "#f4a582", mid_col, "#92c5de", blue))(201)
  pct_col <- function(p) pal[round(100 + 100 * pct_pos(p)) + 1]
  # NPP input arrows: from the NPP box straight down to each receiving pool
  npp_path <- function(pool, nodes) {
    k <- match(pool, nodes$pool)
    data.frame(x = nodes$x[k], y = c(npp_y - hh - 0.08, nodes$y[k] + hh + 0.1))
  }
  npp_box <- data.frame(xmin = npp_x[1], xmax = npp_x[2], ymin = npp_y - hh, ymax = npp_y + hh,
                        x = mean(npp_x), y = npp_y, label = "Net primary production (NPP)")

  gmax  <- max(vapply(nets, function(n) max(abs(n$edges$delta[n$edges$from != "IN"])), 1))
  lw_of <- function(v) 0.15 + 2.6 * max(tscale, 0.75) * sqrt(abs(v) / gmax)

  #----------------------------------------------------------------------#
  # one scenario panel
  #----------------------------------------------------------------------#
  # numbers = absolute change (pools g C m-2, fluxes g C m-2 yr-1), with sign;
  # colour = % change of the no-animal value, ONE scale for pools and fluxes
  # (pct_pal(); a flux that only exists with animals counts as >= +pct_clamp)
  scenario_panel <- function(net, title) {
    nodes <- box_label(nodes0, net$scenario)
    st <- net$stocks[match(nodes$pool, net$stocks$pool), ]
    keep <- st$baseline > 0 | st$animal > 0
    nodes <- nodes[keep, ]; st <- st[keep, ]
    e <- net$edges
    is_pool <- e$from %in% nodes$pool & e$to %in% nodes$pool
    pe <- e[is_pool & pmax(abs(e$baseline), abs(e$animal)) > 0, ]
    pe$g <- match(paste(pe$from, pe$to), key_geo)
    ins <- e[e$from == "IN" & e$to %in% nodes$pool & pmax(abs(e$baseline), abs(e$animal)) > 0, ]
    stubs <- .flux_stubs[.flux_stubs$kind != "IN" & .flux_stubs$pool %in% nodes$pool, ]
    sumk <- function(col) mapply(function(p, k) sum(e[[col]][e$from == p & e$to == k]),
                                 stubs$pool, stubs$kind)
    stubs$delta <- sumk("delta"); stubs$baseline <- sumk("baseline"); stubs$animal <- sumk("animal")
    stubs <- stubs[pmax(abs(stubs$baseline), abs(stubs$animal)) > 0, ]
    pmax_d <- max(abs(c(pe$delta, stubs$delta, ins$delta)))

    # arrows coloured by direction: large change (>= sig_frac of the panel's
    # largest) blue (larger) / red (smaller), with its number in the same
    # colour; small change grey; no change (|change| < zero_tol) faint dashed
    none <- function(v) abs(v) < zero_tol
    big  <- function(v) !none(v) & abs(v) >= sig_frac * pmax_d
    colf <- function(d, b = NULL) ifelse(none(d), faint, ifelse(!big(d), grey,
                                         ifelse(d > 0, blue, red)))
    lwc  <- function(d) ifelse(none(d), 0.2, lw_of(d))
    ltc  <- function(d) ifelse(none(d), "22", "solid")

    ord <- order(!none(pe$delta), abs(pe$delta))
    paths <- do.call(rbind, lapply(ord, function(i) {
      p <- geo$path[[pe$g[i]]]
      data.frame(id = paste("e", i), x = p$x, y = p$y, lw = lwc(pe$delta[i]),
                 col = colf(pe$delta[i], pe$baseline[i]), lt = ltc(pe$delta[i]))
    }))
    ipaths <- do.call(rbind, lapply(seq_len(nrow(ins)), function(i) {
      p <- npp_path(ins$to[i], nodes)
      data.frame(id = paste("in", i), x = p$x, y = p$y, lw = lwc(ins$delta[i]),
                 col = colf(ins$delta[i], ins$baseline[i]), lt = ltc(ins$delta[i]))
    }))
    paths <- rbind(ipaths, paths)

    # loss arrows: always named, number when large
    fixed <- matrix(numeric(0), ncol = 4); stxt <- list(); spath <- list()
    for (j in seq_len(nrow(stubs))) {
      s <- stubs[j, ]; k <- match(s$pool, nodes$pool)
      ex <- nodes$x[k] + s$dx * (hw + 0.12); ey <- nodes$y[k] + s$dy * (hh + 0.12)
      fx <- ex + s$dx * stub_len;            fy <- ey + s$dy * stub_len
      spath[[j]] <- data.frame(id = paste("s", j), x = c(ex, fx), y = c(ey, fy),
                               lw = lwc(s$delta), col = colf(s$delta, s$baseline), lt = ltc(s$delta))
      word <- c(CO2 = U$co2, LEACH = "Leached")[[s$kind]]
      txt  <- if (big(s$delta)) paste(word, fmt_signed(s$delta)) else word
      hj <- if (s$dx > 0) 0 else if (s$dx < 0) 1 else 0.5
      vj <- if (s$dy > 0) 0 else if (s$dy < 0) 1 else 0.5
      tx <- fx + s$dx * 0.15; ty <- fy + s$dy * 0.15
      stxt[[j]] <- data.frame(x = tx, y = ty, label = txt, hjust = hj, vjust = vj,
                              face = if (big(s$delta)) "bold" else "plain",
                              col = if (big(s$delta)) colf(s$delta) else "grey45")
      tw <- nchar(txt) * char_w
      fixed <- rbind(fixed, c(tx - hj * tw, tx + (1 - hj) * tw, ty - vj * line_h, ty + (1 - vj) * line_h))
    }
    paths <- rbind(paths, do.call(rbind, spath)); stxt <- do.call(rbind, stxt)

    # numbers on every large change (pool-to-pool and NPP inputs)
    lp <- c(lapply(which(big(pe$delta)), function(i) geo$path[[pe$g[i]]]),
            lapply(which(big(ins$delta)), function(i) npp_path(ins$to[i], nodes)))
    lv <- c(pe$delta[big(pe$delta)], ins$delta[big(ins$delta)])
    labs <- NULL
    if (length(lv)) {
      box_rects <- rbind(cbind(nodes$x - hw, nodes$x + hw, nodes$y - hh, nodes$y + hh),
                         c(npp_x, npp_y - hh, npp_y + hh))
      l <- data.frame(label = fmt_signed(lv), col = colf(lv))
      labs <- .place_labels(l, lp, box_rects, fixed, char_w, line_h)
    }

    # boxes: fill = % change, number = absolute change of the stock
    # (the added animal: animal colour, name only)
    pct <- ifelse(st$baseline > 0, 100 * st$delta / st$baseline, NA)
    nodes$fill <- ifelse(is.na(pct), animal_fill, pct_col(pct))
    nodes$text <- ifelse(is.na(pct), nodes$label, paste0(nodes$label, "\n", fmt_signed(st$delta)))
    nodes$tcol <- ifelse(!is.na(pct) & abs(pct_pos(pct)) > 0.75, "white", "black")

    ggplot2::ggplot() +
      ggplot2::geom_path(data = paths, ggplot2::aes(x, y, group = id, linewidth = lw,
                                                    colour = col, linetype = lt),
                         lineend = "butt", linejoin = "mitre", arrow = ahead()) +
      ggplot2::geom_rect(data = npp_box, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                         fill = npp_fill, colour = "grey40", linewidth = 0.25) +
      ggplot2::geom_text(data = npp_box, ggplot2::aes(x, y, label = label), size = box_tsize) +
      ggplot2::geom_rect(data = nodes, ggplot2::aes(xmin = x - hw, xmax = x + hw, ymin = y - hh,
                                                    ymax = y + hh, fill = fill),
                         colour = "grey40", linewidth = 0.25) +
      ggplot2::geom_text(data = nodes, ggplot2::aes(x, y, label = text, colour = tcol),
                         size = box_tsize, lineheight = 0.85) +
      { if (!is.null(labs)) ggplot2::geom_label(data = labs, ggplot2::aes(x, y, label = label, colour = col),
          size = lab_size, fill = "white", label.size = 0, fontface = "bold",
          label.padding = grid::unit(0.04, "lines")) } +
      ggplot2::geom_text(data = stxt, ggplot2::aes(x, y, label = label, hjust = hjust, vjust = vjust,
                                                   colour = col, fontface = face), size = lab_size) +
      ggplot2::scale_fill_identity() + ggplot2::scale_linewidth_identity() +
      ggplot2::scale_colour_identity() + ggplot2::scale_linetype_identity() +
      ggplot2::coord_fixed(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") +
      ggplot2::labs(title = title) + ggplot2::theme_void(base_size = 9) + title_theme
  }

  #----------------------------------------------------------------------#
  # (a) model structure
  #----------------------------------------------------------------------#
  Lg <- .flux_general_layers("(a) Model structure", panel_w, lab_size, box_tsize, hw, hh, stub_len, ys)
  Lg$boxes <- box_label(Lg$boxes)
  in_pools <- unique(.flux_stubs$pool[.flux_stubs$kind == "IN"])
  ipa <- do.call(rbind, lapply(in_pools, function(p)
    cbind(id = paste("in", p), npp_path(p, nodes0), col = "#5a5a5a")))
  pa <- ggplot2::ggplot() +
    ggplot2::geom_path(data = rbind(ipa, Lg$paths[, c("id", "x", "y", "col")]),
                       ggplot2::aes(x, y, group = id, colour = col), linewidth = 0.35,
                       arrow = ahead(0.92)) +
    ggplot2::geom_rect(data = npp_box, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       fill = npp_fill, colour = "grey40", linewidth = 0.25) +
    ggplot2::geom_text(data = npp_box, ggplot2::aes(x, y, label = label), size = box_tsize) +
    ggplot2::geom_rect(data = Lg$boxes, ggplot2::aes(xmin = x - hw, xmax = x + hw, ymin = y - hh,
                                                     ymax = y + hh, fill = fill),
                       colour = "grey40", linewidth = 0.25) +
    ggplot2::geom_text(data = Lg$boxes, ggplot2::aes(x, y, label = label), size = box_tsize,
                       lineheight = 0.85) +
    ggplot2::geom_text(data = Lg$stub_txt, ggplot2::aes(x, y, label = label, hjust = hjust, vjust = vjust),
                       size = lab_size, colour = "grey35") +
    ggplot2::scale_colour_identity() + ggplot2::scale_fill_identity() +
    ggplot2::coord_fixed(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") +
    ggplot2::labs(title = "(a) Model structure") + ggplot2::theme_void(base_size = 9) + title_theme

  #----------------------------------------------------------------------#
  # key
  #----------------------------------------------------------------------#
  wide <- layout == "portrait"
  ks <- if (wide) 0.78 else 0.95 * max(tscale, 0.8)
  kv <- c(10, 100, 400)
  head_txt <- function(x, y, lab) ggplot2::annotate("text", x = x, y = y, label = lab, hjust = 0,
                                                    size = 3 * ks, fontface = "bold")
  body_txt <- function(x, y, lab, col = "black") ggplot2::annotate("text", x = x, y = y, label = lab,
                                                                   hjust = 0, size = 2.8 * ks, colour = col)
  # block origins (heading position): widths, arrow colours, pool colours
  o_w <- c(0, 5.0)
  o_c <- if (wide) c(5.4, 5.0) else c(4.6, 5.0)
  o_f <- if (wide) c(14.1, 5.0) else c(0, 1.9)
  bw  <- if (wide) 6.4 else 4.2                      # colour bar width
  yy  <- o_w[2] - c(0.7, 1.4, 2.1, 2.8)
  key_w <- data.frame(id = rep(1:3, each = 2), x = o_w[1] + rep(c(0, 1.4), 3),
                      y = rep(yy[1:3], each = 2), lw = rep(lw_of(kv), each = 2))
  key_c <- data.frame(id = rep(1:4, each = 2), x = o_c[1] + rep(c(0, 1.4), 4),
                      y = rep(o_c[2] - c(0.7, 1.4, 2.1, 2.8), each = 2),
                      col = rep(c(blue, red, grey, faint), each = 2),
                      lt = rep(c("solid", "solid", "solid", "22"), each = 2),
                      lw = rep(c(1.1, 1.1, 0.6, 0.25), each = 2))
  fy <- o_f[2] - 0.75
  fill_df <- data.frame(t = seq(-1, 1, length.out = 101))          # bar in sqrt space
  fill_df$col <- pal[round(100 + 100 * fill_df$t) + 1]
  tick <- c(-pct_clamp, -pct_clamp * 0.2, -pct_clamp * 0.04, 0, pct_clamp * 0.04, pct_clamp * 0.2, pct_clamp)
  tick_lab <- c(paste0(U$le, U$minus, pct_clamp), paste0(U$minus, abs(tick[2:3])), "0",
                paste0("+", tick[5:6]), paste0(U$ge, "+", pct_clamp))
  ox <- function(v) o_f[1] + (pct_pos(v) + 1) / 2 * bw
  sx <- if (wide) o_f[1] else o_f[1] + bw + 0.6     # animal swatch
  sy <- if (wide) fy - 1.15 else fy
  pk <- ggplot2::ggplot() +
    head_txt(o_w[1], o_w[2], "Change in flux") +
    ggplot2::geom_path(data = key_w, ggplot2::aes(x, y, group = id, linewidth = lw), colour = "grey30",
                       lineend = "butt", arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "closed")) +
    body_txt(o_w[1] + 1.65, yy[1:3], paste(kv, U$units)) +
    ggplot2::geom_path(data = key_c, ggplot2::aes(x, y, group = id, colour = col, linetype = lt, linewidth = lw),
                       arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "closed")) +
    body_txt(o_c[1] + 1.65, o_c[2] - c(0.7, 1.4, 2.1, 2.8),
             c("larger with animals", "smaller with animals",
               paste0("small (<", 100 * sig_frac, "% of largest)"), "no change")) +
    head_txt(o_f[1], o_f[2], "Change in pool (% of no-animal stock)") +
    ggplot2::geom_tile(data = fill_df, ggplot2::aes(x = o_f[1] + (t + 1) / 2 * bw, y = fy, fill = col),
                       height = 0.45, width = bw / 100) +
    ggplot2::annotate("text", x = ox(tick), y = fy - 0.5, size = 2.6 * ks, label = tick_lab) +
    ggplot2::annotate("rect", xmin = sx, xmax = sx + 0.6, ymin = sy - 0.23, ymax = sy + 0.23,
                      fill = animal_fill, colour = "grey40", linewidth = 0.25) +
    body_txt(sx + 0.75, sy, "animal (absent without animals)") +
    ggplot2::annotate("text", x = if (wide) o_f[1] else 0, y = if (wide) sy - 1.0 else fy - 1.25,
                      hjust = 0, size = 2.6 * ks, colour = "grey25",
                      label = paste0("Numbers: change in g C m\u207b\u00b2 (pools) and ",
                                     if (wide) "\n" else "", U$units, " (fluxes)")) +
    ggplot2::scale_linewidth_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_colour_identity() + ggplot2::scale_linetype_identity() +
    ggplot2::coord_cartesian(xlim = c(0, if (wide) 21 else 10.5),
                             ylim = c(if (wide) 0.6 else -0.1, 5.3), clip = "off") +
    ggplot2::theme_void() + ggplot2::theme(plot.margin = ggplot2::margin(if (wide) 4 else 10, 4, 4, 10))

  #----------------------------------------------------------------------#
  # assemble
  #----------------------------------------------------------------------#
  sc <- names(nets)
  if (is.null(titles))
    titles <- paste0("(", letters[seq_along(sc) + 1], ") ",
                     vapply(sc, function(s) if (s %in% names(scenario_labels)) scenario_labels[[s]] else s, ""))
  ps <- Map(scenario_panel, nets, titles)
  ph <- panel_w * 0.94 * diff(lim$y) / diff(lim$x)
  if (layout == "portrait") {
    kh <- 1.1
    fig <- patchwork::wrap_plots(c(list(pa, pk), unname(ps)), ncol = 1,
                                 heights = c(ph, kh, rep(ph, length(ps))))
    fw <- panel_w + 0.15; fh <- (length(ps) + 1) * (ph + 0.22) + kh + 0.1
  } else {
    rows <- c(list(patchwork::wrap_plots(pa, pk, nrow = 1)),
              lapply(seq(1, length(ps), by = 2), function(i)
                patchwork::wrap_plots(c(unname(ps[i:min(i + 1, length(ps))]),
                                        if (i + 1 > length(ps)) list(patchwork::plot_spacer())),
                                      nrow = 1)))
    fig <- patchwork::wrap_plots(rows, ncol = 1)
    fw <- 2 * panel_w + 0.3; fh <- length(rows) * (ph + 0.32) + 0.1
  }
  list(plot = fig, width = fw, height = fh)
}

# save_flux_network_summary(): writes plot_flux_network_summary() to a PNG
save_flux_network_summary <- function(nets, file, layout = c("portrait", "landscape"),
                                      dpi = 300, ...) {
  layout <- match.arg(layout)
  if (!isTRUE(l10n_info()[["UTF-8"]]))     # subscripts, superscripts, minus signs
    for (loc in c("C.UTF-8", "en_US.UTF-8", "English_United States.utf8"))
      if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  f <- plot_flux_network_summary(nets, layout = layout, ...)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file, f$plot, width = f$width, height = f$height, dpi = dpi, bg = "white")
  invisible(f)
}
