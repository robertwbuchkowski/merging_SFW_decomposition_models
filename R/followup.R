#------------------------------------------------------------------------#
# Seasonal follow-up runs: adding animals to a spun-up soil ----
#------------------------------------------------------------------------#
# Used by Scripts/3_followup_analysis.R.
#   followup_add_animals()        animals introduced into the no-animal limit cycle
#   followup_continue_baseline()  the same limit cycle continued without animals
#                                 (time-matched control)
#   save_followup() / load_followup()  Data/followup/millennial_<scenario>_<kind>.rds
#   plot_followup_add()           both runs of one scenario, every pool
#   plot_followup_with_eq()       change through time (added - control),
#                                 stacked by pool, next to the equilibrium
#                                 effect from Scripts/2

#------------------------------------------------------------------------#
# Runs ----
#------------------------------------------------------------------------#
# run_followup(): seasonal simulation of `n_years` from `start_state`, with
# the parameters and active pools of the setup object `target`.
run_followup <- function(start_state, target, n_years = 100, by = 5,
                         verbose = TRUE) {
  check_by(by)
  parms <- target$parms
  parms$climate_forcing <- make_climate_forcing(parms)
  y0    <- start_state[names(target$working_state)]
  if (any(is.na(y0)))
    stop("start_state is missing pools needed by the target setup: ",
         paste(names(target$working_state)[is.na(y0)], collapse = ", "))
  if (verbose) message(sprintf("follow-up: %d yr seasonal run on %d pools (%s)",
                               n_years, length(y0), target$model))
  deSolve::ode(y = y0, times = seq(0, 365 * n_years, by = by),
               func = target$model_fn, parms = parms)
}

# followup_add_animals(): start from a saved no-animal limit cycle and add the
# animals of the treatment setup. Plant and soil pools start from the limit
# cycle; animals start at seed_mod x their biomass in the treatment setup
# (or at `seed`).
followup_add_animals <- function(baseline_saved, treatment_setup,
                                 seed = NULL, seed_mod = 0.01, n_years = 100, by = 5,
                                 verbose = TRUE) {
  ws     <- treatment_setup$working_state
  shared <- intersect(names(ws), names(baseline_saved$state))
  ws[shared] <- baseline_saved$state[shared]
  animals <- intersect(c("Earthworm", "Detritivore", "RootHerb"), names(ws))
  if (is.null(seed)) seed <- treatment_setup$working_state[animals] * seed_mod
  for (a in animals) if (a %in% names(seed)) ws[a] <- seed[a]
  if (verbose) message("adding animals: ", paste(animals, collapse = ", "),
                       " (seed = ", paste(signif(ws[animals], 3), collapse = ", "), ")")
  list(start = ws,
       out = run_followup(ws, treatment_setup, n_years = n_years, by = by, verbose = verbose))
}

# followup_continue_baseline(): the saved no-animal limit cycle continued for
# the same time without animals: the control for followup_add_animals().
followup_continue_baseline <- function(baseline_saved, baseline_setup,
                                       n_years = 100, by = 5, verbose = TRUE) {
  ws     <- baseline_setup$working_state
  shared <- intersect(names(ws), names(baseline_saved$state))
  ws[shared] <- baseline_saved$state[shared]
  if (verbose) message("continuing baseline (no animals) for ", n_years, " yr")
  list(start = ws,
       out = run_followup(ws, baseline_setup, n_years = n_years, by = by, verbose = verbose))
}

#------------------------------------------------------------------------#
# save_followup() / load_followup() ----
#------------------------------------------------------------------------#
# kind is "add" or "continue_baseline"
save_followup <- function(scenario, kind, result, dir = "Data/followup") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  file <- file.path(dir, sprintf("%s_%s_%s.rds", model_name, scenario, kind))
  saveRDS(list(start = result$start, out = result$out, model = model_name,
               scenario = scenario, kind = kind, saved = Sys.time()), file)
  message("saved follow-up (", kind, ") -> ", file)
  invisible(file)
}

load_followup <- function(scenario, kind, dir = "Data/followup") {
  file <- file.path(dir, sprintf("%s_%s_%s.rds", model_name, scenario, kind))
  if (!file.exists(file)) stop("Follow-up file not found: ", file)
  readRDS(file)
}

# scenarios with both saved follow-up runs
followup_scenarios <- function(dir = "Data/followup") {
  fs <- list.files(dir, pattern = paste0("^", model_name, "_.*_add\\.rds$"))
  scenarios <- sub(paste0("^", model_name, "_(.*)_add\\.rds$"), "\\1", fs)
  scenarios[file.exists(file.path(dir,
              sprintf("%s_%s_continue_baseline.rds", model_name, scenarios)))]
}

#------------------------------------------------------------------------#
# plot_followup_add() ----
#------------------------------------------------------------------------#
# Every pool of the add-animals run and of its control, one panel per pool.
# by: keep only every `by` days (e.g. 365 for yearly points); NULL keeps all.
plot_followup_comparison <- function(control_out, treatment_out,
                                     control_label = "Continued baseline (no animals)",
                                     treatment_label = "Animals added",
                                     variable_cols = NULL, title = NULL, by = NULL) {
  prep <- function(ode_out, run_label) {
    df <- as.data.frame(ode_out)
    names(df)[1] <- "time"
    cols <- if (is.null(variable_cols)) setdiff(names(df), "time") else variable_cols
    cols <- setdiff(cols, "mass_balance_check")
    df %>%
      select(time, all_of(cols)) %>%
      pivot_longer(-time, names_to = "state", values_to = "value") %>%
      mutate(run = run_label)
  }

  df_long <- bind_rows(prep(control_out, control_label),
                       prep(treatment_out, treatment_label))
  if (!is.null(by)) df_long <- df_long %>% filter(time %in% seq(0, max(df_long$time), by = by))

  ggplot(df_long, aes(x = time, y = value, color = run)) +
    geom_line() +
    facet_wrap(~state, scales = "free_y") +
    labs(x = "Time", y = "State variable value", color = NULL,
         title = if (is.null(title)) "Follow-up: baseline continued vs. animals added" else title) +
    theme_minimal() +
    theme(legend.position = "top")
}

plot_followup_add <- function(scenario, dir = "Data/followup", by = NULL, ...) {
  control   <- load_followup(scenario, "continue_baseline", dir = dir)
  treatment <- load_followup(scenario, "add", dir = dir)
  plot_followup_comparison(control$out, treatment$out,
                           title = sprintf("%s / %s: baseline continued vs. animals added",
                                           model_name, pretty_scenario(scenario)), by = by, ...)
}

#------------------------------------------------------------------------#
# plot_followup_with_eq() ----
#------------------------------------------------------------------------#
# followup_change_long(): change (added - continued baseline) per pool through
# time for one scenario, every `by` days; animal pools are left out.
followup_change_long <- function(scenario, dir = "Data/followup", by = 365) {
  add  <- load_followup(scenario, "add", dir = dir)$out
  ctrl <- load_followup(scenario, "continue_baseline", dir = dir)$out
  a <- as.data.frame(add);  names(a)[1] <- "time"
  b <- as.data.frame(ctrl); names(b)[1] <- "time"

  drop <- c("time", "mass_balance_check", animal_pool_names)
  keep <- setdiff(intersect(names(a), names(b)), drop)
  tt   <- intersect(a$time, b$time)
  if (!is.null(by)) tt <- tt[tt %in% seq(0, max(tt), by = by)]
  a <- a[a$time %in% tt, , drop = FALSE]
  b <- b[b$time %in% tt, , drop = FALSE]

  ch <- a[, keep, drop = FALSE] - b[match(a$time, b$time), keep, drop = FALSE]
  data.frame(
    time     = rep(a$time, times = length(keep)),
    state    = rep(keep, each = nrow(a)),
    change   = as.vector(as.matrix(ch)),
    pretty   = rep(relabel_pools(keep), each = nrow(a)),
    scenario = scenario,
    stringsAsFactors = FALSE)
}

# read_eq_change(): the equilibrium effect per pool from Scripts/2
# (Results/animal_eq_effect.csv; columns name, difference, scenario, type).
#   eq_type  "total", "nontrophic" or "trophic"
read_eq_change <- function(eq_csv = "Results/animal_eq_effect.csv",
                           eq_type = "total") {
  if (!file.exists(eq_csv)) {
    warning("equilibrium effect file not found: ", eq_csv,
            " -- run Scripts/2_animal_equilibrium_effect.R. Equilibrium bar omitted.")
    return(NULL)
  }
  e <- utils::read.csv(eq_csv, stringsAsFactors = FALSE)
  e <- e[e$type == eq_type & !is.na(e$difference) &
         !(e$name %in% animal_pool_names), , drop = FALSE]
  data.frame(scenario = e$scenario,
             pretty   = relabel_pools(e$name),
             change   = e$difference,
             stringsAsFactors = FALSE)
}

# plot_followup_with_eq(): one panel per scenario. The change through time
# (added - control) stacked by pool, and to the right, past a dotted break,
# the equilibrium effect as a stacked bar with the same pool colours. Dashed
# white lines mark the net change through time and at equilibrium.
#   gap_frac, bar_frac  width of the break and of the bar, as fractions of
#                       the simulated time span
plot_followup_with_eq <- function(scenarios = NULL,
                                  dir = "Data/followup",
                                  by = 365,
                                  eq_csv = "Results/animal_eq_effect.csv",
                                  eq_type = "total",
                                  gap_frac = 0.06,
                                  bar_frac = 0.14) {
  if (is.null(scenarios)) scenarios <- followup_scenarios(dir)
  if (!length(scenarios)) stop("No scenarios with saved add + continue_baseline runs in ", dir)

  # change through time (stacked area)
  traj <- bind_rows(lapply(scenarios, function(s)
    followup_change_long(s, dir = dir, by = by))) %>%
    group_by(scenario, pretty, time) %>%
    summarise(change = sum(change, na.rm = TRUE), .groups = "drop") %>%
    mutate(years = time / 365)

  tmax <- max(traj$years)
  gap  <- gap_frac * tmax
  barw <- bar_frac * tmax
  x_bar_centre <- tmax + gap + barw / 2

  # equilibrium effect (stacked bar)
  eq <- read_eq_change(eq_csv, eq_type)
  if (!is.null(eq)) eq <- eq %>% filter(scenario %in% scenarios)

  lv <- pool_order
  lv <- lv[lv %in% unique(traj$pretty)]
  traj$group <- factor(traj$pretty, levels = lv)

  net_traj <- traj %>% group_by(scenario, years) %>%
    summarise(change = sum(change), .groups = "drop")
  net_eq <- if (!is.null(eq)) eq %>% group_by(scenario) %>%
    summarise(net = sum(change), .groups = "drop") else NULL

  p <- ggplot(traj, aes(years, change, fill = group)) +
    geom_area(stat = "identity", alpha = 0.9, colour = "white", linewidth = 0.1) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_line(data = net_traj, aes(years, change),
              inherit.aes = FALSE, linewidth = 0.6, linetype = "dashed", color = "white")

  if (!is.null(eq) && nrow(eq)) {
    eq$group <- factor(relabel_pools(eq$pretty), levels = lv)
    eq$xmin  <- x_bar_centre - barw / 2
    eq$xmax  <- x_bar_centre + barw / 2
    # stack positive and negative changes separately
    eq <- eq %>% group_by(scenario) %>%
      arrange(group, .by_group = TRUE) %>%
      mutate(pos = pmax(change, 0), neg = pmin(change, 0),
             ytop_pos = cumsum(pos), ybot_pos = ytop_pos - pos,
             ybot_neg = cumsum(neg), ytop_neg = ybot_neg - neg) %>%
      ungroup()

    p <- p +
      geom_rect(data = eq %>% filter(change > 0),
                aes(xmin = xmin, xmax = xmax, ymin = ybot_pos, ymax = ytop_pos, fill = group),
                inherit.aes = FALSE, colour = "white", linewidth = 0.1) +
      geom_rect(data = eq %>% filter(change < 0),
                aes(xmin = xmin, xmax = xmax, ymin = ytop_neg, ymax = ybot_neg, fill = group),
                inherit.aes = FALSE, colour = "white", linewidth = 0.1)

    if (!is.null(net_eq))
      p <- p +
        geom_segment(data = net_eq,
                     aes(x = tmax + gap, xend = x_bar_centre + barw / 2,
                         y = net, yend = net),
                     inherit.aes = FALSE, linetype = "dashed", linewidth = 0.5,
                     color = "white")

    p <- p +
      geom_vline(xintercept = tmax + gap / 2, linetype = "dotted",
                 colour = "grey60", linewidth = 0.3) +
      scale_x_continuous(
        breaks = c(pretty(c(0, tmax)), x_bar_centre),
        labels = c(as.character(pretty(c(0, tmax))), "eq"),
        expand = expansion(mult = c(0.01, 0.02)))
  }

  p + facet_wrap(vars(scenario = order_scenarios(scenario)), scales = "free_y", labeller = scenario_labeller) +
    scale_fill_viridis_d(drop = FALSE) +
    labs(x = "Years after animals added  (eq = equilibrium)",
         y = expression("Animal Effect (g C m"^-2*")"), fill = "Pool") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right")
}
