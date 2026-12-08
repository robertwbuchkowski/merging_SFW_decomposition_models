#------------------------------------------------------------------------#
# Equilibria and seasonal limit cycles ----
#------------------------------------------------------------------------#
#   spinup_equilibrium()     steady state under constant annual-mean forcing
#                            (rootSolve::runsteady). Used by every analysis
#                            except the seasonal runs of Scripts/3.
#   dynamic_spinup_newton()  the seasonal limit cycle (Newton shooting),
#                            started from the constant-forcing equilibrium
#   save_spinup() / load_spinup()  store a spun-up state in Data/spinup/
#   final_state(), check_by()      small helpers for deSolve output

#------------------------------------------------------------------------#
# runsteady_spinup() ----
#------------------------------------------------------------------------#
# runsteady_spinup(): integrate y forward to steady state under the forcing in
# `parms`. A solver failure or a non-finite result returns converged = FALSE
# and an NA state instead of an error, so callers (e.g. the bracket search of
# the animal fitting) can skip it.
runsteady_spinup <- function(y, model_fn, parms,
                             max_time = 1e7, stol = 1e-8, verbose = TRUE) {
  ss <- tryCatch(
    rootSolve::runsteady(y = y, time = c(0, max_time),
                         func = model_fn, parms = parms, stol = stol),
    error = function(e) { if (verbose) message("  runsteady error: ", conditionMessage(e)); NULL }
  )

  if (is.null(ss) || any(!is.finite(ss$y))) {
    return(list(final_state = setNames(rep(NA_real_, length(y)), names(y)),
                converged = FALSE, time_to_steady = NA_real_, max_deriv = Inf, raw = ss))
  }

  y_eq <- ss$y; names(y_eq) <- names(y)
  converged <- isTRUE(attr(ss, "steady"))
  t_steady  <- attr(ss, "time")
  d_end   <- tryCatch(model_fn(t_steady, y_eq, parms)[[1]], error = function(e) Inf)
  max_drv <- max(abs(d_end))

  if (verbose)
    cat(sprintf("  runsteady: %s | t = %.3g d | max|dy/dt| = %.2e\n",
                if (converged) "CONVERGED" else "NOT converged (raise max_time / relax stol)",
                t_steady, max_drv))

  list(final_state = y_eq, converged = converged,
       time_to_steady = t_steady, max_deriv = max_drv, raw = ss)
}

#------------------------------------------------------------------------#
# spinup_equilibrium() ----
#------------------------------------------------------------------------#
# spinup_equilibrium(): constant-forcing steady state of a setup object.
# Stores it in obj$init_state_spin (and solver details in obj$spin_info).
#   warm_start  starting values for the pools it shares with the object
#               (e.g. the no-animal equilibrium when solving the treatment)
spinup_equilibrium <- function(obj, warm_start = NULL,
                               max_time = 1e7, stol = 1e-8, verbose = TRUE) {
  y0 <- obj$working_state
  if (!is.null(warm_start)) {
    shared <- intersect(names(y0), names(warm_start))
    ok <- shared[is.finite(warm_start[shared])]          # never start from NA
    y0[ok] <- warm_start[ok]
    if (verbose && length(ok))
      cat(sprintf("  warm-started %d shared pool(s) from a previous equilibrium\n", length(ok)))
  }

  obj$parms$climate_forcing <- make_climate_forcing_equilibrium(obj$parms)
  res <- runsteady_spinup(y0, obj$model_fn, obj$parms,
                          max_time = max_time, stol = stol, verbose = verbose)
  obj$parms$climate_forcing <- make_climate_forcing(obj$parms)   # back to seasonal

  obj$init_state_spin <- res$final_state
  obj$spin_info <- list(method = "runsteady", converged = res$converged,
                        time_to_steady = res$time_to_steady, max_deriv = res$max_deriv)
  obj
}

#------------------------------------------------------------------------#
# Helpers for deSolve output ----
#------------------------------------------------------------------------#
# final_state(): last row of an ODE output as a named state vector (without
# the time and mass_balance_check columns)
final_state <- function(out) {
  df   <- as.data.frame(out)
  cols <- setdiff(names(df), c("time", "mass_balance_check"))
  v    <- as.numeric(df[nrow(df), cols])
  setNames(v, cols)
}

# check_by(): the output step of a seasonal run must divide the year
# (365 = 5 x 73: 1, 5, 73 or 365), or yearly outputs fall at drifting dates.
valid_by <- c(1, 5, 73, 365)
check_by <- function(by) {
  if (!isTRUE(365 %% by == 0))
    warning("by = ", by, " does not divide 365 (365 = 5 x 73), so yearly outputs ",
            "fall at drifting dates. Use one of: ", paste(valid_by, collapse = ", "), ".",
            call. = FALSE)
  invisible(by)
}

#------------------------------------------------------------------------#
# Seasonal limit cycle by Newton shooting ----
#------------------------------------------------------------------------#
# With seasonal forcing the model settles on a limit cycle with a period of
# 365 d. Forward integration approaches it only at the rate of the slowest
# mode (decades here), so the cycle is found directly instead:
#   Phi(y0)  the state after integrating one year from y0
#   solve G(y0) = Phi(y0) - y0 = 0 by Newton steps
#            y0 <- y0 - (M - I)^-1 G(y0),
#   with M = dPhi/dy0 (the monodromy matrix, by finite differences: one
#   one-year run per pool).
# A few one-year runs suffice. The cycle is stable when every eigenvalue of
# M has modulus < 1 (reported as monodromy_rho).

# .year_map(): integrate exactly one period from y0, return the end state
.year_map <- function(y0, parms, model_fn, period = 365, by = 5) {
  times <- sort(unique(c(seq(0, period, by = by), period)))
  out   <- deSolve::ode(y = y0, times = times, func = model_fn, parms = parms,
                        atol = 1e-9, rtol = 1e-9)
  fs <- final_state(out)
  fs[names(y0)]
}

# spinup_limit_cycle(): Newton shooting for the seasonal limit cycle.
#   y0          starting guess (e.g. the constant-forcing equilibrium)
#   tol         stop when max|Phi(y0) - y0| / max(|y0|, floor) < tol
#   max_newton  maximum Newton iterations
#   damping     the step is shrunk by this factor while it would increase the
#               residual or make a pool negative
# Returns the cycle's start state, the one-year trajectory, the residual, the
# monodromy spectral radius and whether it converged.
spinup_limit_cycle <- function(y0, parms, model_fn,
                               period = 365, by = 5,
                               tol = 1e-8, max_newton = 20,
                               fd_rel = 1e-6, floor = 1e-6,
                               damping = 0.5, verbose = TRUE) {
  parms$climate_forcing <- make_climate_forcing(parms)
  y  <- y0
  n  <- length(y)
  I  <- diag(n)

  resid_of <- function(v) .year_map(v, parms, model_fn, period, by) - v
  rel_norm <- function(g, v) max(abs(g) / pmax(abs(v), floor))

  G  <- resid_of(y)
  rho <- NA_real_
  for (it in seq_len(max_newton)) {
    rn <- rel_norm(G, y)
    if (verbose) cat(sprintf("  Newton %2d: max relative |Phi(y)-y| = %.3e\n", it, rn))
    if (is.finite(rn) && rn < tol) {
      if (verbose) cat("  Limit cycle found.\n")
      break
    }

    # monodromy matrix by forward differences
    Phi0 <- G + y
    M <- matrix(0, n, n)
    for (j in seq_len(n)) {
      h  <- fd_rel * max(abs(y[j]), floor)
      yj <- y; yj[j] <- yj[j] + h
      M[, j] <- (.year_map(yj, parms, model_fn, period, by) - Phi0) / h
    }
    rho <- tryCatch(max(Mod(eigen(M, only.values = TRUE)$values)), error = function(e) NA_real_)

    step <- tryCatch(solve(M - I, G), error = function(e) {
      solve(M - I + 1e-8 * I, G)                      # tiny ridge if singular
    })

    # damped line search: shrink the step until the residual drops and all
    # pools stay non-negative
    lam <- 1
    repeat {
      y_new <- y - lam * step
      if (all(is.finite(y_new)) && all(y_new > -floor)) {
        G_new <- resid_of(y_new)
        if (rel_norm(G_new, y_new) < rn || lam < 1e-3) break
      }
      lam <- lam * damping
      if (lam < 1e-6) break
    }
    y <- pmax(y_new, 0)
    G <- resid_of(y)
  }

  out <- deSolve::ode(y = y, times = sort(unique(c(seq(0, period, by = by), period))),
                      func = model_fn, parms = parms, atol = 1e-9, rtol = 1e-9)
  list(final_state = y, out = out,
       residual = rel_norm(G, y),
       monodromy_rho = rho,
       stable = is.finite(rho) && rho < 1 + 1e-6,
       converged = is.finite(rel_norm(G, y)) && rel_norm(G, y) < tol,
       iterations = it)
}

# dynamic_spinup_newton(): the seasonal limit cycle of a setup object,
# started from its constant-forcing equilibrium (obj$init_state_spin) when
# available, else from `from` or its initial state.
dynamic_spinup_newton <- function(obj, from = NULL, by = 5,
                                  tol = 1e-8, max_newton = 20, verbose = TRUE) {
  y0 <- if (!is.null(from)) {
    from[names(obj$working_state)]
  } else if (!is.null(obj$init_state_spin)) {
    obj$init_state_spin[names(obj$working_state)]
  } else {
    obj$working_state
  }
  if (any(is.na(y0))) stop("dynamic_spinup_newton(): start state missing pools of the setup.")

  res <- spinup_limit_cycle(y0, obj$parms, obj$model_fn,
                            by = by, tol = tol, max_newton = max_newton, verbose = verbose)
  if (verbose) {
    cat(sprintf("Newton limit-cycle: residual %.2e, monodromy rho = %.4f (%s), %d iters\n",
                res$residual, res$monodromy_rho,
                if (isTRUE(res$stable)) "stable" else "UNSTABLE / check", res$iterations))
  }
  list(out = res$out, final_state = res$final_state,
       converged = res$converged, stable = res$stable,
       monodromy_rho = res$monodromy_rho, residual = res$residual,
       iterations = res$iterations, method = "newton_shooting")
}

#------------------------------------------------------------------------#
# save_spinup() / load_spinup() ----
#------------------------------------------------------------------------#
# Store a spun-up state with what is needed to restart from it (scenario,
# arm, parameter list, active pools) as Data/spinup/millennial_<scenario>_<arm>.rds.
save_spinup <- function(obj, state, scenario, arm,
                        dir = "Data/spinup", tag = NULL) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  tag  <- if (is.null(tag)) sprintf("%s_%s_%s", obj$model, scenario, arm) else tag
  file <- file.path(dir, paste0(tag, ".rds"))
  saveRDS(list(state = state, model = obj$model, scenario = scenario, arm = arm,
               parms = obj$parms, active = names(obj$working_state),
               saved = Sys.time()), file)
  message("saved spun-up state -> ", file)
  invisible(file)
}

# load_spinup(): refuses a file whose pools the model does not have
load_spinup <- function(file) {
  x <- readRDS(file)
  stale <- setdiff(names(x$state), .POOLS_MILLENNIAL)
  if (length(stale))
    stop(file, " has pools the model does not have (", paste(stale, collapse = ", "),
         "). Rerun Scripts/3_followup_analysis.R with do_spinup <- TRUE.", call. = FALSE)
  x
}
