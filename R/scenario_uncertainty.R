#------------------------------------------------------------------------#
# Parameter uncertainty from Data/scenario_parameters.csv ----
#------------------------------------------------------------------------#
# Used in: Scripts/4, 5 and 6
# read_param_uncertainty() reads the per-scenario parameter values and their
# uncertainty (Value, SD, Min, Max, Category) and gives every row an SD:
#   SD reported (> 0)                         -> that SD               "SD"
#   otherwise                                 -> cv_fallback x |value|  "CV-default"
#     unless Min and Max are reported and imply less spread
#                                             -> (Max - Min) / 4        "CV-MinMax"
# lo / hi = value +/- 2 SD, cut to the reported Min / Max when present.
# Physical bounds (proportions in [0, 1], sign, pH, ...) are applied later by
# param_bounds() in R/sensitivity_helpers.R.
#
# Columns returned: scenario, parameter, units, category, value, sd (used),
# min, max, sd_reported, unc_source, cv, lo, hi.
read_param_uncertainty <- function(path = "Data/scenario_parameters.csv",
                                   cv_fallback = cv_default) {
  d <- utils::read.csv(path, colClasses = "character", na.strings = "",
                       check.names = FALSE, stringsAsFactors = FALSE,
                       fileEncoding = "UTF-8", strip.white = TRUE)
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  get <- function(nm) if (nm %in% names(d)) d[[nm]] else rep(NA, nrow(d))

  out <- data.frame(
    scenario  = rename_scenarios(d$Scenario),
    parameter = trimws(as.character(d$Parameter)),
    units     = as.character(get("Units")),
    category  = as.character(get("Category")),
    value     = num(d$Value),
    sd        = num(get("SD")),
    min       = num(get("Min")),
    max       = num(get("Max")),
    stringsAsFactors = FALSE)
  out <- out[nzchar(out$parameter) & !is.na(out$value), , drop = FALSE]

  out$sd_reported <- ifelse(is.finite(out$sd) & out$sd > 0, out$sd, NA_real_)
  has_mm <- is.finite(out$min) & is.finite(out$max) & (out$max > out$min)
  sd_cv  <- cv_fallback * abs(out$value)
  sd_mm  <- ifelse(has_mm, (out$max - out$min) / 4, NA_real_)
  use_mm <- is.na(out$sd_reported) & has_mm & sd_mm < sd_cv

  out$unc_source <- ifelse(!is.na(out$sd_reported), "SD",
                           ifelse(use_mm, "CV-MinMax", "CV-default"))
  out$sd <- ifelse(out$unc_source == "SD", out$sd_reported,
                   ifelse(use_mm, sd_mm, sd_cv))
  out$cv <- ifelse(out$value != 0, out$sd / abs(out$value), NA_real_)
  out$lo <- out$value - 2 * out$sd
  out$hi <- out$value + 2 * out$sd
  out$lo[has_mm] <- pmax(out$lo[has_mm], out$min[has_mm])
  out$hi[has_mm] <- pmin(out$hi[has_mm], out$max[has_mm])

  rownames(out) <- NULL
  out
}
