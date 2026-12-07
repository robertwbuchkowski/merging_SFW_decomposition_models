#------------------------------------------------------------------------#
# Manuscript parameter tables ----
#------------------------------------------------------------------------#
# Clean tables of the scenario inputs (Data/scenario_parameters.csv,
# Data/state_variables_value.csv, Data/state_variable_include.csv) with values
# and sources, laid out to be copied from Excel into Word:
#   Table 1  scenario structure: plant groups, animal, animal biomass + source
#   Table 2  site conditions (Category Environment + Productivity)
#   Table 3  animal parameters (Category Animal + Effect), with the values
#            fitted by Scripts/1 (Results/fitted_animal_params.csv) where
#            the model uses a fitted value instead of the input value.
#   Table 4  intercept and slope ranges of the non-trophic effects across
#            reference biomasses (fitted by Scripts/1).
# Values are "value ± SD" when an SD is given, "value (min–max)" when only a
# range is given, else the value; 3 significant digits; very small or large
# numbers as "(a ± b) × 10ⁿ". Units are written with superscripts.
#
# Needs: R/setup.R (rename_scenarios, read_scenario_csv),
#        R/sensitivity_settings.R + R/sensitivity_helpers.R (pretty_param),
#        R/compare_functions.R (scenario_labels, order_scenarios).

.sup_map <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
              "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷",
              "8" = "⁸", "9" = "⁹", "-" = "⁻")
.sup <- function(x) paste(.sup_map[strsplit(as.character(x), "")[[1]]], collapse = "")

# tidy_units(): "m2 (g C)-1 day-1" -> "m² (g C)⁻¹ d⁻¹"
tidy_units <- function(u) {
  u <- ifelse(is.na(u), "", trimws(u))
  u <- sub("^Degrees C$", "°C", u)
  u <- sub("^Percent$", "%", u)
  u <- sub("^Proportion$", "proportion", u)
  u <- gsub("\\bday-1\\b", "d-1", u)
  u <- gsub("\\byear-1\\b", "yr-1", u)
  vapply(u, function(s) {
    m <- gregexpr("(?<=[A-Za-z)])-?[0-9]+", s, perl = TRUE)
    regmatches(s, m) <- list(vapply(regmatches(s, m)[[1]], .sup, ""))
    s
  }, "", USE.NAMES = FALSE)
}

# fmt_num(): 3 significant digits, no trailing zeros, thousands separator
.fmt <- function(x, digits = 3) {
  if (!is.finite(x)) return("")
  formatC(signif(x, digits), digits = digits, format = "fg", flag = "#",
          big.mark = ",") |> sub(pattern = "\\.$", replacement = "") |>
    sub(pattern = "(\\.[0-9]*?)0+$", replacement = "\\1") |>
    sub(pattern = "\\.$", replacement = "")
}

# fmt_value(): "v ± sd", "v (min–max)", "v"; scientific when |v| < 0.001 or >= 1e5
fmt_value <- function(v, sd = NA, min = NA, max = NA, digits = 3) {
  mapply(function(v, sd, mn, mx) {
    if (!is.finite(v)) return("")
    e <- if (v != 0 && (abs(v) < 1e-3 || abs(v) >= 1e5)) floor(log10(abs(v))) else 0
    sc <- function(z) {                        # true minus sign for negatives
      if (is.finite(z) && z < 0) paste0("\u2212", .fmt(-z / 10^e, digits)) else .fmt(z / 10^e, digits)
    }
    tail <- if (e != 0) paste0(" × 10", .sup(e)) else ""
    if (is.finite(sd) && sd > 0) {
      core <- paste0(sc(v), " ± ", sc(sd))
      if (e != 0) core <- paste0("(", core, ")")
    } else if (is.finite(mn) && is.finite(mx)) {
      core <- paste0(sc(v), " (", sc(mn), "–", sc(mx), ")")
    } else core <- sc(v)
    paste0(core, tail)
  }, v, sd, min, max, USE.NAMES = FALSE)
}

.num <- function(x) suppressWarnings(as.numeric(as.character(x)))
.clean_ref <- function(x) { x <- ifelse(is.na(x), "", trimws(x)); gsub("\\s+", " ", x) }

# manuscript_parameter_tables(): returns a list of data frames (one per table)
manuscript_parameter_tables <- function(dir = "Data",
                                        fitted_file = "Results/fitted_animal_params.csv",
                                        ranges_file = "Results/fitted_intercept_slope_ranges.csv",
                                        model = "millennial") {
  pr  <- read_scenario_csv(file.path(dir, "scenario_parameters.csv"))
  iv  <- read_scenario_csv(file.path(dir, "state_variables_value.csv"))
  inc <- read_scenario_csv(file.path(dir, "state_variable_include.csv"))
  pr$scenario  <- rename_scenarios(pr$Scenario)
  iv$scenario  <- rename_scenarios(iv$Scenario)
  inc$scenario <- rename_scenarios(inc$Scenario)
  scen <- unique(pr$scenario)
  lab  <- function(s) unname(scenario_labels[s])

  fitted <- if (!is.null(fitted_file) && file.exists(fitted_file)) {
    f <- utils::read.csv(fitted_file, stringsAsFactors = FALSE)
    if (exists("rename_scenarios", mode = "function")) f$scenario <- rename_scenarios(f$scenario)
    f[f$model == model, , drop = FALSE]
  } else NULL

  targets <- if (file.exists(file.path(dir, "effect_targets.csv"))) {
    tg <- utils::read.csv(file.path(dir, "effect_targets.csv"), stringsAsFactors = FALSE)
    tg$scenario <- rename_scenarios(tg$scenario)
    tg[tg$model == model, , drop = FALSE]
  } else NULL
  pool_words <- function(p) switch(p, A = "aggregate C", Litter = "litter C",
                                   P = "particulate organic C", M = "mineral-associated organic C",
                                   B = "microbial C", L = "low-molecular-weight C", p)

  #----------------------------------------------------------------------#
  # Table 1: scenario structure + animal biomass
  #----------------------------------------------------------------------#
  animal_of <- c(earthworm = "Earthworm", Detritivore = "Detritivore", RootHerb = "RootHerb")
  t1 <- do.call(rbind, lapply(scen, function(s) {
    on <- function(sv) any(inc$scenario == s & tolower(inc$StateVariable) == tolower(sv) &
                             .num(inc$Inclusion) == 1)
    a  <- names(animal_of)[vapply(names(animal_of), on, logical(1))]
    pool <- if (length(a)) animal_of[[a[1]]] else NA
    row <- iv[iv$scenario == s & iv$StateVariable %in% pool, , drop = FALSE]
    data.frame(
      Scenario = lab(s),
      `Plant groups` = paste(c(if (on("Tree")) "Trees", if (on("Herb")) "Herbs"), collapse = ", "),
      `Animal biomass (g C m⁻²)` = if (nrow(row)) fmt_value(.num(row$InitialEq[1])) else "",
      Source = if (nrow(row)) .clean_ref(row$Reference[1]) else "",
      check.names = FALSE, stringsAsFactors = FALSE)
  }))

  #----------------------------------------------------------------------#
  # Tables 2 and 3: long tables grouped by scenario
  #----------------------------------------------------------------------#
  long_table <- function(categories, add_fitted = FALSE) {
    do.call(rbind, lapply(scen, function(s) {
      d <- pr[pr$scenario == s & pr$Category %in% categories & is.finite(.num(pr$Value)), , drop = FALSE]
      out <- data.frame(
        param     = d$Parameter,
        Parameter = pretty_param(d$Parameter, s),
        Units     = tidy_units(d$Units),
        Value     = fmt_value(.num(d$Value), .num(d$SD), .num(d$Min), .num(d$Max)),
        Source    = .clean_ref(d$Reference),
        stringsAsFactors = FALSE)
      if (add_fitted && !is.null(fitted)) {
        fs <- fitted[fitted$scenario == s, , drop = FALSE]
        for (i in seq_len(nrow(fs))) {
          j <- match(fs$param[i], out$param)
          if (is.na(j)) {                       # e.g. adj_* feeding-rate multipliers
            out <- rbind(out, data.frame(
              param = fs$param[i],
              Parameter = pretty_param(fs$param[i], s),
              Units = "–", Value = fmt_value(fs$value[i]),
              Source = "Fitted so that the equilibrium animal biomass matches Table 1",
              stringsAsFactors = FALSE))
          } else {
            out$Value[j]  <- fmt_value(fs$value[i])
            tgt <- if (!is.null(targets))
              targets[targets$scenario == s & targets$param == fs$param[i], , drop = FALSE] else NULL
            out$Source[j] <- if (grepl("^fitted", out$Source[j], ignore.case = TRUE))
              out$Source[j]           # the reference already describes the fit
            else if (!is.null(tgt) && nrow(tgt))
              sprintf("Fitted to a %s%% change in %s at equilibrium. %s",
                      if (tgt$pct[1] < 0) paste0("\u2212", -tgt$pct[1]) else paste0("+", tgt$pct[1]),
                      pool_words(tgt$pool[1]), out$Source[j])
            else paste0("Fitted. ", out$Source[j])
          }
        }
      }
      out <- out[order(out$Parameter), , drop = FALSE]
      data.frame(Scenario = c(lab(s), rep("", nrow(out) - 1)), out[, -1],
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
  }
  t2 <- long_table(c("Environment", "Productivity"))
  t3 <- long_table(c("Animal", "Effect"), add_fitted = TRUE)
  rownames(t1) <- rownames(t2) <- rownames(t3) <- NULL

  tabs <- list(`Table 1 Scenarios`         = t1,
               `Table 2 Site conditions`   = t2,
               `Table 3 Animal parameters` = t3)

  #----------------------------------------------------------------------#
  # Table 4: intercept and slope ranges of the non-trophic effects
  # (fitted by Scripts/1), when available
  #----------------------------------------------------------------------#
  if (!is.null(ranges_file) && file.exists(ranges_file)) {
    r <- utils::read.csv(ranges_file, stringsAsFactors = FALSE)
    r <- r[order(match(r$scenario, scen), r$role), , drop = FALSE]
    pct <- function(x) paste0(round(100 * x), "%")
    t4 <- data.frame(
      Scenario  = ifelse(duplicated(r$scenario), "", lab(r$scenario)),
      Parameter = pretty_param(r$parameter, r$scenario),
      Role      = sub(" \\(.*", "", r$role),
      Default = fmt_value(r$default),
      Range     = paste0(fmt_value(r$lo), " to ", fmt_value(r$hi)),
      `Reference biomass` = paste0(pct(r$ref_frac_min), "\u2013", pct(r$ref_frac_max)),
      check.names = FALSE, stringsAsFactors = FALSE)
    # the default is the value at the model's reference biomass
    f0 <- if (!is.null(r$ref_frac_default)) r$ref_frac_default[1] else 0
    names(t4)[names(t4) == "Default"] <- paste0("Default (reference ", pct(f0), ")")
    tabs[["Table 4 Non-trophic ranges"]] <- t4
  }
  tabs
}

# write_manuscript_tables(): one CSV per table + one Excel workbook (one sheet
# per table, plain formatting that pastes cleanly into Word).
write_manuscript_tables <- function(tabs, out_dir = "Results/tables",
                                    xlsx = file.path(out_dir, "manuscript_parameter_tables.xlsx")) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # CSVs written as UTF-8 bytes whatever the session locale (the units and
  # values use superscripts, ±, × and en dashes)
  q <- function(x) { x <- enc2utf8(ifelse(is.na(x), "", as.character(x)))
                     paste0("\"", gsub("\"", "\"\"", x, fixed = TRUE), "\"") }
  for (nm in names(tabs)) {
    d   <- tabs[[nm]]
    txt <- c(paste(q(names(d)), collapse = ","),
             do.call(paste, c(lapply(d, q), sep = ",")))
    con <- file(file.path(out_dir, paste0(gsub("[^A-Za-z0-9]+", "_", nm), ".csv")), "wb")
    writeLines(txt, con, useBytes = TRUE)
    close(con)
  }
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    message("openxlsx not installed: CSVs written, no Excel workbook")
    return(invisible(out_dir))
  }
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", border = c("top", "bottom"),
                              fontName = "Times New Roman", fontSize = 10, wrapText = TRUE,
                              valign = "top")
  bs <- openxlsx::createStyle(fontName = "Times New Roman", fontSize = 10, wrapText = TRUE,
                              valign = "top")
  gs <- openxlsx::createStyle(border = "top", fontName = "Times New Roman", fontSize = 10,
                              wrapText = TRUE, valign = "top")
  ls <- openxlsx::createStyle(border = "bottom", fontName = "Times New Roman", fontSize = 10,
                              wrapText = TRUE, valign = "top")
  for (nm in names(tabs)) {
    d  <- tabs[[nm]]; sh <- substr(nm, 1, 31)
    openxlsx::addWorksheet(wb, sh, gridLines = FALSE)
    openxlsx::writeData(wb, sh, d, headerStyle = hs)
    nr <- nrow(d); nc <- ncol(d)
    openxlsx::addStyle(wb, sh, bs, rows = 2:(nr + 1), cols = 1:nc, gridExpand = TRUE)
    # a line above each new scenario group (long tables) and below the last row
    starts <- which(nzchar(d$Scenario))[-1]
    if (length(starts) && nr > length(unique(d$Scenario)))
      openxlsx::addStyle(wb, sh, gs, rows = starts + 1, cols = 1:nc, gridExpand = TRUE)
    openxlsx::addStyle(wb, sh, ls, rows = nr + 1, cols = 1:nc, gridExpand = TRUE)
    wid <- vapply(names(d), function(n) if (n == "Source") 60 else
      min(45, max(10, nchar(n), max(nchar(d[[n]]), 0) + 2)), numeric(1))
    openxlsx::setColWidths(wb, sh, cols = 1:nc, widths = wid)
  }
  openxlsx::saveWorkbook(wb, xlsx, overwrite = TRUE)
  invisible(xlsx)
}
