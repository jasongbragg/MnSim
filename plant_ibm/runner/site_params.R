# runner/site_params.R
#
# Shared helpers for site-specific runs: the per-cell table written by
# spatial/02_cross_reference_layers.R and how a cell's values override the
# base parameters. Used by the range-wide ensemble, the talk figures and the
# Pegg et al. validation (which runs at the rust anchor cell).
# The table is the default species' (config/run_defaults.yaml):
# spatial/data/<species>/site_params.csv.

source("R/species_config.R")
SITE_PARAMS_PATH <- file.path(load_species_spatial()$data_dir, "site_params.csv")

# Read the cell table; optionally drop cells lacking rust or fire values.
load_site_params <- function(path = SITE_PARAMS_PATH, drop_incomplete = TRUE) {
  s <- read.csv(path)
  if (drop_incomplete) {
    ok <- !is.na(s$annual_env_alpha) & !is.na(s$annual_env_beta) &
          !is.na(s$fire_prob_annual) & !is.na(s$fire_p_fimp)
    attr_n <- sum(!ok); attr_w <- sum(s$weight_n_raw[!ok]) / sum(s$weight_n_raw)
    s <- s[ok, ]
    attr(s, "n_dropped") <- attr_n; attr(s, "weight_dropped") <- attr_w
  }
  s
}

# The row of the rust anchor cell (flagged by 02 / 02c; nearest cell to the
# anchor coordinates as a fallback for older tables).
anchor_site_row <- function(sites, anchor = RUST_ANCHOR) {
  if ("rust_anchor_cell" %in% names(sites) && any(sites$rust_anchor_cell %in% TRUE))
    return(sites[which(sites$rust_anchor_cell %in% TRUE)[1], ])
  d2 <- (sites$lon_centre - anchor$lon)^2 + (sites$lat_centre - anchor$lat)^2
  sites[which.min(d2), ]
}

# Fire regimes a run can use (docs/methodological_notes.md D5):
#   "wild" (default)  wildfire only: the standard columns of the site table
#   "all"             all recorded fire (wildfire + planned burns): *_all columns
# 'fire_scale' multiplies the annual fire probability (e.g. 0.5 = wildfire
# suppression halving fire frequency; 1 = as recorded).
FIRE_REGIME_CHOICES <- c("wild", "all")

site_fire_values <- function(site_row, fire_regime = "wild") {
  fire_regime <- match.arg(fire_regime, FIRE_REGIME_CHOICES)
  sfx <- if (fire_regime == "wild") "" else paste0("_", fire_regime)
  cols <- paste0(c("fire_prob_annual", "fire_p_fimp", "sd_frac_burned"), sfx)
  miss <- setdiff(cols, names(site_row))
  if (length(miss))
    stop("site table has no ", paste(miss, collapse = ", "),
         ": rebuild it with spatial/02_cross_reference_layers.R (fire regime '", fire_regime, "')")
  list(prob = site_row[[cols[1]]], p_fimp = site_row[[cols[2]]], size_sd = site_row[[cols[3]]])
}

# Override base params with one cell's values.
# 'fire_change': a fire-change scenario (notes T15), list(year, rate = 1,
# size = 1, ramp = 0): from 'year' the fire probability is multiplied by
# 'rate' and the mean burnt fraction by 'size', over 'ramp' years. NULL = none.
build_site_params <- function(base_params, site_row, fire_regime = "wild", fire_scale = 1,
                              fire_change = NULL) {
  p <- base_params

  # Site-specific fire regime
  fv <- site_fire_values(site_row, fire_regime)
  stopifnot(is.numeric(fire_scale), length(fire_scale) == 1L, fire_scale >= 0)
  p$fire_prob_annual <- min(1, fv$prob * fire_scale)
  p$fire_p_fimp      <- fv$p_fimp
  # Between-fire sd of burnt fraction: the cell's own where it had >= 2
  # fire years, else the base value (range-wide median).
  if (!is.null(fv$size_sd) && !is.na(fv$size_sd))
    p$fire_size_sd   <- fv$size_sd
  p$fire_years       <- integer(0)   # must use fire_prob_annual for long runs
  if (!is.null(fire_change)) p <- set_fire_change(p, fire_change)

  # Site-specific rust pressure (SDM, normalised at the rust anchor cell)
  p$annual_env_alpha <- site_row$annual_env_alpha
  p$annual_env_beta  <- site_row$annual_env_beta
  # microclim_alpha/beta held constant (within-site individual variation,
  # assumed similar across all M. nodosa sites)

  # --- RESISTANCE HOOK -------------------------------------------------------
  # When site-level resistance data are available, add a resist_freq0 column
  # to the site table (spatial/data/<sp>/site_params.csv) and uncomment:
  # p$resist_freq0 <- c(site_row$resist_freq0)
  # For now: resist_freq0 from params.R (fully susceptible everywhere)
  # ---------------------------------------------------------------------------

  p
}

# Write a fire-change scenario into params (hashed into run IDs).
set_fire_change <- function(p, fc) {
  stopifnot(is.list(fc), is.numeric(fc$year), length(fc$year) == 1L,
            all(names(fc) %in% c("year", "rate", "size", "ramp")))
  get <- function(k, d) if (is.null(fc[[k]])) d else fc[[k]]
  v <- c(rate = get("rate", 1), size = get("size", 1), ramp = get("ramp", 0))
  stopifnot(all(is.finite(v)), all(v >= 0))
  p$fire_change_year <- as.double(fc$year)
  p$fire_change_rate <- as.double(v[["rate"]])
  p$fire_change_size <- as.double(v[["size"]])
  p$fire_change_ramp <- as.double(v[["ramp"]])
  p
}

# ---- Persistent site effect on rust pressure (notes C3, V6) -----------------
# Sites with the same modelled rust pressure differ a lot in post-fire
# mortality (Pegg et al. 2025: 0-56% across seven plots). Two sources of
# between-site variation are compared in Phase 2: year-to-year variation
# (the Beta concentration annual_env_alpha + annual_env_beta) and a persistent
# site effect -- a deviation z ~ Normal(0, rust_site_sd) in the logit of the
# site's mean annual pressure, fixed for the whole run. rust_site_sd = 0 (the
# params.R default) switches it off; then no random numbers are used, so runs
# and plans are unchanged.
draw_rust_site_effect <- function(p) {
  sd <- if (is.null(p$rust_site_sd)) 0 else p$rust_site_sd
  if (sd <= 0) return(0)
  stats::rnorm(1, 0, sd)
}

# Shift the site's mean annual pressure by z on the logit scale, keeping the
# Beta concentration (year-to-year variability) unchanged.
apply_rust_site_effect <- function(p, z) {
  if (is.null(z) || z == 0) { p$rust_site_z <- 0; return(p) }
  conc <- p$annual_env_alpha + p$annual_env_beta
  mu   <- stats::plogis(stats::qlogis(p$annual_env_alpha / conc) + z)
  p$annual_env_alpha <- mu * conc
  p$annual_env_beta  <- (1 - mu) * conc
  p$rust_site_z      <- z
  p
}

# ---- Persistent site effect on damage tolerance (notes T52) -----------------
# docs/design_site_tolerance.md. Sites differ in how lethal a given crown damage
# is (site stress, idealised): u ~ Normal(0, damage_tolerance_site_sd) shifts the
# logit of the damage-to-death curve's half-saturation point, fixed for the run
# and shared by the site's plants. u > 0: more tolerant. Drawn after the rust
# site effect; with sd 0 (the default) no random number is used and nothing
# changes. Damage mode only.
draw_damage_tolerance_effect <- function(p) {
  sd <- if (is.null(p$damage_tolerance_site_sd)) 0 else p$damage_tolerance_site_sd
  if (sd <= 0) return(0)
  if (!identical(p$rust_hazard_mode, "damage"))
    stop("damage_tolerance_site_sd > 0 needs rust_hazard_mode: damage")
  stats::rnorm(1, 0, sd)
}

# With the damage debt on (damage_debt accumulate), the same draw shifts the debt's
# tolerance instead, and the level curve is untouched (design_damage_debt.md
# section 10; notes T58): the site sets how much damage a plant there can sustain.
apply_damage_tolerance_effect <- function(p, u) {
  if (is.null(u) || u == 0) return(p)
  if (identical(p$damage_debt, "accumulate")) {
    p$damage_tolerance <- stats::plogis(stats::qlogis(p$damage_tolerance) + u)
  } else {
    h <- p$damage_mortality_dose_response$half_sat
    p$damage_mortality_dose_response$half_sat <- stats::plogis(stats::qlogis(h) + u)
  }
  p$damage_tolerance_z <- u
  p
}

# Stressful years (design_site_tolerance.md 3.2; notes T53): one shift per model
# year in 'years', v_t ~ N(0, damage_tolerance_year_sd), as a series named by
# year for nominate_deaths(). Draw it once per run and give the same series to
# every site of the run (shared regional weather). sd 0 or unset: no draw, NULL.
draw_damage_tolerance_years <- function(p, years) {
  sd <- if (is.null(p$damage_tolerance_year_sd)) 0 else p$damage_tolerance_year_sd
  if (sd <= 0) return(NULL)
  if (!identical(p$rust_hazard_mode, "damage"))
    stop("damage_tolerance_year_sd > 0 needs rust_hazard_mode: damage")
  if (identical(p$damage_debt, "accumulate"))       # stage 2 is defined on the level curve only (T58)
    stop("damage_tolerance_year_sd > 0 is not defined with damage_debt accumulate")
  stats::setNames(stats::rnorm(length(years), 0, sd), years)
}
apply_damage_tolerance_years <- function(p, series) {
  if (!is.null(series)) p$damage_tolerance_year_series <- series
  p
}

# ---- Episodic sparing (docs/design_episodic_sparing.md; notes T61) ----------
# A site's sparing state s in [0, 1]: each year a spell starts with probability
# sparing_rate (s jumps to 1), else s decays with the current spell's half-life,
# drawn per spell from a lognormal (median sparing_half_life, log-sd
# sparing_half_life_sd). The year's rust pressure is multiplied by
# 1 - (1 - sparing_floor) * s. Every site has the same rate, so no site is a
# lasting refuge. The process starts SPARING_BURNIN years before the first year
# so the state in that year is drawn from its stationary distribution.
# sparing_rate 0 or unset: no random numbers, NULL.
SPARING_BURNIN <- 20L
draw_sparing_series <- function(p, years) {
  f <- if (is.null(p$sparing_rate)) 0 else p$sparing_rate
  if (f <= 0) return(NULL)
  get <- function(k, d) if (is.null(p[[k]])) d else p[[k]]
  floor <- get("sparing_floor", 0.1); hl <- get("sparing_half_life", 3); hsd <- get("sparing_half_life_sd", 0.5)
  n <- length(years) + SPARING_BURNIN
  onset <- stats::runif(n) < f
  hls   <- hl * exp(stats::rnorm(n, 0, hsd))       # one per year; used in the years a spell starts
  s <- numeric(n); cur <- 0; k <- Inf
  for (i in seq_len(n)) {
    if (onset[i]) { cur <- 1; k <- log(2) / hls[i] } else cur <- cur * exp(-k)
    s[i] <- cur
  }
  s <- s[(SPARING_BURNIN + 1L):n]
  stats::setNames(1 - (1 - floor) * s, years)
}
apply_sparing_series <- function(p, series) {
  if (!is.null(series)) p$rust_sparing_series <- series
  p
}

# Site-varying exposure lag (stage B; docs/design_average_decline_model.md section 3;
# notes T64): the site's E50 is rust_lag_half x exp(z), z ~ N(0, rust_lag_site_sd).
# No draw when the sd is 0 or absent, so other runs are unchanged.
draw_lag_site_effect <- function(p) {
  sd <- if (is.null(p$rust_lag_site_sd)) 0 else p$rust_lag_site_sd
  if (sd <= 0) return(NULL)
  stats::rnorm(1, 0, sd)
}
apply_lag_site_effect <- function(p, z) {
  if (is.null(z)) return(p)
  p$rust_lag_half <- p$rust_lag_half * exp(z)
  p$rust_lag_z <- z
  p
}

# ---- North-south gradient in rust pressure (rust_anchor mode sdm_gradient) --
# docs/design_rust_pressure_modes.md section 3.2; notes T18. Shifts the cell's
# mean annual pressure on the logit scale by
#   g x (lat_anchor - lat) / 10
# so g is the change in logit pressure per 10 degrees SOUTH of the anchor cell
# (g < 0: less rust to the south). The anchor cell's latitude keeps its mean
# exactly; the Beta concentration is kept. g = 0 returns p unchanged (and
# leaves rust_gradient out of the list, so run IDs equal those of mode sdm).
apply_rust_gradient <- function(p, g, lat, lat_anchor) {
  p$rust_gradient <- NULL
  if (is.null(g) || g == 0) return(p)
  stopifnot(is.numeric(g), length(g) == 1L, is.finite(g))
  conc <- p$annual_env_alpha + p$annual_env_beta
  mu   <- stats::plogis(stats::qlogis(p$annual_env_alpha / conc) + g * (lat_anchor - lat) / 10)
  p$annual_env_alpha <- mu * conc
  p$annual_env_beta  <- (1 - mu) * conc
  p$rust_gradient    <- as.double(g)
  p
}

# The gradient for one run: the runner's fixed value if given, else the run's
# draw (draw_params() puts an ensemble_draws value of rust_gradient in p), else
# none. Refused unless the species' rust mode is sdm_gradient.
run_rust_gradient <- function(p, fixed = NULL, mode = "sdm") {
  g <- if (!is.null(fixed)) fixed else p$rust_gradient
  if (!is.null(g) && g != 0 && !identical(mode, "sdm_gradient"))
    stop("rust_gradient needs the species' rust_anchor mode 'sdm_gradient' (mode is '", mode, "')")
  g
}

# Set the Beta concentration (year-to-year variability) keeping the mean.
set_rust_concentration <- function(p, conc) {
  mu <- p$annual_env_alpha / (p$annual_env_alpha + p$annual_env_beta)
  p$annual_env_alpha <- mu * conc
  p$annual_env_beta  <- (1 - mu) * conc
  p
}
