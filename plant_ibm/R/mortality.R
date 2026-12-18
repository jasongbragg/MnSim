# R/mortality.R
#
# Mortality is fully vectorised: every alive individual gets a single
# p_death computed in one pass, then one rbinom() draw nominates deaths.
# There is no per-individual for-loop.
#
# COMBINATION RULE
# ----------------
# All hazard components are combined via the proper probability-union
# formula rather than the additive approximation + clip:
#
#   p_death = 1 - (1-p_age) * (1-p_sen) * (1-p_jd) * (1-p_rust)
#
# This is the exact probability of "at least one of these independent
# causes kills this individual." It never exceeds 1 by construction.

#' Age-dependent hazard, Weibull form: (k/lambda) * (age/lambda)^(k-1)
weibull_hazard <- function(age, params) {
  k        <- params$weibull_k
  lambda   <- params$weibull_lambda
  age_safe <- pmax(age, 0.01)   # floor: avoids 0^(k-1) blowing up for k<1
  (k / lambda) * (age_safe / lambda) ^ (k - 1)
}

#' Annual probability of death from the Weibull background hazard, for a
#' plant in its age-th year (age already incremented this step): the hazard
#' integrated over [age - 1, age],
#'   p = 1 - exp(-(H(age) - H(age - 1))),  H(x) = (x / lambda)^k.
#' This is what the model applies each year; weibull_hazard() above is the
#' instantaneous rate, kept for diagnostics. For k = 1, p = 1 - exp(-1/lambda)
#' (e.g. 0.01653 for lambda = 60, vs the hazard 0.01667).
weibull_death_prob <- function(age, params) {
  k <- params$weibull_k; lambda <- params$weibull_lambda
  H <- function(x) (pmax(x, 0) / lambda) ^ k
  1 - exp(-(H(age) - H(age - 1)))
}

#' Declining Hill-function weight: 1 at x = 0, 0.5 at x = half_sat,
#' approaching 0 as x → ∞. Used for the juvenile-decline age-decay and
#' the fire kill/resprout split. Large hill values produce a sharper,
#' more gate-like transition. Setting half_sat = Inf returns 1 for all
#' finite x (effectively turns off any age-weighting).
hill_weight <- function(x, half_sat, hill) {
  x <- pmax(x, 0)
  1 / (1 + (x / half_sat) ^ hill)
}

#' Generic dose-response transform, mapping a non-negative pressure
#' value to a realised effect size. `cfg` needs: max_effect, form,
#' half_sat, hill. Forms: "linear", "power", "saturating", "sigmoid",
#' "threshold".
dose_response <- function(pressure, cfg) {
  pressure <- pmax(pressure, 0)
  max_eff  <- cfg$max_effect
  hs       <- cfg$half_sat
  hill     <- cfg$hill

  out <- switch(cfg$form,
    linear     = max_eff * pressure,
    power      = max_eff * pressure ^ hill,
    saturating = max_eff * pressure / (pressure + hs),
    sigmoid    = max_eff * pressure ^ hill / (pressure ^ hill + hs ^ hill),
    threshold  = ifelse(pressure >= hs, max_eff, 0),
    stop("Unknown dose_response form: '", cfg$form, "'. Must be one of: ",
         "linear, power, saturating, sigmoid, threshold.")
  )
  pmax(out, 0)
}

#' Returns the resprout-delay modifier rust imposes this year.
#' Returns delay_extra = 0 before rust_start_year (resistance locus is
#' then selectively neutral -- freely drifting).
#'
#' Note: the model itself no longer uses this function. Rust mortality is
#' computed in nominate_deaths() and the resprout delay in
#' rust_resprout_delay(), both through the disease triangle. Kept for the
#' diagnostic functions in diag_rust_pressure.R.
#' Extra resprout delay (years, Poisson mean) that rust adds for each
#' surviving plant, through the disease triangle:
#'   rust_pressure * (1 - resistance) * microsite * mean annual pressure
#' The site's MEAN annual pathogen pressure (alpha / (alpha + beta)) is used,
#' not the fire year's draw, because the delay spans several years. Zero
#' before rust arrives.
rust_resprout_delay <- function(pop, idx, params, t) {
  if (length(idx) == 0L || t < params$rust_start_year) return(numeric(length(idx)))
  mu  <- params$annual_env_alpha / (params$annual_env_alpha + params$annual_env_beta)
  if (!is.null(params$rust_ramp_years)) mu <- mu * rust_ramp_factor(params, t)   # notes T18
  if (!is.null(params$rust_protection)) mu <- mu * (1 - rust_protected_share(params, t))   # notes T20
  if (!is.null(params$rust_sparing_series)) mu <- mu * rust_sparing_multiplier(params, t)   # notes T61
  eff <- (1 - pop$resist_score[idx]) * pop$env_susceptibility[idx] * mu
  dose_response(params$rust_pressure * eff, params$rust_dose_response$delay)
}

rust_modifiers <- function(params, t) {
  if (t < params$rust_start_year) {
    return(list(delay_extra = 0))
  }
  list(
    delay_extra = dose_response(params$rust_pressure, params$rust_dose_response$delay)
  )
}

#' Juvenile-decline excess hazard: declining Hill in age, with height
#' scaled by canopy density (dose_response on N_canopy). Applies only to
#' true juveniles (age < AFR, !resprout) in nominate_deaths().
#'
#' hill_weight replaces the old exp(-age/tau) decay: same biological
#' intent (rapid early decline) but parameterised with half_sat and hill,
#' which subsumes the exponential as a special case (hill = 1 is similar
#' in shape, large hill recovers a near-gate). juv_decline_tau is removed.
juv_decline_hazard <- function(age, N_canopy, params) {
  height <- dose_response(N_canopy, params$juv_decline_dose_response)
  height * hill_weight(age, params$juv_decline_age_half_sat,
                        params$juv_decline_age_hill)
}

#' Senescence hazard: a RISING Hill function of age, replacing Weibull
#' (k > 1) as a more interpretable alternative. Reuses dose_response()'s
#' "sigmoid" form directly, with age as the pressure axis:
#'
#'   hazard(age) = max_effect * age^hill / (age^hill + half_sat^hill)
#'
#' hazard(0) = 0. hazard(half_sat) = max_effect / 2 EXACTLY -- half_sat
#' is the age at which senescence reaches half its eventual ceiling, a
#' single interpretable number (e.g. half_sat = 30 means "by age 30,
#' senescence-driven mortality is halfway to its max"). hazard -> max_effect
#' as age -> Inf, a hard asymptotic ceiling (unlike Weibull, which is
#' unbounded for any k > 1). hill controls steepness of the transition --
#' larger hill = senescence stays negligible for longer, then rises more
#' sharply around half_sat.
#'
#' max_effect = 0 by default: off unless explicitly parameterised, so
#' existing scenarios/tests (including matrix-equivalence, which builds
#' its survival schedule from weibull_hazard only) are unaffected.
#'
#' RECOMMENDED PAIRING: this is meant to REPLACE weibull_k > 1 senescence,
#' not stack with it. To switch a scenario over: set weibull_k = 1 (flat
#' background hazard only) and senescence_dose_response$max_effect > 0.
#' Both terms remain independently addressable in the union formula in
#' nominate_deaths() if you have a specific reason to want both shapes
#' active simultaneously, but that would double-count age-related
#' mortality for most use cases.
senescence_hazard <- function(age, params) {
  dose_response(age, params$senescence_dose_response)
}

#' Compute p_death for every alive individual and draw deaths.
#' Returns a vector of ROW INDICES (into pop) nominated to die this year.
#'
#' Components, combined via the probability-union formula:
#'   p_age  = Weibull background hazard (flat when weibull_k = 1)
#'   p_sen  = senescence hazard, rising Hill function of age (off by
#'            default; intended to REPLACE weibull_k > 1, not stack with it)
#'   p_jd   = juvenile-decline hazard (canopy-dependent height, Hill age-decay;
#'            juveniles only -- this is where population density feeds into
#'            mortality, via canopy_density() rather than a separate dd term)
#'   p_rust = rust hazard via disease triangle (continuous Hill age-decay
#'            with floor; resprout individuals get an additional state bonus)
#'
#' annual_env_t is the pathogen vertex of the disease triangle (one Beta
#' draw per year, shared by all individuals, passed in from simulate.R).
#' Default 0 → no rust effect (used by tests that call nominate_deaths()
#' directly without simulating an annual loop).
# ---- Accumulating rust damage (docs/design_accumulating_damage.md; notes T19)
# Optional: rust_hazard_mode "damage". Each living plant carries rust_damage D
# in [0, 1], the share of its crown lost to rust. Each year, before mortality:
#   D <- D * (1 - damage_recovery)
#   D <- D + (1 - D) * gain,  gain = dose_response(rust_pressure * eff_susc,
#                                                  damage_gain_dose_response)
# with eff_susc the disease triangle of the rust hazard. Deterministic: no
# random numbers. D adds a death risk dose_response(D, damage_mortality_dose_response)
# to the union in nominate_deaths(). Off (instant, the default) nothing here
# runs and pop has no rust_damage column.
RUST_HAZARD_MODES <- c("instant", "damage")
is_damage_mode <- function(params) identical(params$rust_hazard_mode, "damage")

# Exposure lag on rust death (docs/design_average_decline_model.md; notes T64).
# Mode exposure_hill: p_rust x L(E), L(E) = E^n / (E^n + E50^n), with E the years
# of exposure since rust arrived at the site, counting year t itself (E = 1 in the
# first rust year), shared by every plant there (a site clock: plants born after
# arrival meet the site's current factor). E depends only on t, so runs continued
# in segments (init_state) need no carried state. E50 = rust_lag_half (0 = no lag),
# n = rust_lag_hill. A runner may scale E50 per site (rust_lag_site_sd, stage B).
# Mode none (the default) changes nothing.
has_rust_lag <- function(params) identical(params$rust_lag_mode, "exposure_hill")
rust_lag_factor <- function(params, t) {
  E <- t - params$rust_start_year + 1
  if (E <= 0) return(0)
  e50 <- params$rust_lag_half
  if (is.null(e50) || e50 <= 0) return(1)
  n <- if (is.null(params$rust_lag_hill)) 4 else params$rust_lag_hill
  E^n / (E^n + e50^n)
}

# Damage debt (docs/design_damage_debt.md; notes T49, T58): damage mode with
# damage_debt "accumulate". Each living plant also carries rust_debt C, damage-years of
# crown damage above damage_tolerance: after D is updated, C <- max(0, C + D -
# tolerance), so damage below the tolerance pays the debt back at the same rate.
# Death risk min(1, C / damage_reserve) joins the union in nominate_deaths(). C
# stands for depleted reserves: kept through fire; new plants start at 0. With
# "none" (the default) nothing here runs and pop has no rust_debt column.
# The site tolerance effect (damage_tolerance_site_sd) shifts damage_tolerance when
# the debt is on (runner/site_params.R; design_damage_debt.md section 10).
has_damage_debt <- function(params) is_damage_mode(params) && identical(params$damage_debt, "accumulate")
rust_debt_hazard <- function(C, params) pmin(1, C / params$damage_reserve)

update_rust_damage <- function(pop, t, params, annual_env_t) {
  a <- which(pop$alive)
  if (!length(a)) return(pop)
  D <- pop$rust_damage[a] * (1 - params$damage_recovery)
  if (t >= params$rust_start_year && annual_env_t > 0) {
    eff  <- (1 - pop$resist_score[a]) * pop$env_susceptibility[a] * annual_env_t
    gain <- pmin(1, dose_response(params$rust_pressure * eff, params$damage_gain_dose_response))
    D    <- D + (1 - D) * gain
  }
  pop$rust_damage[a] <- pmin(1, pmax(0, D))
  if (has_damage_debt(params))                      # notes T49
    pop$rust_debt[a] <- pmax(0, pop$rust_debt[a] + pop$rust_damage[a] - params$damage_tolerance)
  pop
}

# Stage 2 of site tolerance (docs/design_site_tolerance.md section 3.2; notes
# T53): a yearly shift v_t in the logit of the damage-to-death half_sat (v_t < 0:
# a stressful year, when the same damage is more lethal). Read from
# params$damage_tolerance_year_series, named by model year and drawn by the
# runner so that sites in one run share their years. Absent (the default), or
# before rust: no shift.
damage_tolerance_year_shift <- function(params, t) {
  s <- params$damage_tolerance_year_series
  if (is.null(s) || is.null(t) || t < params$rust_start_year) return(0)
  v <- s[as.character(t)]
  if (length(v) != 1L || is.na(v)) stop("damage_tolerance_year_series has no value for year ", t)
  unname(v)
}

rust_damage_hazard <- function(D, params, t = NULL) {
  dr <- params$damage_mortality_dose_response
  v  <- damage_tolerance_year_shift(params, t)
  if (v != 0) dr$half_sat <- stats::plogis(stats::qlogis(dr$half_sat) + v)
  pmin(1, dose_response(D, dr))
}

nominate_deaths <- function(pop, t, params, annual_env_t = 0) {
  alive_idx <- which(pop$alive)
  n_alive   <- length(alive_idx)
  if (n_alive == 0) return(integer(0))

  N_canopy <- canopy_density(pop)

  age_i      <- pop$age[alive_idx]
  resprout_i <- pop$resprout[alive_idx]
  juv_i      <- (age_i < pop$age_first_flower[alive_idx]) & !resprout_i
  resist_i   <- pop$resist_score[alive_idx]
  env_susc_i <- pop$env_susceptibility[alive_idx]

  # --- Background Weibull hazard ------------------------------------------
  # With weibull_k = 1 (recommended pairing for senescence_hazard below),
  # this is a flat constant background, not a senescence term.
  p_age <- weibull_death_prob(age_i, params)

  # --- Senescence hazard: rising Hill function of age ----------------------
  # Off by default (max_effect = 0). See senescence_hazard() docstring --
  # intended to replace weibull_k > 1, not stack with it.
  p_sen <- senescence_hazard(age_i, params)

  # --- Juvenile-decline hazard (juveniles only) ---------------------------
  # Canopy density feeds into mortality here: high canopy → high juv_decline
  # peak, so population density affects mortality through canopy_density()
  # rather than a separate density-dependent term.
  p_jd <- numeric(n_alive)
  if (any(juv_i)) {
    p_jd[juv_i] <- juv_decline_hazard(age_i[juv_i], N_canopy, params)
  }

  # --- Rust hazard via disease triangle ------------------------------------
  # effective_susceptibility = host × environment × pathogen
  #   host        = (1 - resist_score)         genetic, heritable
  #   environment = env_susceptibility          microsite, fixed at birth
  #   pathogen    = annual_env_t               site-wide draw each year
  p_rust <- numeric(n_alive)
  if (t >= params$rust_start_year && annual_env_t > 0) {
    eff_susc <- (1 - resist_i) * env_susc_i * annual_env_t

    # Continuous Hill age-decay with floor, scaled by rust_pressure
    rust_age_decay <- hill_weight(age_i,
                                   params$rust_dose_response$age_half_sat,
                                   params$rust_dose_response$age_hill)
    peak <- params$rust_pressure * params$rust_dose_response$age_peak
    rust_age_h <- params$rust_dose_response$age_floor +
                  (peak - params$rust_dose_response$age_floor) * rust_age_decay

    # State-based resprout bonus (post-fire stressed tissue)
    rust_resprout_h <- ifelse(resprout_i,
      dose_response(params$rust_pressure, params$rust_dose_response$resprout), 0)

    p_rust <- eff_susc * (rust_age_h + rust_resprout_h)
    if (has_rust_lag(params)) p_rust <- p_rust * rust_lag_factor(params, t)   # notes T64
  }

  # --- Probability union ---------------------------------------------------
  p_death <- 1 - (1 - p_age) * (1 - p_sen) * (1 - p_jd) * (1 - p_rust)
  if (is_damage_mode(params))                       # notes T19
    p_death <- 1 - (1 - p_death) * (1 - rust_damage_hazard(pop$rust_damage[alive_idx], params, t))
  if (has_damage_debt(params))                      # notes T49, T58
    p_death <- 1 - (1 - p_death) * (1 - rust_debt_hazard(pop$rust_debt[alive_idx], params))
  p_death <- pmin(p_death, 1)   # defensive -- union formula should not need this

  dead_draw <- rbinom(n_alive, 1, p_death) == 1
  alive_idx[dead_draw]
}
