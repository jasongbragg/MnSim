# runner/simple_model.R
#
# The average-decline model and its fit helpers (docs/design_average_decline_model.md; notes T64),
# used by runner/fit_simple.R and runner/range_simple.R. Since notes T72 the fit code is in
# runner/species_fit.R and the set-up in species/<sp>_validation.yaml (fit block); the constants here
# are the same values, kept for the old runners and checked against the files
# (tests/testthat/test-species-fit.R). Sources nothing: needs runner/species_fit.R and what it needs.

SIMPLE_SEED      <- c(r_rubescens = 20261220L, r_psidioides = 20261221L)
SIMPLE_POOL      <- 10L
SIMPLE_POOL_BASE <- 30000000L           # fit draws
SIMPLE_CHECK_POOL_BASE <- 40000000L     # fresh-seed checks: different stands
SIMPLE_CHECK_SEED <- 20261222L

SIMPLE_KEYS <- list(A = c("rust_dose_response__age_floor", "rust_lag_half"),
                    B = c("rust_dose_response__age_floor", "rust_lag_half", "rust_lag_site_sd"))
# Demographic and clonal parameters held fixed in the fit (design note section 5), drawn on their
# priors in the demographic sensitivity of the projections (runner/range_simple.R demog; notes T67).
SIMPLE_DEMOG_KEYS <- c("weibull_lambda", "senescence_dose_response__max_effect",
                       "senescence_dose_response__half_sat", "juv_decline_dose_response__max_effect",
                       "R_max", "K_half", "age_first_flower_mean", "sucker_rate",
                       "rootstock_hazard_no_canopy")
# Means only (stage A; user 2026-12-19); stage B adds the share of sites with no deaths, the
# between-site pattern the site-varying lag is meant to give.
SIMPLE_STATS <- list(
  A = list(r_rubescens = c("S1_mean_dead", "cum_dead_2016"), r_psidioides = c("P1_mean_dead", "P2_share_extinct")),
  B = list(r_rubescens = c("S1_mean_dead", "cum_dead_2016", "S1_share_none"),
           r_psidioides = c("P1_mean_dead", "P2_share_extinct", "P1_share_none")))

# The average-decline settings on top of a species' params (T64). Everything else stays at the
# species file's values (demography, fire, clonal stage, fruit suppression). Since notes T68 the
# Rhodo- species files carry these settings themselves (stage A, adopted in T66), so this changes
# nothing there (tests/testthat/test-fit-simple.R); it is kept so the fit and range runners state
# the model they assume, whatever file they are given.
simple_variant <- function(p) {
  p$rust_hazard_mode <- "instant"
  p$damage_debt <- "none"
  p$rust_flower_driver <- "pressure"
  p$rust_flower_dose_response$max_effect <- 0      # flowering suppression off, as M. nodosa
  p$sparing_rate <- 0
  p$rust_site_sd <- 0
  p$damage_tolerance_site_sd <- 0
  p$damage_tolerance_year_sd <- 0
  p$rust_lag_mode <- "exposure_hill"
  p
}

simple_config <- function(slug, stage, root = normalizePath("..")) {
  cfg <- species_config(slug, root = root)
  keys <- SIMPLE_KEYS[[stage]]
  if (!all(keys %in% cfg$priors$key)) stop("priors missing: ", paste(setdiff(keys, cfg$priors$key), collapse = ", "))
  cfg$priors <- cfg$priors[match(keys, cfg$priors$key), ]
  cfg$params <- simple_variant(cfg$params)
  cfg
}

# Old names (runner/species_fit.R holds the code; design_shared_fit.md section 5).
simple_hash        <- function(...) fit_hash(...)
simple_site_params <- function(...) fit_site_params(...)
simple_run         <- function(...) survey_run(...)
simple_sites_table <- function(...) fit_sites_table(...)
