# runner/simple_model.R
#
# The average-decline model and its fit helpers (docs/design_average_decline_model.md; notes T64),
# used by runner/fit_simple.R and runner/range_simple.R. Sources nothing: needs the model code,
# runner/params_utils.R, runner/site_params.R, runner/survey_sites.R, scripts/targets.R and
# runner/fit_mortality.R (mort_derive) loaded. See runner/fit_simple.R for the spin-up cache.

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

# Hash of the fixed parameters (fitted keys removed), for the cache directory.
simple_hash <- function(base, keys) {
  b <- base
  for (k in keys) b <- .set_nested(b, strsplit(k, "__", fixed = TRUE)[[1]], NULL)
  substr(digest::digest(b), 1, 10)
}

# A stand from a cached spin-up (end of 2009) and post-rust segments seeded from 'seed'.
run_survey_stand_cached <- function(p, seed, ends, spinup_years, spin_seed, cache_file) {
  set.seed(seed)
  seeds <- sample.int(99999L, length(ends))
  p$rust_start_year <- SURVEY_YEAR_RUST
  if (file.exists(cache_file)) {
    pre <- readRDS(cache_file)
  } else {
    set.seed(spin_seed)
    q <- p; q$seed <- sample.int(99999L, 1L); q$n_years <- spinup_years
    r <- run_simulation(q, year0 = SURVEY_YEAR_RUST - spinup_years)
    pre <- r[intersect(SURVEY_STATE, names(r))]
    tmp <- paste0(cache_file, ".", Sys.getpid(), ".tmp")
    saveRDS(pre, tmp); file.rename(tmp, cache_file)
  }
  out <- list(pre = pre); s <- pre; from <- SURVEY_YEAR_RUST; census <- list()
  for (j in seq_along(ends)) {
    q <- p; q$seed <- seeds[j]; q$n_years <- ends[j] - from + 1L
    r <- run_simulation(q, init_state = s, year0 = from)
    s <- r[intersect(SURVEY_STATE, names(r))]
    out[[as.character(ends[j])]] <- s
    census[[j]] <- r$census
    from <- ends[j] + 1L
  }
  out$census <- do.call(rbind, census)
  out
}

# One site's parameters: the cell from the spin-up seed, the site effects from the draw's seed.
simple_site_params <- function(ps, sites_table, cell_rust, spin_seed, site_seed) {
  set.seed(spin_seed)
  k <- sample.int(nrow(sites_table), 1L, prob = sites_table$weight_n_raw)
  p <- build_site_params(ps, sites_table[k, ])
  if (!cell_rust) { p$annual_env_alpha <- ps$annual_env_alpha; p$annual_env_beta <- ps$annual_env_beta }
  set.seed(site_seed)
  p <- apply_rust_site_effect(p, draw_rust_site_effect(p))
  p <- apply_lag_site_effect(p, draw_lag_site_effect(p))
  p$fire_years <- integer(0)
  attr(p, "cell_id") <- sites_table$cell_id[k]
  p
}

# As simulate_survey() (runner/survey_sites.R), with cached spin-ups.
simulate_survey_cached <- function(slug, base, sites_table, n_sites, n_populations = 0L, cell_rust = TRUE,
                                   master_seed, cache_dir, pool_base = SIMPLE_POOL_BASE, pool = SIMPLE_POOL,
                                   seed_step = 2e5, N0_site = 100L, N0_population = 30L, spinup_years = 100L, baseline = 0.32,
                                   min_age = SURVEY$min_age) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  resurvey <- if (slug == "r_rubescens") SURVEY$year_resurvey else NULL
  j <- (master_seed %/% seed_step) %% pool; sm <- pool_base + j * 1e6   # draw i -> set i mod pool
  ps <- scale_stand(base, N0_site)
  sites <- lapply(seq_len(n_sites), function(k) {
    p <- simple_site_params(ps, sites_table, cell_rust, sm + k, master_seed + k)
    cf <- file.path(cache_dir, sprintf("p%d_site%03d.rds", pool_base + j, k))
    simulate_survey_site(p, master_seed + k, resurvey = resurvey, min_age = min_age, baseline = baseline,
                         spinup_years = spinup_years,
                         stand_fn = function(p, seed, ends, sy) run_survey_stand_cached(p, seed, ends, sy, sm + k, cf))
  })
  pops <- NULL
  if (n_populations > 0L) {
    pp <- scale_stand(base, N0_population)
    pops <- do.call(rbind, lapply(seq_len(n_populations), function(k) {
      p <- simple_site_params(pp, sites_table, cell_rust, sm + 100000L + k, master_seed + 100000L + k)
      cf <- file.path(cache_dir, sprintf("p%d_pop%03d.rds", pool_base + j, k))
      simulate_status_population(p, master_seed + 100000L + k, spinup_years = spinup_years, min_age = min_age,
                                 stand_fn = function(p, seed, ends, sy) run_survey_stand_cached(p, seed, ends, sy, sm + 100000L + k, cf))
    }))
  }
  list(sites = lapply(sites, `[[`, "stems"), populations = pops,
       site_fruit = vapply(sites, `[[`, numeric(1), "fruit"))
}

# One survey at parameter values 'vec' (signature of morris_survey_run()). survey_args carries
# cache_dir and pool_base; with olney = TRUE (checks) R. rubescens adds the Olney stand mortality.
simple_run <- function(slug, base, vec, sites_table, design, master_seed, survey_args = list()) {
  p <- vec_to_params(base, vec)
  sv <- do.call(simulate_survey_cached, c(list(slug = slug, base = p, sites_table = sites_table,
                                               n_sites = design$n_sites,
                                               n_populations = if (is.null(design$n_populations)) 0L else design$n_populations,
                                               cell_rust = !identical(attr(sites_table, "rust_mode"), "constant"),
                                               master_seed = master_seed), survey_args[c("cache_dir", "pool_base")]))
  set.seed(master_seed)
  st <- survey_stats(slug, sv$sites, sv$populations, sv$site_fruit, design)
  if (isTRUE(survey_args$olney) && slug == "r_rubescens") {
    set.seed(master_seed + 555L)
    q <- build_site_params(p, sites_table[sites_table$cell_id == OLNEY_CELL, ])
    q <- apply_lag_site_effect(q, draw_lag_site_effect(q))
    q$fire_years <- integer(0); attr(q, "cell_id") <- OLNEY_CELL
    st <- c(st, olney_stand = mean(vapply(1:3, function(j)
      mean(simulate_survey_site(scale_stand(q, 100L), master_seed + 600L + j)$stems$dead_survey), 0)))
  }
  unlist(mort_derive(as.list(st)))
}

simple_sites_table <- function(cfg) {
  tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))
  attr(tab, "rust_mode") <- if (is.null(cfg$rust_anchor$mode)) "sdm" else cfg$rust_anchor$mode
  tab
}

