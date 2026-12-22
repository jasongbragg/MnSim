# runner/species_fit.R
#
# Helpers of the shared fit (runner/fit_species.R; docs/design_shared_fit.md; notes T70-T72). A
# species' fit set-up is the `fit` block of species/<sp>_validation.yaml: the simulator, the stages
# (fitted keys, statistics, seed) and the held-out checks. Sources nothing: needs the model code,
# runner/params_utils.R, runner/site_params.R, runner/survey_sites.R, scripts/targets.R,
# runner/fit_survey.R (fit_targets) and runner/fit_mortality.R (mort_derive) loaded.
#
# Simulators (FIT_SIMULATORS): 'survey', simulated site surveys with cached spin-ups (the Rhodo-
# species; notes T64), and 'pegg', the Pegg et al. (2025) plots (M. nodosa; runner/pegg_fit.R;
# design section 3, notes T73).

FIT_POOL            <- 10L
FIT_POOL_BASE       <- 30000000L   # fit draws
FIT_CHECK_POOL_BASE <- 40000000L   # fresh-seed checks: different stands

# The fit set-up of one stage: simulator, seed, fitted keys, statistics, demographic keys, checks.
fit_spec <- function(slug, stage, root = mnsim_root()) {
  f <- validation_config(slug, root = root)$fit
  if (is.null(f)) stop("species/", slug, "_validation.yaml has no fit block")
  st <- f$stages[[stage]]
  if (is.null(st) || is.null(st$seed) || is.null(st$keys) || is.null(st$stats))
    stop(sprintf("stage '%s' is not set (seed, keys, stats) in the fit block of species/%s_validation.yaml; stages: %s",
                 stage, slug, paste(names(f$stages), collapse = ", ")))
  list(slug = slug, stage = stage, simulator = f$simulator, seed = st$seed, keys = st$keys, stats = st$stats,
       check_seed = f$check_seed, demog_keys = f$demog_keys,
       checks = if (is.null(f$checks)) numeric(0) else unlist(f$checks))
}

# Observed values of the fit statistics (named, in the order of spec$stats). Errors on a statistic
# with no target.
fit_observed <- function(spec, root = mnsim_root()) {
  z <- switch(spec$simulator,
    survey = unlist(mort_derive(as.list(fit_targets(spec$slug, root = root)$z))),
    pegg   = pegg_targets(spec$slug, root = root),
    stop("unknown simulator ", spec$simulator))
  miss <- setdiff(spec$stats, names(z))
  if (length(miss)) stop("statistics without targets for ", spec$slug, ": ", paste(miss, collapse = ", "))
  z
}

# The species' config for a fit: priors cut to the fitted keys, in their order. 'variant' changes the
# params (identity by default; the old runner/fit_simple.R passes simple_variant()).
fit_config <- function(spec, root = mnsim_root(), variant = identity) {
  cfg <- species_config(spec$slug, root = root)
  for (ks in list(spec$keys, spec$demog_keys)) {
    miss <- setdiff(ks, cfg$priors$key)
    if (length(miss)) stop("keys without priors for ", spec$slug, ": ", paste(miss, collapse = ", "))
  }
  cfg$priors <- cfg$priors[match(spec$keys, cfg$priors$key), ]
  cfg$params <- variant(cfg$params)
  cfg
}

# The design passed to the run function: the survey design, or the Pegg plots (all plots for checks).
fit_design <- function(spec, root = mnsim_root(), check = FALSE)
  switch(spec$simulator,
    survey = observed_targets(spec$slug, root)$design,
    pegg   = pegg_design(spec, root, all_plots = check),
    stop("unknown simulator ", spec$simulator))

# The simulator's run function (signature of morris_survey_run()).
fit_run_fn <- function(spec)
  switch(spec$simulator, survey = survey_run, pegg = pegg_run, stop("unknown simulator ", spec$simulator))

# Hash of the fixed parameters (fitted keys removed), for the cache directory.
fit_hash <- function(base, keys) {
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
fit_site_params <- function(ps, sites_table, cell_rust, spin_seed, site_seed) {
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
                                   master_seed, cache_dir, pool_base = FIT_POOL_BASE, pool = FIT_POOL,
                                   seed_step = 2e5, N0_site = 100L, N0_population = 30L, spinup_years = 100L, baseline = 0.32,
                                   min_age = SURVEY$min_age) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  resurvey <- if (slug == "r_rubescens") SURVEY$year_resurvey else NULL
  j <- (master_seed %/% seed_step) %% pool; sm <- pool_base + j * 1e6   # draw i -> set i mod pool
  ps <- scale_stand(base, N0_site)
  sites <- lapply(seq_len(n_sites), function(k) {
    p <- fit_site_params(ps, sites_table, cell_rust, sm + k, master_seed + k)
    cf <- file.path(cache_dir, sprintf("p%d_site%03d.rds", pool_base + j, k))
    simulate_survey_site(p, master_seed + k, resurvey = resurvey, min_age = min_age, baseline = baseline,
                         spinup_years = spinup_years,
                         stand_fn = function(p, seed, ends, sy) run_survey_stand_cached(p, seed, ends, sy, sm + k, cf))
  })
  pops <- NULL
  if (n_populations > 0L) {
    pp <- scale_stand(base, N0_population)
    pops <- do.call(rbind, lapply(seq_len(n_populations), function(k) {
      p <- fit_site_params(pp, sites_table, cell_rust, sm + 100000L + k, master_seed + 100000L + k)
      cf <- file.path(cache_dir, sprintf("p%d_pop%03d.rds", pool_base + j, k))
      simulate_status_population(p, master_seed + 100000L + k, spinup_years = spinup_years, min_age = min_age,
                                 stand_fn = function(p, seed, ends, sy) run_survey_stand_cached(p, seed, ends, sy, sm + 100000L + k, cf))
    }))
  }
  list(sites = lapply(sites, `[[`, "stems"), populations = pops,
       site_fruit = vapply(sites, `[[`, numeric(1), "fruit"))
}

# Simulator 'survey': one survey at parameter values 'vec' (signature of morris_survey_run()).
# survey_args carries cache_dir and pool_base; with olney = TRUE (checks) R. rubescens adds the Olney
# stand mortality.
survey_run <- function(slug, base, vec, sites_table, design, master_seed, survey_args = list()) {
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

fit_sites_table <- function(cfg) {
  tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))
  attr(tab, "rust_mode") <- if (is.null(cfg$rust_anchor$mode)) "sdm" else cfg$rust_anchor$mode
  tab
}

