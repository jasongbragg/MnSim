# runner/survey_sites.R
#
# Simulated field surveys for the Phase 5 calibration
# (docs/design_calibration_targets.md, approved 2026-12-07; notes T36, T38).
# Builds the inputs of survey_stats() in scripts/targets.R from one parameter
# set: one small simulated stand per survey site, and for R. psidioides one per
# population of the 2018 status survey.
#
# DESIGN
#   - Each site or population is its own stand, with its own seed, simulated
#     from SURVEY_YEAR_RUST - spinup_years to before rust, then on through the
#     survey years. Rust starts in model year 2010 everywhere (assessment
#     year_rust, notes T4).
#   - Each site draws a cell from the species' site table (weighted by
#     records, as the range ensemble): the cell sets the fire regime, and in
#     mode sdm also the rust pressure (decision 2). In mode constant
#     (cell_rust = FALSE) the species' own pressure is kept. Then the
#     persistent site effect (rust_site_sd, notes T30).
#   - Every site and population has its own full spin-up in every draw: no
#     stand is shared between draws (user, 2026-12-08; notes T38).
#   - Stand size: N0 plants, with R_max, K_half, canopy half_sat values and
#     founder genets scaled to it (notes T1; decision 3).
#   - Surveyable stems: alive at the end of model year 2009 (before rust), and
#     at least min_age old at the survey, or at death if they died: a dead stem
#     was counted only if it had reached 0.5 m (decision 6). Stems that start
#     after rust (seedlings, suckers) are not surveyed.
#   - Crown transparency T = b + (1 - b) D, dead = 1 (as the Olney run, T35).
#   - Fruit: per site, mean over model years >= 2012 of the census fruit success
#     (mean over flowering plants; NA when none flowered).
#   - Population status: living stems, and living stems of reproductive age
#     (the IUCN mature count, notes A4), at the end of model year 2017.
#
# USAGE (from plant_ibm/, with the model code loaded)
#   source("runner/survey_sites.R"); source("../scripts/targets.R")
#   cfg <- species_config("r_rubescens")
#   sv  <- simulate_survey("r_rubescens", cfg$params, sites_table = load_site_params(path),
#                          n_sites = 42, master_seed = 1)
#   (R. psidioides: its own table, cell_rust = FALSE, n_populations = 66)
#   survey_stats("r_rubescens", sv$sites, sv$populations, sv$site_fruit, design)

SURVEY_YEAR_RUST <- 2010L
SURVEY_STATE     <- c("individuals", "resist_gt", "genets")   # carried between segments (as T35)

# Stand-size values in species files are scaled to N0 = 10000 (notes T1).
scale_stand <- function(p, N0) {
  f <- N0 / p$N0
  p$N0 <- N0
  p$R_max <- p$R_max * f; p$K_half <- p$K_half * f
  p$juv_decline_dose_response$half_sat <- p$juv_decline_dose_response$half_sat * f
  p$shade_dose_response$half_sat <- p$shade_dose_response$half_sat * f
  if (!is.null(p$clonal_founder_genets)) p$clonal_founder_genets <- max(1, round(p$clonal_founder_genets * f))
  p
}

# One site's parameters: a cell's fire regime and (cell_rust = TRUE, mode sdm)
# its rust pressure, then the persistent site effect. Without a table, the
# species' own values. Uses the current RNG stream.
survey_site_params <- function(base, sites_table = NULL, cell_rust = TRUE) {
  p <- base
  cell <- NA_integer_
  if (!is.null(sites_table)) {
    k <- sample.int(nrow(sites_table), 1L, prob = sites_table$weight_n_raw)
    p <- build_site_params(p, sites_table[k, ])
    if (!cell_rust) { p$annual_env_alpha <- base$annual_env_alpha; p$annual_env_beta <- base$annual_env_beta }
    cell <- sites_table$cell_id[k]
  }
  p <- apply_rust_site_effect(p, draw_rust_site_effect(p))
  p$fire_years <- integer(0)
  attr(p, "cell_id") <- cell
  p
}

# Run one stand from before rust to the end of each year in 'ends'; returns
# the state at the end of 2009 and at each end, and the census after rust.
run_survey_stand <- function(p, seed, ends, spinup_years) {
  set.seed(seed)
  seeds <- sample.int(99999L, length(ends) + 1L)
  p$rust_start_year <- SURVEY_YEAR_RUST
  q <- p; q$seed <- seeds[1]; q$n_years <- spinup_years
  r <- run_simulation(q, year0 = SURVEY_YEAR_RUST - spinup_years)
  out <- list(pre = r[intersect(SURVEY_STATE, names(r))])
  s <- out$pre; from <- SURVEY_YEAR_RUST; census <- list()
  for (j in seq_along(ends)) {
    q <- p; q$seed <- seeds[1L + j]; q$n_years <- ends[j] - from + 1L
    r <- run_simulation(q, init_state = s, year0 = from)
    s <- r[intersect(SURVEY_STATE, names(r))]
    out[[as.character(ends[j])]] <- s
    census[[j]] <- r$census
    from <- ends[j] + 1L
  }
  out$census <- do.call(rbind, census)
  out
}

# Clonal species: the surveyed unit is the clump (genet), not the stem (notes
# T41). A clump is surveyable when it has a surveyable stem (rows k of the
# survey table, given as 'stems'). It is dead only when it has no living stem of
# at least min_age (one that has reached 0.5 m), counting stems that started
# after rust; a bare rootstock is not visible, so counts as dead. Its
# transparency is the mean over its surveyable stems (dead = 1), standing for
# the crown of the whole clump. Returns one row per clump, id = genet_id.
clump_survey <- function(stems, sv, k, min_age, rs = NULL) {
  g <- sv$genet_id[k]
  live_clumps <- function(ind) unique(ind$genet_id[ind$alive & ind$age >= min_age])
  ids <- unique(g)
  out <- data.frame(id = ids, dead_survey = !ids %in% live_clumps(sv),
                    transparency = as.numeric(tapply(stems$transparency, factor(g, ids), mean)))
  if (!is.null(rs)) out$dead_resurvey <- !ids %in% live_clumps(rs)
  out
}

# One survey site: its surveyable stems (and their fate at the resurvey), and fruit.
# For a clonal species the rows are clumps (clump_survey()).
simulate_survey_site <- function(p, seed, survey = SURVEY$year_survey, resurvey = NULL,
                                 min_age = SURVEY$min_age, baseline = 0.32, spinup_years = 100L,
                                 fruit_from = SURVEY$year_fruit_from) {
  st  <- run_survey_stand(p, seed, c(survey, resurvey), spinup_years)
  pre <- st$pre$individuals
  ids <- pre$id[pre$alive]
  sv  <- st[[as.character(survey)]]$individuals
  k   <- match(ids, sv$id)
  ok  <- sv$age[k] >= min_age
  k   <- k[ok]
  stems <- data.frame(id = sv$id[k], dead_survey = !sv$alive[k],
                      transparency = crown_transparency(sv$alive[k], sv$rust_damage[k], baseline))
  if (!is.null(resurvey)) {
    rs <- st[[as.character(resurvey)]]$individuals
    stems$dead_resurvey <- !rs$alive[match(stems$id, rs$id)]
  }
  if (!is.null(sv$genet_id)) {
    stems <- clump_survey(stems, sv, k, min_age,
                          if (!is.null(resurvey)) st[[as.character(resurvey)]]$individuals)
  }
  cs <- st$census
  fr <- cs$fruit_success[cs$year >= fruit_from]
  list(stems = stems, fruit = if (is.null(fr) || all(is.na(fr))) NA_real_ else mean(fr, na.rm = TRUE),
       n_pre = length(ids), cell_id = attr(p, "cell_id"), rust_site_z = p$rust_site_z)
}

# One population for the status survey: living and mature stems at 'year',
# and the mature count before rust.
simulate_status_population <- function(p, seed, year = SURVEY$year_status, spinup_years = 100L) {
  st  <- run_survey_stand(p, seed, year, spinup_years)
  pre <- st$pre$individuals
  ind <- st[[as.character(year)]]$individuals
  data.frame(n_alive = sum(ind$alive), n_mature = sum(ind$alive & ind$age >= ind$age_first_flower),
             n_mature_pre = sum(pre$alive & pre$age >= pre$age_first_flower),
             cell_id = attr(p, "cell_id"), rust_site_z = p$rust_site_z)
}

# All survey sites (and populations) for one parameter set. base: the
# species' params; sites_table: the species' site table; cell_rust: FALSE for
# a species in mode constant (cells set fire only). Site k uses seed master_seed + k; population k uses
# master_seed + 100000 + k.
simulate_survey <- function(slug, base, sites_table = NULL, n_sites, n_populations = 0L, cell_rust = TRUE,
                            master_seed, N0_site = 100L, N0_population = 30L,
                            spinup_years = 100L, baseline = 0.32, min_age = SURVEY$min_age,
                            cores = 1L) {
  resurvey <- if (slug == "r_rubescens") SURVEY$year_resurvey else NULL
  # Each site sets its own seeds, so results do not depend on 'cores'.
  apply_fn <- function(X, FUN) if (cores > 1L) parallel::mclapply(X, FUN, mc.cores = cores) else lapply(X, FUN)
  ps <- scale_stand(base, N0_site)
  sites <- apply_fn(seq_len(n_sites), function(k) {
    set.seed(master_seed + k)
    p <- survey_site_params(ps, sites_table, cell_rust)
    simulate_survey_site(p, master_seed + k, resurvey = resurvey, min_age = min_age,
                         baseline = baseline, spinup_years = spinup_years)
  })
  pops <- NULL
  if (n_populations > 0L) {
    pp <- scale_stand(base, N0_population)
    pops <- do.call(rbind, apply_fn(seq_len(n_populations), function(k) {
      set.seed(master_seed + 100000L + k)
      p <- survey_site_params(pp, sites_table, cell_rust)
      simulate_status_population(p, master_seed + 100000L + k, spinup_years = spinup_years)
    }))
  }
  list(sites = lapply(sites, `[[`, "stems"),
       site_info = data.frame(site = seq_len(n_sites),
                              n_pre = vapply(sites, `[[`, numeric(1), "n_pre"),
                              n_stems = vapply(sites, function(s) nrow(s$stems), numeric(1)),
                              cell_id = vapply(sites, function(s) as.numeric(s$cell_id), numeric(1)),
                              rust_site_z = vapply(sites, `[[`, numeric(1), "rust_site_z")),
       site_fruit = vapply(sites, `[[`, numeric(1), "fruit"),
       populations = pops)
}
