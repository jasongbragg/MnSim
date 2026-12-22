# runner/pegg_fit.R
#
# Simulator 'pegg' of the shared fit (docs/design_shared_fit.md section 3; notes T71, T73): the
# Pegg et al. (2025) M. nodosa plots, sampled as the paper sampled them, so the simulated statistics
# carry the plots' sampling error. Sources nothing: needs runner/species_fit.R, runner/pegg_sites.R
# (pegg_plot_cells(), interval_mortality()) and runner/survey_sites.R (scale_stand()) loaded.
#
# SCENARIO (species/<sp>_validation.yaml, pegg block, as runner/pegg_validation.R): spin-up from
#   1910, rust from 2010, one fire in model year 2020 burning every plant, no other fire. One stand
#   per plot (N0 PEGG_N0), at the plot's nearest occupied grid cell, which sets its rust pressure.
#   No persistent site effect (rust_site_sd 0; notes T71).
# CACHE: the stand at the end of 2009 does not depend on the fitted parameter, so it is cached per
#   pool set and plot (runner/fit_species.R). Each draw runs 2010-2022 with its own seeds, so the
#   rust years before the fire differ between draws.
# OBSERVATION: the cohort is the plants of reproductive age alive before the fire and not killed by
#   it (as runner/pegg_sites.R, cohort "mature"). Its survival at 12, 24, 36 months after the fire
#   gives each interval's mortality (constant rate within a year, interval_mortality()). Each plot's
#   tagged trees (n_at_risk of its first interval) die binomially interval by interval, those at
#   risk being the survivors of the interval before.
# STATISTICS (pegg_targets(), from the plot table):
#   Y_dead            Yarringully, share of tagged trees dead at the last visit (24/50)
#   plots_mean_dead   mean over plots of the share dead at each plot's last visit
#   plots_share_none  share of plots with no deaths
#   *_exact           the same over the plots with exact totals (audit P8)
#   dead_<plot>       each plot's share dead (reported in checks)
#   Y_flowering       Yarringully: share of surviving cohort plants recovered from resprouting, able
#                     to flower, at the end of model year 2021 (Jan 2022), against 4/26 flowering: the
#                     comparison of V5 (runner/pegg_validation.R, 'recovered'). A held-out check

PEGG_ANCHOR_PLOT <- "Yarringully"
PEGG_N0 <- 500L

pegg_block <- function(slug, root = mnsim_root()) {
  v <- validation_config(slug, root = root)$pegg
  if (is.null(v)) stop("species/", slug, "_validation.yaml has no pegg block")
  v
}

# The plot table (path in the pegg block, relative to plant_ibm/), with a key per plot.
pegg_plots <- function(slug, root = mnsim_root()) {
  d <- utils::read.csv(file.path(root, "plant_ibm", pegg_block(slug, root)$plots), comment.char = "#",
                       stringsAsFactors = FALSE)
  d$plot <- trimws(d$plot)
  d$key <- gsub("[^A-Za-z0-9]+", "_", d$plot)
  d
}

# One row per plot: tagged trees, deaths over its record, share dead, total exact.
pegg_plot_summary <- function(plots) {
  u <- unique(plots$plot)
  data.frame(plot = u, key = plots$key[match(u, plots$plot)],
             n0 = vapply(u, function(p) plots$n_at_risk[plots$plot == p][1], 0),
             deaths = vapply(u, function(p) sum(plots$deaths[plots$plot == p]), 0),
             total_exact = vapply(u, function(p) all(plots$total_exact[plots$plot == p]), TRUE),
             row.names = NULL) |>
    transform(dead = deaths / n0)
}

# Statistics of plot outcomes (observed or simulated): ps has plot, key, dead, total_exact.
pegg_stats <- function(ps) {
  ex <- ps[ps$total_exact, ]
  c(Y_dead = ps$dead[ps$plot == PEGG_ANCHOR_PLOT],
    plots_mean_dead = mean(ps$dead), plots_share_none = mean(ps$dead == 0),
    plots_mean_dead_exact = mean(ex$dead), plots_share_none_exact = mean(ex$dead == 0),
    stats::setNames(ps$dead, paste0("dead_", ps$key)))
}

# Observed statistics. Yarringully's total must equal the pegg block's observed value (its CSV row).
pegg_targets <- function(slug, root = mnsim_root()) {
  z <- pegg_stats(pegg_plot_summary(pegg_plots(slug, root)))
  obs <- pegg_block(slug, root)$observed
  if (abs(z[["Y_dead"]] - obs) > 1e-9) stop("Yarringully in the plot table (", z[["Y_dead"]],
                                           ") differs from the pegg block's observed value (", obs, ")")
  z
}

# Plots a stage needs: Yarringully alone when every statistic is a Yarringully one, else all.
pegg_needed_plots <- function(stats, plots) {
  if (all(startsWith(stats, "Y_"))) PEGG_ANCHOR_PLOT else unique(plots$plot)
}

# Design passed to pegg_run(): the pegg block, the plot table (cut to the plots needed) and each
# plot's index in the full table (its seeds and cache file do not depend on the stage).
pegg_design <- function(spec, root = mnsim_root(), all_plots = FALSE) {
  pl <- pegg_plots(spec$slug, root)
  need <- if (all_plots) unique(pl$plot) else pegg_needed_plots(spec$stats, pl)
  list(pegg = pegg_block(spec$slug, root), plots = pl[pl$plot %in% need, ],
       index = stats::setNames(match(need, unique(pl$plot)), need))
}

# A plot's parameters: the cell's values, then the Pegg scenario (every plant burnt in year_fire).
pegg_fit_scenario <- function(p, site_row, v) {
  p <- build_site_params(p, site_row)
  p$rust_site_sd <- 0
  p$fire_years <- as.integer(v$year_fire)
  p$fire_prob_annual <- 0
  for (nm in names(v$scenario)) p[[nm]] <- v$scenario[[nm]]
  attr(p, "cell_id") <- site_row$cell_id
  p
}

# Cohort survival S(12k months), k = 1..n_post, and the share of survivors recovered (resprout =
# FALSE, able to flower; V5) at the end of the survey year, from the states of run_survey_stand_cached() at the ends of year_fire - 1, year_survey - 1
# and year_fire + n_post - 1.
pegg_cohort <- function(st, v) {
  pre <- st[[as.character(v$year_fire - 1L)]]$individuals
  ids <- pre$id[pre$alive & pre$age >= pre$age_first_flower]
  end <- st[[as.character(v$year_fire + v$n_post - 1L)]]$individuals
  ind <- end[match(ids, end$id), ]
  resp <- !(!ind$alive & ind$death_cause %in% "fire")
  n <- sum(resp)
  S <- vapply(seq_len(v$n_post), function(k)
    1 - sum(!ind$alive[resp] & !is.na(ind$death_year[resp]) & ind$death_year[resp] <= v$year_fire + k - 1L) / n, 0)
  sv <- st[[as.character(v$year_survey - 1L)]]$individuals
  si <- sv[match(ids[resp], sv$id), ]
  list(S = S, n_cohort = length(ids), n_resprout = n,
       flowering = if (any(si$alive)) mean(!si$resprout[si$alive]) else NA_real_)
}

# Simulator 'pegg': one draw at parameter values 'vec' (signature of morris_survey_run()).
# survey_args carries cache_dir and pool_base.
pegg_run <- function(slug, base, vec, sites_table, design, master_seed, survey_args = list()) {
  v <- design$pegg
  if (v$year_rust != SURVEY_YEAR_RUST) stop("pegg: the cache assumes rust from ", SURVEY_YEAR_RUST)
  pool_base <- if (is.null(survey_args$pool_base)) FIT_POOL_BASE else survey_args$pool_base
  cache_dir <- survey_args$cache_dir
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  j <- (master_seed %/% 2e5) %% FIT_POOL; sm <- pool_base + j * 1e6
  ps <- scale_stand(vec_to_params(base, vec), PEGG_N0)
  pl <- design$plots
  cells <- pegg_plot_cells(pl, sites_table)
  ends <- sort(unique(as.integer(c(v$year_fire - 1L, v$year_survey - 1L, v$year_fire + v$n_post - 1L))))
  coh <- lapply(names(design$index), function(nm) {
    k <- design$index[[nm]]
    p <- pegg_fit_scenario(ps, sites_table[cells$cell_row[cells$plot == nm], ], v)
    cf <- file.path(cache_dir, sprintf("p%d_plot%02d.rds", pool_base + j, k))
    st <- run_survey_stand_cached(p, master_seed + k, ends, v$year_rust - v$year_spinup, sm + k, cf)
    pegg_cohort(st, v)
  })
  names(coh) <- names(design$index)
  # The tagged trees, interval by interval.
  set.seed(master_seed)
  dead <- vapply(names(coh), function(nm) {
    obs <- pl[pl$plot == nm, ]; obs <- obs[order(obs$t1_months), ]
    n0 <- obs$n_at_risk[1]; d <- 0
    for (r in seq_len(nrow(obs)))
      d <- d + stats::rbinom(1L, n0 - d, interval_mortality(coh[[nm]]$S, obs$t1_months[r], obs$t2_months[r]))
    d / n0
  }, 0)
  ps_sim <- pegg_plot_summary(pl)
  ps_sim$dead <- dead[ps_sim$plot]
  st <- pegg_stats(ps_sim)
  if (all(ps_sim$plot == PEGG_ANCHOR_PLOT)) st <- st[c("Y_dead", paste0("dead_", ps_sim$key))]
  y <- coh[[PEGG_ANCHOR_PLOT]]
  c(st, if (!is.null(y)) c(Y_flowering = y$flowering, Y_S12 = y$S[1], Y_S24 = y$S[2], Y_n_cohort = y$n_cohort))
}
