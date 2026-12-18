# runner/prior_survey.R
#
# Stage 1 of the Phase 5 fit (PLAN.md Phase 5; notes T40, T42): simulated
# surveys at parameter sets drawn from the priors. Gives the prior-predictive
# check (can any draw reproduce all the observed statistics together?) and the
# reference table for ABC rejection with regression adjustment.
#
# DESIGN
#   - Draws: every ranged numeric prior (the Morris factors, morris_factors()),
#     uniform on [min, max]; integer fields rounded. Choice priors (forms) and
#     the per-site fire values stay as in the species file / site cells.
#   - Draw i takes its own RNG stream (seed + i) for the parameters, and its own
#     survey seed (seed + i * 1e6), so draws are independent replicates and the
#     table can be extended later (more reps) without changing earlier draws.
#   - Each draw is a whole survey (simulate_survey(), every site with its own full
#     spin-up; notes T38), scored with survey_stats() (scripts/targets.R).
#   - A draw that fails (e.g. too few sites with plants: the stand died out before
#     rust) is kept with NA statistics and its message; the ABC rejects it.
#   - Resumable: each draw is saved as draws/<i>.rds and skipped if present.
#   - Waves (runner/abc_waves.R; notes T59): 'units' gives the draws on the unit
#     scale (one row per draw, columns named by prior key) in place of
#     prior_unit_draw(); draw numbers start at offset + 1 and the survey seed is
#     seed + i * seed_step. 'run_fn' replaces morris_survey_run() (same
#     signature). The defaults give the earlier behaviour unchanged.
#
# USAGE (from plant_ibm/)
#   Rscript runner/prior_survey.R r_rubescens --reps 1000 --cores 8 --out results/prior_survey/r_rubescens
# Output: prior_draws.csv (one row per draw: i, seed, the parameters, the
# statistics, error).

prior_unit_draw <- function(i, k, seed) { set.seed(seed + i); stats::runif(k) }

run_prior_survey <- function(slug, cfg, sites_table, reps, cores = 1L, results_dir,
                             seed = 20261209L,
                             design = observed_targets(slug, mnsim_root())$design,
                             survey_args = list(), units = NULL, offset = 0L, seed_step = 1e6,
                             run_fn = morris_survey_run) {
  fac <- morris_factors(cfg$priors)
  if (!is.null(units)) {
    if (!all(fac$key %in% colnames(units))) stop("units lack: ", paste(setdiff(fac$key, colnames(units)), collapse = ", "))
    units <- units[, fac$key, drop = FALSE]
    if (any(units < 0 | units > 1)) stop("units must lie in [0, 1]")
    reps <- nrow(units)
  }
  if (seed + (offset + reps) * seed_step + 2e5 > .Machine$integer.max) stop("survey seeds would overflow: lower seed_step or offset")
  dir.create(file.path(results_dir, "draws"), recursive = TRUE, showWarnings = FALSE)
  message(sprintf("Prior draws (%s): %d draws, %d parameters, %d core(s)", slug, reps, nrow(fac), cores))
  run_one <- function(r) {
    i <- offset + r
    f <- file.path(results_dir, "draws", sprintf("%05d.rds", i))
    if (file.exists(f)) return(readRDS(f))
    u <- if (is.null(units)) prior_unit_draw(i, nrow(fac), seed) else unname(units[r, ])
    vec <- morris_values(u, fac)
    s <- seed + i * seed_step
    err <- NA_character_
    st <- tryCatch(run_fn(slug, cfg$params, vec, sites_table, design, s, survey_args),
                   error = function(e) { err <<- conditionMessage(e); NULL })
    out <- list(i = i, seed = s, values = vec, stats = st, error = err)
    saveRDS(out, f)
    out
  }
  res <- if (cores > 1L) parallel::mclapply(seq_len(reps), run_one, mc.cores = cores, mc.preschedule = FALSE)
         else lapply(seq_len(reps), run_one)
  prior_table(res, results_dir)
}

# One row per draw; writes prior_draws.csv.
prior_table <- function(res, results_dir) {
  res <- Filter(function(r) is.list(r) && !is.null(r$values), res)     # an mclapply worker error
  nm <- unique(unlist(lapply(res, function(r) names(r$stats))))
  tab <- do.call(rbind, lapply(res, function(r) {
    st <- if (is.null(r$stats)) stats::setNames(rep(NA_real_, length(nm)), nm) else r$stats[nm]
    data.frame(i = r$i, seed = r$seed, t(r$values), t(st), error = r$error, check.names = FALSE)
  }))
  tab <- tab[order(tab$i), ]
  utils::write.csv(tab, file.path(results_dir, "prior_draws.csv"), row.names = FALSE)
  tab
}

# ---- CLI ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  opt <- function(name, default) { i <- match(name, a); if (is.na(i)) default else a[i + 1L] }
  slug <- a[1]
  suppressMessages({
    for (f in list.files("R", full.names = TRUE)) source(f)
    source("runner/params_utils.R"); source("runner/site_params.R")
    source("runner/olney_validation.R"); source("runner/survey_sites.R")
    source("runner/morris_survey.R")
    source(file.path(mnsim_root(), "scripts", "targets.R"))
  })
  cfg <- species_config(slug)
  tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))
  attr(tab, "rust_mode") <- if (is.null(cfg$rust_anchor$mode)) "sdm" else cfg$rust_anchor$mode
  out <- run_prior_survey(slug, cfg, tab, reps = as.integer(opt("--reps", 1000L)),
                          cores = as.integer(opt("--cores", 1L)),
                          seed = as.integer(opt("--seed", 20261209L)),
                          results_dir = opt("--out", file.path("results", "prior_survey", slug)))
  message(sprintf("done: %d draws, %d failed", nrow(out), sum(!is.na(out$error))))
}
