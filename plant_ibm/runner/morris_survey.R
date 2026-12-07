# runner/morris_survey.R
#
# Morris screening of the calibration statistics (PLAN.md Phase 5;
# docs/design_calibration_targets.md decision 4; notes T40). Each design point
# is one whole simulated survey (runner/survey_sites.R, every site with its own
# full spin-up), scored with survey_stats() (scripts/targets.R). The result
# ranks the species' priors by their effect on the statistics, to pick the
# 8-12 parameters drawn in the ABC.
#
# DESIGN
#   - Factors: the species' numeric priors with a range (min < max). Left out:
#     choice priors (forms), and fire_prob_annual and fire_p_fimp, which each
#     site takes from its cell (T38).
#   - Morris OAT design on the unit scale (sensitivity::morris), mapped to each
#     prior's [min, max]: elementary effects are per full prior range, so they
#     compare across parameters. Integer fields are rounded.
#   - Common random numbers: every design point uses the same master seed, so
#     the sites, cells, site-effect normals and stem samples are the same and
#     differences come from the parameters.
#   - Ranking: per statistic, mu* divided by the statistic's sd over all runs;
#     the overall score is the mean of that over statistics.
#   - Resumable: each run is saved as runs/<i>.rds and skipped if present.
#
# USAGE (from plant_ibm/)
#   Rscript runner/morris_survey.R r_rubescens --r 10 --cores 8 --out results/morris_survey/r_rubescens
#   Rscript runner/morris_survey.R r_psidioides --r 10 --cores 8 --out results/morris_survey/r_psidioides
# Cost: (k + 1) x r surveys (k ~ 45: ~460 surveys at r = 10; about 83 s each
# for R. rubescens and 170 s for R. psidioides on one core; notes T38).

MORRIS_SITE_SET  <- c("fire_prob_annual", "fire_p_fimp")      # set per site from its cell
MORRIS_INTEGER   <- c("clonal_founder_genets", "resprout_yrs_base")

morris_factors <- function(priors) {
  num <- priors[!is.na(priors$min) & !is.na(priors$max) & priors$max > priors$min, ]
  num[!num$key %in% MORRIS_SITE_SET, c("key", "min", "max")]
}

# Unit-scale design row -> parameter values.
morris_values <- function(u, factors) {
  v <- factors$min + u * (factors$max - factors$min)
  i <- factors$key %in% MORRIS_INTEGER
  v[i] <- round(v[i])
  stats::setNames(v, factors$key)
}

# One survey at parameter values 'vec'; returns the statistics.
morris_survey_run <- function(slug, base, vec, sites_table, design, master_seed, survey_args = list()) {
  p <- vec_to_params(base, vec)
  sv <- do.call(simulate_survey, c(list(slug = slug, base = p, sites_table = sites_table,
                                        n_sites = design$n_sites,
                                        n_populations = if (is.null(design$n_populations)) 0L else design$n_populations,
                                        cell_rust = !identical(attr(sites_table, "rust_mode"), "constant"),
                                        master_seed = master_seed), survey_args))
  set.seed(master_seed)
  survey_stats(slug, sv$sites, sv$populations, sv$site_fruit, design)
}

run_morris_survey <- function(slug, cfg, sites_table, r = 10L, levels = 4L, cores = 1L,
                              results_dir, master_seed = 20261208L, keys = NULL,
                              design = observed_targets(slug, mnsim_root())$design,
                              survey_args = list()) {
  fac <- morris_factors(cfg$priors)
  if (!is.null(keys)) fac <- fac[fac$key %in% keys, ]
  k <- nrow(fac)
  set.seed(master_seed)
  m <- sensitivity::morris(model = NULL, factors = fac$key, r = r,
                           design = list(type = "oat", levels = levels, grid.jump = levels %/% 2L),
                           binf = 0, bsup = 1)
  X <- m$X
  dir.create(file.path(results_dir, "runs"), recursive = TRUE, showWarnings = FALSE)
  message(sprintf("Morris (%s): %d surveys, %d factors (r = %d, levels = %d), %d core(s)",
                  slug, nrow(X), k, r, levels, cores))
  run_one <- function(i) {
    f <- file.path(results_dir, "runs", sprintf("%05d.rds", i))
    if (file.exists(f)) return(readRDS(f)$stats)
    vec <- morris_values(X[i, ], fac)
    st <- tryCatch(morris_survey_run(slug, cfg$params, vec, sites_table, design, master_seed, survey_args),
                   error = function(e) { message("run ", i, ": ", conditionMessage(e)); NULL })
    if (is.null(st)) return(NULL)
    saveRDS(list(i = i, values = vec, stats = st), f)
    st
  }
  res <- if (cores > 1L) parallel::mclapply(seq_len(nrow(X)), run_one, mc.cores = cores, mc.preschedule = FALSE)
         else lapply(seq_len(nrow(X)), run_one)
  nm <- names(Filter(Negate(is.null), res)[[1]])
  Y <- do.call(rbind, lapply(res, function(s) if (is.null(s) || length(s) != length(nm)) rep(NA_real_, length(nm)) else s))
  colnames(Y) <- nm
  morris_summarise(m, X, Y, fac, results_dir)
}

# Elementary effects per statistic and the overall ranking; writes CSVs.
morris_summarise <- function(m, X, Y, fac, results_dir) {
  sensitivity::tell(m, Y)
  ee <- m$ee
  if (length(dim(ee)) == 2L) ee <- array(ee, c(dim(ee), 1L))
  rows <- do.call(rbind, lapply(seq_len(ncol(Y)), function(j) {
    e <- ee[, , j, drop = TRUE]
    s <- stats::sd(Y[, j], na.rm = TRUE)
    data.frame(statistic = colnames(Y)[j], factor = fac$key,
               mu = colMeans(e, na.rm = TRUE), mu_star = colMeans(abs(e), na.rm = TRUE),
               sigma = apply(e, 2L, stats::sd, na.rm = TRUE),
               mu_star_scaled = if (is.finite(s) && s > 0) colMeans(abs(e), na.rm = TRUE) / s else NA_real_)
  }))
  rank <- stats::aggregate(mu_star_scaled ~ factor, rows, mean)
  rank <- rank[order(-rank$mu_star_scaled), ]
  names(rank)[2] <- "score"
  runs <- cbind(as.data.frame(t(apply(X, 1L, morris_values, factors = fac))), as.data.frame(Y))
  utils::write.csv(rows, file.path(results_dir, "morris_ee.csv"), row.names = FALSE)
  utils::write.csv(rank, file.path(results_dir, "morris_rank.csv"), row.names = FALSE)
  utils::write.csv(runs, file.path(results_dir, "morris_runs.csv"), row.names = FALSE)
  list(ee = rows, rank = rank, runs = runs)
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
    source(file.path(mnsim_root(), "scripts", "targets.R"))
  })
  cfg <- species_config(slug)
  tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))
  attr(tab, "rust_mode") <- if (is.null(cfg$rust_anchor$mode)) "sdm" else cfg$rust_anchor$mode
  out <- run_morris_survey(slug, cfg, tab, r = as.integer(opt("--r", 10L)),
                           levels = as.integer(opt("--levels", 4L)),
                           cores = as.integer(opt("--cores", 1L)),
                           results_dir = opt("--out", file.path("results", "morris_survey", slug)))
  print(utils::head(out$rank, 15L), row.names = FALSE)
}
