# runner/range_species.R
#
# Range-wide IUCN A4 ensemble of any species from its fitted posterior (docs/design_shared_fit.md
# section 4; notes T75). Replaces runner/range_simple.R (kept as the old entry point).
#
# Usage (from plant_ibm/):
#   Rscript runner/range_species.R <slug> <n_runs> <cores> <stage> [fe=<x>] [demog] [lag=<E50>]
#   output: results/range/<slug>_<stage>[_fe<x>][_demog][_lag<E50>]/
# - Parameter draws: joint draws from results/fit/<slug>_<stage>/posterior.csv (or the old location
#   results/fit_simple/), as range_simple.R. Stage 'ensemble': no posterior; the species file's
#   ensemble_draws block, as runner/range_ensemble.R.
# - Model settings: the species file as it is (no simple_variant(); the Rhodo- files carry stage A
#   since notes T68).
# - fe=<x>: fire_exposure for every run (sensitivity, notes T65).
# - demog: each run also draws the fit block's demog_keys uniformly on the species file's priors
#   (notes T67). A key the model truncates to whole years (resprout_yrs_base with the fixed
#   resprout window, R/fire.R) is drawn on [min, max + 1) so each whole value is equally likely.
# - lag=<E50>: switches the exposure lag on (rust_lag_mode exposure_hill, rust_lag_half E50), the
#   M. nodosa lag sensitivity (audit P5).
# The parameter draws and cells of a run do not depend on fe or lag, so those ensembles pair up run
# by run with the base one; demog adds draws and so does not pair.

range_species_args <- function(a) {
  if (length(a) < 4L) stop("usage: range_species.R <slug> <n_runs> <cores> <stage> [fe=<x>] [demog] [lag=<E50>]")
  opt <- function(name) { v <- grep(paste0("^", name, "="), a, value = TRUE); if (length(v)) as.numeric(sub(".*=", "", v[1])) else NULL }
  list(slug = a[1], n = as.integer(a[2]), cores = as.integer(a[3]), stage = a[4],
       fe = opt("fe"), lag = opt("lag"), demog = "demog" %in% a)
}

range_species_out <- function(o, out_root = "results/range") {
  out <- file.path(out_root, paste0(o$slug, "_", o$stage))
  if (!is.null(o$fe)) out <- paste0(out, "_fe", o$fe)
  if (o$demog) out <- paste0(out, "_demog")
  if (!is.null(o$lag)) out <- paste0(out, "_lag", o$lag)
  out
}

range_species_posterior <- function(slug, stage, fit_roots = c("results/fit", "results/fit_simple")) {
  if (identical(stage, "ensemble")) return(NULL)
  f <- file.path(fit_roots, paste0(slug, "_", stage), "posterior.csv")
  f <- f[file.exists(f)]
  if (!length(f)) stop("no posterior for ", slug, " stage ", stage, " in ", paste(fit_roots, collapse = ", "),
                       " (run runner/fit_species.R, or use stage 'ensemble')")
  load_posterior(f[1])
}

# Demographic draws on the species' priors (planner format of runner/range_ensemble.R).
range_demog_draws <- function(keys, priors, whole_years = character()) {
  pr <- priors[match(keys, priors$key), ]
  if (anyNA(pr$key)) stop("priors missing for: ", paste(keys[is.na(pr$key)], collapse = ", "))
  stats::setNames(lapply(seq_len(nrow(pr)), function(r)
    list(path = strsplit(pr$key[r], "__", fixed = TRUE)[[1]], min = pr$min[r],
         max = if (pr$key[r] %in% whole_years) pr$max[r] + 1 - 1e-9 else pr$max[r], label = pr$key[r])),
    pr$key)
}

range_species_base <- function(base, o) {
  if (!is.null(o$fe)) base$fire_exposure <- o$fe
  if (!is.null(o$lag)) { base$rust_lag_mode <- "exposure_hill"; base$rust_lag_half <- o$lag }
  base
}

if (sys.nframe() == 0L) {
  o <- range_species_args(commandArgs(TRUE))
  Sys.setenv(MNSIM_SPECIES = o$slug)    # params.R and range_ensemble.R read the species when sourced
  suppressMessages({ source("params.R"); for (f in list.files("R", full.names = TRUE)) source(f)
    source("runner/params_utils.R"); source("runner/iucn_a4.R"); source("runner/range_ensemble.R")
    source("runner/survey_sites.R"); source("../scripts/targets.R"); source("runner/fit_survey.R")
    source("runner/fit_mortality.R"); source("runner/species_fit.R"); source("runner/pegg_sites.R")
    source("runner/pegg_fit.R") })
  root <- normalizePath("..")
  base <- range_species_base(get_default_params(), o)
  post <- range_species_posterior(o$slug, o$stage)
  draws <- if (is.null(post)) DEFAULT_PARAM_DRAWS else list()
  if (o$demog) {
    f <- validation_config(o$slug, root = root)$fit
    if (is.null(f)) stop("demog needs the fit block's demog_keys (species/", o$slug, "_validation.yaml)")
    whole <- if (identical(base$resprout_delay_dist, "fixed")) "resprout_yrs_base" else character()
    draws <- c(draws, range_demog_draws(f$demog_keys, species_config(o$slug, root = root)$priors, whole))
  }
  out <- range_species_out(o)
  t0 <- Sys.time()
  run_range_ensemble(o$n, out, n_cores = o$cores, param_draws = draws, base = base, posterior = post)
  message("elapsed ", round(difftime(Sys.time(), t0, units = "secs")), " s")
  R <- collect_range_ensemble(out)
  sh <- range_category_shares(R$runs)
  sink(file.path(out, "summary.txt"))
  cat(o$slug, "stage", o$stage, "range ensemble (runner/range_species.R):", nrow(R$runs), "runs",
      if (!is.null(o$fe)) paste("fire_exposure", o$fe), if (o$demog) "demography drawn",
      if (!is.null(o$lag)) paste("lag E50", o$lag), "\n")
  print(sh)
  cat("\ndecline (%), 10/50/90%:", round(stats::quantile(R$runs$pct_decline, c(0.1, 0.5, 0.9), na.rm = TRUE), 1), "\n")
  cat("T_g (yr), 10/50/90%:", round(stats::quantile(R$runs$T_g, c(0.1, 0.5, 0.9), na.rm = TRUE), 1), "\n")
  cat("window (yr), 10/50/90%:", round(stats::quantile(R$runs$window_len, c(0.1, 0.5, 0.9), na.rm = TRUE), 1), "\n")
  cat("decline counting flowering plants only (%), 10/50/90%:",
      round(stats::quantile(R$runs$pct_decline_flowering, c(0.1, 0.5, 0.9), na.rm = TRUE), 1), "\n")
  sink(); cat(readLines(file.path(out, "summary.txt")), sep = "\n")
}
