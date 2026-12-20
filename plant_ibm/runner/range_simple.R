# runner/range_simple.R (notes T64): range-wide IUCN ensemble for the average-decline model
# (runner/simple_model.R), with joint draws from its fitted posterior (runner/fit_simple.R).
# Usage (from plant_ibm/, MNSIM_SPECIES set):
#   Rscript runner/range_simple.R <n_runs> <cores> <stage A|B> [fire_exposure] [demog]
#   output: results/range_simple/<slug>_<stage>[_fe<value>][_demog]/
# fire_exposure (optional) overrides the species file's value for every run: the sensitivity of
# docs/design_average_decline_model.md section 6 (0.2 and 1.0 against the placeholder 0.5).
# 'demog' (notes T67): demographic sensitivity. Each run also draws the demographic and clonal
# parameters held fixed in the fit (SIMPLE_DEMOG_KEYS) uniformly on the species file's priors;
# the rust parameters still come from the stage's posterior, fitted with demography fixed.
suppressMessages({ source("params.R"); for (f in list.files("R", full.names = TRUE)) source(f)
  source("runner/params_utils.R"); source("runner/iucn_a4.R"); source("runner/range_ensemble.R")
  source("runner/survey_sites.R"); source("../scripts/targets.R"); source("runner/fit_mortality.R")
  source("runner/simple_model.R") })
a <- commandArgs(TRUE); n <- as.integer(a[1]); cores <- as.integer(a[2]); stage <- a[3]
demog <- "demog" %in% a; a <- setdiff(a, "demog")
slug <- Sys.getenv("MNSIM_SPECIES")
base <- simple_variant(get_default_params())
out <- file.path("results/range_simple", paste0(slug, "_", stage))
if (length(a) >= 4L) { base$fire_exposure <- as.numeric(a[4]); out <- paste0(out, "_fe", a[4]) }
draws <- list()
if (demog) {
  pr <- species_config(slug, root = normalizePath(".."))$priors
  pr <- pr[match(SIMPLE_DEMOG_KEYS, pr$key), ]
  if (anyNA(pr$key)) stop("priors missing for some of SIMPLE_DEMOG_KEYS")
  draws <- setNames(lapply(seq_len(nrow(pr)), function(r)
    list(path = strsplit(pr$key[r], "__", fixed = TRUE)[[1]], min = pr$min[r], max = pr$max[r], label = pr$key[r])),
    pr$key)
  out <- paste0(out, "_demog")
}
post <- load_posterior(file.path("results/fit_simple", paste0(slug, "_", stage), "posterior.csv"))
t0 <- Sys.time()
run_range_ensemble(n, out, n_cores = cores, param_draws = draws, base = base, posterior = post)
message("elapsed ", round(difftime(Sys.time(), t0, units = "secs")), " s")
R <- collect_range_ensemble(out)
print(range_category_shares(R$runs))
