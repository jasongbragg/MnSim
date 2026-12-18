# runner/fit_sparing.R
#
# Fit with episodic sparing (docs/design_episodic_sparing.md; notes T61): the persistent site
# spreads (rust_site_sd, damage_tolerance_site_sd) fixed at 0, sparing_rate added to the fitted
# set; sparing_floor and the half-life stay at the species file's assumed values.
#
# Draws are uniform on the priors of SPARING_KEYS (a plain prior sample, so no importance
# weights), simulated as whole surveys (runner/fit_survey.R: fit_survey_run, with the Olney trial
# for R. rubescens). ABC as runner/fit_mortality.R (mort_abc: nearest share tol, Epanechnikov,
# local-linear adjustment), on SPARING_STATS.
#
# Usage (from plant_ibm/):
#   Rscript runner/fit_sparing.R <slug> --sim <n> <cores> [--offset k]   # simulate draws k+1..k+n
#   Rscript runner/fit_sparing.R <slug> --abc [--tol 0.1] [--check <n> <cores>]
#   either with --set k=v[,k=v]: fixed sparing settings changed for a sensitivity run (notes T61);
#   output then in results/abc_sparing/<slug>_<k><v>..., and the values written into posterior.csv
#   so range projections use them.
# Output: results/abc_sparing/<slug>/{draws/, prior_draws.csv, posterior.csv, summary.txt, check/}

suppressMessages({ for (f in list.files("R", full.names = TRUE)) source(f)
  source("runner/params_utils.R"); source("runner/site_params.R"); source("runner/olney_validation.R")
  source("runner/survey_sites.R"); source("../scripts/targets.R"); source("runner/morris_survey.R")
  source("runner/prior_survey.R"); source("runner/fit_survey.R"); source("runner/abc_waves.R")
  source("runner/fit_mortality.R") })

SPARING_SEED <- c(r_rubescens = 20261218L, r_psidioides = 20261219L)
SPARING_KEYS <- c(setdiff(FIT_KEYS, MORT_SITE_KEYS), "sparing_rate")
# Plant-number statistics with the site spread that sparing is meant to give (user 2026-12-17).
SPARING_STATS <- list(
  r_rubescens  = c("cum_dead_2016", "olney_stand", "S1_share_none"),
  r_psidioides = c("P1_mean_dead", "P1_share_none", "P1_share_tail", "P2_share_extinct"))
SPARING_WEIGHTS <- list(r_rubescens = c(cum_dead_2016 = 2, olney_stand = 1, S1_share_none = 1))

sparing_config <- function(slug, root) {
  cfg <- species_config(slug, root = root)
  if (!all(SPARING_KEYS %in% cfg$priors$key))
    stop("priors missing: ", paste(setdiff(SPARING_KEYS, cfg$priors$key), collapse = ", "))
  cfg$priors <- cfg$priors[match(SPARING_KEYS, cfg$priors$key), ]
  for (k in MORT_SITE_KEYS) cfg$params[[k]] <- 0
  cfg
}

a <- commandArgs(TRUE); slug <- a[1]
root <- normalizePath(".."); cfg <- sparing_config(slug, root); fac <- morris_factors(cfg$priors)
SPARING_FIXED <- c("sparing_floor", "sparing_half_life", "sparing_half_life_sd")
set <- if ("--set" %in% a) { kv <- strsplit(strsplit(a[match("--set", a) + 1L], ",")[[1]], "=")
  setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1)) } else numeric(0)
if (!all(names(set) %in% SPARING_FIXED)) stop("--set only takes ", paste(SPARING_FIXED, collapse = ", "))
for (k in names(set)) cfg$params[[k]] <- set[[k]]
out <- file.path("results/abc_sparing", paste0(slug, if (length(set)) paste0("_", paste0(sub("sparing_", "", names(set)), set, collapse = "_")))); dir.create(out, recursive = TRUE, showWarnings = FALSE)
tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))

if ("--sim" %in% a) {
  n <- as.integer(a[match("--sim", a) + 1L]); cores <- as.integer(a[match("--sim", a) + 2L])
  off <- if ("--offset" %in% a) as.integer(a[match("--offset", a) + 1L]) else 0L
  set.seed(SPARING_SEED[[slug]])
  U <- matrix(stats::runif(5000L * nrow(fac)), ncol = nrow(fac), dimnames = list(NULL, fac$key))
  U <- U[off + seq_len(n), , drop = FALSE]                 # draws k+1..k+n of one fixed sequence
  t0 <- Sys.time()
  run_prior_survey(slug, cfg, tab, results_dir = out, seed = SPARING_SEED[[slug]], cores = cores,
                   run_fn = fit_survey_run, units = U, offset = off, seed_step = 2e5)
  message("elapsed ", round(difftime(Sys.time(), t0, units = "secs")), " s")
}

if ("--abc" %in% a) {
  tol <- if ("--tol" %in% a) as.numeric(a[match("--tol", a) + 1L]) else 0.1
  res <- lapply(list.files(file.path(out, "draws"), "\\.rds$", full.names = TRUE), readRDS)
  d <- prior_table(res, out); d <- d[is.na(d$error), ]
  d <- mort_derive(d)
  z <- unlist(mort_derive(as.list(fit_targets(slug, root = root)$z)))[SPARING_STATS[[slug]]]
  r <- mort_abc(d, rep(1 / nrow(d), nrow(d)), fac, z, tol, SPARING_WEIGHTS[[slug]])
  for (k in MORT_SITE_KEYS) r$post[[k]] <- 0
  for (k in names(set)) r$post[[k]] <- set[[k]]
  utils::write.csv(r$post, file.path(out, "posterior.csv"), row.names = FALSE)
  pw <- r$post$weight
  s <- t(vapply(fac$key, function(k) {
    u <- (r$post[[k]] - fac$min[fac$key == k]) / (fac$max[fac$key == k] - fac$min[fac$key == k])
    c(wq(r$post[[k]], pw, c(0.1, 0.5, 0.9)), unit_med = wq(u, pw, 0.5))
  }, numeric(4)))
  colnames(s) <- c("q10", "q50", "q90", "unit_median")
  ps <- t(vapply(names(z), function(j) c(obs = unname(z[j]), wq(r$stats[[j]], pw, c(0.1, 0.5, 0.9))), numeric(4)))
  colnames(ps) <- c("obs", "acc_q10", "acc_q50", "acc_q90")
  sink(file.path(out, "summary.txt"))
  cat(slug, ": ABC with episodic sparing (notes T61); statistics:", paste(names(z), collapse = ", "), "\n")
  cat("draws", r$n, "  accepted", nrow(r$post), "(tol", tol, ")  posterior ESS", round(r$ess), "\n\n")
  cat("posterior, adjusted (weighted 10/50/90%; unit-scale median)\n"); print(signif(s, 3))
  cat("\naccepted draws' own statistics against field (weighted, before adjustment)\n"); print(round(ps, 3))
  sink(); cat(readLines(file.path(out, "summary.txt")), sep = "\n")
  if ("--check" %in% a) {
    n <- as.integer(a[match("--check", a) + 1L]); cores <- as.integer(a[match("--check", a) + 2L])
    set.seed(MORT_CHECK_SEED)
    pick <- sample.int(nrow(r$post), n, replace = TRUE, prob = pw)
    U <- wave_units(r$post[pick, ], fac)
    unlink(file.path(out, "check"), recursive = TRUE)        # cached runs would belong to an earlier fit
    pc <- run_prior_survey(slug, cfg, tab, results_dir = file.path(out, "check"), seed = MORT_CHECK_SEED,
                           cores = cores, run_fn = fit_survey_run, units = U, seed_step = 2e5)
    pc <- mort_derive(pc); allz <- unlist(mort_derive(as.list(fit_targets(slug, root = root)$z)))
    qs <- t(vapply(names(allz), function(j) c(obs = unname(allz[j]), stats::quantile(pc[[j]], c(0.1, 0.5, 0.9), na.rm = TRUE)),
                   numeric(4)))
    sink(file.path(out, "check.txt"))
    cat(slug, ": posterior predictive check, fresh seeds,", nrow(pc), "draws; fitted:", paste(names(z), collapse = ", "), "\n")
    print(round(qs, 3)); sink(); cat(readLines(file.path(out, "check.txt")), sep = "\n")
  }
}
