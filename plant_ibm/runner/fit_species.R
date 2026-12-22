# runner/fit_species.R
#
# The shared fit (docs/design_shared_fit.md; notes T70-T72): rejection ABC with local-linear
# adjustment (mort_abc()) on draws from the priors of the fitted keys, for any species with a `fit`
# block in species/<sp>_validation.yaml. All other parameters stay at the species file's values, so
# the stand before the fitted parameters act does not depend on the draw and is cached.
#
# SPIN-UP CACHE
#   Each simulated draw belongs to one of FIT_POOL spin-up sets (j = (draw seed %/% 2e5) mod
#   FIT_POOL, i.e. draw number mod FIT_POOL, as run_prior_survey() gives draw i the seed seed + i * 2e5).
#   In set j, stand k draws its cell and runs its spin-up from seed pool_base + j * 1e6 + k, so the
#   stand at the end of the spin-up is the same for every draw in the set and is computed once
#   (<out_root>/cache/<slug>_<hash>/). The years after use the draw's own seeds. The cache directory
#   is keyed by a hash of the fixed parameters, so a changed species file cannot reuse a stale stand.
#   Checks use a different pool_base, so they run on fresh stands.
#
# Usage (from plant_ibm/):
#   Rscript runner/fit_species.R <slug> <stage> --sim <n> <cores>        # draws 1..n
#   Rscript runner/fit_species.R <slug> <stage> --abc [--tol 0.05] [--check <n> <cores>]
#   Rscript runner/fit_species.R <slug> <stage> --bench <cores>          # time 2 draws (cold, warm)
# Stages are those of the species' fit block (e.g. A, B). Output: results/fit/<slug>_<stage>/
#   {draws/, prior_draws.csv, posterior.csv, summary.txt, check.txt}. runner/fit_simple.R is the old
#   entry point (results/fit_simple/, with simple_variant()).

suppressMessages({ for (f in list.files("R", full.names = TRUE)) source(f)
  source("runner/params_utils.R"); source("runner/site_params.R"); source("runner/olney_validation.R")
  source("runner/survey_sites.R"); source("../scripts/targets.R"); source("runner/morris_survey.R")
  source("runner/prior_survey.R"); source("runner/fit_survey.R"); source("runner/abc_waves.R")
  source("runner/fit_mortality.R"); source("runner/species_fit.R"); source("runner/simple_model.R")
  source("runner/pegg_sites.R"); source("runner/pegg_fit.R") })

fit_species_cli <- function(a, out_root = "results/fit", variant = identity) {
  slug <- a[1]; stage <- a[2]
  root <- normalizePath(".."); spec <- fit_spec(slug, stage, root)
  cfg <- fit_config(spec, root, variant); fac <- morris_factors(cfg$priors)
  zall <- fit_observed(spec, root)
  tab <- fit_sites_table(cfg); run_fn <- fit_run_fn(spec); design <- fit_design(spec, root)
  out <- file.path(out_root, paste0(slug, "_", stage)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  cache <- file.path(out_root, "cache", paste0(slug, "_", fit_hash(cfg$params, fac$key)))
  sargs <- list(cache_dir = cache, pool_base = FIT_POOL_BASE)
  nseed <- spec$seed

  if ("--bench" %in% a) {
    for (rep in 1:2) {
      t0 <- Sys.time()
      st <- run_fn(slug, cfg$params, morris_values(rep(0.5, nrow(fac)), fac), tab,
                   design, nseed + 1e6 * FIT_POOL, sargs)
      message(sprintf("draw %d (%s cache): %.1f s", rep, if (rep == 1) "cold" else "warm",
                      as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
    print(round(st, 3))
  }

  if ("--sim" %in% a) {
    n <- as.integer(a[match("--sim", a) + 1L]); cores <- as.integer(a[match("--sim", a) + 2L])
    set.seed(nseed)
    U <- matrix(stats::runif(n * nrow(fac)), ncol = nrow(fac), dimnames = list(NULL, fac$key))
    # Warm the cache first, one draw per pool set, so workers do not build the same stand twice.
    warm <- seq_len(min(n, FIT_POOL))
    t0 <- Sys.time()
    run_prior_survey(slug, cfg, tab, results_dir = out, seed = nseed, cores = min(cores, length(warm)),
                     design = design, run_fn = run_fn, units = U[warm, , drop = FALSE], seed_step = 2e5, survey_args = sargs)
    if (n > length(warm))
      run_prior_survey(slug, cfg, tab, results_dir = out, seed = nseed, cores = cores, design = design, run_fn = run_fn,
                       units = U[-warm, , drop = FALSE], offset = length(warm), seed_step = 2e5, survey_args = sargs)
    message("elapsed ", round(difftime(Sys.time(), t0, units = "secs")), " s")
  }

  if ("--abc" %in% a) {
    tol <- if ("--tol" %in% a) as.numeric(a[match("--tol", a) + 1L]) else 0.05
    res <- lapply(list.files(file.path(out, "draws"), "\\.rds$", full.names = TRUE), readRDS)
    d <- prior_table(res, out); d <- d[is.na(d$error), ]
    z <- zall[spec$stats]
    r <- mort_abc(d, rep(1 / nrow(d), nrow(d)), fac, z, tol)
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
    cat(slug, "stage", stage, ": ABC, simulator", spec$simulator, "(docs/design_shared_fit.md); statistics:",
        paste(names(z), collapse = ", "), "\n")
    cat("draws", r$n, "  accepted", nrow(r$post), "(tol", tol, ")  posterior ESS", round(r$ess),
        "  smallest distance", round(min(r$post$dist), 2), "\n\n")
    cat("posterior, adjusted (weighted 10/50/90%; unit-scale median)\n"); print(signif(s, 3))
    cat("\naccepted draws' own statistics against field (weighted, before adjustment)\n"); print(round(ps, 3))
    sink(); cat(readLines(file.path(out, "summary.txt")), sep = "\n")
    if ("--check" %in% a) {
      n <- as.integer(a[match("--check", a) + 1L]); cores <- as.integer(a[match("--check", a) + 2L])
      set.seed(spec$check_seed)
      pick <- sample.int(nrow(r$post), n, replace = TRUE, prob = pw)
      U <- wave_units(r$post[pick, ], fac)
      unlink(file.path(out, "check"), recursive = TRUE)
      cargs <- list(cache_dir = cache, pool_base = FIT_CHECK_POOL_BASE, olney = "olney_stand" %in% names(spec$checks))
      pc <- run_prior_survey(slug, cfg, tab, results_dir = file.path(out, "check"), seed = spec$check_seed,
                             cores = cores, design = fit_design(spec, root, check = TRUE), run_fn = run_fn,
                             units = U, seed_step = 2e5, survey_args = cargs)
      zz <- c(zall, spec$checks)
      js <- intersect(names(zz), names(pc))
      qs <- t(vapply(js, function(j) c(obs = unname(zz[j]), stats::quantile(pc[[j]], c(0.1, 0.5, 0.9), na.rm = TRUE),
                                       within_50 = mean(abs(pc[[j]] - zz[j]) / zz[j] < 0.5, na.rm = TRUE)), numeric(5)))
      sink(file.path(out, "check.txt"))
      cat(slug, "stage", stage, ": fresh-seed check (fresh stands),", nrow(pc), "draws; fitted:", paste(names(z), collapse = ", "), "\n")
      print(round(qs, 3)); sink(); cat(readLines(file.path(out, "check.txt")), sep = "\n")
    }
  }
  invisible(out)
}

if (sys.nframe() == 0L) fit_species_cli(commandArgs(TRUE))
