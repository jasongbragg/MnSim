# runner/fit_simple.R
#
# The average-decline model (docs/design_average_decline_model.md; notes T64): the M. nodosa
# rust hazard (instant mode) times an exposure lag, flowering suppression off (as M. nodosa),
# fruit suppression kept, clonal stage kept, no between-site variation (stage A) or a site-varying
# lag (stage B). Fitted on mean statistics only, with all other parameters at the species file's
# values, so the pre-rust spin-up does not depend on the draw and is cached.
#
# SPIN-UP CACHE
#   Each simulated survey belongs to one of POOL spin-up sets (j = (survey seed %/% 2e5) mod POOL,
#   i.e. draw number mod POOL, as run_prior_survey() gives draw i the seed seed + i * 2e5). In set j,
#   site k draws its cell and runs its 100-yr spin-up from seed pool_base + j * 1e6 + k (status
#   populations: + 100000 + k), so the stand at the end of 2009 is the same for every draw in the
#   set and is computed once (results/fit_simple/cache/<slug>_<hash>/). The years after rust use
#   the draw's own seeds (survey seed + k), as do the site effects. The cache directory is keyed by
#   a hash of the fixed parameters, so a changed species file cannot reuse a stale stand. Checks
#   use a different pool_base, so they run on fresh stands.
#
# Usage (from plant_ibm/):
#   Rscript runner/fit_simple.R <slug> <stage A|B> --sim <n> <cores>        # draws 1..n
#   Rscript runner/fit_simple.R <slug> <stage> --abc [--tol 0.05] [--check <n> <cores>]
#   Rscript runner/fit_simple.R <slug> <stage> --bench <cores>              # time 2 draws (cold, warm)
# Output: results/fit_simple/<slug>_<stage>/{draws/, prior_draws.csv, posterior.csv, summary.txt,
#   check.txt}

suppressMessages({ for (f in list.files("R", full.names = TRUE)) source(f)
  source("runner/params_utils.R"); source("runner/site_params.R"); source("runner/olney_validation.R")
  source("runner/survey_sites.R"); source("../scripts/targets.R"); source("runner/morris_survey.R")
  source("runner/prior_survey.R"); source("runner/fit_survey.R"); source("runner/abc_waves.R")
  source("runner/fit_mortality.R"); source("runner/simple_model.R") })

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); slug <- a[1]; stage <- a[2]
  if (!stage %in% names(SIMPLE_KEYS)) stop("stage must be A or B")
  root <- normalizePath(".."); cfg <- simple_config(slug, stage, root); fac <- morris_factors(cfg$priors)
  tab <- simple_sites_table(cfg)
  out <- file.path("results/fit_simple", paste0(slug, "_", stage)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  cache <- file.path("results/fit_simple/cache", paste0(slug, "_", simple_hash(cfg$params, fac$key)))
  sargs <- list(cache_dir = cache, pool_base = SIMPLE_POOL_BASE)
  nseed <- SIMPLE_SEED[[slug]] + if (stage == "B") 7L else 0L

  if ("--bench" %in% a) {
    for (rep in 1:2) {
      t0 <- Sys.time()
      st <- simple_run(slug, cfg$params, morris_values(rep(0.5, nrow(fac)), fac), tab,
                       observed_targets(slug, root)$design, nseed + 1e6 * SIMPLE_POOL, sargs)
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
    warm <- seq_len(min(n, SIMPLE_POOL))
    t0 <- Sys.time()
    run_prior_survey(slug, cfg, tab, results_dir = out, seed = nseed, cores = min(cores, length(warm)),
                     run_fn = simple_run, units = U[warm, , drop = FALSE], seed_step = 2e5, survey_args = sargs)
    if (n > length(warm))
      run_prior_survey(slug, cfg, tab, results_dir = out, seed = nseed, cores = cores, run_fn = simple_run,
                       units = U[-warm, , drop = FALSE], offset = length(warm), seed_step = 2e5, survey_args = sargs)
    message("elapsed ", round(difftime(Sys.time(), t0, units = "secs")), " s")
  }

  if ("--abc" %in% a) {
    tol <- if ("--tol" %in% a) as.numeric(a[match("--tol", a) + 1L]) else 0.05
    res <- lapply(list.files(file.path(out, "draws"), "\\.rds$", full.names = TRUE), readRDS)
    d <- prior_table(res, out); d <- d[is.na(d$error), ]
    zall <- unlist(mort_derive(as.list(fit_targets(slug, root = root)$z)))
    z <- zall[SIMPLE_STATS[[stage]][[slug]]]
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
    cat(slug, "stage", stage, ": average-decline model ABC (notes T64); statistics:", paste(names(z), collapse = ", "), "\n")
    cat("draws", r$n, "  accepted", nrow(r$post), "(tol", tol, ")  posterior ESS", round(r$ess),
        "  smallest distance", round(min(r$post$dist), 2), "\n\n")
    cat("posterior, adjusted (weighted 10/50/90%; unit-scale median)\n"); print(signif(s, 3))
    cat("\naccepted draws' own statistics against field (weighted, before adjustment)\n"); print(round(ps, 3))
    sink(); cat(readLines(file.path(out, "summary.txt")), sep = "\n")
    if ("--check" %in% a) {
      n <- as.integer(a[match("--check", a) + 1L]); cores <- as.integer(a[match("--check", a) + 2L])
      set.seed(SIMPLE_CHECK_SEED)
      pick <- sample.int(nrow(r$post), n, replace = TRUE, prob = pw)
      U <- wave_units(r$post[pick, ], fac)
      unlink(file.path(out, "check"), recursive = TRUE)
      cargs <- list(cache_dir = cache, pool_base = SIMPLE_CHECK_POOL_BASE, olney = TRUE)
      pc <- run_prior_survey(slug, cfg, tab, results_dir = file.path(out, "check"), seed = SIMPLE_CHECK_SEED,
                             cores = cores, run_fn = simple_run, units = U, seed_step = 2e5, survey_args = cargs)
      js <- intersect(c(names(zall), "olney_stand"), names(pc))
      zz <- c(zall, olney_stand = 0.533)
      qs <- t(vapply(js, function(j) c(obs = unname(zz[j]), stats::quantile(pc[[j]], c(0.1, 0.5, 0.9), na.rm = TRUE),
                                       within_50 = mean(abs(pc[[j]] - zz[j]) / zz[j] < 0.5, na.rm = TRUE)), numeric(5)))
      sink(file.path(out, "check.txt"))
      cat(slug, "stage", stage, ": fresh-seed check (fresh stands),", nrow(pc), "draws; fitted:", paste(names(z), collapse = ", "), "\n")
      print(round(qs, 3)); sink(); cat(readLines(file.path(out, "check.txt")), sep = "\n")
    }
  }
}
