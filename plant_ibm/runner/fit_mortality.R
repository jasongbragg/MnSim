# runner/fit_mortality.R
#
# Mortality-only fit (notes T61): ABC on the statistics about numbers of plants, ignoring the crown
# statistics (transparency), on the draws already simulated by the waves (runner/abc_waves.R).
#
# The waves after the first sampled uniformly inside regions cut with all statistics, crowns
# included, so the pooled draws are not a sample from the prior. Each draw gets an importance
# weight 1 / q(x), with q the mixture of the sampling stages: stage s put n_s draws uniformly in
# region R_s (volume v_s, the kept share of the prior), q(x) = sum_s (n_s / N) 1[x in R_s] / v_s.
# The regions are rebuilt exactly from the saved cuts (wave_in_region()).
#
# ABC: statistics on the logit scale (wave_logit()), scaled by their median absolute deviation;
# accept the nearest share 'tol' of draws; weight each by Epanechnikov kernel x importance weight;
# local-linear adjustment (Beaumont et al. 2002) on logit-transformed parameters within the prior
# bounds, fitted by weighted least squares.
#
# Usage (from plant_ibm/): Rscript runner/fit_mortality.R <slug> [--tol 0.1] [--check <n> <cores>]
#   writes results/abc_mortality/<slug>/{posterior.csv, summary.txt}
#   --nosite <thr>: no between-site variation (notes T61, user 2026-12-17). Fit only on the draws
#   whose site spreads (MORT_SITE_KEYS) are both below thr, leave those keys out of the adjustment
#   and set them to 0 in the posterior; writes to results/abc_mortality/<slug>/nosite/.
#   --stats a,b: fit only these statistics; output directory gets the suffix _a+b.

if (!exists("wave_in_region")) source(file.path("runner", "abc_waves.R"))

MORT_CHECK_SEED <- 20261217L

# Persistent between-site spreads (T30, T52), fixed at 0 by --nosite.
MORT_SITE_KEYS <- c("rust_site_sd", "damage_tolerance_site_sd")

MORT_STATS <- list(
  r_rubescens  = c("cum_dead_2016", "olney_stand"),
  r_psidioides = c("P1_mean_dead", "P1_share_none", "P1_share_tail", "P2_share_extinct"))

# Weights on the squared terms of the ABC distance (notes T61, user 2026-12-17: the last survey
# word at a site counts most). R. rubescens v2 (cumulative loss 2, Olney 1, 2014 statistics 0.5
# each) still gave a 2016 loss of 0.13 on fresh seeds (field 0.42); v3 fits the 2016 cumulative
# loss and the Olney stand only, the 2014 statistics kept as checks. Unlisted: equal weights.
MORT_WEIGHTS <- list(r_rubescens = c(cum_dead_2016 = 2, olney_stand = 1))

# Derived statistic: cumulative loss by the resurvey, 1 - (1 - S1 dead)(1 - S2), from the stored
# statistics (draws or field targets); NULL-safe for species without S2.
mort_derive <- function(x) {
  if (all(c("S1_mean_dead", "S2_dead_among_survivors") %in% names(x)))
    x[["cum_dead_2016"]] <- 1 - (1 - x[["S1_mean_dead"]]) * (1 - x[["S2_dead_among_survivors"]])
  x
}

# Sampling stages of each species' waves: directory, cuts that define the region, kept share.
# 'cuts' = waves whose cut.rds apply (region of wave k = cuts 2..k); share from the summaries.
mort_stages <- function(slug) {
  switch(slug,
    r_rubescens = list(list(dir = "wave1", cuts = integer(0)), list(dir = "wave2", cuts = 2L),
                       list(dir = "wave3", cuts = 2:3), list(dir = "final", cuts = 2:4)),
    r_psidioides = list(list(dir = "wave1", cuts = integer(0)), list(dir = "wave2", cuts = 2L),
                        list(dir = "wave3", cuts = 2:3)),
    stop("no stages for ", slug))
}

# One row per scored draw, from draws.csv or else the per-draw rds files; column 'stage'.
mort_load <- function(slug, base = "results/abc_waves") {
  st <- mort_stages(slug)
  do.call(rbind, lapply(seq_along(st), function(s) {
    dd <- file.path(base, slug, st[[s]]$dir)
    f <- file.path(dd, "draws.csv")
    x <- if (file.exists(f)) utils::read.csv(f) else {
      res <- lapply(list.files(file.path(dd, "draws"), "\\.rds$", full.names = TRUE), readRDS)
      td <- tempfile("mort_"); dir.create(td); prior_table(res, td)
    }
    x <- x[is.na(x$error), ]
    x$stage <- s
    x
  }))
}

# Kept share of the prior for the region of each stage: 1 for the prior, else from the cut of its
# last wave (the share recorded when that wave's candidates were drawn).
mort_shares <- function(slug, base = "results/abc_waves") {
  vapply(mort_stages(slug), function(s) {
    if (!length(s$cuts)) return(1)
    cu <- readRDS(file.path(base, slug, paste0("wave", max(s$cuts)), "cut.rds"))
    if (is.null(cu$kept_share)) {
      txt <- readLines(file.path(base, slug, paste0("wave", max(s$cuts)), "summary.txt"), 1L)
      as.numeric(sub(".*kept share of the prior ([0-9.]+).*", "\\1", txt))
    } else cu$kept_share
  }, 0)
}

# Importance weights 1/q(x), normalised to sum 1.
mort_weights <- function(d, fac, slug, base = "results/abc_waves") {
  st <- mort_stages(slug); v <- mort_shares(slug, base)
  U <- wave_units(d, fac)
  n <- tabulate(d$stage, length(st)); N <- sum(n)
  cuts_all <- lapply(sort(unique(unlist(lapply(st, `[[`, "cuts")))), function(k)
    readRDS(file.path(base, slug, paste0("wave", k), "cut.rds")))
  names(cuts_all) <- sort(unique(unlist(lapply(st, `[[`, "cuts"))))
  q <- rep(0, nrow(d))
  for (s in seq_along(st)) {
    inside <- if (!length(st[[s]]$cuts)) rep(TRUE, nrow(d)) else wave_in_region(cuts_all[as.character(st[[s]]$cuts)], U)
    q <- q + (n[s] / N) * inside / v[s]
  }
  if (any(q <= 0)) stop("a draw lies outside the region it was sampled from")
  w <- 1 / q
  w / sum(w)
}

# Weighted rejection + local-linear ABC. Returns accepted draws with adjusted parameters (natural
# scale) and their weights.
mort_abc <- function(d, w, fac, z, tol = 0.1, sw = NULL) {
  if (is.null(sw)) sw <- stats::setNames(rep(1, length(z)), names(z))
  S <- vapply(names(z), function(j) wave_logit(d[[j]]), numeric(nrow(d)))
  ok <- stats::complete.cases(S)
  d <- d[ok, ]; w <- w[ok]; S <- S[ok, , drop = FALSE]
  sc <- apply(S, 2, stats::mad); sc[sc == 0] <- 1
  zs <- wave_logit(z)
  dist <- sqrt(rowSums(sweep(sweep(sweep(S, 2, zs), 2, sc, "/")^2, 2, sw[names(z)], "*")))
  h <- stats::quantile(dist, tol)
  acc <- which(dist <= h)
  kw <- 1 - (dist[acc] / h)^2
  ww <- kw * w[acc]; ww <- ww / sum(ww)
  lo <- fac$min; hi <- fac$max
  P <- as.matrix(d[acc, fac$key, drop = FALSE])
  eps <- 1e-6 * (hi - lo)
  Pt <- vapply(seq_along(fac$key), function(j) stats::qlogis((pmin(pmax(P[, j], lo[j] + eps[j]), hi[j] - eps[j]) - lo[j]) / (hi[j] - lo[j])), numeric(nrow(P)))
  Pt <- matrix(Pt, nrow(P))
  X <- sweep(S[acc, , drop = FALSE], 2, zs)
  fit <- stats::lm.wfit(cbind(1, X), Pt, ww)
  B <- as.matrix(fit$coefficients)[-1, , drop = FALSE]
  B[is.na(B)] <- 0
  adj <- Pt - X %*% B
  Padj <- vapply(seq_along(fac$key), function(j) lo[j] + (hi[j] - lo[j]) * stats::plogis(adj[, j]), numeric(nrow(P)))
  Padj <- matrix(Padj, nrow(P), dimnames = list(NULL, fac$key))
  list(post = data.frame(i = d$i[acc], seed = d$seed[acc], Padj, weight = ww, dist = dist[acc], check.names = FALSE),
       unadj = data.frame(P, check.names = FALSE), stats = d[acc, names(z), drop = FALSE],
       ess = 1 / sum(ww^2), ess_is = 1 / sum(w^2), n = nrow(d), h = unname(h))
}

wq <- function(x, w, p) { o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w); vapply(p, function(pp) x[which(cw >= pp)[1]], 0) }

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); slug <- a[1]
  tol <- if ("--tol" %in% a) as.numeric(a[match("--tol", a) + 1L]) else 0.1
  suppressMessages({ for (f in list.files("R", full.names = TRUE)) source(f)
    source("runner/params_utils.R"); source("runner/site_params.R"); source("runner/olney_validation.R")
    source("runner/survey_sites.R"); source("../scripts/targets.R"); source("runner/morris_survey.R")
    source("runner/prior_survey.R"); source("runner/fit_survey.R") })
  root <- normalizePath("..")
  cfg <- fit_config(slug, root = root); fac <- morris_factors(cfg$priors)
  # --stats a,b: fit these statistics instead of MORT_STATS (e.g. the mean share dead only).
  stats_use <- if ("--stats" %in% a) strsplit(a[match("--stats", a) + 1L], ",")[[1]] else MORT_STATS[[slug]]
  z <- mort_derive(as.list(fit_targets(slug, root = root)$z)); z <- unlist(z)[stats_use]
  d <- mort_derive(mort_load(slug)); w <- mort_weights(d, fac, slug)
  out <- file.path("results/abc_mortality", slug)
  fac_all <- fac
  if ("--nosite" %in% a) {
    thr <- as.numeric(a[match("--nosite", a) + 1L])
    keep <- Reduce(`&`, lapply(MORT_SITE_KEYS, function(k) d[[k]] < thr))
    d <- d[keep, ]; w <- w[keep] / sum(w[keep])
    fac <- fac[!fac$key %in% MORT_SITE_KEYS, ]
    out <- file.path(out, "nosite")
  }
  if ("--stats" %in% a) out <- paste0(out, "_", paste(stats_use, collapse = "+"))
  r <- mort_abc(d, w, fac, z, tol, MORT_WEIGHTS[[slug]])
  if ("--nosite" %in% a) {
    for (k in MORT_SITE_KEYS) r$post[[k]] <- 0
    r$post <- r$post[, c("i", "seed", fac_all$key, "weight", "dist")]
    fac <- fac_all
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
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
  cat(slug, ": mortality-only ABC (notes T61); statistics:", paste(names(z), collapse = ", "), "\n")
  if (!is.null(MORT_WEIGHTS[[slug]])) cat("distance weights:", paste(names(MORT_WEIGHTS[[slug]]), MORT_WEIGHTS[[slug]], sep = " = ", collapse = ", "), "\n")
  cat("draws", r$n, " by stage", paste(tabulate(d$stage), collapse = "/"), " importance ESS", round(r$ess_is),
      "  accepted", nrow(r$post), "(tol", tol, ")  posterior ESS", round(r$ess), "\n\n")
  cat("posterior, adjusted (weighted 10/50/90%; unit-scale median: 0 = prior min, 1 = prior max)\n"); print(signif(s, 3))
  cat("\naccepted draws' own statistics against field (weighted, before adjustment)\n"); print(round(ps, 3))
  sink()
  cat(readLines(file.path(out, "summary.txt")), sep = "\n")
  # --check n cores: posterior predictive check with fresh seeds (T61 step 2). n draws resampled by
  # weight from the adjusted posterior, each simulated once with a new seed (MORT_CHECK_SEED).
  if ("--check" %in% a) {
    n <- as.integer(a[match("--check", a) + 1L]); cores <- as.integer(a[match("--check", a) + 2L])
    set.seed(MORT_CHECK_SEED)
    pick <- sample.int(nrow(r$post), n, replace = TRUE, prob = pw)
    U <- wave_units(r$post[pick, ], fac)
    tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))
    pc <- run_prior_survey(slug, cfg, tab, results_dir = file.path(out, "check"), seed = MORT_CHECK_SEED,
                           cores = cores, run_fn = fit_survey_run, units = U, seed_step = 2e5)
    pc <- mort_derive(pc); allz <- unlist(mort_derive(as.list(fit_targets(slug, root = root)$z)))
    qs <- t(vapply(names(allz), function(j) c(obs = unname(allz[j]), stats::quantile(pc[[j]], c(0.1, 0.5, 0.9), na.rm = TRUE),
                                             share_within_50 = mean(abs(pc[[j]] - allz[j]) / allz[j] < 0.5, na.rm = TRUE)), numeric(5)))
    sink(file.path(out, "check.txt"))
    cat(slug, ": posterior predictive check, fresh seeds,", nrow(pc), "draws; fitted:", paste(names(z), collapse = ", "),
        "\n(other statistics shown for information, not fitted)\n"); print(round(qs, 3))
    sink(); cat(readLines(file.path(out, "check.txt")), sep = "\n")
  }
}
