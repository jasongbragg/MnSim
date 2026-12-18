# runner/abc_waves.R
#
# Calibration in waves (docs/design_calibration_waves.md; notes T59): history matching with GAM
# emulators, then one rejection ABC with regression adjustment in the region kept. No SMC.
#
# DESIGN
#   - Parameters on the unit scale of their uniform priors (fit set FIT_KEYS, runner/fit_survey.R).
#   - Statistics on the logit scale, clamped to [0.005, 0.995].
#   - Wave k (k >= 2): one GAM per fitted statistic on all draws of waves 1..k-1 (an additive
#     smooth per parameter plus tensor interactions for the pairs in WAVE_PAIRS). For a parameter
#     set x, implausibility I_j(x) = |mu_j(x) - z_j| / sqrt(se_j(x)^2 + sigma_j^2 + tau_j^2), with
#     sigma_j the GAM's residual sd (the model's own noise) and tau_j^2 the field sampling variance
#     (delta method) plus a model discrepancy (0.1 on the logit scale). Cut: the rank-th largest
#     I_j at most 3 in wave 2 (rank 2). From wave 3 a joint score (user 2026-12-14): e' V^-1 e with
#     V the residual correlation scaled by sigma plus diag(se^2 + tau^2), cut at the chi-squared
#     99.5% quantile. The kept region is the intersection of every
#     wave's cut, so it is rebuilt from the saved cuts (wave<k>/cut.rds).
#   - Sample: 200,000 uniform candidates (seeded), keep those inside the region, simulate n of them.
#     Kept candidates are uniform on the region because the prior is uniform.
#   - Final: m draws uniform in the last region, then abc::abc (loclinear, parameters on the logit
#     of their prior range), with the boundary, coverage and predictive checks.
#   - Wave 1 is the T58 check, copied in by --init (R. psidioides: the T60 rescore).
#
# USAGE (from plant_ibm/)
#   Rscript runner/abc_waves.R r_rubescens --init results/focused_t58/rr/prior_draws.csv
#   Rscript runner/abc_waves.R r_rubescens --wave 2 --n 1000 --cores 7   # --dry: cut and sample only
#   Rscript runner/abc_waves.R r_rubescens --final 5000 --cores 7      # after the last wave
#   Rscript runner/abc_waves.R r_rubescens --abc                        # rejection on the final draws
# Output: results/abc_waves/<slug>/wave<k>/ (draws.csv, cut.rds, candidates.csv, summary.txt), final/.

WAVE_CUTOFF   <- 3
WAVE_JOINT_LEVEL <- 0.995     # joint cut from wave 3: chi-squared quantile (user 2026-12-14, T59)
WAVE_TAU      <- 0.1          # model discrepancy, logit scale (user 2026-12-14, T59)
WAVE_CAND     <- 200000L
WAVE_CLAMP    <- c(0.005, 0.995)
WAVE_PAIRS    <- list(c("damage_tolerance", "damage_tolerance_site_sd"),
                      c("damage_tolerance", "damage_reserve"),
                      c("damage_gain_dose_response__max_effect", "damage_recovery"))

# predict() on a gam read back from cut.rds needs mgcv's S3 methods registered (else predict.glm).
if (!requireNamespace("mgcv", quietly = TRUE)) stop("abc_waves.R needs the mgcv package")

wave_logit <- function(p) stats::qlogis(pmin(pmax(p, WAVE_CLAMP[1]), WAVE_CLAMP[2]))

# Field sd on the proportion scale -> logit scale (delta method, p kept in [0.05, 0.95]); plus discrepancy.
wave_tau <- function(z, sd_p, discrepancy = WAVE_TAU) {
  q <- pmin(pmax(z, 0.05), 0.95)
  sqrt((sd_p / (q * (1 - q)))^2 + discrepancy^2)
}

# Parameter values -> unit scale of the priors (fac: morris_factors()).
wave_units <- function(d, fac) {
  u <- vapply(seq_len(nrow(fac)), function(j) (d[[fac$key[j]]] - fac$min[j]) / (fac$max[j] - fac$min[j]),
              numeric(nrow(d)))
  u <- matrix(u, nrow(d), dimnames = list(NULL, fac$key))
  pmin(pmax(u, 0), 1)
}

wave_formula <- function(keys, k = 6L) {
  sm <- paste0("s(", keys, ", k = ", k, ")")
  pr <- Filter(function(p) all(p %in% keys), WAVE_PAIRS)
  ti <- vapply(pr, function(p) sprintf("ti(%s, %s, k = c(4, 4))", p[1], p[2]), "")
  stats::as.formula(paste("y ~", paste(c(sm, ti), collapse = " + ")))
}

# One GAM per statistic. U: unit matrix; Y: statistics (proportion scale), columns = statistics.
wave_emulate <- function(U, Y, k = 6L) {
  f <- wave_formula(colnames(U), k)
  lapply(stats::setNames(colnames(Y), colnames(Y)), function(j) {
    dat <- data.frame(U, y = wave_logit(Y[, j]))
    dat <- dat[is.finite(dat$y), ]
    m <- mgcv::gam(f, data = dat, method = "REML")
    list(gam = m, sigma = sqrt(m$sig2), r2 = summary(m)$r.sq, n = nrow(dat))
  })
}

# Implausibility matrix (rows = parameter sets, columns = statistics).
wave_implausibility <- function(ems, U, z, tau) {
  nd <- as.data.frame(U)
  I <- vapply(names(ems), function(j) {
    pr <- stats::predict(ems[[j]]$gam, newdata = nd, se.fit = TRUE)
    as.vector(abs(pr$fit - wave_logit(z[[j]])) / sqrt(pr$se.fit^2 + ems[[j]]$sigma^2 + tau[[j]]^2))
  }, numeric(nrow(nd)))
  matrix(I, nrow(nd), dimnames = list(NULL, names(ems)))     # a matrix also for one row
}

# The rank-th largest implausibility per row (rank 1 = maximum).
wave_score <- function(I, rank = 1L)
  apply(as.matrix(I), 1, function(r) sort(r, decreasing = TRUE)[min(rank, length(r))])

wave_cut <- function(ems, z, tau, rank, cutoff = WAVE_CUTOFF)
  list(type = "max", ems = ems, z = z, tau = tau, rank = rank, cutoff = cutoff)

# Correlation of the emulators' residuals over the training draws (rows with every statistic),
# forced positive definite. The model's own noise is shared between statistics (same sites,
# same Olney draw), so this carries information the one-at-a-time cut wastes.
wave_resid_cor <- function(ems, U, Y) {
  R <- vapply(names(ems), function(j) wave_logit(Y[, j]) -
                as.vector(stats::predict(ems[[j]]$gam, newdata = as.data.frame(U))), numeric(nrow(U)))
  R <- R[stats::complete.cases(R), , drop = FALSE]
  C <- stats::cor(R)
  e <- eigen(C, symmetric = TRUE); C <- e$vectors %*% diag(pmax(e$values, 1e-3)) %*% t(e$vectors)
  C <- stats::cov2cor(C); dimnames(C) <- list(names(ems), names(ems)); C
}

# Joint cut: the emulators, the residual correlation, and the chi-squared cut-off at 'level'.
wave_cut_joint <- function(ems, z, tau, rcor, level = WAVE_JOINT_LEVEL)
  list(type = "joint", ems = ems, z = z, tau = tau, rcor = rcor, level = level,
       cutoff = stats::qchisq(level, length(z)))

# Joint implausibility per row: e' V^-1 e, e = mu - z (logit), V = D rcor D + diag(se^2 + tau^2),
# D = diag(sigma) (the model's own noise, correlated); emulator and field variances independent.
wave_implausibility_joint <- function(cu, U) {
  nd <- as.data.frame(U); js <- names(cu$ems)
  pr <- lapply(js, function(j) stats::predict(cu$ems[[j]]$gam, newdata = nd, se.fit = TRUE))
  E  <- vapply(seq_along(js), function(k) as.vector(pr[[k]]$fit) - wave_logit(cu$z[[js[k]]]), numeric(nrow(nd)))
  SE <- vapply(pr, function(x) as.vector(x$se.fit), numeric(nrow(nd)))
  E <- matrix(E, nrow(nd)); SE <- matrix(SE, nrow(nd))
  sg <- vapply(cu$ems, `[[`, 0, "sigma")
  S0 <- cu$rcor * outer(sg, sg); tau2 <- unname(cu$tau[js])^2
  vapply(seq_len(nrow(nd)), function(i) {
    L <- chol(S0 + diag(SE[i, ]^2 + tau2, length(js)))
    sum(backsolve(L, E[i, ], transpose = TRUE)^2)
  }, 0)
}

# The score a cut compares with its cut-off (rows of U).
wave_cut_score <- function(cu, U) {
  if (identical(cu$type, "joint")) return(wave_implausibility_joint(cu, U))
  wave_score(wave_implausibility(cu$ems, U, cu$z, cu$tau), cu$rank)
}

# TRUE for rows of U inside every cut (applied in order, each only on survivors).
wave_in_region <- function(cuts, U) {
  keep <- rep(TRUE, nrow(U))
  for (cu in cuts) {
    i <- which(keep); if (!length(i)) break
    keep[i] <- wave_cut_score(cu, U[i, , drop = FALSE]) <= cu$cutoff
  }
  keep
}

# Uniform candidates in the region; returns the kept share and n of them (or all if fewer).
wave_sample <- function(cuts, keys, n, seed, n_cand = WAVE_CAND) {
  set.seed(seed)
  U <- matrix(stats::runif(n_cand * length(keys)), n_cand, dimnames = list(NULL, keys))
  keep <- wave_in_region(cuts, U)
  K <- U[keep, , drop = FALSE]
  pick <- if (nrow(K) > n) sort(sample.int(nrow(K), n)) else seq_len(nrow(K))
  list(units = K[pick, , drop = FALSE], kept_share = mean(keep), n_kept = sum(keep))
}

# Hold-out check of the emulators: refit on 90%, standardised errors on the other 10%.
wave_validate <- function(U, Y, seed = 1L, k = 6L) {
  set.seed(seed)
  te <- sample.int(nrow(U), ceiling(nrow(U) / 10))
  ems <- wave_emulate(U[-te, , drop = FALSE], Y[-te, , drop = FALSE], k)
  t(vapply(names(ems), function(j) {
    pr <- stats::predict(ems[[j]]$gam, newdata = as.data.frame(U[te, , drop = FALSE]), se.fit = TRUE)
    y <- wave_logit(Y[te, j]); ok <- is.finite(y)
    e <- (y[ok] - pr$fit[ok]) / sqrt(pr$se.fit[ok]^2 + ems[[j]]$sigma^2)
    c(r2 = ems[[j]]$r2, share_abs_over_3 = mean(abs(e) > 3), sd_std_err = stats::sd(e))
  }, numeric(3)))
}

# ---- Final rejection ABC ------------------------------------------------------

# d: draws (parameters as values, statistics on the proportion scale). Returns the abc object
# (parameters back-transformed by abc's logit on each prior's range).
wave_final_abc <- function(d, fac, z, tol = 0.03, method = "loclinear") {
  S <- vapply(names(z), function(j) wave_logit(d[[j]]), numeric(nrow(d)))
  ok <- stats::complete.cases(S)
  P <- as.matrix(d[ok, fac$key, drop = FALSE])
  abc::abc(target = wave_logit(z), param = P, sumstat = S[ok, , drop = FALSE], tol = tol, method = method,
           transf = rep("logit", nrow(fac)), logit.bounds = cbind(fac$min, fac$max))
}

# Coverage on pseudo-data: n_test draws in turn as if observed, ABC on the rest; share of the true
# values inside the central 80% and 95% intervals of the adjusted posterior, per parameter.
wave_coverage <- function(d, fac, stats_names, n_test = 30L, tol = 0.03, seed = 1L) {
  set.seed(seed)
  S <- vapply(stats_names, function(j) wave_logit(d[[j]]), numeric(nrow(d)))
  d <- d[stats::complete.cases(S), ]; S <- S[stats::complete.cases(S), , drop = FALSE]
  P <- as.matrix(d[, fac$key])
  idx <- sample.int(nrow(d), n_test)
  hit <- lapply(idx, function(i) {
    a <- suppressWarnings(abc::abc(target = S[i, ], param = P[-i, ], sumstat = S[-i, , drop = FALSE], tol = tol,
                                   method = "loclinear", transf = rep("logit", nrow(fac)),
                                   logit.bounds = cbind(fac$min, fac$max)))
    post <- if (is.null(a$adj.values)) a$unadj.values else a$adj.values
    q <- apply(post, 2, stats::quantile, c(0.025, 0.1, 0.9, 0.975))
    rbind(c80 = P[i, ] >= q[2, ] & P[i, ] <= q[3, ], c95 = P[i, ] >= q[1, ] & P[i, ] <= q[4, ])
  })
  list(c80 = colMeans(do.call(rbind, lapply(hit, function(h) h["c80", ]))),
       c95 = colMeans(do.call(rbind, lapply(hit, function(h) h["c95", ]))))
}

# ---- Driver -------------------------------------------------------------------

wave_dir <- function(slug, k, base = "results/abc_waves") file.path(base, slug, if (is.character(k)) k else paste0("wave", k))

# All draws of waves 1..k-1 that scored (no error).
wave_draws <- function(slug, upto, base = "results/abc_waves") {
  d <- do.call(rbind, lapply(seq_len(upto), function(k) {
    f <- file.path(wave_dir(slug, k, base), "draws.csv")
    if (!file.exists(f)) stop("missing ", f)
    x <- utils::read.csv(f); x$wave <- k; x
  }))
  d[is.na(d$error), ]
}

wave_cuts <- function(slug, upto, base = "results/abc_waves")
  lapply(seq(2L, length.out = max(0L, upto - 1L)), function(k) readRDS(file.path(wave_dir(slug, k, base), "cut.rds")))

# Run wave k: emulate on waves 1..k-1, cut, sample n, simulate them.
run_wave <- function(slug, k, n, cores, cfg, tab, tg, base = "results/abc_waves", simulate = TRUE) {
  stopifnot(k >= 2L)
  fac <- morris_factors(cfg$priors)
  d <- wave_draws(slug, k - 1L, base)
  U <- wave_units(d, fac)
  Y <- as.matrix(d[, names(tg$z), drop = FALSE])
  out <- wave_dir(slug, k, base); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  cf <- file.path(out, "cut.rds")
  if (file.exists(cf)) cu <- readRDS(cf) else {
    ems <- wave_emulate(U, Y); tau <- wave_tau(tg$z, tg$sd_p)
    cu <- if (k == 2L) wave_cut(ems, tg$z, tau, rank = 2L)        # wave 2: second-largest I (T59)
          else wave_cut_joint(ems, tg$z, tau, wave_resid_cor(ems, U, Y))   # wave 3 on: joint (user, T59)
    saveRDS(cu, cf)
  }
  cuts <- c(wave_cuts(slug, k - 1L, base), list(cu))
  smp <- wave_sample(cuts, fac$key, n, seed = FIT_SEED[[slug]] + 9000L + k)
  val <- wave_validate(U, Y)
  old_in <- sum(wave_cut_score(cu, U) <= cu$cutoff)
  sink(file.path(out, "summary.txt"))
  rule <- if (identical(cu$type, "joint")) sprintf("joint, chi-squared %g%% = %.2f", 100 * cu$level, cu$cutoff)
          else sprintf("rank %d at %g", cu$rank, cu$cutoff)
  cat(sprintf("%s wave %d: %d draws from waves 1-%d; cut %s; kept share of the prior %.5f (%d of %d)\n",
              slug, k, nrow(d), k - 1L, rule, smp$kept_share, smp$n_kept, WAVE_CAND))
  if (!is.null(cu$rcor)) { cat("residual correlation:\n"); print(round(cu$rcor, 2)) }
  cat("tau (logit):\n"); print(round(cu$tau, 3))
  cat("emulators: R^2, residual sd (logit), hold-out check\n")
  print(round(cbind(r2 = sapply(cu$ems, `[[`, "r2"), sigma = sapply(cu$ems, `[[`, "sigma"), val[, -1]), 3))
  cat("earlier draws inside the new cut:", old_in, "of", nrow(d), "\n")
  cat("kept candidates, parameter 10/50/90% (unit scale):\n")
  if (nrow(smp$units)) print(round(t(apply(smp$units, 2, stats::quantile, c(.1, .5, .9))), 2))
  sink()
  utils::write.csv(smp$units, file.path(out, "candidates.csv"), row.names = FALSE)
  message(paste(readLines(file.path(out, "summary.txt")), collapse = "\n"))
  if (!simulate || !nrow(smp$units)) return(invisible(smp))
  offset <- max(wave_draws_all_i(slug, k - 1L, base))
  tabd <- run_prior_survey(slug, cfg, tab, reps = nrow(smp$units), cores = cores, results_dir = out,
                           seed = FIT_SEED[[slug]] + 250000L, design = tg$design, units = smp$units,
                           offset = offset, seed_step = 2e5, run_fn = fit_survey_run)
  file.rename(file.path(out, "prior_draws.csv"), file.path(out, "draws.csv"))
  invisible(tabd)
}

# Draw numbers used so far (failed draws included), so later waves never reuse one.
# A wave cut but not simulated (--dry, e.g. the last cut before the final step) has no draws.csv.
wave_draws_all_i <- function(slug, upto, base = "results/abc_waves") {
  fs <- file.path(vapply(seq_len(upto), function(k) wave_dir(slug, k, base), ""), "draws.csv")
  unlist(lapply(fs[file.exists(fs)], function(f) utils::read.csv(f)$i))
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  opt <- function(name, default = NULL) { i <- match(name, a); if (is.na(i)) default else a[i + 1L] }
  slug <- a[1]
  suppressMessages({
    for (f in list.files("R", full.names = TRUE)) source(f)
    source("runner/params_utils.R"); source("runner/site_params.R")
    source("runner/olney_validation.R"); source("runner/survey_sites.R")
    source("runner/morris_survey.R"); source("runner/prior_survey.R"); source("runner/fit_survey.R")
    source(file.path(mnsim_root(), "scripts", "targets.R"))
  })
  cfg <- fit_config(slug)
  tg  <- fit_targets(slug)
  tab <- load_site_params(file.path(cfg$spatial$data_dir, "site_params.csv"))
  attr(tab, "rust_mode") <- if (is.null(cfg$rust_anchor$mode)) "sdm" else cfg$rust_anchor$mode
  cores <- as.integer(opt("--cores", 1L))
  if (!is.null(opt("--init"))) {
    out <- wave_dir(slug, 1L); dir.create(out, recursive = TRUE, showWarnings = FALSE)
    d <- utils::read.csv(opt("--init"))
    if (!all(c(FIT_KEYS, names(tg$z)) %in% names(d))) stop("wave 1 table lacks fit keys or statistics")
    utils::write.csv(d, file.path(out, "draws.csv"), row.names = FALSE)
    message("wave 1: ", nrow(d), " draws from ", opt("--init"))
  } else if (!is.null(opt("--wave"))) {
    run_wave(slug, as.integer(opt("--wave")), as.integer(opt("--n", 1000L)), cores, cfg, tab, tg,
             simulate = !"--dry" %in% a)
  } else if (!is.null(opt("--final"))) {
    k <- max(as.integer(sub("wave", "", list.files(file.path("results/abc_waves", slug), pattern = "^wave"))))
    fac <- morris_factors(cfg$priors)
    smp <- wave_sample(wave_cuts(slug, k), fac$key, as.integer(opt("--final")), seed = FIT_SEED[[slug]] + 9999L)
    out <- wave_dir(slug, "final"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
    message(sprintf("final: region of wave %d, kept share %.5f, %d draws", k, smp$kept_share, nrow(smp$units)))
    run_prior_survey(slug, cfg, tab, reps = nrow(smp$units), cores = cores, results_dir = out,
                     seed = FIT_SEED[[slug]] + 250000L, design = tg$design, units = smp$units,
                     offset = max(wave_draws_all_i(slug, k)), seed_step = 2e5, run_fn = fit_survey_run)
  } else if ("--abc" %in% a) {
    fac <- morris_factors(cfg$priors)
    d <- utils::read.csv(file.path(wave_dir(slug, "final"), "prior_draws.csv")); d <- d[is.na(d$error), ]
    res <- wave_final_abc(d, fac, tg$z, tol = as.numeric(opt("--tol", 0.03)))
    print(summary(res))
    saveRDS(res, file.path(wave_dir(slug, "final"), "abc.rds"))
  }
}
