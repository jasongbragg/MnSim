# tests/testthat/test-abc-waves.R
#
# runner/abc_waves.R and runner/fit_survey.R (docs/design_calibration_waves.md; notes T59):
# implausibility, the region rebuilt from saved cuts, the units option of run_prior_survey(),
# and a toy where the waves keep a known parameter while shrinking the region.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(repo_root, "scripts", "targets.R"))
source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))
source(file.path(proj_root, "runner", "morris_survey.R"))
source(file.path(proj_root, "runner", "prior_survey.R"))
source(file.path(proj_root, "runner", "fit_survey.R"))
source(file.path(proj_root, "runner", "abc_waves.R"))
# The damage-mode fit needs the files as before notes T68 (runner/fit_survey.R, damage_mode_root)
dm_root <- damage_mode_root(root = repo_root)

# Toy simulator: two statistics of a and b (unit scale) with noise; truth a = 0.3, b = 0.7.
toy_stats <- function(U, noise = 0.15) {
  cbind(s1 = plogis(4 * (U[, "a"] - 0.5) + rnorm(nrow(U), 0, noise)),
        s2 = plogis(3 * (U[, "b"] - 0.5) + 2 * (U[, "a"] - 0.5) + rnorm(nrow(U), 0, noise)))
}
toy_units <- function(n) matrix(runif(2 * n), n, dimnames = list(NULL, c("a", "b")))

test_that("implausibility follows the formula; rank picks the k-th largest", {
  set.seed(1)
  U <- toy_units(150); Y <- toy_stats(U)
  ems <- wave_emulate(U, Y, k = 5L)
  x <- matrix(c(0.2, 0.8), 1, dimnames = list(NULL, c("a", "b")))
  z <- c(s1 = 0.4, s2 = 0.6); tau <- c(s1 = 0.2, s2 = 0.3)
  I <- wave_implausibility(ems, x, z, tau)
  pr <- predict(ems$s1$gam, newdata = as.data.frame(x), se.fit = TRUE)
  expect_equal(as.numeric(I[1, "s1"]), as.numeric(abs(pr$fit - qlogis(0.4)) / sqrt(pr$se.fit^2 + ems$s1$sigma^2 + 0.2^2)))
  M <- matrix(c(1, 5, 2, 4, 3, 0), 2)
  expect_identical(wave_score(M, 1L), c(3, 5))
  expect_identical(wave_score(M, 2L), c(2, 4))
  expect_equal(wave_logit(c(0, 1)), qlogis(c(0.005, 0.995)))
  expect_equal(wave_tau(c(x = 0.5), c(x = 0)), c(x = 0.1))
})

test_that("the region is rebuilt exactly from saved cuts; the waves keep the truth and shrink", {
  set.seed(2)
  truth <- matrix(c(0.3, 0.7), 1, dimnames = list(NULL, c("a", "b")))
  z <- toy_stats(truth, noise = 0)[1, ]
  tau <- c(s1 = 0.1, s2 = 0.1)
  U1 <- toy_units(200); Y1 <- toy_stats(U1)
  cut2 <- wave_cut(wave_emulate(U1, Y1, k = 5L), z, tau, rank = 1L)
  f <- tempfile(fileext = ".rds"); saveRDS(cut2, f); on.exit(unlink(f))
  s1 <- wave_sample(list(cut2), c("a", "b"), 100L, seed = 9L, n_cand = 20000L)
  s2 <- wave_sample(list(readRDS(f)), c("a", "b"), 100L, seed = 9L, n_cand = 20000L)
  expect_identical(s1$units, s2$units)
  expect_lt(s1$kept_share, 0.5)
  expect_true(wave_in_region(list(cut2), truth))
  # Wave 3 on all draws: inside wave 2's region, smaller again, truth still kept
  U2 <- s1$units; Y2 <- toy_stats(U2)
  cut3 <- wave_cut(wave_emulate(rbind(U1, U2), rbind(Y1, Y2), k = 5L), z, tau, rank = 1L)
  s3 <- wave_sample(list(cut2, cut3), c("a", "b"), 100L, seed = 10L, n_cand = 20000L)
  expect_lt(s3$kept_share, s1$kept_share)
  expect_true(wave_in_region(list(cut2, cut3), truth))
  expect_true(all(wave_in_region(list(cut2), s3$units)))
})

test_that("units given to run_prior_survey() reproduce the default draws; offsets and seed steps apply", {
  set.seed(3)
  rr <- species_config("r_rubescens", root = repo_root)
  tab <- load_site_params(file.path(proj_root, rr$spatial$data_dir, "site_params.csv"))
  fac <- morris_factors(rr$priors)
  fake <- function(slug, base, vec, sites_table, design, master_seed, survey_args = list())
    c(stat = unname(vec[1]), s = master_seed)
  d0 <- run_prior_survey("r_rubescens", rr, tab, reps = 2L, results_dir = tempfile("w0_"), seed = 5L,
                         design = list(), run_fn = fake)
  U <- rbind(prior_unit_draw(1L, nrow(fac), 5L), prior_unit_draw(2L, nrow(fac), 5L))
  colnames(U) <- fac$key
  d1 <- run_prior_survey("r_rubescens", rr, tab, results_dir = tempfile("w1_"), seed = 5L,
                         design = list(), run_fn = fake, units = U[, rev(fac$key)])   # column order free
  expect_equal(d1[, fac$key], d0[, fac$key])
  d2 <- run_prior_survey("r_rubescens", rr, tab, results_dir = tempfile("w2_"), seed = 5L,
                         design = list(), run_fn = fake, units = U, offset = 300L, seed_step = 2e5)
  expect_identical(d2$i, c(301L, 302L))
  expect_equal(d2$seed, 5 + c(301, 302) * 2e5)
  expect_error(run_prior_survey("r_rubescens", rr, tab, results_dir = tempfile("w3_"), seed = 5L,
                                design = list(), run_fn = fake, units = U, offset = 3000L),
               "overflow")
  expect_error(run_prior_survey("r_rubescens", rr, tab, results_dir = tempfile("w4_"), seed = 5L,
                                design = list(), run_fn = fake, units = U * 2), "\\[0, 1\\]")
})

test_that("fit set-up: keys, targets and field sd for both species", {
  set.seed(4)
  for (slug in c("r_rubescens", "r_psidioides")) {
    cfg <- fit_config(slug, root = dm_root)
    expect_identical(cfg$priors$key, FIT_KEYS)
    tg <- fit_targets(slug, root = repo_root)
    expect_identical(names(tg$sd_p), names(tg$z))
    expect_true(all(tg$z > 0 & tg$z < 1 & tg$sd_p > 0))
  }
  expect_length(fit_targets("r_rubescens", root = repo_root)$z, 8L)
  expect_true("P2_share_extinct" %in% names(fit_targets("r_psidioides", root = repo_root)$z))
})

test_that("the damage-mode build restores the earlier settings; the species files hold stage A (T68)", {
  set.seed(4)
  for (slug in c("r_rubescens", "r_psidioides")) {
    d <- species_config(slug, root = dm_root)$params
    expect_identical(d$rust_hazard_mode, "damage"); expect_identical(d$damage_debt, "accumulate")
    expect_identical(d$rust_flower_driver, "damage"); expect_identical(d$rust_site_sd, 1)
    expect_null(d$rust_lag_mode)                                   # none: the default
    s <- species_config(slug, root = repo_root)$params
    expect_null(s$rust_hazard_mode); expect_null(s$damage_debt)    # instant, none: the defaults
    expect_identical(s$rust_lag_mode, "exposure_hill")
  }
})

test_that("joint score: the formula; uncorrelated residuals give the sum of squared single scores", {
  set.seed(5)
  U <- toy_units(150); Y <- toy_stats(U)
  ems <- wave_emulate(U, Y, k = 5L)
  z <- c(s1 = 0.4, s2 = 0.6); tau <- c(s1 = 0.2, s2 = 0.3)
  x <- toy_units(4)
  cu0 <- wave_cut_joint(ems, z, tau, diag(2))
  expect_equal(wave_implausibility_joint(cu0, x), rowSums(wave_implausibility(ems, x, z, tau)^2))
  rc <- wave_resid_cor(ems, U, Y)
  expect_equal(diag(rc), c(s1 = 1, s2 = 1))
  expect_true(abs(rc[1, 2]) < 1)
  cu <- wave_cut_joint(ems, z, tau, matrix(c(1, 0.6, 0.6, 1), 2))
  pr <- lapply(c("s1", "s2"), function(j) predict(ems[[j]]$gam, newdata = as.data.frame(x[1, , drop = FALSE]), se.fit = TRUE))
  e <- sapply(pr, function(p) as.numeric(p$fit)) - qlogis(z)
  sg <- c(ems$s1$sigma, ems$s2$sigma); se <- sapply(pr, function(p) as.numeric(p$se.fit))
  V <- matrix(c(1, 0.6, 0.6, 1), 2) * outer(sg, sg) + diag(se^2 + tau^2)
  expect_equal(wave_implausibility_joint(cu, x)[1], drop(t(e) %*% solve(V, e)))
  expect_equal(cu$cutoff, qchisq(0.995, 2))
  # A joint cut keeps the truth and works in a region with a max cut before it
  truth <- matrix(c(0.3, 0.7), 1, dimnames = list(NULL, c("a", "b")))
  zt <- toy_stats(truth, noise = 0)[1, ]
  cj <- wave_cut_joint(ems, zt, tau, rc)
  expect_true(wave_in_region(list(wave_cut(ems, zt, tau, 2L), cj), truth))
})
