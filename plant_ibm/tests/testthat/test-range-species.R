# tests/testthat/test-range-species.R
#
# The shared range runner (runner/range_species.R; docs/design_shared_fit.md section 4; notes T75):
# options, posterior lookup, demographic draws, and identity of the run plans with the old
# runner/range_simple.R for a Rhodo- species.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(proj_root, "runner", "species_fit.R"))
source(file.path(proj_root, "runner", "simple_model.R"))
source(file.path(proj_root, "runner", "range_species.R"))

test_that("options: output directory, fire exposure and lag", {
  set.seed(1)
  o <- range_species_args(c("m_nodosa", "100", "4", "A", "lag=1.6", "demog", "fe=0.5"))
  expect_identical(o$n, 100L); expect_equal(o$lag, 1.6); expect_equal(o$fe, 0.5); expect_true(o$demog)
  expect_identical(range_species_out(o), "results/range/m_nodosa_A_fe0.5_demog_lag1.6")
  expect_identical(range_species_out(range_species_args(c("r_rubescens", "10", "1", "A"))), "results/range/r_rubescens_A")
  b <- range_species_base(list(rust_lag_mode = "none", fire_exposure = 1), o)
  expect_identical(b$rust_lag_mode, "exposure_hill"); expect_equal(b$rust_lag_half, 1.6); expect_equal(b$fire_exposure, 0.5)
  b0 <- range_species_base(list(rust_lag_mode = "none"), range_species_args(c("m_nodosa", "1", "1", "A")))
  expect_identical(b0, list(rust_lag_mode = "none"))
  expect_error(range_species_args(c("m_nodosa", "1")), "usage")
})

test_that("posterior: fitted file, old location, or none for stage 'ensemble'", {
  set.seed(1)
  d <- tempfile("fitroot_"); on.exit(unlink(d, recursive = TRUE))
  dir.create(file.path(d, "old", "sp_A"), recursive = TRUE)
  write.csv(data.frame(i = 1:2, seed = 1:2, k = c(0.2, 0.4), weight = c(0.5, 0.5), dist = 0),
            file.path(d, "old", "sp_A", "posterior.csv"), row.names = FALSE)
  p <- range_species_posterior("sp", "A", file.path(d, c("new", "old")))
  expect_identical(attr(p, "keys"), "k")
  expect_null(range_species_posterior("sp", "ensemble", file.path(d, "new")))
  expect_error(range_species_posterior("sp", "B", file.path(d, c("new", "old"))), "no posterior for sp stage B")
})

test_that("demographic draws use the priors; whole-year keys get each whole value equally", {
  set.seed(1)
  pr <- species_config("m_nodosa", root = repo_root)$priors
  keys <- fit_spec("m_nodosa", "A", repo_root)$demog_keys
  dr <- range_demog_draws(keys, pr, "resprout_yrs_base")
  expect_identical(names(dr), keys)
  expect_equal(dr$weibull_lambda$min, 30); expect_equal(dr$weibull_lambda$max, 120)
  expect_identical(dr$fire_kill_scalar$path, "fire_kill_scalar")
  expect_equal(dr$resprout_yrs_base$min, 1)
  v <- as.integer(stats::runif(20000, dr$resprout_yrs_base$min, dr$resprout_yrs_base$max))
  expect_identical(sort(unique(v)), 1:4)
  expect_true(all(abs(table(v) / 20000 - 0.25) < 0.02))
  expect_error(range_demog_draws(c(keys, "no_such_key"), pr), "priors missing for: no_such_key")
})

test_that("Rhodo-: the run plans equal those of range_simple.R (same cells, seeds, posterior rows)", {
  set.seed(1)
  cfg <- species_config("r_psidioides", root = repo_root)
  sites <- load_site_params(file.path(proj_root, cfg$spatial$data_dir, "site_params.csv"))
  sites$region <- "NSW"
  post <- data.frame(rust_dose_response__age_floor = c(0.3, 0.35, 0.4), rust_lag_half = c(1, 1.5, 2),
                     weight = c(0.2, 0.5, 0.3))
  attr(post, "keys") <- c("rust_dose_response__age_floor", "rust_lag_half")
  base <- range_species_base(cfg$params, range_species_args(c("r_psidioides", "5", "1", "A")))
  for (i in 1:5) {
    a <- plan_range_run(i, sites, base, param_draws = list(), posterior = post)
    b <- plan_range_run(i, sites, simple_variant(cfg$params), param_draws = list(), posterior = post)
    keep <- setdiff(names(a$row), "run_id")
    expect_identical(a$row[keep], b$row[keep])
    expect_identical(a$params$rust_lag_half, b$params$rust_lag_half)
    expect_identical(a$params$rust_dose_response$age_floor, b$params$rust_dose_response$age_floor)
  }
})

test_that("a single-key posterior (M. nodosa) sets its key in every run (notes T75)", {
  set.seed(2)
  cfg <- species_config("r_psidioides", root = repo_root)
  sites <- load_site_params(file.path(proj_root, cfg$spatial$data_dir, "site_params.csv"))
  sites$region <- "NSW"
  post <- data.frame(rust_dose_response__resprout__max_effect = c(0.11, 0.22), weight = c(0.5, 0.5))
  attr(post, "keys") <- "rust_dose_response__resprout__max_effect"
  for (i in 1:4) {
    a <- plan_range_run(i, sites, cfg$params, param_draws = list(), posterior = post)
    v <- a$params$rust_dose_response$resprout$max_effect
    expect_true(v %in% c(0.11, 0.22))
    expect_identical(a$row$rust_dose_response__resprout__max_effect, v)
  }
})
