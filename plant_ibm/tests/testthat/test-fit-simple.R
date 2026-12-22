# tests/testthat/test-fit-simple.R
#
# The average-decline fit (runner/fit_simple.R; notes T64): the spin-up cache and the variant.

source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))   # loads runner/site_params.R
source(file.path(proj_root, "runner", "species_fit.R"))
source(file.path(proj_root, "runner", "simple_model.R"))

test_that("a cached spin-up gives the same stand as the run that wrote it; post-rust seeds vary", {
  set.seed(1)
  p <- make_toy_params(N0 = 60L, rust_start_year = 2010)
  p$rust_pressure <- 1
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f))
  a <- run_survey_stand_cached(p, seed = 11, ends = c(2014L, 2016L), spinup_years = 20L, spin_seed = 5, cache_file = f)
  expect_true(file.exists(f))
  b <- run_survey_stand_cached(p, seed = 11, ends = c(2014L, 2016L), spinup_years = 20L, spin_seed = 5, cache_file = f)
  expect_identical(a, b)
  c2 <- run_survey_stand_cached(p, seed = 12, ends = c(2014L, 2016L), spinup_years = 20L, spin_seed = 5, cache_file = f)
  expect_identical(a$pre, c2$pre)
})

test_that("the variant sets the M. nodosa-form rust settings and turns site variation off", {
  q <- simple_variant(list(rust_hazard_mode = "damage", damage_debt = "accumulate", rust_flower_driver = "damage",
                           rust_flower_dose_response = list(max_effect = 0.9), sparing_rate = 0.4, rust_site_sd = 1))
  expect_identical(q$rust_hazard_mode, "instant"); expect_identical(q$damage_debt, "none")
  expect_identical(q$rust_flower_driver, "pressure"); expect_identical(q$rust_flower_dose_response$max_effect, 0)
  expect_identical(q$sparing_rate, 0); expect_identical(q$rust_site_sd, 0)
  expect_identical(q$rust_lag_mode, "exposure_hill")
})

test_that("the Rhodo- species files carry the stage A settings: the variant changes nothing (notes T68)", {
  set.seed(1)
  for (s in c("r_rubescens", "r_psidioides")) {
    p <- species_config(s, root = normalizePath(file.path(proj_root, "..")))$params
    p$N0 <- 300L; p$clonal_founder_genets <- 60L; p$n_years <- 20L; p$rust_start_year <- 2000
    p$rust_pressure <- 1; p$seed <- 3L
    a <- run_simulation(p, year0 = 1985)
    b <- run_simulation(simple_variant(p), year0 = 1985)
    expect_identical(a, b)
    expect_identical(p$rust_lag_mode, "exposure_hill")
    p0 <- p; p0$rust_pressure <- 0
    expect_false(identical(a$census, run_simulation(p0, year0 = 1985)$census))   # rust is live
  }
})
