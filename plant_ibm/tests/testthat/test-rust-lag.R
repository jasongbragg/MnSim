# tests/testthat/test-rust-lag.R
#
# Exposure lag on rust death (docs/design_average_decline_model.md; notes T64): p_rust x L(E),
# L(E) = E^n / (E^n + E50^n), E the years since rust arrived at the site. Mode none (the default)
# changes nothing; the stage B site factor on E50 draws nothing when its sd is 0.

source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))   # loads runner/site_params.R

lag_toy <- function(...) {
  set.seed(1)
  p <- make_toy_params(n_years = 30L, rust_start_year = 5, fire_prob_annual = 0.2, fire_p_fimp = 0.5)
  p$rust_pressure <- 1
  modifyList(p, list(...))
}

test_that("the lag factor: 0 before arrival, 1/2 at E50, 1 without a lag", {
  p <- list(rust_start_year = 2010, rust_lag_mode = "exposure_hill", rust_lag_half = 4, rust_lag_hill = 4)
  expect_identical(rust_lag_factor(p, 2009), 0)
  expect_equal(rust_lag_factor(p, 2013), 0.5)                  # E = 4 in the fourth rust year
  expect_lt(rust_lag_factor(p, 2011), 0.1)
  expect_gt(rust_lag_factor(p, 2020), 0.9)
  expect_identical(rust_lag_factor(modifyList(p, list(rust_lag_half = 0)), 2010), 1)
  steep <- modifyList(p, list(rust_lag_hill = 8))
  expect_lt(rust_lag_factor(steep, 2011), rust_lag_factor(p, 2011))
})

test_that("mode none or unset leaves runs exactly as before", {
  p <- lag_toy()
  a <- run_simulation(p)
  set.seed(1); b <- run_simulation(modifyList(p, list(rust_lag_mode = "none", rust_lag_half = 5, rust_lag_hill = 4)))
  expect_identical(a, b)
})

test_that("the lag delays rust deaths and draws no extra random numbers", {
  p <- lag_toy()
  p$rust_dose_response$age_floor <- 0.3; p$rust_dose_response$age_peak <- 0.3
  a <- run_simulation(p)
  b <- run_simulation(modifyList(p, list(rust_lag_mode = "exposure_hill", rust_lag_half = 6, rust_lag_hill = 4)))
  early <- function(r) sum(r$census$deaths[r$census$year %in% 5:7])
  expect_lt(early(b), early(a))
  # a lag of 0 is no lag: identical to the run without one
  c0 <- run_simulation(modifyList(p, list(rust_lag_mode = "exposure_hill", rust_lag_half = 0)))
  expect_identical(a$census, c0$census)
})

test_that("site lag factor: no draw at sd 0; E50 scaled by exp(z) otherwise", {
  for (q in list(list(rust_lag_half = 4), list(rust_lag_half = 4, rust_lag_site_sd = 0))) {
    set.seed(3); u0 <- runif(1)
    set.seed(3); z <- draw_lag_site_effect(q); u1 <- runif(1)
    expect_null(z); expect_identical(u0, u1)
    expect_identical(apply_lag_site_effect(q, z), q)
  }
  q <- list(rust_lag_half = 4, rust_lag_site_sd = 1)
  set.seed(2); z <- draw_lag_site_effect(q)
  r <- apply_lag_site_effect(q, z)
  expect_equal(r$rust_lag_half, 4 * exp(z)); expect_identical(r$rust_lag_z, z)
})
