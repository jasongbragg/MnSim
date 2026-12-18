# tests/testthat/test-episodic-sparing.R
#
# Episodic sparing (docs/design_episodic_sparing.md; notes T61): spells that cut a
# site's rust pressure to sparing_floor and fade with a half-life drawn per spell.
# With sparing_rate 0 (the default) nothing is drawn and nothing changes.

source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))   # loads runner/site_params.R

test_that("rate 0 or unset: no random draw, no series", {
  for (q in list(list(), list(sparing_rate = 0))) {
    set.seed(3); u0 <- runif(1)
    set.seed(3); s <- draw_sparing_series(q, 2010:2030); u1 <- runif(1)
    expect_null(s)
    expect_identical(u0, u1)
    expect_identical(apply_sparing_series(q, s), q)
  }
})

test_that("series is named by year, within [floor, 1], and reproducible", {
  p <- list(sparing_rate = 0.2, sparing_floor = 0.1, sparing_half_life = 3, sparing_half_life_sd = 0.5)
  set.seed(11); s <- draw_sparing_series(p, 2010:2100)
  set.seed(11); s2 <- draw_sparing_series(p, 2010:2100)
  expect_identical(s, s2)
  expect_identical(names(s), as.character(2010:2100))
  expect_true(all(s >= 0.1 - 1e-12 & s <= 1))
  expect_true(any(s < 0.2))                # spells happen
  expect_true(any(s > 0.95))               # and wear off
})

test_that("a fixed half-life decays at the stated rate between onsets", {
  p <- list(sparing_rate = 0.05, sparing_floor = 0, sparing_half_life = 2, sparing_half_life_sd = 0)
  set.seed(5); s <- 1 - draw_sparing_series(p, 1:2000)     # the sparing state
  on <- which(s == 1)
  i <- on[on < 1995 & s[pmin(on + 1, 2000)] < 1][1]       # an onset followed by a decay year
  expect_equal(unname(s[i + 1] / s[i]), 2^(-1 / 2))
})

test_that("the long-run share of time spared follows the rate", {
  # Mean state with fixed half-life h and rate f: E[s] = f / (1 - (1 - f) * 2^(-1/h)).
  p <- list(sparing_rate = 0.1, sparing_floor = 0, sparing_half_life = 3, sparing_half_life_sd = 0)
  set.seed(9); s <- 1 - draw_sparing_series(p, 1:50000)
  expect_equal(unname(mean(s)), 0.1 / (1 - 0.9 * 2^(-1 / 3)), tolerance = 0.03)
})

test_that("the multiplier scales the year's rust pressure, and is 1 outside the series", {
  p <- make_toy_params(rust_start_year = 0, annual_env_alpha = 2, annual_env_beta = 2)
  p$annual_env_series <- c("5" = 0.6, "6" = 0.6)
  q <- p; q$rust_sparing_series <- c("5" = 0.25)
  expect_equal(draw_annual_env(q, 5), 0.15)
  expect_equal(draw_annual_env(q, 6), 0.6)
  expect_equal(rust_sparing_multiplier(q, 7), 1)
})
