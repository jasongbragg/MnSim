# tests/testthat/test-site-tolerance.R
#
# Site tolerance (docs/design_site_tolerance.md; notes T52): a persistent site
# shift in the logit of the damage-to-death curve's half-saturation point.
# With sd 0 (the default) nothing is drawn and nothing changes.

source(file.path(proj_root, "runner", "olney_validation.R"))   # crown_transparency()
source(file.path(proj_root, "runner", "survey_sites.R"))

dr <- function(max_effect, form, half_sat, hill) list(max_effect = max_effect, form = form,
                                                      half_sat = half_sat, hill = hill)
tol_params <- function(...) {
  base <- list(rust_hazard_mode = "damage",
               damage_gain_dose_response      = dr(0.9, "saturating", 0.2, 1),
               damage_recovery                = 0.85,
               damage_mortality_dose_response = dr(0.6, "sigmoid", 0.8, 10))
  do.call(make_toy_params, modifyList(base, list(...)))
}

test_that("sd 0 or unset: no random draw and the params are unchanged", {
  p <- tol_params()
  for (q in list(p, modifyList(p, list(damage_tolerance_site_sd = 0)))) {
    set.seed(3); u0 <- runif(1)
    set.seed(3); u <- draw_damage_tolerance_effect(q); u1 <- runif(1)
    expect_identical(u, 0)
    expect_identical(u0, u1)
    expect_identical(apply_damage_tolerance_effect(q, u), q)
  }
})

test_that("the effect shifts the logit of half_sat and nothing else", {
  p <- tol_params()
  q <- apply_damage_tolerance_effect(p, 1)
  expect_equal(q$damage_mortality_dose_response$half_sat, plogis(qlogis(0.8) + 1))
  expect_identical(q$damage_mortality_dose_response[c("max_effect", "form", "hill")],
                   p$damage_mortality_dose_response[c("max_effect", "form", "hill")])
  expect_identical(q$damage_tolerance_z, 1)
  expect_lt(apply_damage_tolerance_effect(p, -1)$damage_mortality_dose_response$half_sat, 0.8)
})

test_that("refused outside damage mode when sd > 0", {
  expect_error(draw_damage_tolerance_effect(modifyList(make_toy_params(), list(damage_tolerance_site_sd = 1))),
               "needs rust_hazard_mode")
  expect_identical(draw_damage_tolerance_effect(make_toy_params()), 0)
})

test_that("at the same damage, a stressed site loses more plants than a tolerant one", {
  p <- tol_params(n_years = 15L, N0 = 300L, rust_start_year = 3)
  p$rust_pressure <- 1
  dead <- function(u) {
    set.seed(11)
    cs <- run_simulation(apply_damage_tolerance_effect(p, u))$census
    c(lost = 1 - tail(cs$N_alive, 1) / cs$N_alive[2], damage = cs$mean_damage[cs$year == 5])
  }
  lo <- dead(-2); hi <- dead(2)
  expect_gt(lo[["lost"]], hi[["lost"]] + 0.2)
  expect_lt(abs(lo[["damage"]] - hi[["damage"]]), 0.15)     # similar crowns (deaths already differ by year 5)
  # the same damage carries a higher death risk at the stressed site
  expect_gt(rust_damage_hazard(0.7, apply_damage_tolerance_effect(p, -2)),
            rust_damage_hazard(0.7, apply_damage_tolerance_effect(p, 2)) + 0.4)
})

test_that("survey sites: the rust site effect is drawn first and unchanged by the tolerance draw", {
  p <- tol_params(rust_site_sd = 1)
  set.seed(5); a <- survey_site_params(p)
  set.seed(5); b <- survey_site_params(modifyList(p, list(damage_tolerance_site_sd = 1)))
  expect_identical(a$rust_site_z, b$rust_site_z)
  expect_null(a$damage_tolerance_z)
  expect_false(identical(a$damage_mortality_dose_response$half_sat, b$damage_mortality_dose_response$half_sat))
})

# ---- Stage 2: stressful years (design_site_tolerance.md 3.2; notes T53) ----------

test_that("year sd 0 or unset: no draw, no series, hazard unchanged", {
  p <- tol_params()
  for (q in list(p, modifyList(p, list(damage_tolerance_year_sd = 0)))) {
    set.seed(4); u0 <- runif(1)
    set.seed(4); s <- draw_damage_tolerance_years(q, 2010:2020); u1 <- runif(1)
    expect_null(s)
    expect_identical(u0, u1)
    expect_identical(apply_damage_tolerance_years(q, s), q)
  }
  expect_identical(rust_damage_hazard(0.7, p, 2015), rust_damage_hazard(0.7, p))
})

test_that("the yearly shift moves half_sat in its year only, and not before rust", {
  set.seed(1)
  p <- tol_params(rust_start_year = 2010, damage_tolerance_year_sd = 1)
  s <- draw_damage_tolerance_years(p, 2010:2012)
  expect_identical(names(s), as.character(2010:2012))
  s[] <- c(0, -2, 1)
  q <- apply_damage_tolerance_years(p, s)
  h <- function(v) { r <- p; r$damage_mortality_dose_response$half_sat <- plogis(qlogis(0.8) + v)
                     rust_damage_hazard(0.7, r) }
  expect_equal(rust_damage_hazard(0.7, q, 2010), h(0))
  expect_equal(rust_damage_hazard(0.7, q, 2011), h(-2))
  expect_equal(rust_damage_hazard(0.7, q, 2012), h(1))
  expect_gt(rust_damage_hazard(0.7, q, 2011), rust_damage_hazard(0.7, q, 2010) + 0.3)
  expect_equal(rust_damage_hazard(0.7, q, 2005), h(0))              # before rust: no lookup
  expect_error(rust_damage_hazard(0.7, q, 2013), "no value for year 2013")
  expect_error(draw_damage_tolerance_years(modifyList(make_toy_params(), list(damage_tolerance_year_sd = 1)), 1:3),
               "needs rust_hazard_mode")
})

test_that("a stressful year kills more plants that year than a benign one", {
  p <- tol_params(n_years = 8L, N0 = 400L, rust_start_year = 1)
  p$rust_pressure <- 1
  run <- function(v6) {
    s <- setNames(rep(0, 8), 1:8); s["6"] <- v6
    set.seed(12)
    cs <- run_simulation(apply_damage_tolerance_years(p, s), year0 = 1L)$census
    1 - cs$N_alive[cs$year == 6] / cs$N_alive[cs$year == 5]
  }
  expect_gt(run(-2), run(0) + 0.15)
})

test_that("survey: one series per survey, shared by all sites; none when off", {
  p <- scale_stand(tol_params(damage_tolerance_year_sd = 1), 100L)
  s1 <- survey_tolerance_years(p, 7L); s2 <- survey_tolerance_years(p, 7L)
  expect_identical(s1, s2)
  expect_identical(names(s1), as.character(SURVEY_TOLERANCE_YEARS))
  expect_null(survey_tolerance_years(tol_params(), 7L))
})
