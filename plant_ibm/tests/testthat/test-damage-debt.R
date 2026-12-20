# tests/testthat/test-damage-debt.R
#
# Damage debt (docs/design_damage_debt.md; notes T49, T58): an optional death risk
# from crown damage accumulated above a tolerance. Off by default, and then the
# model is exactly as without it.

repo_root <- normalizePath(file.path(proj_root, ".."))

dr <- function(max_effect, form, half_sat, hill) list(max_effect = max_effect, form = form,
                                                      half_sat = half_sat, hill = hill)
damage_params <- function(...) {
  base <- list(rust_hazard_mode = "damage",
               damage_gain_dose_response      = dr(0.5, "linear", 0, 1),
               damage_recovery                = 0.5,
               damage_mortality_dose_response = dr(0.6, "sigmoid", 0.5, 8))
  do.call(make_toy_params, modifyList(base, list(...)))
}
debt_on <- function(p, tol, K) modifyList(p, list(damage_debt = "accumulate", damage_tolerance = tol, damage_reserve = K))
toy_pop <- function(p, n = 20L) {
  pop <- create_population(modifyList(p, list(N0 = n)))$pop
  pop$age <- 50L; pop$resist_score <- 0; pop$env_susceptibility <- 1
  pop$rust_damage <- 0; pop$rust_debt <- 0
  pop
}

test_that("off (unset or 'none') is the model without debt, death for death", {
  set.seed(1)
  p <- damage_params(n_years = 25L, rust_start_year = 5, annual_env_alpha = 14, annual_env_beta = 6,
                     fire_prob_annual = 0.1, fire_p_fimp = 0.5)
  p$rust_pressure <- 1
  a <- run_simulation(p)
  b <- run_simulation(modifyList(p, list(damage_debt = "none")))
  expect_identical(b$census, a$census)
  expect_identical(b$individuals, a$individuals)
  expect_false(any(c("rust_debt", "mean_debt") %in% c(names(a$individuals), names(a$census))))
  # On, with a tolerance no damage can exceed: the debt stays 0 and deaths are unchanged
  c1 <- run_simulation(debt_on(p, tol = 1, K = 1))
  expect_identical(c1$census[names(a$census)], a$census)
  expect_true(all(c1$individuals$rust_debt == 0))
  expect_true("mean_debt" %in% names(c1$census))
})

test_that("M. nodosa and the Rhodo- stage A files leave it off (T68; on from T58 to T67)", {
  expect_null(load_species("m_nodosa", root = repo_root)$damage_debt)
  for (sp in c("r_rubescens", "r_psidioides")) {
    s <- load_species(sp, root = repo_root)
    expect_null(s$damage_debt)                                     # none, the default
    expect_null(s$damage_mortality_dose_response)                  # damage chain not in the file
  }
})

test_that("site tolerance shifts the debt's tolerance when the debt is on, the level curve when off", {
  p  <- damage_params()
  pd <- debt_on(p, tol = 0.6, K = 2)
  q  <- apply_damage_tolerance_effect(pd, 1)
  expect_equal(q$damage_tolerance, plogis(qlogis(0.6) + 1))
  expect_identical(q$damage_mortality_dose_response, pd$damage_mortality_dose_response)
  expect_identical(q$damage_tolerance_z, 1)
  expect_lt(apply_damage_tolerance_effect(pd, -1)$damage_tolerance, 0.6)
  expect_identical(apply_damage_tolerance_effect(pd, 0), pd)
  # off: stage 1 as before (test-site-tolerance.R)
  r <- apply_damage_tolerance_effect(p, 1)
  expect_equal(r$damage_mortality_dose_response$half_sat, plogis(qlogis(0.5) + 1))
  expect_null(r[["damage_tolerance"]])          # [[ ]]: $ would partial-match damage_tolerance_z
  # stage 2 is not defined with the debt
  expect_error(draw_damage_tolerance_years(modifyList(pd, list(damage_tolerance_year_sd = 1)), 2010:2012),
               "not defined with damage_debt")
})

test_that("with the debt, a stressed site dies on a faster clock than a tolerant one at the same damage", {
  set.seed(1)
  p <- debt_on(modifyList(damage_params(n_years = 15L, N0 = 300L, rust_start_year = 3),
                          list(damage_mortality_dose_response = dr(0, "sigmoid", 0.5, 8))), tol = 0.5, K = 2)
  p$rust_pressure <- 1
  lost <- function(u) { set.seed(11); cs <- run_simulation(apply_damage_tolerance_effect(p, u))$census
                        1 - tail(cs$N_alive, 1) / cs$N_alive[2] }
  expect_gt(lost(-2), lost(2) + 0.2)
})

test_that("the debt adds damage above the tolerance, pays back below it, and draws no random numbers", {
  set.seed(1)
  p <- debt_on(damage_params(rust_start_year = 1, damage_recovery = 0), tol = 0.3, K = 2)
  pop <- toy_pop(p, 5L); pop$rust_damage <- 0.8        # env 0 and no recovery: D stays 0.8
  set.seed(7); u0 <- runif(1)
  set.seed(7); pop <- update_rust_damage(pop, 1, p, 0); u1 <- runif(1)
  expect_identical(u0, u1)
  for (t in 2:3) pop <- update_rust_damage(pop, t, p, 0)
  expect_equal(pop$rust_debt, rep(1.5, 5))
  expect_equal(rust_debt_hazard(pop$rust_debt, p), rep(0.75, 5))
  pop <- update_rust_damage(pop, 4, p, 0)
  expect_equal(rust_debt_hazard(pop$rust_debt, p), rep(1, 5))   # dead by K / (D - tol) years
  pop$rust_damage <- 0.1                                          # below the tolerance
  for (t in 5:10) pop <- update_rust_damage(pop, t, p, 0)
  expect_equal(pop$rust_debt, rep(0.8, 5))                       # 2.0 - 6 x 0.2
  for (t in 11:20) pop <- update_rust_damage(pop, t, p, 0)
  expect_true(all(pop$rust_debt == 0))
})

test_that("with the debt the survivors' death rate keeps rising; with the damage level it settles", {
  set.seed(1)
  base <- make_toy_params(n_years = 12L, N0 = 500L, R_max = 0, rust_start_year = 1,
                          annual_env_alpha = 1e4, annual_env_beta = 1e4 * 0.3 / 0.7,
                          microclim_alpha = 1e4, microclim_beta = 1, weibull_lambda = 1e9,
                          age_first_flower_mean = 1, age_first_flower_sd = 0)
  base$rust_pressure <- 1; base$resist_freq0[] <- 0
  base$rust_dose_response$age_peak <- 0; base$rust_dose_response$age_floor <- 0
  dmg <- modifyList(base, list(rust_hazard_mode = "damage",
                               damage_gain_dose_response = dr(0.6, "linear", 0, 1),
                               damage_recovery = 0.5,
                               damage_mortality_dose_response = dr(0.1, "linear", 0, 1)))
  rate <- function(cen) { n <- cen$N_alive; (head(n, -1) - tail(n, -1)) / head(n, -1) }
  level <- rate(run_simulation(dmg)$census)
  cen   <- run_simulation(debt_on(modifyList(dmg, list(damage_mortality_dose_response = dr(0, "linear", 0, 1))),
                                  tol = 0.2, K = 3))$census
  debt  <- rate(cen)
  expect_lt(abs(mean(level[6:9]) - mean(level[2:5])), 0.03)     # level: settles
  expect_lt(debt[1], 0.25)                                       # debt: starts low ...
  expect_gt(mean(debt[5:7]), mean(debt[2:3]) + 0.2)              # ... and keeps rising
  expect_identical(tail(cen$N_alive, 1), 0L)                     # all dead once the debt reaches K
})

test_that("fire keeps the debt; new plants start at 0; needs damage mode", {
  set.seed(1)
  p <- debt_on(damage_params(fire_p_fimp = 1, fire_extent_mode = "plant", fire_size_sd = 0,
                             fire_kill_scalar = 0, fire_kill_prob = 0), tol = 0.3, K = 2)
  pop <- toy_pop(p, 40L); pop$rust_damage <- 0.7; pop$rust_debt <- 0.6
  a <- apply_fire(pop, p, 10)
  rs <- which(a$alive & a$resprout)
  expect_gt(length(rs), 0)
  expect_true(all(a$rust_damage[rs] == 0))
  expect_true(all(a$rust_debt[rs] == 0.6))
  set.seed(1)
  q <- debt_on(damage_params(n_years = 20L, rust_start_year = 5,
                             clonal_mode = "genet", clonal_founder_genets = 20L, sucker_rate = 0.1,
                             sucker_rate_rootstock = 0.5, sucker_pulse = 1,
                             rootstock_fire_survival = 0.8, rootstock_hazard_no_canopy = 0), tol = 0.3, K = 2)
  q$rust_pressure <- 1
  r <- run_simulation(q)
  ind <- r$individuals
  born_last <- ind$birth_year == max(r$census$year)
  expect_gt(sum(born_last), 0)
  expect_true(all(ind$rust_debt[born_last] == 0))
  expect_true(all(ind$rust_debt >= 0))
  expect_error(run_simulation(modifyList(make_toy_params(), list(damage_debt = "accumulate",
                                                                 damage_tolerance = 0.3, damage_reserve = 2))),
               "needs rust_hazard_mode")
})
