# tests/testthat/test-morris-survey.R
#
# runner/morris_survey.R (PLAN.md Phase 5; notes T40): factor selection, the
# unit-scale mapping, and a tiny screening run end to end.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(repo_root, "scripts", "targets.R"))
source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))
source(file.path(proj_root, "runner", "morris_survey.R"))
source(file.path(proj_root, "runner", "fit_survey.R"))

# The screen was of the damage-mode model: the files as before notes T68 (damage_mode_root)
rr <- species_config("r_rubescens", root = damage_mode_root("r_rubescens", root = repo_root))

test_that("factors are the ranged numeric priors, without site-set fire values", {
  set.seed(1)
  f <- morris_factors(rr$priors)
  expect_true(all(f$max > f$min))
  expect_false(any(c("fire_prob_annual", "fire_p_fimp", "juv_decline_dose_response__hill") %in% f$key))
  expect_true(all(c("rust_site_sd", "damage_recovery", "weibull_lambda") %in% f$key))
  v <- morris_values(rep(0.5, nrow(f)), f)
  expect_equal(unname(v["damage_recovery"]), (0.5 + 0.95) / 2)
  expect_identical(unname(v["clonal_founder_genets"]), round((1000 + 10000) / 2))
})

test_that("a tiny screening runs end to end and ranks the factors", {
  set.seed(1)
  tab <- load_site_params(file.path(proj_root, rr$spatial$data_dir, "site_params.csv"))
  out_dir <- tempfile("morris_"); on.exit(unlink(out_dir, recursive = TRUE))
  des <- list(n_sites = 2L, trees_per_site = 20L, tail_cut = 0.2, n_resurvey = 1L)
  r <- run_morris_survey("r_rubescens", rr, tab, r = 2L, levels = 4L, results_dir = out_dir,
                         keys = c("rust_site_sd", "damage_recovery"), design = des,
                         survey_args = list(N0_site = 30L, spinup_years = 10L))
  expect_identical(nrow(r$runs), 6L)                      # (k + 1) x r
  expect_setequal(r$rank$factor, c("rust_site_sd", "damage_recovery"))
  expect_true(all(file.exists(file.path(out_dir, c("morris_ee.csv", "morris_rank.csv", "morris_runs.csv")))))
  expect_length(list.files(file.path(out_dir, "runs")), 6L)
})
