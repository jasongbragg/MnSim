# tests/testthat/test-prior-survey.R
#
# runner/prior_survey.R (PLAN.md Phase 5; notes T42): prior draws, independent
# and extendable, a tiny run end to end, failures kept.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(repo_root, "scripts", "targets.R"))
source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))
source(file.path(proj_root, "runner", "morris_survey.R"))
source(file.path(proj_root, "runner", "prior_survey.R"))
source(file.path(proj_root, "runner", "fit_survey.R"))

# The prior survey was of the damage-mode model: the files as before notes T68 (damage_mode_root)
rr <- species_config("r_rubescens", root = damage_mode_root("r_rubescens", root = repo_root))

test_that("each draw has its own stream: same draw, same values, whatever the order", {
  set.seed(1)
  expect_identical(prior_unit_draw(3L, 5L, 10L), prior_unit_draw(3L, 5L, 10L))
  expect_false(identical(prior_unit_draw(3L, 5L, 10L), prior_unit_draw(4L, 5L, 10L)))
  u <- prior_unit_draw(1L, 1000L, 10L)
  expect_true(all(u >= 0 & u <= 1))
})

test_that("a tiny prior run end to end; draws inside the priors; resumable", {
  set.seed(1)
  tab <- load_site_params(file.path(proj_root, rr$spatial$data_dir, "site_params.csv"))
  out_dir <- tempfile("prior_"); on.exit(unlink(out_dir, recursive = TRUE))
  des <- list(n_sites = 2L, trees_per_site = 20L, tail_cut = 0.2, n_resurvey = 1L)
  sa <- list(N0_site = 30L, spinup_years = 10L)
  t1 <- run_prior_survey("r_rubescens", rr, tab, reps = 2L, results_dir = out_dir, seed = 5L,
                         design = des, survey_args = sa)
  expect_identical(nrow(t1), 2L)
  f <- morris_factors(rr$priors)
  for (k in f$key) expect_true(all(t1[[k]] >= f$min[f$key == k] & t1[[k]] <= f$max[f$key == k]))
  expect_true(all(c("S1_mean_dead", "S3_mean_transparency", "error", "seed") %in% names(t1)))
  expect_true(file.exists(file.path(out_dir, "prior_draws.csv")))
  # Extending to 3 draws keeps the first two
  t2 <- run_prior_survey("r_rubescens", rr, tab, reps = 3L, results_dir = out_dir, seed = 5L,
                         design = des, survey_args = sa)
  expect_identical(nrow(t2), 3L)
  expect_identical(t2[1:2, ], t1)
  # A draw that cannot be scored is kept, with NA statistics and its message
  # No stem past the juvenile stage (notes T46): flowering age fixed out of reach
  nojuv <- rr; nojuv$priors <- nojuv$priors[nojuv$priors$key != "age_first_flower_mean", ]
  nojuv$params$age_first_flower_mean <- 1000
  bad <- run_prior_survey("r_rubescens", nojuv, tab, reps = 1L, results_dir = tempfile("prior_bad_"), seed = 5L,
                          design = des, survey_args = sa)
  expect_identical(nrow(bad), 1L)
  expect_match(bad$error, "need 2 sites with stems, got 0")
})
