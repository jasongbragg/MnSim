# tests/testthat/test-species-fit.R
#
# The shared fit set-up (runner/species_fit.R, runner/fit_species.R; docs/design_shared_fit.md;
# notes T72): the fit block of species/<sp>_validation.yaml, its checks, and identity with the
# average-decline constants (runner/simple_model.R) for the Rhodo- species.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(repo_root, "scripts", "targets.R"))
source(file.path(proj_root, "runner", "olney_validation.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))
source(file.path(proj_root, "runner", "fit_survey.R"))
source(file.path(proj_root, "runner", "abc_waves.R"))
source(file.path(proj_root, "runner", "fit_mortality.R"))
source(file.path(proj_root, "runner", "species_fit.R"))
source(file.path(proj_root, "runner", "simple_model.R"))

# A copy of the repo's config, species and data with one text replacement in 'file'.
fit_broken_root <- function(file, from, to) {
  root <- tempfile("mnsim_fit_"); dir.create(root)
  for (d in c("config", "species", "data")) file.copy(file.path(repo_root, d), root, recursive = TRUE)
  path <- file.path(root, file); txt <- readLines(path)
  new <- sub(from, to, txt, fixed = TRUE)
  if (identical(new, txt)) stop("test setup: '", from, "' not found in ", file)
  writeLines(new, path)
  root
}

test_that("the Rhodo- fit blocks hold the average-decline constants unchanged", {
  set.seed(1)
  for (s in c("r_rubescens", "r_psidioides")) for (stage in c("A", "B")) {
    sp <- fit_spec(s, stage, repo_root)
    expect_identical(sp$simulator, "survey")
    expect_identical(sp$keys, SIMPLE_KEYS[[stage]])
    expect_identical(sp$stats, SIMPLE_STATS[[stage]][[s]])
    expect_identical(sp$seed, SIMPLE_SEED[[s]] + if (stage == "B") 7L else 0L)
    expect_identical(sp$check_seed, SIMPLE_CHECK_SEED)
    expect_identical(sp$demog_keys, SIMPLE_DEMOG_KEYS)
  }
  expect_identical(fit_spec("r_rubescens", "A", repo_root)$checks, c(olney_stand = 0.533))
  expect_length(fit_spec("r_psidioides", "A", repo_root)$checks, 0L)
  expect_identical(c(FIT_POOL, FIT_POOL_BASE, FIT_CHECK_POOL_BASE),
                   c(SIMPLE_POOL, SIMPLE_POOL_BASE, SIMPLE_CHECK_POOL_BASE))
})

test_that("through the old wrapper the config and the spin-up cache hash are as before", {
  set.seed(1)
  for (s in c("r_rubescens", "r_psidioides")) for (stage in c("A", "B")) {
    old <- simple_config(s, stage, repo_root)
    new <- fit_config(fit_spec(s, stage, repo_root), repo_root, variant = simple_variant)
    expect_identical(new$params, old$params)
    expect_identical(new$priors, old$priors)
    expect_identical(fit_hash(new$params, new$priors$key), simple_hash(old$params, old$priors$key))
  }
  # Without the variant (runner/fit_species.R) the priors are the same; the params are the file's.
  sp <- fit_spec("r_rubescens", "A", repo_root)
  expect_identical(fit_config(sp, repo_root)$priors, simple_config("r_rubescens", "A", repo_root)$priors)
  expect_identical(fit_config(sp, repo_root)$params, species_config("r_rubescens", root = repo_root)$params)
})

test_that("the observed statistics come from the targets; a statistic without one is refused", {
  set.seed(1)
  sp <- fit_spec("r_psidioides", "B", repo_root)
  z <- fit_observed(sp, repo_root)
  expect_true(all(sp$stats %in% names(z)))
  sp$stats <- c(sp$stats, "no_such_stat")
  expect_error(fit_observed(sp, repo_root), "statistics without targets for r_psidioides: no_such_stat", fixed = TRUE)
  expect_error(fit_run_fn(list(simulator = "other")), "unknown simulator", fixed = TRUE)
  expect_identical(fit_run_fn(fit_spec("r_psidioides", "A", repo_root)), survey_run)
})

test_that("fit block checks: unknown stage, keys without priors, unknown or ill-typed settings", {
  set.seed(1)
  expect_error(fit_spec("r_psidioides", "C", repo_root), "stage 'C' is not set", fixed = TRUE)
  expect_error(fit_spec("a_beckleri", "A", repo_root), "has no fit block", fixed = TRUE)
  f <- "species/r_psidioides_validation.yaml"
  root <- fit_broken_root(f, "value: [rust_dose_response__age_floor, rust_lag_half]",
                          "value: [rust_dose_response__age_floor, no_such_key]")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  expect_error(fit_config(fit_spec("r_psidioides", "A", root), root), "keys without priors for r_psidioides: no_such_key",
               fixed = TRUE)
  root2 <- fit_broken_root(f, "  check_seed:", "  chek_seed:\n    value: 1\n    source: \"x\"\n  check_seed:")
  on.exit(unlink(root2, recursive = TRUE), add = TRUE)
  expect_error(validation_config("r_psidioides", root = root2), "fit$chek_seed: not a setting", fixed = TRUE)
  root3 <- fit_broken_root(f, "value: \"survey\"", "value: \"grid\"")
  on.exit(unlink(root3, recursive = TRUE), add = TRUE)
  expect_error(validation_config("r_psidioides", root = root3), "'grid' is not one of: survey, pegg", fixed = TRUE)
  root4 <- fit_broken_root(f, "value: [P1_mean_dead, P2_share_extinct]", "value: []")
  on.exit(unlink(root4, recursive = TRUE), add = TRUE)
  expect_error(validation_config("r_psidioides", root = root4), "expected one or more strings", fixed = TRUE)
})
