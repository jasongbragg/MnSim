# tests/testthat/test-survey-sites.R
#
# runner/survey_sites.R (PLAN.md Phase 5; docs/design_calibration_targets.md;
# notes T38): simulated survey sites and populations in the form
# survey_stats() (scripts/targets.R) takes. Small stands, short spin-up.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(repo_root, "scripts", "targets.R"))
source(file.path(proj_root, "runner", "olney_validation.R"))   # crown_transparency()
source(file.path(proj_root, "runner", "survey_sites.R"))

rr <- species_config("r_rubescens", root = repo_root)
rr_sites <- load_site_params(file.path(proj_root, rr$spatial$data_dir, "site_params.csv"))

test_that("R. rubescens survey sites: surveyable stems, fates and site cells", {
  set.seed(1)
  sv <- simulate_survey("r_rubescens", rr$params, rr_sites, n_sites = 3L, master_seed = 5L,
                        N0_site = 40L, spinup_years = 30L)
  expect_length(sv$sites, 3L)
  for (s in sv$sites) {
    expect_true(all(c("dead_survey", "transparency", "dead_resurvey") %in% names(s)))
    expect_gt(nrow(s), 0L)
    expect_true(all(s$transparency[s$dead_survey] == 1))
    expect_true(all(s$transparency >= 0.32 & s$transparency <= 1))
    expect_false(anyDuplicated(s$id) > 0)                        # one row per clump (notes T41)
  }
  expect_true(all(sv$site_info$cell_id %in% rr_sites$cell_id))
  expect_true(all(sv$site_info$n_stems <= sv$site_info$n_pre))
  d <- list(n_sites = 3L, trees_per_site = 20L, tail_cut = 0.2, n_resurvey = 2L)
  st <- survey_stats("r_rubescens", sv$sites, design = d)
  expect_true(all(is.finite(st)))
  # Same seed, same survey; sites run in parallel give the same result
  sv2 <- simulate_survey("r_rubescens", rr$params, rr_sites, n_sites = 3L, master_seed = 5L,
                         N0_site = 40L, spinup_years = 30L, cores = 2L)
  expect_identical(sv2$sites, sv$sites)
})

test_that("surveyed stems are past the juvenile stage (notes T46)", {
  set.seed(1)
  p <- scale_stand(rr$params, 40L); p$fire_prob_annual <- 0
  p$age_first_flower_mean <- 6; p$age_first_flower_sd <- 2
  st <- run_survey_stand(p, 11L, SURVEY$year_survey, 30L)
  pre <- st$pre$individuals; sv <- st[[as.character(SURVEY$year_survey)]]$individuals
  ids <- pre$id[pre$alive]; k <- match(ids, sv$id)
  expect_true(any(sv$age[k] < sv$age_first_flower[k]))          # juveniles present in the stand
  s <- simulate_survey_site(p, 11L, spinup_years = 30L)$stems
  adult <- k[sv$age[k] >= sv$age_first_flower[k]]
  expect_setequal(s$id, unique(sv$genet_id[adult]))             # rows are clumps (notes T41)
})

test_that("R. psidioides: cells set fire, pressure stays constant; status populations and fruit", {
  set.seed(1)
  rp <- species_config("r_psidioides", root = repo_root)
  rp_sites <- load_site_params(file.path(proj_root, rp$spatial$data_dir, "site_params.csv"))
  set.seed(3)
  q <- survey_site_params(rp$params, rp_sites, cell_rust = FALSE)
  k <- match(attr(q, "cell_id"), rp_sites$cell_id)
  expect_identical(q$fire_prob_annual, rp_sites$fire_prob_annual[k])
  expect_equal(q$annual_env_alpha / (q$annual_env_alpha + q$annual_env_beta),
               plogis(qlogis(0.7) + q$rust_site_z))                  # anchor level, site effect only
  sv <- simulate_survey("r_psidioides", rp$params, rp_sites, n_sites = 2L, n_populations = 3L,
                        cell_rust = FALSE, master_seed = 7L, N0_site = 40L, N0_population = 20L,
                        spinup_years = 30L)
  expect_false("dead_resurvey" %in% names(sv$sites[[1]]))
  expect_true(all(sv$site_info$cell_id %in% rp_sites$cell_id))
  expect_identical(nrow(sv$populations), 3L)
  expect_true(all(sv$populations$n_visible <= sv$populations$n_alive))
  expect_true(all(sv$populations$n_mature <= sv$populations$n_alive))
  expect_true(all(sv$populations$n_canopy <= sv$populations$n_mature))
  expect_true(all(sv$site_fruit >= 0 & sv$site_fruit <= 1))            # fruit_score: never NA (0 when none flowered)
  expect_true(all(sv$populations$n_mature_pre > 0))
  expect_length(sv$site_fruit, 2L)
  d <- list(n_sites = 2L, trees_per_site = 20L, tail_cut = 0.9, n_populations = 3L)
  st <- survey_stats("r_psidioides", sv$sites, sv$populations, sv$site_fruit, d)
  expect_true(all(is.finite(st[c("P1_mean_dead", "P2_share_extinct", "P3_mean_transparency")])))
})

test_that("clump_survey: a clump is dead only when no stem of it is alive and old enough", {
  set.seed(1)
  # Survey table: clump 1 has one dead and one living stem; clump 2 only dead
  # stems, plus a living sucker too young to see; clump 3 a living sucker old enough.
  sv <- data.frame(id = 1:6, genet_id = c(1, 1, 2, 2, 2, 3), alive = c(FALSE, TRUE, FALSE, FALSE, TRUE, TRUE),
                   age = c(30, 20, 25, 25, 1, 4))
  k <- 1:4                                                       # surveyable stems (alive before rust)
  stems <- data.frame(id = sv$id[k], dead_survey = !sv$alive[k], transparency = c(1, 0.5, 1, 1))
  rs <- transform(sv, alive = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE), age = age + 2)
  cl <- clump_survey(stems, sv, k, min_age = 3, rs = rs)
  expect_identical(cl$id, c(1, 2))
  expect_identical(cl$dead_survey, c(FALSE, TRUE))
  expect_equal(cl$transparency, c(0.75, 1))
  expect_identical(cl$dead_resurvey, c(TRUE, FALSE))             # clump 2's sucker reached 3 yr
})

test_that("scale_stand scales stand-size values to N0", {
  set.seed(1)
  p <- scale_stand(rr$params, 100L)
  expect_identical(p$N0, 100L)
  expect_equal(p$R_max, rr$params$R_max / 100)
  expect_equal(p$K_half, rr$params$K_half / 100)
  expect_equal(p$clonal_founder_genets, max(1, round(rr$params$clonal_founder_genets / 100)))
})
