# tests/testthat/test-targets.R
#
# scripts/targets.R (PLAN.md Phase 5; docs/design_calibration_targets.md;
# notes T36): observed statistics come from the CSV and the per-site table
# with Olney held out, and simulated sites give the same statistics.

repo_root <- normalizePath(file.path(proj_root, ".."))
tg <- new.env()
sys.source(file.path(repo_root, "scripts", "targets.R"), envir = tg)

test_that("observed targets: R. rubescens without the Olney trial stand", {
  set.seed(1)
  o <- tg$observed_targets("r_rubescens", repo_root)
  expect_identical(o$design$n_sites, 42L)
  expect_identical(o$design$n_resurvey, 5L)
  expect_equal(unname(o$stats["S1_mean_dead"]), 0.0814, tolerance = 1e-3)
  expect_equal(unname(o$stats["S1_share_none"]), 25 / 42)
  expect_equal(unname(o$stats["S1_share_tail"]), 6 / 42)
  among <- c((0.916 - 0.733) / 0.267, 0.05 / 0.75, 0.308, 0.4 / 0.9, (0.5 - 0.233) / 0.767)
  expect_equal(unname(o$stats["S2_dead_among_survivors"]), mean(among))
  expect_equal(unname(o$stats["S3_mean_transparency"]), 0.763)
  expect_equal(unname(o$stats["S3_share_over_60"]), 0.79)
})

test_that("observed targets: R. psidioides", {
  set.seed(1)
  o <- tg$observed_targets("r_psidioides", repo_root)
  expect_identical(o$design$n_sites, 18L)
  expect_identical(o$design$n_populations, 66L)
  expect_equal(unname(o$stats[c("P1_mean_dead", "P1_share_none", "P1_share_tail")]),
               c(0.4354, 3 / 18, 4 / 18), tolerance = 1e-3)
  expect_equal(unname(o$stats[c("P2_share_extinct", "P2_share_suckers", "P3_mean_transparency", "P4_fruit_success")]),
               c(0.23, 0.61, 0.9488, 0))
  expect_equal(unname(o$stats["P3_share_over_90"]), 0.82)
})

site <- function(n, n_dead, n_dead_later = 0L, alive_tr = 0.5) {
  d <- seq_len(n) <= n_dead
  data.frame(dead_survey = d, transparency = ifelse(d, 1, alive_tr),
             dead_resurvey = d | seq_len(n) <= n_dead + n_dead_later)
}

test_that("simulated sites give the statistics, sampled as the survey", {
  set.seed(1)
  des <- list(n_sites = 4L, trees_per_site = 20L, tail_cut = 0.2, n_resurvey = 2L)
  sites <- list(site(20, 0, 10), site(20, 10, 5), site(30, 0, 0), site(20, 20), site(0, 0))
  s <- tg$survey_stats("r_rubescens", sites, design = des)
  expect_equal(unname(s["S1_mean_dead"]), (0 + 0.5 + 0 + 1) / 4)
  expect_equal(unname(s["S1_share_none"]), 0.5)
  expect_equal(unname(s["S1_share_tail"]), 0.5)
  # the fully dead site cannot be resurveyed; the 30-stem site is sampled down to 20
  expect_true(s["S2_dead_among_survivors"] >= 0 && s["S2_dead_among_survivors"] <= 0.5)
  expect_equal(unname(s["S3_mean_transparency"]), (20 * 0.5 + 10 * 1 + 10 * 0.5 + 20 * 0.5 + 20 * 1) / 80)
  expect_equal(unname(s["S3_share_over_60"]), 30 / 80)                 # dead (1) above 0.6, living (0.5) not
  expect_error(tg$survey_stats("r_rubescens", sites[1:3], design = des), "need 4 sites")
  expect_error(tg$survey_stats("r_rubescens", list(site(5, 0)[, 1:2]), design = des), "dead_resurvey")
})

test_that("simulated populations give the status shares", {
  set.seed(1)
  des <- list(n_sites = 2L, trees_per_site = 20L, tail_cut = 0.9, n_populations = 4L)
  # Suckers = visible stems but none with a canopy: a mature stem with a dead crown counts as suckers (notes T44).
  # Extinct = no visible stem: the first population has only seedlings, unseen in the field (notes T60)
  pops <- data.frame(n_alive = c(4, 5, 3, 10), n_visible = c(0, 2, 3, 10),
                     n_mature = c(0, 0, 1, 4), n_canopy = c(0, 0, 0, 4))
  s <- tg$survey_stats("r_psidioides", list(site(20, 19), site(20, 2)), pops,
                       site_fruit = c(0.1, NA), design = des)
  expect_equal(unname(s[c("P1_mean_dead", "P1_share_tail")]), c(0.525, 0.5))
  expect_equal(unname(s[c("P2_share_extinct", "P2_share_suckers", "P4_fruit_success")]), c(0.25, 0.5, 0.1))
  expect_equal(unname(s["P3_share_over_90"]), 21 / 40)                 # dead (1) above 0.9, living (0.5) not
  expect_error(tg$survey_stats("r_psidioides", list(site(20, 1), site(20, 1)), pops[1:2, ], design = des),
               "4 simulated populations")
})
