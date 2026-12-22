# tests/testthat/test-pegg-fit.R
#
# Simulator 'pegg' of the shared fit (runner/pegg_fit.R; docs/design_shared_fit.md section 3; notes
# T73): observed statistics, the cohort, the tagged-tree sample, and small runs at N0 500.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(repo_root, "scripts", "targets.R"))
source(file.path(proj_root, "runner", "survey_sites.R"))
source(file.path(proj_root, "runner", "species_fit.R"))
source(file.path(proj_root, "runner", "pegg_fit.R"))
# The site table path in the species file is relative to plant_ibm/.
proj_sites_table <- function(cfg) { old <- setwd(proj_root); on.exit(setwd(old)); fit_sites_table(cfg) }

test_that("observed statistics come from the plot table (0.48, 0.19, 0.43; exact plots 0.27, 0.2)", {
  set.seed(1)
  z <- pegg_targets("m_nodosa", repo_root)
  expect_equal(unname(z[c("Y_dead", "plots_mean_dead", "plots_share_none", "plots_mean_dead_exact",
                          "plots_share_none_exact")]),
               c(24 / 50, (24 + 0 + 28 + 10 + 5 + 0 + 0) / 350, 3 / 7, (24 + 0 + 28 + 10 + 5) / 250, 1 / 5))
  expect_equal(z[["dead_Kiwarrak"]], 0.56)
  sp <- fit_spec("m_nodosa", "A", repo_root)
  expect_identical(sp$simulator, "pegg"); expect_identical(sp$stats, "Y_dead")
  expect_identical(sp$keys, "rust_dose_response__resprout__max_effect")
  expect_identical(fit_spec("m_nodosa", "B", repo_root)$stats, "plots_mean_dead")
  expect_identical(fit_spec("m_nodosa", "Bx", repo_root)$stats, "plots_mean_dead_exact")
  expect_equal(sp$checks[["Y_flowering"]], 0.15)
  expect_true(all(sp$demog_keys %in% species_config("m_nodosa", root = repo_root)$priors$key))
})

test_that("stage A needs Yarringully alone; stages B and checks need every plot, indexed as in the table", {
  set.seed(1)
  dA <- pegg_design(fit_spec("m_nodosa", "A", repo_root), repo_root)
  expect_identical(names(dA$index), "Yarringully"); expect_identical(unname(dA$index), 1L)
  expect_identical(nrow(dA$plots), 2L)
  dB <- pegg_design(fit_spec("m_nodosa", "B", repo_root), repo_root)
  expect_length(dB$index, 7L)
  expect_identical(pegg_design(fit_spec("m_nodosa", "A", repo_root), repo_root, all_plots = TRUE)$index, dB$index)
})

test_that("the cohort is mature plants alive before the fire, without those the fire killed", {
  set.seed(1)
  v <- list(year_fire = 2020L, year_survey = 2022L, n_post = 3L)
  mk <- function(alive, age, death_year = NA, death_cause = NA, resprout = FALSE)
    data.frame(id = 1:6, alive = alive, age = age, age_first_flower = 5, death_year = death_year,
               death_cause = death_cause, resprout = resprout, flowering = FALSE)
  pre <- mk(c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE), c(10, 10, 10, 10, 2, 10))   # 5: juvenile; 6: dead
  end <- mk(c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE), 10,
            death_year = c(2020, 2020, NA, 2022, 2020, 2000), death_cause = c("fire", "rust", NA, "rust", "fire", "x"))
  mid <- mk(c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE), 10, resprout = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
  st <- list(`2019` = list(individuals = pre), `2021` = list(individuals = mid), `2022` = list(individuals = end))
  ch <- pegg_cohort(st, v)
  expect_identical(ch$n_cohort, 4L)                  # plants 1-4
  expect_identical(ch$n_resprout, 3L)                # plant 1 killed by the fire
  expect_equal(ch$S, c(2 / 3, 2 / 3, 1 / 3))         # plant 2 dies in year 1, plant 4 in year 3
  expect_equal(ch$flowering, 1 / 2)                  # survivors 3 (recovered) and 4 (still resprouting)
})

test_that("tagged trees die interval by interval among those still at risk", {
  set.seed(1)
  S <- c(0.8, 0.5, 0.5)
  # Yarringully's intervals: [3, 12] then [12, 25]; at p = 1 in the first, none are left for the second
  expect_equal(interval_mortality(S, 0, 12), 0.2)
  expect_equal(interval_mortality(S, 12, 24), 1 - 0.5 / 0.8)
  expect_equal(interval_mortality(c(0, 0, 0), 3, 12), 1)
})

test_that("a stage A draw runs Yarringully only, from the cache; more resprout mortality, more deaths", {
  set.seed(1)
  sp <- fit_spec("m_nodosa", "A", repo_root); cfg <- fit_config(sp, repo_root)
  tab <- proj_sites_table(cfg); d <- fit_design(sp, repo_root)
  cache <- tempfile("pegg_cache_"); on.exit(unlink(cache, recursive = TRUE))
  sa <- list(cache_dir = cache, pool_base = FIT_POOL_BASE)
  key <- "rust_dose_response__resprout__max_effect"
  s0 <- pegg_run("m_nodosa", cfg$params, setNames(0, key), tab, d, 20261223L, sa)
  expect_true(all(c("Y_dead", "Y_flowering", "Y_S12") %in% names(s0)))
  expect_false("plots_mean_dead" %in% names(s0))
  expect_identical(list.files(cache), sprintf("p%d_plot01.rds", FIT_POOL_BASE + (20261223L %/% 2e5) %% FIT_POOL))
  s1 <- pegg_run("m_nodosa", cfg$params, setNames(1, key), tab, d, 20261223L, sa)
  expect_gt(s1[["Y_dead"]], s0[["Y_dead"]] + 0.2)
  expect_identical(pegg_run("m_nodosa", cfg$params, setNames(1, key), tab, d, 20261223L, sa), s1)   # warm = same
  expect_true(s1[["Y_n_cohort"]] > 50)
})

test_that("a draw over all seven plots gives the plot statistics", {
  set.seed(1)
  sp <- fit_spec("m_nodosa", "B", repo_root); cfg <- fit_config(sp, repo_root)
  cache <- tempfile("pegg_cache_"); on.exit(unlink(cache, recursive = TRUE))
  s <- pegg_run("m_nodosa", cfg$params, c(rust_dose_response__resprout__max_effect = 0.5), proj_sites_table(cfg),
                fit_design(sp, repo_root), 20261230L, list(cache_dir = cache, pool_base = FIT_POOL_BASE))
  dead <- s[grep("^dead_", names(s))]
  expect_length(dead, 7L)
  expect_equal(s[["plots_mean_dead"]], mean(dead))
  expect_equal(s[["plots_share_none"]], mean(dead == 0))
  expect_equal(s[["Y_dead"]], s[["dead_Yarringully"]])
  expect_true(all(abs(dead * 50 - round(dead * 50)) < 1e-9))     # whole trees of 50
})
