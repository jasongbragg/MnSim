# tests/testthat/test-species-smoke.R
#
# Smoke test for the generated species files (PLAN.md Phase 4; notes T34): each
# loads, runs 50 years without errors at a small stand, keeps a population
# without rust, loses mature plants under rust, survives a forced fire, and
# writes the clonal, damage and reproduction census columns its modes switch on.

repo_root <- normalizePath(file.path(proj_root, ".."))

# Stand-size values in the species files are scaled to N0 = 10000 (notes T1).
small_stand <- function(p, N0 = 400L) {
  f <- N0 / p$N0
  p$N0 <- N0
  p$R_max <- p$R_max * f; p$K_half <- p$K_half * f
  p$juv_decline_dose_response$half_sat <- p$juv_decline_dose_response$half_sat * f
  p$shade_dose_response$half_sat <- p$shade_dose_response$half_sat * f
  if (!is.null(p$clonal_founder_genets)) p$clonal_founder_genets <- max(1, round(p$clonal_founder_genets * f))
  p
}

for (sp in c("r_rubescens", "r_psidioides")) {
  test_that(paste(sp, "runs 50 years and gives plausible output"), {
    set.seed(1)
    p <- small_stand(load_species(sp, root = repo_root))
    p$n_years <- 50L; p$fire_years <- integer(0)

    p$rust_start_year <- Inf
    r0 <- run_simulation(p)
    cs0 <- r0$census
    expect_identical(nrow(cs0), 50L)
    expect_false(anyNA(cs0$N_IUCN))
    expect_gt(min(cs0$N_IUCN), 0)
    expect_gt(tail(cs0$N_IUCN, 1), 0.3 * cs0$N_IUCN[1])          # persists without rust
    expect_true(all(c("N_genets", "N_rootstock_only", "births_sucker", "mean_damage") %in% names(cs0)))
    expect_true(all(cs0$mean_damage == 0))

    p$rust_start_year <- 20
    r1 <- run_simulation(p)
    cs1 <- r1$census
    expect_false(anyNA(cs1$N_IUCN))
    expect_true(all(c("share_flowering_suppressed", "fruit_success") %in% names(cs1)))
    expect_gt(max(cs1$mean_damage[cs1$year >= 20]), 0.3)
    # NA in a year with no plant eligible to flower (late in a heavy decline)
    expect_gt(mean(cs1$share_flowering_suppressed[cs1$year >= 22], na.rm = TRUE), 0.2)
    expect_lt(tail(cs1$N_IUCN, 1), 0.7 * cs1$N_IUCN[cs1$year == 19])  # rust removes mature plants

    # A fire that reaches the stand: fire kill, resprouting and rootstock paths run.
    # Plant-level extent, so the fire is certain to reach the stand (a stand-level
    # fire reaches it with P = its size, which made this test depend on the stream)
    q <- modifyList(p, list(fire_prob_annual = 0, fire_years = 30L, fire_p_fimp = 0.95, fire_size_sd = 0.01,
                            fire_extent_mode = "plant"))
    cs2 <- run_simulation(q)$census
    expect_false(anyNA(cs2$N_IUCN))
    expect_true(cs2$fire_event[cs2$year == 30])
    expect_gt(cs2$deaths_fire[cs2$year == 30], 0)
  })
}
