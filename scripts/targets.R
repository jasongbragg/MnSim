#!/usr/bin/env Rscript
# scripts/targets.R
#
# Calibration targets as summary statistics (PLAN.md Phase 5;
# docs/design_calibration_targets.md, approved 2026-12-07; notes T36).
#
#   observed_targets(slug)  the observed statistics, read from the species'
#                           calibration_target rows and data/validation/, with
#                           the survey design (sites, trees per site, ...).
#   survey_stats(slug, sites, populations, site_fruit, design)
#                           the same statistics from simulated sites, sampled
#                           as the surveys were (same numbers of sites and
#                           trees), so simulated statistics carry the surveys'
#                           sampling error.
#
# Olney is held out entirely as a validation (notes T35): the trial stand
# (Olney SF 1) is dropped from the per-site table. Olney SF 2 is another site.
#
# SIMULATED INPUT (built by the site runner, one simulated stand per site)
#   sites        list, one data.frame per simulated survey site, holding the
#                stems a surveyor could sample: alive when rust arrived and
#                past the juvenile stage (age >= age_first_flower) at the
#                survey or at death (notes T46). Columns:
#                  dead_survey    logical, dead at the 2014 survey (end of model year 2013)
#                  transparency   crown transparency at the survey, b + (1 - b) D, dead = 1
#                  dead_resurvey  logical, dead at the 2016 resurvey (R. rubescens only)
#   populations  R. psidioides only: data.frame, one row per simulated
#                population at the end of model year 2017, columns n_alive
#                (living stems), n_visible (living stems of age >= SURVEY$min_age,
#                standing for 0.5 m), n_mature (living stems of reproductive age)
#                and n_canopy (of those, stems with crown damage below
#                SURVEY$canopy_dead_damage). "Extinct or not found" = no visible
#                stem (seedlings and new sprouts under 0.5 m are not seen; notes
#                T60). "Reduced to suckers" = visible stems but none with a canopy
#                (notes T44).
#   site_fruit   R. psidioides only: numeric, per site, mean over model years
#                2012 on of the yearly mean fruit success of flowering plants,
#                0 in a year no plant flowered (notes T44).
#
# USAGE (from the repository root, with R 4.3.1)
#   Rscript scripts/targets.R r_rubescens     # print the observed statistics

SURVEY <- list(
  trees_per_site = 20L,   # "the 20 nearest trees >0.5 m" (Carnegie et al. 2016)
  min_age        = 3,     # yr, standing in for 0.5 m (notes T36, decision 6); since T46 only for a clump's visible living stem
  year_survey    = 2013L, # end of model year 2013 = 2014 survey, ~3.5 yr after rust
  year_resurvey  = 2015L, # Table 10 resurvey, 2016
  year_status    = 2017L, # Fensham et al. 2020 population status, 2018
  year_fruit_from = 2012L,
  canopy_dead_damage = 0.9, # crown damage D at which a stem counts as canopy dead (transparency ~0.93; notes T44)
  held_out_sites = "Olney SF 1"
)

TARGET_SPECIES <- c(r_rubescens = "Rhodamnia rubescens", r_psidioides = "Rhodomyrtus psidioides")

targets_root <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) normalizePath(file.path(dirname(sub("^--file=", "", a[1])), ".."))
  else normalizePath(".")
}

# ---- Observed ----------------------------------------------------------------

target_rows <- function(slug, root) {
  d <- utils::read.csv(file.path(root, "data", "rust_species_params.csv"), colClasses = "character")
  d[d$species == TARGET_SPECIES[[slug]] & d$role == "calibration_target", ]
}

row_value <- function(rows, parameter) {
  v <- rows$value[rows$parameter == parameter]
  if (length(v) != 1L) stop("expected one calibration_target row '", parameter, "', found ", length(v))
  v
}

numbers_in <- function(s) as.numeric(regmatches(s, gregexpr("-?[0-9]*\\.?[0-9]+", s))[[1]])

site_mortality <- function(slug, root) {
  d <- utils::read.csv(file.path(root, "data", "validation", "carnegie2016_site_mortality.csv"),
                       comment.char = "#")
  d <- d[d$species == TARGET_SPECIES[[slug]] & !d$site %in% SURVEY$held_out_sites, ]
  d$pct_dead / 100
}

# Per-site statistics: mean share dead, share of sites with none, share at or
# above the tail cut (20% for R. rubescens, where one site exceeds 50%; 90%
# for R. psidioides).
TAIL_CUT <- c(r_rubescens = 0.20, r_psidioides = 0.90)

site_stats <- function(dead_share, tail_cut, prefix) {
  setNames(c(mean(dead_share), mean(dead_share == 0), mean(dead_share >= tail_cut - 1e-9)),
           paste0(prefix, c("_mean_dead", "_share_none", "_share_tail")))
}

observed_targets <- function(slug, root = targets_root()) {
  if (!slug %in% names(TARGET_SPECIES)) stop("no targets for '", slug, "'")
  rows <- target_rows(slug, root)
  dead <- site_mortality(slug, root)
  design <- list(n_sites = length(dead), trees_per_site = SURVEY$trees_per_site,
                 tail_cut = TAIL_CUT[[slug]])
  if (slug == "r_rubescens") {
    rs <- rows$value[startsWith(rows$parameter, "site_mortality_2014_2016[")]
    pairs <- t(vapply(rs, function(s) numbers_in(s)[c(1, 3)], numeric(2)))   # 2014, 2016 shares
    among <- (pairs[, 2] - pairs[, 1]) / (1 - pairs[, 1])
    design$n_resurvey <- length(rs)
    stats <- c(site_stats(dead, design$tail_cut, "S1"),
               S2_dead_among_survivors = mean(among),
               S3_mean_transparency = as.numeric(row_value(rows, "mean_crown_transparency")),
               S3_share_over_60 = as.numeric(row_value(rows, "share_trees_transparency_over_60")))   # notes T56
  } else {
    u <- rows$units[rows$parameter == "populations_extinct_or_not_found_2018"]
    design$n_populations <- as.integer(numbers_in(u)[1])
    stats <- c(site_stats(dead, design$tail_cut, "P1"),
               P2_share_extinct = as.numeric(row_value(rows, "populations_extinct_or_not_found_2018")),
               P2_share_suckers = as.numeric(row_value(rows, "populations_reduced_to_suckers_2018")),
               P3_mean_transparency = as.numeric(row_value(rows, "mean_crown_transparency")),
               P3_share_over_90 = as.numeric(row_value(rows, "share_trees_transparency_over_90")),   # notes T56
               P4_fruit_success = as.numeric(row_value(rows, "fruit_production_post_rust")))
  }
  list(stats = stats, design = design)
}

# ---- Simulated ---------------------------------------------------------------

sample_stems <- function(st, n) st[sample.int(nrow(st), min(n, nrow(st))), , drop = FALSE]

survey_stats <- function(slug, sites, populations = NULL, site_fruit = NULL, design) {
  need <- c("dead_survey", "transparency", if (slug == "r_rubescens") "dead_resurvey")
  for (s in sites) if (!all(need %in% names(s))) stop("site table lacks: ", paste(setdiff(need, names(s)), collapse = ", "))
  sites <- Filter(function(s) nrow(s) > 0L, sites)
  if (length(sites) < design$n_sites) stop("need ", design$n_sites, " sites with stems, got ", length(sites))
  sites <- sites[sample.int(length(sites), design$n_sites)]
  sampled <- lapply(sites, sample_stems, design$trees_per_site)
  dead <- vapply(sampled, function(s) mean(s$dead_survey), numeric(1))
  transp <- mean(unlist(lapply(sampled, `[[`, "transparency")))
  if (slug == "r_rubescens") {
    open <- which(vapply(sampled, function(s) any(!s$dead_survey), logical(1)))
    pick <- open[sample.int(length(open), min(design$n_resurvey, length(open)))]
    among <- vapply(sampled[pick], function(s) mean(s$dead_resurvey[!s$dead_survey]), numeric(1))
    c(site_stats(dead, design$tail_cut, "S1"),
      S2_dead_among_survivors = if (length(among)) mean(among) else NA_real_,
      S3_mean_transparency = transp,
      S3_share_over_60 = mean(unlist(lapply(sampled, `[[`, "transparency")) > 0.6))   # dead = 1 (notes T56)
  } else {
    if (is.null(populations) || nrow(populations) < design$n_populations)
      stop("need ", design$n_populations, " simulated populations")
    pp <- populations[sample.int(nrow(populations), design$n_populations), ]
    c(site_stats(dead, design$tail_cut, "P1"),
      P2_share_extinct = mean(pp$n_visible == 0),                      # notes T60
      P2_share_suckers = mean(pp$n_visible > 0 & pp$n_canopy == 0),
      P3_mean_transparency = transp,
      P3_share_over_90 = mean(unlist(lapply(sampled, `[[`, "transparency")) > 0.9),   # dead = 1 (notes T56)
      P4_fruit_success = if (all(is.na(site_fruit))) NA_real_ else mean(site_fruit, na.rm = TRUE))
  }
}

# ---- CLI ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 1L) stop("usage: Rscript scripts/targets.R <slug>")
  o <- observed_targets(args[1])
  print(round(o$stats, 3))
  str(o$design)
}
