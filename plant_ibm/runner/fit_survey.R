# runner/fit_survey.R
#
# The Phase 5 fit set-up per species (notes T58, T59, T60; docs/design_calibration_waves.md
# section 4): the fitted parameters, the fitted statistics with their observed values and field
# sampling sd, and the simulator for one parameter set (a whole survey, plus the Olney trial for
# R. rubescens). Used by runner/abc_waves.R. Requires scripts/targets.R, runner/survey_sites.R,
# runner/olney_validation.R, runner/site_params.R, runner/morris_survey.R loaded.

# Fitted parameters (T50 set plus the site tolerance sd; T52, T58). The other priors stay at the
# species file's values.
FIT_KEYS <- c("damage_gain_dose_response__half_sat", "damage_gain_dose_response__max_effect",
              "rust_site_sd", "senescence_dose_response__max_effect", "damage_recovery",
              "age_first_flower_mean", "R_max", "damage_tolerance", "damage_reserve",
              "damage_tolerance_site_sd")

# The Rhodo- species files select the stage A model since notes T68. The damage-mode fits and
# screens (T40-T63: this file, runner/abc_waves.R, runner/morris_survey.R) need the earlier files:
# damage_mode_root() writes a separate root (config, data, species) whose copy of
# data/rust_species_params.csv holds these values (the rows' values before T68) and whose species
# files are built from it by scripts/csv_to_yaml.R. Pass it as 'root'. The repository is not changed.
# For the command-line runs, write it to a lasting directory (dir = ...) and set MNSIM_ROOT to it
# (runner/fit_sparing.R takes '..' as its root and needs that line changed). Not yet tried end to end.
DAMAGE_MODE_SET <- list(rust_hazard_mode = "damage", damage_debt = "accumulate", rust_flower_driver = "damage",
                        rust_flower_dose_response__max_effect = "0.95", rust_lag_mode = "none",
                        rust_site_sd = "1", damage_tolerance_site_sd = "1",
                        rust_dose_response__age_floor = "0.01", rust_lag_half = "4")
damage_mode_root <- function(slugs = c("r_rubescens", "r_psidioides"), root = mnsim_root(),
                             dir = tempfile("mnsim_damage_")) {
  dir.create(file.path(dir, "species"), recursive = TRUE)
  for (d in c("config", "data")) file.copy(file.path(root, d), dir, recursive = TRUE)
  c2y <- new.env(); sys.source(file.path(root, "scripts", "csv_to_yaml.R"), envir = c2y)
  f <- file.path(dir, "data", "rust_species_params.csv")
  d <- utils::read.csv(f, colClasses = "character", check.names = FALSE)
  for (s in slugs) for (k in names(DAMAGE_MODE_SET)) {
    i <- which(d$species == c2y$SPECIES[[s]] & d$parameter == k & d$role == "parameter")
    if (length(i) != 1L) stop("damage-mode set: no single row for ", s, " ", k)
    d$value[i] <- DAMAGE_MODE_SET[[k]]
  }
  utils::write.csv(d, f, row.names = FALSE)
  for (s in slugs) {
    r <- suppressWarnings(c2y$build_species_yaml(s, dir))
    if (!r$ok) stop("damage-mode build of ", s, " has gaps: ", paste(r$gaps$key, collapse = ", "))
    writeLines(r$text, file.path(dir, "species", paste0(s, ".yaml")))
  }
  dir
}

# Seeds of the T58 checks (wave 1). Later waves use seed + 250000 with a draw step of 2e5, so no
# survey seed of a later wave equals one of wave 1 (step 1e6) and the per-site offsets (< 1e5 +
# 100) of two draws never overlap.
FIT_SEED <- c(r_rubescens = 20261211L, r_psidioides = 20261212L)

OLNEY_CELL <- 120913L                      # Olney SF (notes T35)
OLNEY_M14  <- c(0.733, 0.25, 0, 0.10, 0.233)  # Table 10 resurvey sites, 2014 mortality (S2 matched; T52)

# Observed statistics and their field sampling sd on the proportion scale.
#   Site means (mean dead, S2): sd of the per-site values / sqrt(number of sites).
#   Site shares (none, tail) and the 2018 status: binomial over sites / populations.
#   Mean transparency: binomial over sites, sqrt(p (1 - p) / n_sites) (no per-site values published;
#     conservative).
#   Olney: stand mortality binomial over 20 trees (a survey site); trial arms, assumed sd 0.03
#     (untreated) and 0.02 (treated; the reading 0.30-0.34, T50).
# The simulated statistics already carry the survey's sampling noise (same design), so adding the
# field sd counts it twice: deliberately conservative (keeps more space; design note section 2).
fit_targets <- function(slug, root = mnsim_root()) {
  o <- observed_targets(slug, root); s <- o$stats; n <- o$design$n_sites
  dead <- site_mortality(slug, root)
  bin <- function(p, m) sqrt(p * (1 - p) / m)
  if (slug == "r_rubescens") {
    rows <- target_rows(slug, root)
    rs <- rows$value[startsWith(rows$parameter, "site_mortality_2014_2016[")]
    pairs <- t(vapply(rs, function(x) numbers_in(x)[c(1, 3)], numeric(2)))
    among <- (pairs[, 2] - pairs[, 1]) / (1 - pairs[, 1])
    z <- c(s[c("S1_mean_dead", "S1_share_none", "S1_share_tail", "S2_dead_among_survivors",
               "S3_mean_transparency")],
           olney_stand = 0.533, olney_untr = 0.93, olney_trt = 0.32)   # T50: Table 2; Fig. 3 Aug 2014, Aug 2013
    sd <- c(sd(dead) / sqrt(n), bin(z[2], n), bin(z[3], n), sd(among) / sqrt(length(among)),
            bin(z[5], n), bin(0.533, 20), 0.03, 0.02)
  } else {
    z <- s[c("P1_mean_dead", "P1_share_none", "P1_share_tail", "P3_mean_transparency", "P2_share_extinct")]
    sd <- c(sd(dead) / sqrt(n), bin(z[2], n), bin(z[3], n), bin(z[4], n),
            bin(z[5], o$design$n_populations))
  }
  list(z = z, sd_p = stats::setNames(unname(sd), names(z)), design = o$design)
}

# One simulated survey at parameter values 'vec' (signature of morris_survey_run()).
# R. rubescens adds S2 on sites matched to the Table 10 sites and the Olney trial (T50, T52).
fit_survey_run <- function(slug, base, vec, sites_table, design, master_seed, survey_args = list()) {
  if (slug != "r_rubescens") return(morris_survey_run(slug, base, vec, sites_table, design, master_seed, survey_args))
  p <- vec_to_params(base, vec)
  sv <- do.call(simulate_survey, c(list(slug = slug, base = p, sites_table = sites_table,
                                        n_sites = design$n_sites, cell_rust = TRUE,
                                        master_seed = master_seed), survey_args))
  set.seed(master_seed)
  st <- survey_stats(slug, sv$sites, sv$populations, sv$site_fruit, design)
  ms <- fit_matched_s2(sv$sites, design, master_seed)
  ol <- tryCatch(fit_olney_stats(p, sites_table, master_seed),
                 error = function(e) c(olney_stand = NA, olney_untr = NA, olney_trt = NA, olney_z = NA, olney_u = NA))
  c(st, ms, ol)
}

fit_olney_stats <- function(p, sites_table, master_seed, n_stand = 3L, n_reps = 2L) {
  set.seed(master_seed + 555L)
  q <- build_site_params(p, sites_table[sites_table$cell_id == OLNEY_CELL, ])
  q <- apply_rust_site_effect(q, draw_rust_site_effect(q))
  q <- apply_damage_tolerance_effect(q, draw_damage_tolerance_effect(q))
  q <- apply_sparing_series(q, draw_sparing_series(q, SURVEY_TOLERANCE_YEARS))   # notes T61; none at rate 0
  q <- apply_lag_site_effect(q, draw_lag_site_effect(q))   # notes T64; none when sd 0
  q$fire_years <- integer(0); attr(q, "cell_id") <- OLNEY_CELL
  stand <- mean(vapply(seq_len(n_stand), function(j) {
    s <- simulate_survey_site(scale_stand(q, 100L), master_seed + 600L + j)
    mean(s$stems$dead_survey) }, 0))
  tr <- run_olney_validation(scale_stand(q, 300L), n_reps = n_reps, tree_age = c(3, 15), baseline = 0.32,
                             master_seed = master_seed + 700L)$trees
  c(olney_stand = stand,
    olney_untr = mean(tr$mean_transparency[tr$arm == "untreated" & tr$model_year == 2013]),
    olney_trt  = mean(tr$mean_transparency[tr$arm == "treated" & tr$model_year == 2012]),
    olney_z = q$rust_site_z, olney_u = if (is.null(q$damage_tolerance_z)) 0 else q$damage_tolerance_z)
}

fit_matched_s2 <- function(sites, design, master_seed) {
  set.seed(master_seed)                                  # same sampling as survey_stats()
  sites <- Filter(function(s) nrow(s) > 0L, sites)
  sites <- sites[sample.int(length(sites), design$n_sites)]
  sampled <- lapply(sites, sample_stems, design$trees_per_site)
  dead <- vapply(sampled, function(s) mean(s$dead_survey), numeric(1))
  open <- which(vapply(sampled, function(s) any(!s$dead_survey), logical(1)))
  pick <- integer(0)
  for (m in OLNEY_M14) { cand <- setdiff(open, pick); if (!length(cand)) break
    pick <- c(pick, cand[which.min(abs(dead[cand] - m))]) }
  among <- vapply(sampled[pick], function(s) mean(s$dead_resurvey[!s$dead_survey]), numeric(1))
  c(S2_matched = mean(among), S2_matched_2014 = mean(dead[pick]))
}

# Species config restricted to the fit set, in FIT_KEYS order.
fit_config <- function(slug, root = mnsim_root()) {
  cfg <- species_config(slug, root = root)
  if (!all(FIT_KEYS %in% cfg$priors$key)) stop("priors missing: ", paste(setdiff(FIT_KEYS, cfg$priors$key), collapse = ", "))
  cfg$priors <- cfg$priors[match(FIT_KEYS, cfg$priors$key), ]
  cfg
}
