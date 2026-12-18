# Design note: calibration targets for R. rubescens and R. psidioides

Status: **approved 2026-12-07** (all recommended options; notes T36). Built: `scripts/targets.R`
(PLAN.md Phase 5, first item).
Olney is held out entirely as a validation (notes T35).

## 1. Purpose

Phase 5 fits the Phase 4 priors (notes T25–T33) to field data by rejection ABC. ABC compares
simulated and observed **summary statistics**. This note decides:
- which calibration-target rows become statistics;
- how a field survey is simulated (the observation model);
- which parameters are drawn and which stay at their prior centres;
- how the statistics are compared.

`scripts/targets.R` then turns the targets into statistics with their observed values, and
supplies a function that computes the same statistics from simulated sites.

## 2. Targets

### R. rubescens

| Statistic | Observed | Source row |
|---|---|---|
| S1. Per-site % dead, 2014 (~3.5 yr after rust): mean over sites, share of sites with no deaths, share ≥ 20% | 8.1%; 25/42 none; 6/42 ≥ 20% (Olney SF 1, the trial stand, held out) | `site_mortality_by_site` (Carnegie et al. 2016, Table 2) |
| S2. Paired resurveys 2014 → 2016: share of 2014 survivors dead by 2016, mean over sites | 0.371 from 5 sites (0.73 → 0.92, 0.25 → 0.30, 0 → 0.31, 0.10 → 0.50, 0.23 → 0.50) | `site_mortality_2014_2016[...]` (Pegg et al. 2017, Table 10) |
| S3. Mean crown transparency of surveyed trees, 2014 | 0.763 | `mean_crown_transparency` |

### R. psidioides

| Statistic | Observed | Source row |
|---|---|---|
| P1. Per-site % dead, 2014: mean over sites, share with no deaths, share ≥ 90% | 43.5% (57% pooled over trees); 3/18 none; 4/18 ≥ 90% | `site_mortality_by_site` (Carnegie et al. 2016, Table 4) |
| P2. Population status 2018: share extinct or not found; share reduced to suckers | 0.23; 0.61 (66 populations) | `populations_extinct_or_not_found_2018`, `populations_reduced_to_suckers_2018` (Fensham et al. 2020) |
| P3. Mean crown transparency, 2014 | 0.949 | `mean_crown_transparency` |
| P4. Fruit: mean fruit success of flowering plants after 2012, a year without flowering counted as 0 (T44) | ≈ 0 | `fruit_production_post_rust` |

### Left out, with the reason

- Leaf incidence, severity and disease ratings: the model has no leaf-level state.
- `resprout_fate` and `root_sucker_height_before_infection`: qualitative, or need a height the
  model does not have.
- `root_sucker_decline` (one site), `followup_site_mortality` and
  `tree_mortality_2016_subsample` (low confidence): kept as checks on the fitted model, not fitted.
- `post_fire_mortality` and `post_fire_reshoot_infection` (*R. rubescens*): one-off walkthrough
  counts after the 2019/20 fires. They are a check of the fire block, not fitted here.
- `annualised_decline_rate_r` and `tree_mortality_2014`: the same data as S1 and P1.
- All Olney rows: validation (notes T35). This includes Olney SF 1 in Table 2 (53.3%), which is
  the trial stand; Olney SF 2 is a different site and stays.

## 3. Observation model

- **A survey site is a small simulated stand.** Each site is simulated from before rust to the
  survey with its own seed. Stand-size values are scaled to it, as in the smoke test (notes T1,
  T34).
- **Surveyed trees.** Carnegie et al. took about the 20 nearest trees over 0.5 m. Each simulated
  site samples 20 stems alive when rust arrived that are older than an age standing in for 0.5 m.
  The same age assumption is used in the Olney run (T35).
  For a clonal species the sampled unit is the clump (genet), dead only when the whole plant is
  dead (user, 2026-12-08; notes T41).
- **Timing.** Rust starts in model year 2010 at every site (assessment `year_rust`, T4). The 2014
  survey is the end of model year 2013 (~3.5 yr). The Table 10 resurvey is the end of 2015, and
  the population status is the end of 2017.
- **Population status (P2).** A *R. psidioides* site counts as extinct or not found when it has no
  living stem. It counts as reduced to suckers when it has living stems but none of them mature
  with a living canopy (crown damage below 0.9; T44: "canopy dead; persisting as root suckers").
  The answer depends on stand size, so P2 needs a realistic population size (decision 3).
- **Site rust pressure.**
  - *R. psidioides* is in constant mode: every site has the anchor level.
  - *R. rubescens* is in SDM mode, so each site needs a pressure. The 43 Carnegie sites have names
    but no coordinates in our data. Decision 2 covers this.
  - In both cases the persistent site effect (`rust_site_sd`, T30) varies sites around their
    level. That is what produces sites with no deaths next to sites with 100% dead.

## 4. Parameters drawn

With about 50 priors per species, rejection ABC on all of them would need far too many runs. The
proposal is to **screen first**:
- Run a Morris screening of the targets' statistics over all priors (`runner/morris.R`, already
  written).
- Draw the most influential 8–12 parameters in ABC.
- Keep the rest at their prior centres. They are varied later in the Phase 6 sensitivity analysis.

Likely influential, judging from the smoke runs: the damage gain, recovery and death terms,
`rust_site_sd`, the young-plant rust terms, and for P2 the rootstock rate and hazard.

## 5. Comparing statistics

- **Distance.** Euclidean distance on statistics scaled by their spread across prior draws, the
  standard choice for rejection ABC (`abc` package).
- **Sampling error.** Each statistic carries the sampling error of the survey:
  - 43 and 18 sites, about 20 trees each;
  - 5 resurvey sites;
  - 66 populations.

  It is added to the simulated values by drawing the same number of sites and trees as the
  survey. The simulated statistics are therefore as noisy as the observed ones, and the posterior
  is not over-tight.
- **Acceptance.** Keep the closest 1% of draws. The posterior predictive check (a PLAN item) shows
  whether the fit reproduces the between-site spread as well as the mean.

## 6. Cost (to be benchmarked)

A 300-yr run of a 10,000-plant stand takes about 4 s. A site of a few hundred plants from 1700 to
2018 should take well under 1 s.
- **Per draw:** 43 sites (*R. rubescens*), or 18 sites plus 66 populations (*R. psidioides*), so
  roughly 30–60 s.
- **Total:** 10,000 draws is about 100–170 core-hours. That is overnight on a multi-core machine,
  or longer on the laptop.
- **Saving:** share one spin-up per site across draws of parameters that act only after rust (as
  `runner/pegg_sites.R` does). That cuts the cost severalfold.

Benchmark before deciding (PLAN item).

## 7. Decisions needed

1. **Targets as listed in section 2** (*recommended*), including the left-out list.
2. **Site pressures for R. rubescens.** (a) Draw each site's pressure from the SDM pressures of
   the species' occupied cells. This needs the spatial pipeline run for *R. rubescens*, which is
   the next spatial step anyway. (*recommended*) (b) Get the 43 site coordinates from Carnegie et
   al. 2016 (Table 1, if given) and use each site's own cell. (c) Use the anchor level for every
   site (the Olney run's choice), which would make `rust_site_sd` carry all the between-site
   spread.
3. **Stand size per simulated site.** About 200 plants for a Carnegie site, from which 20 trees are
   sampled. For a *R. psidioides* population in P2, a few dozen mature plants (the listing's
   "typical patch size"), with R_max, K_half and the canopy values scaled to it (T28's open item)
   (*recommended*). The alternative is one size for all.
4. **Screen with Morris, then fit 8–12 parameters** (*recommended*). The alternative is to fit
   all of them with a sequential ABC, which is much costlier.
5. **Sampling error built into the simulated statistics** (*recommended*).
6. **The age standing in for "over 0.5 m"** (*recommended*: 3 yr, the lower end of the Olney
   tree-age assumption). This is a prior, logged with its reason.

## 8. Decisions (2026-12-07, user: "recommended options all look good")

1. Targets as in section 2.
2. *R. rubescens* site pressures drawn from the SDM pressures of the species' occupied cells (needs
   the spatial pipeline run for *R. rubescens*).
3. About 200 plants per Carnegie site; a few dozen mature plants per *R. psidioides* population
   for P2, with stand-size values scaled to each.
4. Morris screening, then 8–12 parameters fitted.
5. Sampling error built into the simulated statistics.
6. Age 3 yr stands in for "over 0.5 m" (prior [2, 5]).

Changes made while building `scripts/targets.R`, from the per-site table:
- Holding Olney out drops Olney SF 1 (the trial stand, 53.3%) from S1: 42 sites, mean 8.1% (was
  9.2% over 43).
- Without it only one site (73%) is at or above 50%, so a "≥ 50%" share would rest on one site.
  S1's tail statistic is the share of sites at or above 20% instead (6/42). P1 keeps ≥ 90% (4/18).
- S2 is the mean over the 5 sites of the share of 2014 survivors dead by 2016; simulated, from
  5 sites drawn at random among those with survivors.
