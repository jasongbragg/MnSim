# Design note: a stripped-back model of average decline for the *Rhodo-* species

Status: **approved by the user 2026-12-19 and built** (notes T64; decisions in section 9). Stage A and
stage B both fitted and compared (user: build stage B too, for the full comparison). Results
2026-12-20 in notes T65: CR 99-100% for both species, fire exposure no effect. Stage A adopted (T66);
synthesis in `docs/rhodo_average_decline.md`. Section 8's species-file settings are in the Rhodo-
species files since 2026-12-21 (notes T68); `simple_variant()` (`runner/simple_model.R`) still sets them in the runners.

## 1. Principle

The *Rhodo-* species are here to show that the *M. nodosa* model generalises (user, 2026-12-19). So
the model for them goes back to the *M. nodosa* form, and departs from it only where the biology or
the decline of these species demands it. Build the simplest version first and add complexity only
when a comparison shows it is needed. Do not start complex and strip down.

The core goal is now the **average decline** (T61): plant numbers fitted on means, with the
range-wide data as corroboration only, and a plain statement of what the model misses
(`docs/knowledge_gaps.md`). The mechanisms tried for the spread between sites and for the timing of
deaths (damage memory, damage debt, site tolerance, variable rust years, episodic sparing; T43-T63)
did not improve the average fits, and none reconciled average death rates with spared sites. They
stay documented as good-faith attempts. Their code stays, switched off at defaults that leave runs
unchanged.

## 2. What changes, against the current *Rhodo-* model and against *M. nodosa*

| Part | Current *Rhodo-* model | Proposed | *M. nodosa* |
|---|---|---|---|
| Rust death | crown damage D (gain, recovery) → damage hazard + damage debt (tolerance, reserve) | **M. nodosa disease-triangle hazard × an exposure lag** (section 3) | disease-triangle hazard, no lag |
| Flowering under rust | driven by crown damage | **off** (as built: `rust_flower_dose_response` max_effect 0, as *M. nodosa*; fruit suppression alone stops recruitment) | off |
| Fruit under rust | saturating in pressure | unchanged | as *Rhodo-* (hook added T21) |
| Between-site variation | episodic sparing (*R. psidioides*), persistent site effects (earlier fits) | **none**: `rust_site_sd` 0, site tolerance off, `sparing_rate` 0 | `rust_site_sd` 0 |
| Clonal stage | genets, root suckering, rootstock survival | **kept** (user: the biology matters, and it carries the model to *U. australis*) | none |
| Fire parameters | in the prior draws (Morris: last) | **fixed** (section 6) | fitted to Pegg plots (Phase 2) |
| Demographic parameters | senescence, R_max, age at first flowering in the fit set | **fixed at prior centres** (section 5) | fitted / sourced |
| Fitted statistics | 3-5 per species, including between-site shares | **means only** (section 4) | Pegg plot mortality |

The departures from *M. nodosa* that remain, each needed by the data: the exposure lag (a slow
start, then rising death: *R. rubescens* 8% dead by 2014, 42% by 2016), the clonal stage, fruit
suppression (no fruit seen since rust), and the species-specific rust mode and arrival (T24).

## 3. Rust death with an exposure lag

Rust death keeps the *M. nodosa* form, the disease triangle in `nominate_deaths()`:
p_rust = (1 - resistance) × microsite susceptibility × annual pressure × (age hazard + resprout
bonus), with the age hazard falling from `age_peak` (young plants) to `age_floor` (adults). One
factor is added:

    p_rust <- p_rust × L(E_t),   L(E) = E^n / (E^n + E50^n)

- **E_t is the site's exposure time**: the years since rust arrived at the site, counting the
  current year (E = 1 in 2010). As built it is not weighted by pressure: the SDM pressure is nearly
  uniform over *R. rubescens* cells (T37) and *R. psidioides* uses constant pressure, so the two
  would hardly differ, and a count of years needs no state carried between run segments. It is a
  property of the site, so every plant there shares it. Young plants born after
  arrival therefore meet the full hazard (seedling susceptibility is high from the start, T27, T30).
  Fire does not reset it.
- **E50** (`rust_lag_half`, years) is the lag. **n** (`rust_lag_hill`) sets how abruptly
  the risk switches on. A large n gives a delayed pulse.
- The lag applies to death only. Flowering and fruit suppression act from the first year (no fruit
  seen since 2010, T32).
- Default `rust_lag_mode: none` gives L = 1, which is the *M. nodosa* model unchanged. No random
  numbers are drawn, so regression references hold.

**Why this may succeed where the debt failed.** T61 found that the shape of a per-plant
death-risk curve did not make a pulse, because the debt built at very different rates between sites,
which smeared the pulse out. Here the clock is the time since arrival, and arrival is 2010
everywhere (T44). With no site variation, the risk rises at the same time at every site, so a pulse
is possible by construction. This is the shared timing that T61 said a synchronous pulse needs.

**Later, only if needed (stage B):** let E50 vary between sites (a lognormal sd, one parameter), as
the user suggested. At any survey some sites would have collapsed abruptly while others were still
healthy, but every site is hit eventually. That agrees with the observation that few sites with
healthy trees remain, and it avoids the lasting refuges that persistent site effects carried into
the projections (T61). Stage B would let the share of sites with no deaths be fitted. Not built
now.

## 4. What is fitted

| Species | Fitted statistics (means only) | Fitted parameters | Checks, not fitted |
|---|---|---|---|
| *R. rubescens* | 2014 mean dead (0.081); cumulative loss by 2016 (0.42) | `age_floor`, `rust_lag_half` | Olney stand (held out, T35); share of sites with no deaths; tail |
| *R. psidioides* | 2014 mean dead (0.435); 2018 share of populations extinct (0.23) | `age_floor`, `rust_lag_half` (user: fit the lag) | shares none / tail |

- For *R. rubescens*, the 2014 and 2016 means together identify the level and the lag. In T61 the
  2014 statistic held the fit down, but that was a fit without a lag, where an early death rate
  implied a low later one. With a lag the two no longer conflict.
- For *R. psidioides* one mean cannot identify two parameters. So the lag stays prior-only and is
  reported as unnarrowed. That is a fieldwork-priority result in its own right (PLAN Phase 5).
  Alternatively, the 2018 extinct share is added if the model can reach it without site variation.
  The zero-spread fit could not (T61), so that is unlikely.
- `rust_lag_hill` n is fixed (4, a prior with range [2, 8] and a reason) unless there is a third
  statistic. `age_peak` stays at its prior centre (seedling hazard; the surveys count stems aged
  3 years or more).
- Priors: `age_floor` widened to [0, 0.5]. The current [0, 0.05] assumed adults die by damage, and
  42% loss in six years needs an annual adult risk of about 0.1 or more once the lag has passed.
  `rust_lag_half` [0, 10] years. Both need CSV rows (rule 5).

## 5. Fixed demographic parameters and a shared spin-up

Senescence, R_max and age at first flowering are fixed at their prior centres in the species files.
Under rust, flowering and fruit are suppressed, so they hardly affect the surveyed decline. With
only rust parameters varying, the pre-rust spin-up no longer depends on the draw. It is run once per
site and replicate and cached. T61 showed that a cached spin-up reproduces the run exactly. The
spin-up is about 95% of run time (T38), so a draw becomes roughly 10-20× cheaper. That allows
thousands of draws and a well-sampled posterior, where the current one has an ESS of about 20.

To keep variation between stands, cache several spin-ups per site (for example 10 seeds) and give
each draw one at random. The post-rust seed is new for each draw. This reverses T39 (full spin-up in
every draw), which assumed demographic parameters in the fit.

## 6. Fire: fixed, and how to justify it

- **The data cannot inform it.** Morris put the fire terms last for both species (T40, T42). The
  survey statistics barely respond to fire over 2010-2018. Fitting parameters the statistics do not
  respond to only adds noise to the posterior.
- **Generality.** The fire response parameters are those of *M. nodosa* (the *Rhodo-* priors are
  centred on them, T31), the one species where they were fitted to field data (Pegg plots, Phase 2).
  Keeping them is the default under the principle in section 1.
- **Habitat enters through fire frequency, not the response.** What differs for rainforest-margin
  species is how often fire reaches them. That is `fire_exposure`, the share of a cell's fire rate
  the habitat receives (T15, T31), now 0.5 for both species as a placeholder. Its justification
  comes from vegetation type: fire rates by vegetation class from FESM / the fire-rust project
  analyses (the existing Phase 5 item). Until those exist, the projections are repeated at
  `fire_exposure` 0.2 and 1.0 (its prior range), so the dependence is reported rather than hidden.
- Cell fire regimes in the range runs are unchanged (fire tables, D1-D5).

## 7. Runs and comparison

1. Benchmark the cached spin-up on 4 workers (at most 4-5 on a 15 GB machine, T63).
2. Fit as section 4: draws uniform on the fitted priors, ABC on the means, fresh-seed check.
3. **Comparison (user: "if it does just as well, it is in"):** the simple model against the current
   fits (*R. rubescens* zero-spread cum16 + Olney, T61; *R. psidioides* sparing, T61), on the fitted
   means, the checks and the range projections. Judged on means. The between-site checks are
   reported for both.
4. Range projections, 100 runs per species, 4 workers.

## 8. Implementation and tests

- `R/simulate.R`: carry E_t (cumulative relative pressure from `rust_start_year`).
  `R/mortality.R`: `rust_lag_factor(params, E)`, applied to `p_rust`. `config/schema.yaml`:
  `rust_lag_mode` {none, exposure_hill}, `rust_lag_half`, `rust_lag_hill`, all optional with
  defaults that turn them off.
- Species files: `rust_hazard_mode: instant`, `damage_debt: none`, `rust_flower_driver: pressure`,
  `sparing_rate: 0`, site sds 0, lag on. CSV rows for the changed values. The damage priors go,
  because the damage mode is off.
- `runner/fit_simple.R`: fit with the spin-up cache. The cache is keyed by species, site, seed and a
  hash of the non-fitted parameters, so a stale cache cannot be used.
- Tests: mode none identical (regression references unchanged); L(E50) = 0.5; L = 0 before arrival;
  E accumulates pressure; a cached spin-up and a full run give identical results; flowering by
  pressure as for *M. nodosa*.

## 9. Decisions (user, 2026-12-19)

Answers: (1) site clock; (2) fit the lag for both species (for *R. psidioides* with the 2018 extinct
share as the second statistic); (3) fixed demographic parameters and the cached spin-up, for now;
(4) fire as section 6; (5) stage B built now as well, for the full comparison. Stage B fits the
level, the lag and `rust_lag_site_sd`, on the stage A statistics plus the share of sites with no
deaths. Fit sizes: 3,000 draws per species and stage, rejection at the nearest 5%, 100-draw
fresh-seed checks on fresh stands (`runner/fit_simple.R`); projections `runner/range_simple.R`.

Original questions:


1. The rust hazard: the *M. nodosa* disease triangle × an exposure lag, with E counted from rust
   arrival at the site (shared by all plants there), as in section 3? Or per plant (time each plant
   has been exposed), which would also protect young plants born after arrival?
2. Fitted statistics and parameters as in section 4, with *R. psidioides*' lag prior-only?
3. Fixed demographic parameters and the cached spin-up (reversing T39)?
4. Fire fixed at the *M. nodosa*-centred values, with projections at `fire_exposure` 0.2 / 0.5 / 1.0
   until vegetation-type fire rates are available?
5. Stage B (lag varying between sites) only after the stage A comparison?
