# The average-decline model for *Rhodamnia rubescens* and *Rhodomyrtus psidioides*

Status: adopted 2026-12-20 (user; methodological notes T64-T66). This is the model used for the
*Rhodo-* IUCN projections from now on. Design: `docs/design_average_decline_model.md`. Gaps and
research programme: `docs/knowledge_gaps.md`.

## 1. In one paragraph

The *Rhodo-* model is the *M. nodosa* model with one addition: rust death switches on gradually
after rust reaches a site, following a Hill curve in the years since arrival. Everything else
is fixed at the species files' values, either taken from *M. nodosa* or sourced for these species:
demography, fire, the clonal stage and fruit suppression. Two parameters are fitted per species,
the adult rust hazard and the lag, to the mean death rates in the published surveys. The fitted
model matches those means, gives CR in essentially every range-wide run, does not depend on the
assumed fire exposure, and comes closer to independent range-wide data than any earlier version.
The more detailed field data show what it does not capture: the spread between sites, the
fungicide trial stand, whole-population loss in *R. psidioides*, bare-crowned survivors, and what
happens after the die-off. Those misses set out the research needed (section 7).

## 2. Why this form

The *Rhodo-* species are here to show that the *M. nodosa* model generalises (user, 2026-12-19).
So the model departs from the *M. nodosa* form only where the biology or the decline of these
species demands it, and complexity is added only when a comparison shows it is needed (notes T64).

The model was reached by subtraction. From 2026-12-08 to 2026-12-19 (notes T42-T63) the *Rhodo-*
model carried a crown-damage chain (damage gain and recovery, a damage-driven death hazard, a damage
"debt" with tolerance and reserve), between-site variation (persistent site effects, site tolerance,
yearly stress, episodic sparing), and 8-11 fitted parameters, including demographic ones. Those
mechanisms were attempts to reproduce the timing of deaths and the spared sites in the 2014 survey
together with the average loss. None did both, none improved the fit to the averages, and the
persistent site effects carried lucky refuges into the projections (section 8). The user then
set the goal as the best model of the **average** decline, stated plainly with its misses (T64).

## 3. The model

Rust death keeps the *M. nodosa* disease-triangle form (`nominate_deaths()`, `R/mortality.R`):

    p_rust = (1 - resistance) x microsite susceptibility x annual pressure
             x (age hazard + resprout bonus) x L(E)

    L(E) = E^n / (E^n + E50^n)

- The age hazard falls from `age_peak` (seedlings) to `age_floor` (adults). `age_floor` is fitted.
- **E** is the years since rust arrived at the site, counting the current year (E = 1 in 2010). It
  is a property of the site, shared by every plant there, so plants born after arrival meet the
  full hazard. Fire does not reset it. It is not weighted by pressure: pressure is nearly uniform
  over *R. rubescens* cells (T37), and *R. psidioides* uses constant pressure.
- **E50** (`rust_lag_half`, years) is the lag and is fitted. **n** (`rust_lag_hill`) is fixed at 4
  (prior [2, 8]).
- `rust_lag_mode: none` (the default) gives L = 1, the *M. nodosa* model unchanged.

Departures from *M. nodosa*, each needed by the data or the biology:

| Part | Here | *M. nodosa* | Why |
|---|---|---|---|
| Exposure lag on rust death | on | off | *R. rubescens*: 8% dead by 2014, 42% by 2016; a slow start, then rising death |
| Clonal stage (genets, root suckers, rootstock survival) | kept | none | the biology of both species; carries the model to *U. australis* (user) |
| Fruit suppression under rust | kept | as *Rhodo-* (hook T21) | no fruit seen since rust (T32) |
| Flowering suppression under rust | off | off | as *M. nodosa*; fruit suppression alone stops recruitment |
| Rust mode and arrival | species-specific (T24) | SDM, anchor cell | as configured per species |

Fixed rather than fitted:
- **Demography** (senescence, R_max, age at first flowering): at the species files' values. Under
  rust, flowering and fruit are suppressed, so these hardly affect the surveyed decline. Fixing
  them makes the pre-rust spin-up independent of the draw. It is cached (10 stands per site),
  which makes a draw 10-20x cheaper and allowed 3,000 draws per fit.
- **Fire**: the *M. nodosa* response parameters (the one species where they were fitted to
  field data). Habitat enters through `fire_exposure`, the share of a cell's fire rate the habitat
  receives, placeholder 0.5. Morris ranked fire last for both species (T40, T42), and the
  projections do not respond to it (section 5).
- **Between-site variation**: none (`rust_site_sd`, site tolerance, sparing all 0).

These settings are in the species files (`species/r_rubescens.yaml`, `species/r_psidioides.yaml`;
notes T68). There `rust_dose_response$age_floor` and `rust_lag_half` hold the posterior medians, for
single runs. The fit and range runners also apply them through `simple_variant()` in
`runner/simple_model.R`, which changes nothing on these files. Runs before T68 used the damage-mode
files plus `simple_variant()`; they give identical results.

## 4. Fitting

| Species | Fitted statistics (means) | Field | Fitted parameters |
|---|---|---|---|
| *R. rubescens* | share of trees dead per site, 2014 (Carnegie et al. 2016) | 0.081 | `age_floor`, `rust_lag_half` |
| | cumulative loss by 2016 (2014 dead plus 2016 resurvey) | 0.42 | |
| *R. psidioides* | share of trees dead per site, 2014 | 0.435 | `age_floor`, `rust_lag_half` |
| | share of populations extinct by 2018 (Fensham et al. 2020) | 0.23 | |

Rejection ABC: 3,000 draws uniform on the priors (`age_floor` [0, 0.5], `rust_lag_half` [0, 10] yr),
the nearest 5% accepted, local-linear regression adjustment, then a 100-draw check on fresh stands
(`runner/fit_simple.R`).

Posterior (median, 10-90%):

| | `age_floor` | E50, years |
|---|---|---|
| *R. rubescens* | 0.42 (0.33-0.48) | 5.4 (4.8-5.8) |
| *R. psidioides* | 0.34 (0.24-0.47) | 1.6 (0.6-2.5) |

The *R. rubescens* lag is well identified: the 2014 and 2016 means fix both the level and the
delay. For *R. psidioides* the model gives no extinct populations in any draw, so in practice the
fit rests on the 2014 mean alone. The lag is short and only loosely bounded: by 2014, four years
after arrival, 44% of trees were already dead.

Fresh-stand check (median, 10-90%):

| Statistic | Field | Model | Fitted? |
|---|---|---|---|
| *R. rubescens* 2014 share dead | 0.081 | 0.090 (0.069-0.107) | yes |
| *R. rubescens* loss by 2016 | 0.42 | 0.28 (0.23-0.35) | yes |
| *R. psidioides* 2014 share dead | 0.435 | 0.43 (0.39-0.49) | yes |
| *R. psidioides* populations extinct 2018 | 0.23 | 0 | yes |
| *R. rubescens* sites with no deaths, 2014 | 0.60 | 0.17 | no |
| *R. rubescens* Olney stand mortality | 0.53 | 0.09 | no |
| *R. psidioides* sites with no deaths, 2014 | 0.17 | 0 | no |

On the means it does better than the damage-chain model it replaces: that model gave 0.25 for the
*R. rubescens* 2014 share dead (T61, T65).

## 5. Projections

Range-wide runs at full stand size, with cells drawn by abundance, each with its own fire regime
and rust pressure, and parameters drawn from the posterior (`runner/range_simple.R`). Criterion A4:
one fixed window per run, anchored at rust arrival in 2010, length 3 generations capped at 100
years. The cap binds in every run. 100 runs each.

| | CR | Decline over the window (lowest / median) | Generation length (10-50-90%) |
|---|---|---|---|
| *R. rubescens* | 100% | 99.93% / 99.99% | 63 / 66 / 66 yr |
| *R. psidioides* | 100% | 99.66% / 99.82% | 38 / 39 / 40 yr |
| either, `fire_exposure` 0.2 or 1.0 | 100% | unchanged | unchanged |

The earlier damage-chain fits gave CR 97% and EN 3% for both species (T61, T63), with a tail of
runs at 72-94% decline.

## 6. Corroboration with range-wide data

The fitted model was compared with independent range-wide plot data (HAVPlot; private, not in the
repository). Model abundance was converted to plot occupancy through an assumed Poisson link,
weighted by survey year, relative to paired runs without rust. This is corroboration, not
validation: the data had been seen before this model was built (T58).

Qualitatively, the average-decline model comes closer to the range-wide decline than any earlier
version, for both species. It is at the edge of the data's plausible range and still shows
somewhat less decline. For *R. rubescens* it reproduces the delay followed by a steep drop after
2014. For *R. psidioides* the modelled decline still starts earlier than the range-wide data show.
The model was fitted only to the site surveys, so this agreement is evidence that the average-decline
form captures the range-wide trend. Numbers stay out of the repository until the data's owners
decide how they are published.

## 7. What the model misses, and the research each miss points to

Each row is a pattern in the more detailed data that the average model does not reproduce. The
hypotheses and research programme are in `docs/knowledge_gaps.md` (sections 5 and 6).

| Pattern | Data that show it | Model | Points to |
|---|---|---|---|
| Spared sites beside devastated ones | 2014 survey: 60% of *R. rubescens* sites without deaths | 17% | site differences in tolerance or exposure (H3, H4); a marked-plant network across sites |
| A stand much harder hit than the average | Olney fungicide trial: 53% stand mortality | 9% | the same; replicated exclusion plots |
| Whole populations lost early | 23% of *R. psidioides* populations extinct by 2018 | none | site heterogeneity and the fate of sucker populations (H3, H5) |
| Bare-crowned survivors | mean crown transparency 0.76 (*R. rubescens*), 0.95 (*R. psidioides*) | crowns are not linked to death; not fitted | reserves and delayed exhaustion (H2) |
| *R. psidioides* range-wide decline later than modelled | range-wide data (section 6) | decline starts by 2011 | arrival timing and inoculum (H4) |
| Loss by 2016 slightly low | *R. rubescens* resurvey (5 sites) | 0.28 against 0.42 | a larger resurvey; annual census (4.1, 4.6) |
| After the die-off | no population data after 2016 / 2018 | decline continues to near extinction | following populations over time (H6, H7); the decisive unknown for the category |

A site-varying lag (stage B, `rust_lag_site_sd`) was built and fitted as the first test of
between-site variation (T65). It recovers the *R. rubescens* share of sites without deaths (0.45)
and an occasional Olney-like stand, but fits the loss by 2016 less well and the range-wide decline
less well. For *R. psidioides* it still produces no extinct populations, even at the edge of its
prior. The category is unchanged (CR 99-100%). It stays available for when site-level data exist to
fit it.

## 8. What was tried and set aside (notes T42-T63)

Each was a good-faith attempt to explain the timing of deaths or the spared sites. None improved
the fit to the averages, and none reconciled the average death rate with the spared sites. The code
stays, switched off at defaults that leave runs unchanged.

| Mechanism | Notes | Outcome |
|---|---|---|
| Crown-damage chain (gain, recovery, damage-driven death) | T42, T56-T57 | no prior draw reproduced the surveys; thin crowns and imminent death were the same thing in the model |
| Damage memory (running average of damage) | T43, T48 | barely changed the fit; removed |
| Variable rust years; flush-escape years | T45, T47 | no improvement |
| Damage debt (tolerance, reserve), fitted with Olney | T49-T51 | no better than the model without it; removed, later reinstated |
| Site tolerance: persistent per site (stage 1); yearly, shared by sites (stage 2) | T51-T54 | stage 1 helped the 2014 site pattern but no *R. psidioides* extinctions; stage 2 switched off |
| Rootstock and sucker parameters fitted (*R. psidioides*) | T55 | no effect on the 2018 collapse |
| Damage debt with site-varying tolerance; calibration in waves | T58-T59 | lag, but the pulse smeared across sites; waves abandoned (T61) |
| Mortality-only fit on existing draws; persistent site effects | T61 | site effects carried lucky refuges into projections; zero spread chosen |
| Episodic sparing (*R. psidioides*) | T61-T63 | no spared sites in any fit; floor 0.3 no fit |

## 9. Caveats for the IUCN result

- **The projection is the continuing-decline case.** Nothing in the data constrains the years after
  the die-off. Scenarios in which losses stop, slow or recur are proposed
  (`docs/design_pulse_scenario.md`, decisions pending). If they give the same category, the listing
  does not depend on this gap. If they differ, the range of categories is the result.
- **The runs are more uniform than before.** With demography fixed and no site variation, declines
  sit at 99.7-99.99% with almost no spread. Drawing the nine demographic and clonal parameters on
  their priors (notes T67) leaves CR at 100% for both species. The lowest decline is 99.2%
  (*R. rubescens*) and 98.0% (*R. psidioides*), and generation length widens (10-90%: 48-100 and
  28-54 yr). The main driver is the death rate of rootstocks without a canopy. The category does not
  depend on demography within its priors.
- **Generation length** for a clonal species (39 yr for *R. psidioides*, against 15 expected; T26)
  sets the window. Here the 100-year cap binds for both species, so the window does not change
  with it.
- **Fire exposure** is a placeholder until fire rates by vegetation type exist (FESM). The
  result does not depend on it over 0.2-1.0.

## 10. Reproducing the results

From `plant_ibm/`, with R 4.3.1:

    Rscript runner/fit_simple.R <slug> A --sim 3000 6
    Rscript runner/fit_simple.R <slug> A --abc --tol 0.05 --check 100 6
    MNSIM_SPECIES=<slug> Rscript runner/range_simple.R 100 4 A [fire_exposure]

Outputs: `results/fit_simple/<slug>_A/` (posterior, summary, check) and
`results/range_simple/<slug>_A[_fe<v>]/`. Range runs at full stand size use about 2.5 GB per worker,
so use at most 4-5 workers on a 15 GB machine (T63). Stage B: replace `A` with `B`.
