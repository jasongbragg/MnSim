# Design note: episodic sparing of sites from rust

Status: approved by the user 2026-12-17 and built (notes T61). Sensitivity run 2026-12-19 (notes T63):
half-life 1.5 and 6 yr move 4-8% of *R. psidioides* runs out of CR; floor 0.3 gave no acceptable fit.

## 1. Why

The fitted model needs sites to differ. In the 2014 surveys, sites with no deaths sat beside sites
with heavy losses (*R. rubescens*: 60% of sites with no dead trees; *R. psidioides*: 17% with none,
22% with heavy losses, and 23% of populations extinct by 2018). Until now, between-site variation
was a persistent random site effect on rust pressure (`rust_site_sd`, T30) and on damage tolerance
(`damage_tolerance_site_sd`, T52), drawn once per site.

A persistent effect carries a spared stand forward forever. In a range-wide run (one population, one
draw) it turns the whole species into a lucky stand: the 8 LC/NT runs of the *R. psidioides*
projection were core-range cells whose pressure the site draw had cut from 0.70 to 0.01-0.14 (T61).
The user's view (2026-12-17): over the longer record, persistently spared sites do not exist. Sites
escape for a while, in some years, and are then hit. Without site variation (T61, zero-spread fit),
*R. rubescens* still matches its fitted averages, but *R. psidioides* cannot produce extinct and
surviving populations in the same survey.

Episodic sparing replaces the persistent effect with spells of sparing that start at random and wear
off. At any moment some sites are spared; over the decades, every site is hit. It is a model form of
hypotheses H1 (shared or local good years) and H4 (uneven inoculum) in `docs/knowledge_gaps.md`.

## 2. Mechanism

Each site (each simulated population) carries a sparing state s_t in [0, 1], 0 = not spared.

- **Onset.** In each year from rust arrival, with probability `sparing_rate` (f), a spell starts and
  s_t jumps to 1. A new onset during a spell resets s_t to 1.
- **Relaxation.** Between onsets, s_t = s_{t-1} * exp(-log(2) / h), with the half-life h drawn per
  spell from a lognormal with median `sparing_half_life` (3 yr) and log-sd `sparing_half_life_sd`
  (0.5).
- **Effect.** The year's rust pressure is multiplied by m_t = 1 - (1 - `sparing_floor`) * s_t, so a
  fresh spell cuts pressure to `sparing_floor` (0.1) of its value, and the cut fades with the spell.
- **Every site has the same f.** No site has a lasting propensity to be spared, so no refuge is
  carried into the projection. (Site-varying f would bring persistent refuges back.)
- **Start.** The process runs from 20 years before rust arrival, so the state at arrival is drawn
  from its stationary distribution rather than all sites starting unspared.

The persistent site effects stay in the code but are set to 0 (`rust_site_sd`,
`damage_tolerance_site_sd`), as in the zero-spread fit.

Why rust pressure and not tolerance: a spell of low pressure lowers damage, and under the damage debt
(T58) plants pay down their debt while damage is below tolerance. When the spell ends, debt builds
again from where it got to. So sparing delays deaths rather than cancelling them, which fits sites
spared in 2014 losing many trees by 2016. One channel keeps the number of new assumptions small; a
tolerance channel can be added later if the fit needs it.

## 3. Parameters

| Parameter | Role | Value |
|---|---|---|
| `sparing_rate` (f) | yearly chance of a new spell | **fitted**, prior U(0, 0.5) |
| `sparing_floor` | pressure multiplier at the start of a spell | 0.1, assumption |
| `sparing_half_life` | median half-life of a spell, years | 3, assumption (user 2026-12-17) |
| `sparing_half_life_sd` | log-sd of the half-life between spells | 0.5, assumption |

The surveys are snapshots (2014, 2016, 2018), so they cannot separate how often spells start from how
long they last; they constrain the share of sites spared at a given time. So only f is fitted, with
the floor and half-life fixed and logged as assumptions. Sensitivity: half-life 1.5 and 6 yr, floor
0.3, and the range projections repeated under each.

All four go in `config/schema.yaml` and the species YAMLs as `prior: true` with range and reason;
default f = 0 (no sparing), so every existing run and test is unchanged.

## 4. Implementation

- **Model (`R/simulate.R`).** One new optional setting, `rust_sparing_series` (a multiplier named by
  model year), applied in `draw_annual_env()` after the Beta draw or the fixed series, exactly as
  `rust_protection` is. No random numbers are drawn in the simulator, so runs without it are
  unchanged draw for draw.
- **Runner (`runner/site_params.R`).** `draw_sparing_series(p, years)` draws the onsets and
  half-lives and returns the multiplier series; `apply_sparing_series(p, series)` sets it. Called
  wherever the site effects are drawn now: survey sites (`runner/survey_sites.R`), the Olney runs
  (the multiplier sits on top of their shared yearly series, so treated and untreated plots share the
  same spells), and range runs (`runner/range_ensemble.R`, one series per run).
- **Tests.** f = 0 gives no series and identical runs; a fixed seed gives a known series; the long-run
  share of years spared matches its stationary value; the multiplier is in [floor, 1].

## 5. Fitting

Both species, for generality (user 2026-12-17). New simulations are needed, because f changes the
statistics. A focused ABC with the existing machinery (`runner/abc_waves.R`, `runner/fit_mortality.R`):
the parameters of the zero-spread fit plus f, drawn from the prior (one wave, benchmarked first),
fitted to the plant-number statistics.

- *R. psidioides*: 2014 mean share dead, share of sites with no deaths, share with heavy losses,
  share of populations extinct by 2018.
- *R. rubescens*: cumulative loss by 2016 (weight 2), Olney stand mortality, 2014 share of sites
  with no deaths.

Fresh-seed checks, a comparison with the private range-wide data as corroboration only, then the
range projections and the sensitivity runs.

## 6. What it cannot do

- It is not tied to anything measured. Spells start at random, not in particular weather years or
  places; testing H1 and H4 needs the monitoring in `docs/knowledge_gaps.md` section 6.
- Spells at different sites are independent. A shared good year across sites (H1) would need a
  regional onset, which is a later extension.
- The fixed half-life and floor are assumptions. The sensitivity runs show how much the IUCN
  category depends on them.
