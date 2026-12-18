# Design note: rust arrival spread between survey sites

Status: **declined by the user 2026-12-09** (notes T44): rust is assumed to arrive at every site
in 2010 (spread 0). "Probably not correct, but also not far from correct ... not worth the
complexity of more parameters." Kept for the record; nothing built.

## 1. Purpose

After damage memory (T43) and the scoring changes (T44), the *R. rubescens* surveys still cannot be
reproduced. A focused check (300 draws over the fit set and `damage_memory`) shows the misfit is
structural:

| Statistic | Observed | Model |
|---|---|---|
| Share of sites with no deaths, 2014 | 0.595 | at most 0.38 |
| Deaths among survivors 2014-2016 (5 resurvey sites), in draws with low 2014 mortality | 0.371 | 90th percentile 0.11 |

The field pattern needs both:
- many sites with no deaths in 2014;
- a steep rise in deaths in the following two years.

In the model every site gets rust in model year 2010 (`SURVEY_YEAR_RUST`). By 2014 every site has
had the same time to accumulate damage. So between-site differences come only from pressure
(`rust_site_sd`), and that gives sites that die steadily, not sites that have not started yet.

## 2. Proposal: each survey site gets its own arrival year

- Each simulated survey site, resurvey site and status population draws a delay
  `u ~ Uniform(0, rust_arrival_spread)` years.
- It runs with `rust_arrival_year = 2010 + u`. This setting already exists in the schema and
  `draw_annual_env()` (T18), so **no change to the IBM code**: only `run_survey_stand()` /
  `survey_site_params()` in the runner set it.
- `rust_arrival_spread` is a survey-design prior, in `SURVEY` or the species file. At 0 it gives
  today's runner exactly.
- The delay is drawn from the site's own RNG stream, after the cell and site effect, so each
  site's other draws are unchanged.

How it gives the field pattern: a site where rust established in 2012 has had too little time by
the 2014 survey to build damage memory, so it has no deaths. By 2016 it is two years further on,
and deaths rise. That is the T43 lag, now spread across sites.

## 3. What the evidence allows (the main caveat)

- Carnegie et al. (2016) describe the 2014 surveys as "~3-3.5 yr after rust established" at the
  sites (rows site_mortality_by_site, tree_mortality_2014). Taken literally, all sites were
  infected by mid-2011, so the spread is about a year at most.
- Rust was first found in NSW in April 2010 (Central Coast) and in Qld in December 2010. The
  survey sites run from SE Qld to Royal NP, south of Sydney. Spread over the range took about
  a year. These detection dates are not yet in `data/rust_species_params.csv`; if this note is
  approved they go in with a source before the prior is set.
- So the data support **a spread of about 0-1.5 years**, not 3. A narrow prior may not be enough
  to fit; if the fit needs 2-3 years, that is a finding to report (the published "3-3.5 yr" would
  be a range average), not something to force.

Proposed prior: **`rust_arrival_spread` uniform [0, 2] years**, with a reason citing the above.
The user may prefer [0, 1.5].

## 4. Alternatives considered

| Option | Why not (or not alone) |
|---|---|
| A rust ramp over years (`rust_ramp_years`, T42) | Same for every site: lowers late deaths too |
| Shared annual pressure across sites (one weather series per draw, rather than one per site) | Physically realistic (regional epidemics), and could give a bad 2014-15 for all sites, raising the resurvey deaths. But it does not create sites with no deaths. **Worth adding as a second step if the spread alone fails**; no new parameter |
| Arrival delay tied to low site pressure (marginal sites infected later) | One more assumption with no data; the independent delay is simpler |
| Wider per-plant susceptibility (`microclim_alpha/beta`, now fixed at Beta(20, 5)) | Spreads plants, not sites; does not give sites without deaths |

## 5. Details to decide

1. **Prior range**: [0, 2] years (proposed) or [0, 1.5].
2. **Scope**: survey sites and status populations of both *Rhodo-* species (the *R. psidioides*
   fit can find 0); **not** the range-wide IUCN runs. A delay of 1-2 years hardly changes a
   three-generation decline, and the range runs keep each species' `rust_arrival_year`.
3. **Fit set**: `rust_arrival_spread` joins the fit set of both species.

## 6. Verification

- A test that spread 0 gives the same survey, stem for stem, as the runner now.
- A test that a site with delay u has no rust damage before 2010 + u.
- Then a focused check (300 draws, as `results/focused_t43/`) for *R. rubescens*, before any
  full prior run. If no draw comes near the observed share without deaths and the resurvey deaths
  together, stop and report rather than widen the prior.
