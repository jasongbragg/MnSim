# Design note: site tolerance (sites differ in how lethal a given crown damage is)

Status: **stage 1 approved and built 2026-12-11** (notes T51, T52); **stage 2 built 2026-12-11 at the user's request, switchable**, checked, and **turned off in the working model 2026-12-12** (user; `damage_tolerance_year_sd = 0`; revisit only if both species need it; notes T53). Follows the damage debt, which was tested and removed (`docs/design_damage_debt.md`,
section 9; notes T50).

## 1. The problem

The *R. rubescens* surveys show crowns that are **uniformly** heavily damaged but deaths that are
**very uneven** between sites:
- damage: mean crown transparency 0.763 (SE 0.008), 79% of trees above 0.60 (Carnegie et al. 2016);
- deaths in 2014: none at 60% of sites, at least 20% at 14%, up to 73% (Gold Creek), and 53% at
  Olney, whose trial trees were nearly bare (transparency 0.93).

In the model, all variation between sites is in rust pressure (`rust_site_sd`, a shift in the logit
of the site's mean yearly pressure). Pressure becomes damage through a saturating gain, and it
cannot exceed 1, so site effects of -1, 0 and +1 give settled damage of only 0.60, 0.70 and 0.73
(T50). Every death rule driven by damage alone (the damage-to-death curve, damage memory T43, damage
debt T49-T50) then treats the sites alike. Either damage is high enough for the observed crowns and
all sites lose plants, or damage is low everywhere and few deaths are from rust. The draws that match
Olney leave at most 0.19 of sites without deaths (observed 0.595).

The field pattern implies that sites differ in their **response** to damage, not mainly in the
damage itself.

## 2. Hypothesis (idealised, not mechanistic)

The same crown damage is more lethal at some sites than at others. A plant can carry a heavily
infected, thin crown through benign conditions; where conditions are stressful (shallow or dry
soils, exposure, root competition, drought or frost), it cannot get by on few healthy leaves. The
model does not represent any of those causes. It represents their net effect as one persistent
number per site: how much crown damage a plant there can bear.

The pattern is well known for other pathogens. Phytophthora dieback, for example, is strongly
modulated by site water stress and soil. For these species there is a direct hint: both "are known
to be susceptible to drought and frost" (Carnegie et al. 2016). There is no site-level measurement
of stress to set it from, so it enters as a random site effect, the same way pressure does now.

## 3. Proposal

### 3.1 Stage 1: a persistent site effect on tolerance (one parameter)

Each site (survey site, Olney, and each population in the range-wide runs) draws a tolerance effect
u ~ Normal(0, `damage_tolerance_site_sd`). It is fixed for the run and shared by all plants at the
site. It shifts the damage at which the damage-to-death risk reaches half its maximum, on the logit
scale:

    half_sat_site = plogis( qlogis(half_sat) + u )

The rest of `damage_mortality_dose_response` (`max_effect`, `hill`, the sigmoid form) is unchanged.
Positive u means a more tolerant site, where the curve moves to higher damage. Negative u means a
more stressed site, where damage that is harmless elsewhere becomes lethal.

**Why the half-saturation point and not `max_effect`.** Damage sits in a narrow band (about
0.6-0.75) and the fitted curves are steep (hill about 9-14 in the closest draws). Moving the
threshold across that band takes a site from almost no rust deaths to many: this produces both the
spared sites and the hard-hit ones. Scaling `max_effect` instead would scale every site's risk in
proportion and keep the order of sites tied to damage. It would also change the ceiling, which
Olney fixes.

**Relation to the pressure site effect.** The two are independent draws. Pressure varies damage
(and so mean transparency and flowering). Tolerance varies death at that damage. Recommended: both
fitted, priors unchanged for `rust_site_sd`. The fit can push `rust_site_sd` towards 0 if
tolerance carries the variation. A sensitivity run with `rust_site_sd` fixed at 0 would show
whether pressure variation is needed at all.

**Prior.** `damage_tolerance_site_sd` uniform [0, 2] on the logit scale. With half_sat 0.8, a site
at -1 sd has its threshold at 0.60 and one at +1 sd at 0.92. That spans the observed damage band, so
1 sd already separates spared from dying sites; 2 allows extreme sites. 0 is the current model.

### 3.2 Stage 2 (only if stage 1 fails on the resurvey): stressful years

Stage 1 gives each site a constant death rate once damage has settled (about 2011). The resurvey
needs rates that **rise** between 2014 and 2016 at sites that had few deaths by 2014:

| Site (Table 10) | Dead 2014 | Dead 2016 | Deaths 2014-16 among 2014 survivors |
|---|---|---|---|
| Gold Creek Reservoir | 0.733 | 0.916 | 0.69 |
| Tallebudgera Valley 1 | 0.250 | 0.300 | 0.07 |
| Tallebudgera Valley 2 | 0.000 | 0.308 | 0.31 |
| Bongil Bongil NP | 0.100 | 0.500 | 0.44 |
| Royal NP | 0.233 | 0.500 | 0.35 |

At a constant rate, a site with 10% dead after about 3.5 years of settled damage (about 3% a year)
loses about 6% of its survivors over the next two years, not 44%. Stage 1 can supply Gold Creek
and Royal, but probably not Bongil Bongil or Tallebudgera 2.

The user's hypothesis ("if weather is stressful, hard to cope with few healthy leaves") also has a
time dimension: stressful years. Stage 2 adds a yearly stress shift v_t ~ Normal(0,
`damage_tolerance_year_sd`), drawn once per year and **shared by all sites** in a run (regional
weather), so the threshold in year t is

    half_sat_site,t = plogis( qlogis(half_sat) + u_site + v_t )

A stressful year (v_t < 0) kills heavily damaged plants at many sites at once, including sites that
had none die before. This is the kind of jump in Table 10. One parameter. Prior [0, 1.5].
Independent of the yearly rust-pressure draw (`annual_env`). In reality, wet years favour rust and
dry years stress plants, so the two may be negatively correlated. That is a refinement for later,
not needed for the test.

Stage 2 can only be fitted from the timing of deaths (2014 against the 2014-16 resurvey, Olney's
deaths in the third year). It is weakly identified, so it should be added only if stage 1 fails
on S2.

## 4. What it can and cannot be fitted to

- **Site sd:** the spread of the per-site mortality table (share of sites without deaths, share
  at 20% or more) against the mean. These are the statistics that every test so far has missed.
- **Olney:** one site at the low-tolerance end. It is fitted (T50), and its arms tie the damage
  level to death at a known site. As in T50, the surveys and Olney together separate tolerance from
  the curve's other terms; neither does alone.
- **Year sd:** only the timing statistics (S2, Olney stand by 2014).
- **Validation:** the range-wide decline (HAVPlot, T50) and the Olney partially treated arm.
- **Resurvey scoring.** 4 of the 5 Table 10 sites had deaths in 2014, against 40% of all sites.
  With sites now differing in tolerance, which sites are resurveyed matters more. The check scores
  S2 both ways: on random sites (as now) and on sites matched to the Table 10 sites' 2014
  mortality (the T43 option). Which one the fit uses is for the user to decide after seeing both.

## 5. Implementation (if approved)

Stage 1 changes only the runners, not the model core:
- `config/schema.yaml`: `damage_tolerance_site_sd`, species layer, double >= 0, optional, default 0.
- `runner/site_params.R`: `draw_damage_tolerance_effect()` and `apply_damage_tolerance_effect()`,
  following `draw_rust_site_effect()` and `apply_rust_site_effect()`. With sd 0 there is no random
  draw and no change, so *M. nodosa* (instant mode, no damage curve), the regression references and
  all existing runs are unchanged. Refused outside damage mode when sd > 0.
- Called wherever the rust site effect is drawn (`survey_sites.R`, `range_ensemble.R`,
  `pegg_sites.R`), **after** it, so existing random streams are unchanged. The draw is stored as
  `damage_tolerance_z` beside `rust_site_z`.
- CSV rows and the YAML prior for both *Rhodo-* species via `scripts/csv_to_yaml.R`, with the
  reason above (CLAUDE.md rule 5).
- Tests: sd 0 identical to now; the shift moves half_sat as stated; a low-tolerance site dies
  faster at the same damage; no draw when sd = 0; refused outside damage mode.

Stage 2 touches the core: `nominate_deaths()` passes the year to `rust_damage_hazard()`, which reads a
per-year shift from `damage_tolerance_year_series` (a named series, like `annual_env_series`, drawn
in the runner so all sites of a survey share it). Default: no series, so no change. In the range
ensemble each run is one population and draws its own series (notes T53).

## 6. Check (as for the debt) and stop rule

Focused check for *R. rubescens*: 300 draws over the T50 fit set (the current damage curve) plus
`damage_tolerance_site_sd`, fitted to the surveys plus Olney. If stage 1 fails only on S2, a second
arm adds stage 2. The same scripts as T50, about an hour per arm on 8 cores.

**Stop rule:** if no draw comes near the share of sites without deaths, the share at 20% or more
and the Olney stand together, stop and report. Do not widen the priors. Separately, report S2
(random and matched).

*R. psidioides* afterwards, with the same parameter. Its problem is the mirror image (high 2014
mortality almost everywhere, then an 84% collapse by 2018 while 17% of sites had no deaths), and
it is a test of whether the same mechanism serves both.

## 7. Implications to state openly

- For IUCN projections, each simulated population draws its tolerance. Persistence then depends
  on how many populations are tolerant enough to live with settled damage: refugia set by site
  conditions, not by escaping rust. The site sd becomes one of the most decision-relevant
  parameters. If it can be linked to measurable site conditions (soil depth, moisture, aspect), it
  is a fieldwork priority, which fits the project's aim of naming the measurements that matter.
- Stage 2 links rust impact to weather. Under a drier future climate, stressful years become more
  frequent. That is a natural route to climate scenarios later, but out of scope now.
- It is phenomenological. A fitted site sd says sites differ in how lethal damage is; it does not
  say why.
