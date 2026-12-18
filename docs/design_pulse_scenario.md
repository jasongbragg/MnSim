# Design note: the precautionary pulse scenario, and scenarios for after the die-off

Status: **draft for the user's decision, 2026-12-18** (notes T61, T62). Nothing built. Section 8 lists
the decisions needed.

## 1. Why the scenario was planned, and what has changed since

On 2026-12-17 (T61) the plan was to report the fitted projections as a **lower bound**, because the
model cannot make the lagged death pulse seen in the field. A precautionary pulse scenario would sit
beside them. At that point the *R. rubescens* posterior (v1, fitted on the 2014 snapshot) reproduced
almost none of the deaths between 2014 and 2016 (fresh-seed S2 0.03 against a field value of 0.37).
Projections from it would have understated decline badly.

The posteriors now used for projection do not understate decline:

| Species | Posterior used | Range projection (100 runs) | Median A4 decline |
|---|---|---|---|
| *R. rubescens* | zero site spread, fitted on cumulative loss by 2016 + Olney stand | CR 97%, EN 3% | 100% |
| *R. psidioides* | episodic sparing | CR 97%, EN 3% | 99.8% (lowest 73%) |

The model now matches the total loss by 2016 by **bringing deaths forward** (25% dead by 2014
against 8% in the field). It then keeps killing plants at its own rate for the rest of the window:
under persistent rust the damage debt never stops building (`docs/knowledge_gaps.md` 4.5). A
window anchored at 2010 runs about 100 years (3 T_g, capped). Over that span, any decline that
does not stop gives CR.

Two things follow:

1. **A pulse cannot change the pessimistic end.** Nearly every run is already at or near 100%
   decline. A scenario more severe than the model can only move the 3% of EN runs to CR.
2. **All the uncertainty in the category lies on the optimistic side.** What decides the category is
   whether losses continue after the observed die-off (gap 4.5). The model assumes they do. Nothing
   in the data says so. If losses had stopped at the last survey, the decline would be about the
   die-off itself: about 42% of *R. rubescens* trees by 2016, which is the VU band (A4: CR ≥ 80%,
   EN ≥ 50%, VU ≥ 30%). For *R. psidioides* the figure would be around 44% dead per site by 2014,
   with 23% of populations gone by 2018. These figures come from the surveys, not from runs.
   The runs in section 5 would give the actual distribution.

So the useful scenarios are those that **stop or slow the decline after the die-off**. T61 already
planned these for *R. rubescens* ("losses stop; rate slowing; rate constant"). This note proposes
building them, and the pulse, from **one mechanism**, for both species. The pulse becomes a minor
case of that mechanism, not the main deliverable.

## 2. What a pulse would mean biologically

The pulse in the field is a shared event: sites spared in 2014 lost many trees by 2016
(`knowledge_gaps.md` 4.1, 4.2). Of the hypotheses in `knowledge_gaps.md` section 5, it fits best
with **H1**, a shared environmental trigger such as the 2015-16 drought that turns chronic damage
into death. **H2** (delayed exhaustion of reserves) also fits, but the steeper debt curve tested
under T61 did not make a pulse, because debt builds at very different rates between sites. A
scenario that makes a pulse therefore needs a death risk **shared by all sites in a year**, not a
change to the per-plant curve.

## 3. Mechanism: a yearly multiplier on rust-caused death

One optional setting, `rust_death_series`: a multiplier named by model year. It applies to the
rust-caused death hazards only, and is shared by every site and plant in a run.

In `nominate_deaths()` (`R/mortality.R`), for year t with multiplier g_t:

- direct rust hazard: `p_rust <- pmin(1, g_t * p_rust)`
- damage hazard (damage mode): `pmin(1, g_t * rust_damage_hazard(...))`
- debt hazard: `pmin(1, g_t * rust_debt_hazard(...))`

Background death (Weibull, senescence, juvenile decline) and fire are untouched. Damage itself, the
debt, and the rust suppression of flowering and fruit go on as before. So when g_t = 0, rust stops
killing plants but still damages them and stops them reproducing.

- Years missing from the series, or no series at all, mean g_t = 1. The simulator draws no random
  numbers for this, so every run without the setting is unchanged draw for draw (the same contract
  as `rust_sparing_series` and `rust_protection`, T61).
- The series is built by the runner (`runner/site_params.R`, next to `draw_sparing_series()`), once
  per run. In survey runs, all sites of a run share it, which is the point (H1).

## 4. Scenarios built from it

t1 is the first year after the last survey that the fit used: 2017 for *R. rubescens* (2016
resurvey), 2019 for *R. psidioides* (2018 status survey). Up to t1 every scenario is the fitted
model, so each still matches the data it was fitted to.

| Scenario | g_t from t1 | Meaning |
|---|---|---|
| **S0 continuing** (current) | 1 | The model as fitted: decline continues at the model's own rate |
| **S1 losses stop** | 0 | Rust stops killing; damaged plants live on but stay suppressed; deaths only from background and fire |
| **S2 slowing** | exp(-log 2 (t - t1) / h) | Rust deaths halve every h years after the die-off (h = 10 yr; sensitivity 5 and 20) |
| **S3 recurring pulses** (precautionary) | 1 between pulses; k in pulse years | Shared trigger years drawn with yearly probability q; a pulse multiplies rust death by k |

S1 and S2 are the scenarios that test the category. S3 is the precautionary case asked for in T61.
For the reasons in section 1, it is expected to change little beyond a few EN runs becoming CR.

**Rate constant** (the committee's method: field mortality extrapolated as a constant exponential
rate) is not built here. It is Phase 6 committee mode, a calculation outside the IBM.

### 4.1 A fitted pulse (optional, larger)

The same series can also be used **inside** the fit window: g_t < 1 for 2010-13 and g_t > 1 for
2014-16, with the two levels fitted together with the other parameters. This targets gap 4.1
directly: can a shared year effect give 8% dead by 2014 and 42% by 2016? It would show whether
fitting the timing changes the damage posterior and, through that, the projection.

- **Cost.** New simulations: about 1.5 h for 300 *R. psidioides* draws on 6 cores, and several
  times that for *R. rubescens* (Olney runs included). Then ABC on S1 dead 2014, cumulative loss by
  2016 and Olney stand.
- **Risk.** Two more parameters rest on one 2014 survey and a 5-site resurvey (`knowledge_gaps.md`
  4.6). The fit may not separate them from the damage terms.
- **Recommendation.** Not now. Worth doing once there is annual site data (`knowledge_gaps.md` 6.1).

## 5. Runs

For each species and each of S1, S2 (h = 10) and S3, run 100 range runs from the projection
posterior already in use. Keep the **same plan** (cells, seeds, posterior rows) as the S0 run, so
the runs pair up and the difference between scenarios is not seed noise. `run_range_ensemble()`
already pairs fire scenarios this way. S2 at h = 5 and 20 only if S1 and S0 give different
categories.

- Cost: about 2 h per 100 *R. psidioides* runs on 6 cores. *R. rubescens* runs take about 9.5 min
  each, so about 2.5-3 h per 100 on 6 cores. That is 3 scenarios x 2 species, roughly 14-15 h on
  the laptop, run overnight.
- Report the category distribution per scenario, both mature counts (all mature individuals, and
  flowering-only as the alternative; CLAUDE.md IUCN framing), and the median and 10-90% decline.
  Under S1, the all-mature and flowering-only counts may differ the most, because suppressed bare
  plants survive.

## 6. Parameters

All are scenario settings, not fitted. Each needs a CSV row as `model_assumption` with `prior: true`,
a range and a reason (rule 5).

| Setting | Value | Reason |
|---|---|---|
| `scenario_t1` | 2017 (*R. rubescens*), 2019 (*R. psidioides*) | first year after the last fitted survey |
| `rust_death_halflife` (S2) | 10 yr [5, 20] | assumption; brackets slowing within one decade to two |
| `pulse_rate` q (S3) | 0.1 [0.05, 0.2] | assumption: a severe drought year about once a decade. Needs a source, e.g. the BoM drought record for the range, before use |
| `pulse_mult` k (S3) | set so that one pulse year, applied to the fitted model in 2015, kills about the share of 2014 survivors that died by 2016 (37%) | anchored on the 2014-16 resurvey; computed once from the posterior, not hand-tuned per run |

The S3 calibration of k is a one-off calculation from the fitted model and the field value, done by
a logged script, so it stays within rule 4 (no hand-tuning).

## 7. Implementation and tests

- `R/mortality.R`: `rust_death_multiplier(params, t)`, applied to the three hazards in
  `nominate_deaths()` as in section 3.
- `runner/site_params.R`: `make_rust_death_series(p, scenario, years, ...)` for S0-S3.
  `runner/range_ensemble.R`: a `death_scenario` argument, recorded in the plan and the results, as
  `fire_regime` is.
- `runner/range_scenarios.R`: runs S1-S3 against an existing S0 plan.
- `config/schema.yaml`: the new settings, optional with defaults that turn them off.
- Tests: no series gives an identical run (regression references unchanged); g = 0 gives no
  rust-caused deaths; g = 1 everywhere matches no series draw for draw; S2 halves the hazard at
  t1 + h; the S3 series is reproducible from its seed; paired plans share cells, seeds and
  posterior rows.

## 8. Decisions for the user

1. **Change of role.** The fitted projections are no longer a lower bound (section 1). Do you agree
   to report them as the "continuing decline" case, with S1 and S2 as the main sensitivity and S3
   as a minor precautionary check? Or keep the pulse as the headline scenario?
2. **Scope.** S1, S2 and S3 for both species (recommended), or only *R. rubescens* as T61 planned?
3. **S1 definition.** "Losses stop" as rust stops **killing**, while damage still suppresses flowering
   and fruit (recommended, so no recovery through recruitment is assumed)? Or rust switched off
   entirely, which also lets recruitment recover?
4. **Fitted pulse (4.1).** Leave for later (recommended), or build now?
5. **S3 values.** q from a drought record (source to be found) and k anchored on the 2014-16
   resurvey, as in section 6?

## 9. What it cannot do

- None of S0-S3 is fitted to data after the die-off. None exists (gap 4.5). The scenarios bracket the
  category. They do not estimate which case is true.
- S1 and S2 apply a single shared time course to every site. They do not represent resistance
  building up in populations (H7) or recovery of rootstocks (H5). Those would be structural additions
  with their own design notes.
- The pulse years in S3 are random, not tied to observed weather. Tying them to a climate record
  would be a later step, if H1 gains support.
