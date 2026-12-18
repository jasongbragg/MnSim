# Design note: damage debt (death from accumulated damage above a tolerance)

Status: **built 2026-12-11, tested, then removed from the code the same day** (notes T49-T51).
**Reopened 2026-12-14** (notes T58): the debt combined with site tolerance, as one mechanism
(section 10). **Approved by the user 2026-12-14 and built** (both species; theta prior [0.2, 0.9];
the 2018 extinct share fitted for *R. psidioides*). Code restored from `internal/archive/debt_2026-12-11`.
Built as an optional switch, off by default (section 0); the first IBM check (T50, section 9) met
the stop rule: the debt did not improve the *R. rubescens* fit. Removed by the user's decision "for
simplicity"; the code, tests and diagnostic scripts are archived locally,
outside the tracked tree. Kept here as the record. Superseded by
`docs/design_site_tolerance.md`. Damage memory (T43), an earlier attempt at the same problem, was
removed on the same day.

## 0. The user's conditions (2026-12-11)

- **Keep the current model as the default.** The current form already comes fairly close in the
  toy check (section 4), so the debt should not be added complexity for every species. With
  `damage_debt` unset or `none`, runs are identical to the model without it, death for death
  (tested), and *M. nodosa* and the other species run exactly as before.
- **Its parameters can only be fitted where exclusion data exist.** Tolerance and reserve can be
  separated from the rest of the damage chain only with something like the Olney fungicide trial
  (treated, untreated and partially treated trees followed for years). Most species will never
  have that, so for them the debt stays off.
- **Purpose: an illustration.** Where the data exist (*R. rubescens*), run the model with and
  without the debt to show what understanding cumulative impact adds, rather than making it part
  of every assessment.
- Note on the toy numbers the user cited (current form: sites without deaths 0.52 against 0.595,
  later deaths 0.25-0.30 against 0.37): those needed very large site differences (sd 2-3 on the
  logit scale), and in the full IBM the current form gets less close (later deaths at most 0.12
  among draws with at least 45% of sites without deaths; T43, T47).
- **Decided (T50):** fit to Olney if it identifies tolerance and reserve better than the
  surveys; otherwise keep it as validation. A toy check found that it does: Olney alone and the
  surveys alone each fix only the rate (D - theta) / K, but at different damage levels, so
  together they separate theta from K. Olney is therefore fitted for *R. rubescens* (all but the
  partially treated arm), and the range-wide decline in the HAVPlot data becomes the validation.

## 1. The problem it addresses

Every Phase 5 test so far (T42-T47) fails in the same way, for both *Rhodo-* species:

| Field | Model |
|---|---|
| 2014: most crowns heavily damaged (*R. rubescens* transparency 0.76), but few plants dead (8%) and most sites (60%) with no deaths | Draws with few early deaths have healthy crowns (0.63-0.70) |
| 2014-16: 37% of survivors die at the resurvey sites; Bongil Bongil 10% -> >50%, Royal 23% -> >50% | Draws with few early deaths have few later deaths (S2 <= 0.12) |
| *R. psidioides*: 84% of populations without a mature plant by 2018, while 17% of 2014 sites had no deaths | Every draw that collapses has high mortality everywhere in 2014 |
| "all sites of R. rubescens visited since 2010 are in serious decline" (Carnegie et al. 2016) | Low-pressure sites persist |

Across draws, 2014 mortality and later mortality are correlated at 0.85 (T47). Neither more
variable years (T45), escape years (T47), matched resurvey scoring (T43) nor lower background
death (T46) breaks that link.

The cause is the form of the death risk. Today it is a function of the plant's **current damage
level** (directly, or through the running average M of T43). Damage settles within about two
years, where gain balances recovery, so each plant's risk settles too. The settled damage
decides *whether* a plant dies: a plant or site below the risk curve's threshold is safe for
good, and one above it dies early. That is why early and late deaths move together, and why
spared sites never decline.

## 2. Proposal

Switched on with `damage_debt: accumulate` (default `none`; damage mode only). Each plant then
carries a **damage debt** C >= 0, in damage-years. Each year, after damage D is updated:

    C <- max(0, C + D - damage_tolerance)

and the rust death risk is

    p = min(1, C / damage_reserve)

which joins the union of death risks beside the existing damage-level risk
(`damage_mortality_dose_response`). To use the debt alone, that curve's `max_effect` is set to
0; with both, the level curve can stand for acute death at extreme damage.

- `damage_tolerance` (theta, in [0, 1]): the crown damage a plant can carry indefinitely. Damage
  above it draws down the plant's reserves, damage below it lets them refill, both at the rate
  of the difference. No separate refill rate.
- `damage_reserve` (K, damage-years): how much excess damage a plant can absorb. The risk rises
  in proportion to the debt and reaches 1 when the debt reaches K.

What it changes. Under sustained damage D above theta, the debt grows by D - theta each year, so
the death risk **keeps rising** until the plant dies or damage falls. Settled damage then decides
*when* a plant dies, not *whether*: a site at lower pressure is on a slower clock, not safe. This
gives:
- few deaths in the first years, as the debt builds, while crowns are already heavily damaged
  (the long damaged-but-alive phase);
- a rising death rate among survivors;
- sites that differ mainly in timing, so a site with no deaths in 2014 can still decline later.

Plants with damage below theta never die from rust, and their debt pays back. Fungicide
(damage near 0) clears the debt at rate theta per year.

## 3. Why this form, and the fewest parameters

**Evidence for the mechanism:**
- Carnegie et al. (2016): repeated defoliation "leads to reduced foliage re-growth ... and
  ultimately causes tree mortality, likely due to carbohydrate depletion".
- At Olney, untreated trees were nearly fully defoliated by December 2013, "subsequently produced
  a small amount of new flush, which was again severely infected, and by August 2014 these trees
  ceased to produce new flush and had died". That is about three years of heavy damage before
  death: reserves running out, not a risk set by the current crown.
- *R. rubescens* "can cope better with the disease because it can manage to produce some flush
  even after substantial defoliation" (Carnegie et al. 2016): in this form, lower damage above
  the tolerance, so a slower clock.

**Parameter count.** Used alone (level curve's `max_effect` fixed at 0), it replaces the
damage-to-death curve, so a species using it has fewer fitted parameters:

| Today (damage mode with memory, T43) | Proposed |
|---|---|
| `damage_mortality_dose_response`: max_effect, half_sat, hill (form fixed) | `damage_tolerance` |
| `damage_memory` | `damage_reserve` |
| 4 fitted | 2 fitted |

Both have a physical meaning that fieldwork could measure: sustainable defoliation (theta), from
defoliation or partial fungicide trials; and the damage-years to death (K), from repeated
crown scores on marked trees. That fits the project's aim of naming the measurements that would
most change the assessment.

**Forms considered:**

| Form | Parameters | Why not |
|---|---|---|
| Death when C reaches K (deterministic) | 2 | All plants at a site with similar damage die in the same year; sites would jump from no deaths to most dead |
| p = min(1, C / K) (proposed) | 2 | |
| p = dose-response of C (sigmoid) | 4 | Two more parameters with no data to set them |
| Separate depletion and refill rates (design_damage_memory.md section 3) | 3-4 | Nothing to tell them apart; refill at the same rate as depletion is the simplest assumption |
| Reserve size growing with plant size (taller trees less damaged, Carnegie et al. 2016 Table 3) | 2 + a size rule | Possible later refinement; not needed for the first test |

## 4. Toy check (illustration only, not the IBM)

Before writing this note, a toy model was run (`scratchpad toy_debt.R`; not kept):
- 42 sites x 20 plants, settled damage around 0.65 with a logit-normal site effect and the IBM's
  per-plant spread;
- damage rising over two years; survey after 4 years and resurvey after 6;
- the level-based risk (sigmoid, as now) compared with the debt over a grid of parameters.

| Best combinations | 2014 dead (obs. 0.081) | Sites no deaths (obs. 0.595) | 2014-16 deaths at hard-hit sites (obs. 0.371) |
|---|---|---|---|
| Level-based risk, site sd 3 | 0.077 | 0.55 | 0.24 |
| Level-based risk, site sd 2 | 0.109 | 0.51 | 0.30 |
| Debt, theta 0.70, K 3, site sd 3 | 0.059 | 0.60 | 0.37 |
| Debt, theta 0.60, K 3, site sd 1 | 0.068 | 0.58 | 0.39 |

- The level-based risk gets near only with very large site differences (sd 2-3 on the logit
  scale), which Carnegie et al.'s finding of no regional effect argues against, and still falls
  short on the later deaths. In the IBM it does worse (T42-T47).
- The debt fits all three at a moderate site spread (sd 1, the current prior centre).
- The toy leaves out recovery dynamics, background death, recruitment and the survey sampling.
  It shows the form *can* produce the pattern; only the IBM check can show that it does.
- **Correction (T50):** the toy put the site spread directly on damage (D ~0.4-0.85 across sites).
  In the IBM the site effect acts on a bounded pressure through a saturating gain, so sites differ by
  only about +/-0.07 in damage; the toy's fit does not carry over.

## 5. Implementation

As built:
- Schema: `damage_debt` (choices `none`, `accumulate`; default `none`, so species without it are
  unchanged; not `off`/`on`, which YAML reads as true/false); `damage_tolerance` (double, [0, 1])
  and `damage_reserve` (double, >= 0), required when `damage_debt` is `accumulate` and refused
  otherwise. `damage_mortality_dose_response` stays required in damage mode.
- `R/mortality.R`: `has_damage_debt()`, `rust_debt_hazard()`; `update_rust_damage()` updates C
  after D; `nominate_deaths()` adds the debt risk to the union. Plant column `rust_debt`, created
  only when on, and no random draws, so runs without it keep their columns, draws and run IDs.
  `run_simulation()` stops if it is on outside damage mode.
- New plants (seedlings, suckers) start at C = 0; fire keeps C (a resprout from depleted reserves
  starts depleted), as decided for memory (T43).
- Census: `mean_debt` of living mature plants, only when on.
- The direct rust hazard on young plants (`rust_dose_response`) is unchanged.
- Species files: unchanged (off). For the *R. rubescens* illustration the switch and the two
  priors would be set by the runner or added as CSV rows, after the user's decisions in section 6
  and on Olney (section 0).
- Tests (`test-damage-debt.R`): unset and `none` identical runs; on with tolerance 1 gives the
  same deaths as off; no species file switches it on; debt bookkeeping and pay-back with no
  random draws; under constant damage the survivors' death rate keeps rising and all die, while
  the level risk settles; fire keeps the debt; new plants start at 0; refused outside damage
  mode.

## 6. Priors (set by the user 2026-12-11, "as a start"; not yet in any species file)

- `damage_tolerance`: uniform [0.2, 0.8]. Crown damage D runs from 0 (healthy, at the
  understorey baseline transparency of ~0.32) to 1. Living *R. rubescens* crowns averaged D of
  about 0.6 in 2014, with few deaths, so theta is unlikely to be far below that.
- `damage_reserve`: uniform [0.5, 6] damage-years. *R. psidioides* stands lost over half
  their trees within 2-3 years of rust establishing at D near 0.9 (Carnegie et al. 2016), which
  needs K of about 1-3 if theta is 0.3-0.6; the upper end allows a much slower species.
- The priors do not use Olney; the fit does (T50).

## 7. What it implies (to state openly)

- Plants with sustained damage above theta always die eventually; persistence under rust then
  rests on damage below theta (low pressure, resistance, or recovery). For the IUCN runs this
  makes theta one of the most decision-relevant parameters: whether moderate-pressure parts of the
  range persist or decline slowly. The current form hides that choice inside the shape of the
  risk curve.
- The fit may place theta close to typical damage (the toy's best values were 0.55-0.70 against
  mean damage 0.65), which would make projections sensitive to small changes in pressure. That is
  a finding to report, not a flaw to tune away.

## 8. Verification

- Tests: as in section 5; the full suite, with the *M. nodosa* regression references, passes.
- For the illustration, a focused check first (*R. rubescens*, 300 draws with the debt and 300 without, over the fit set plus Olney (T50), with theta and K replacing the
  damage-to-death terms, as `results/focused_t43/`). **Stop rule:** if no *R. rubescens* draw
  comes near the share of sites without deaths together with S2, or no *R. psidioides* draw near
  the 2014 mortality together with the 2018 collapse, stop and report rather than widen priors.
- Olney is part of the fit (T50): untreated and treated arms and the stand's mortality. The
  partially treated arm stays a check, and the range-wide decline (HAVPlot) is the validation.
- Then the 1,000-draw prior runs and the fit.

## 9. Result and removal (T50, T51)

Check as in section 8: 300 draws with the debt (alone; tolerance [0.2, 0.8], reserve [0.5, 6]) and
300 without (the current damage-to-death curve), the same other fitted parameters, fitted to the
surveys plus Olney (T50: Olney fitted for this check, the partially treated arm kept as a check).

| | Current model | With debt | Observed |
|---|---|---|---|
| Draws with 2014 dead < 0.12 and share of sites without deaths > 0.45 | 63 | 84 | |
| Their 2014-16 deaths among survivors (S2), max (90th percentile) | 0.17 (0.05) | 0.17 (0.05) | 0.371 |
| Correlation of 2014 and 2014-16 deaths over draws | 0.92 | 0.92 | |
| Draws within 50% of every statistic | 0 | 0 | |
| Highest share of sites without deaths among draws matching Olney | 0.19 | 0.31 | 0.595 |

What was learned:
- The code worked as designed (traced plant by plant): under sustained damage above the
  tolerance the survivors' death rate rose every year (4, 7, 12, ... 25%).
- It failed because **modelled sites hardly differ in crown damage**. The site effect shifts the
  logit of a pressure bounded by 1 and the damage gain saturates, so site effects of -1, 0 and +1
  give settled damage of 0.60, 0.70 and 0.73 (sd 0.02 between plants within a site). Any death
  rule driven by damage alone treats such sites alike: all die, or damage is low everywhere and
  none die from rust.
- The toy in section 4 put the site spread directly on damage, three to four times wider than
  the IBM gives; its fit did not carry over.
- The field shows the same uniform damage (mean transparency 0.763, SE 0.008; 79% of trees above
  0.60) with site mortality from 0 to 73%. The variation between sites is in the response to
  damage. That is the starting point of `docs/design_site_tolerance.md`.
- Not the cause: the order of updates, the resurvey scoring (sites matched to Table 10: S2 <= 0.15)
  or clump scoring (stems instead: little change).
- Olney identifies tolerance and reserve only together with the surveys (two damage levels); this
  argument carries over to any tolerance parameter.

## 10. Reopened: the debt with a site-varying tolerance (approved and built 2026-12-14; notes T58)

**Why reopen.** Taking stock (user, 2026-12-14): the model under-predicts both crown thinning and
death, for both species, in two ways: (1) death comes as a larger pulse after a lag, and (2) death
varies strongly between sites. Stage 1 site tolerance (T52) covers (2) but not (1): it shifts a
threshold on the *level* of damage, so each site settles to a constant death rate. The debt
covers (1) but failed on (2) in T50, because sites in the model hardly differ in damage. The
two failures are complementary. Independent data now point to (1) as well (the user's note,
T58), so the T50 objection "fitting one episodic pulse" no longer holds.

**One mechanism, not two.** Rather than adding the debt beside the site tolerance, let the debt's
tolerance vary between sites:

    theta_site = plogis( qlogis(damage_tolerance) + u ),   u ~ Normal(0, damage_tolerance_site_sd)
    C <- max(0, C + D - theta_site)          (each year, after damage is updated)
    p_rust = min(1, C / damage_reserve)

and the damage-level curve is switched off (`max_effect` 0). The assumption, in words: *a plant
can sustain crown damage up to a tolerance; damage beyond it draws down reserves, and death risk
rises with the reserves lost. The sustainable damage varies between sites, for example with the
level of other stressors (drought, soil, exposure, competition), following a logit-normal
distribution across sites.*

- It is the same site draw `u` as stage 1, with the same parameter and prior ([0, 2]), applied to
  the threshold the death rule actually has. With the debt off, `u` keeps shifting the level
  curve as now, so stage 1 is unchanged for any species not using the debt.
- **Does it boil down to the same thing as stage 1?** In the site claim, yes: both say sites differ
  in how much damage a plant can bear. In the dynamics, no. In stage 1 a site's threshold sets a
  constant risk. In the debt it sets how fast reserves drain, (D - theta_site) / K a year, so the
  risk rises over time. The result is a site-specific clock: sites with theta_site above their
  damage are spared; sites just below it lose few plants by 2014 and many after (the resurvey
  sites, the 2018 collapse); sites far below it die early.
- **Why vary theta and not the reserve K.** Varying K only changes the speed: every site above
  theta still dies in the end, so no site is spared. Varying theta changes both whether and how
  fast. With one site parameter, theta is the one that can give the observed spared sites. There
  is nothing to separate site variation in theta from site variation in K, so only theta varies.
- **Bare but alive.** Death depends on reserves lost, not on how bare the crown is now, so a plant
  can live a year or two at D near 0.9. That is the *R. psidioides* crown misfit (T56-T57): an
  independent check of the mechanism, not fitted.

**Parameters.** The fit set drops the level curve's three terms (max_effect, half_sat, hill) and
gains theta and K:

| Stage 1 (now) | Proposed |
|---|---|
| level curve: max_effect, half_sat, hill | `damage_tolerance` (theta), `damage_reserve` (K) |
| `damage_tolerance_site_sd` (on half_sat) | `damage_tolerance_site_sd` (on theta) |
| 11 fitted | 10 fitted |

Others as now: damage gain max and half-saturation, recovery, `rust_site_sd`, senescence max, age
at first flowering, R_max. Stage 2 (stressful years) stays off.

**Priors (user, 2026-12-14).** theta [0.2, 0.9] (raised from 0.8: living *R. psidioides* crowns
averaged D about 0.83 in 2014, T57), K [0.5, 6] damage-years, site sd [0, 2] as now. Same for both
species.

**Scope.** Both *Rhodo-* species (user, 2026-12-14), the same structure (the species kept
parallel, T56). This reverses the condition of section 0 that the debt is used only where exclusion data exist
(*R. psidioides* has no Olney). For *R. psidioides*, theta and K are separated only through the
timing (2014 sites, 2018 status), so they may be weakly identified; the check will show it.

**Targets.** *R. rubescens*: S1 x3, S2, S3 mean, Olney (stand, untreated, treated). *R.
psidioides*: P1 x3, P3 mean, and the 2018 extinct share (fitted, user 2026-12-14); suckers a
loose check; the share above 90% scored on living trees only, as a check. The range-wide occupancy
data are not fitted (user, T58); they are compared afterwards, as corroboration.

**Implementation.** Restore the archived debt code (`internal/archive/debt_2026-12-11`), with its
tests; add the routing of the site effect to theta when the debt is on (with a test: the same `u`
shifts theta, the level curve untouched; off, stage 1 unchanged). CSV rows and priors for both
species via `scripts/csv_to_yaml.R`. *M. nodosa* and the regression references unchanged.
As built: the species files set `damage_debt: accumulate` and the level curve's `max_effect` to 0
(half_sat and hill kept but inactive); stage 2 refuses to run with the debt on. Tests in
`test-damage-debt.R` (restored, plus the routing tests); the full suite passes.

**Check and stop rule.** Focused check per species, 300 draws, compared with the stage-1 draws
already run (T52 for *R. rubescens*, T56 for *R. psidioides*). Stop and report, without
widening priors, if no *R. rubescens* draw comes near the share of sites without deaths, S2 and
the Olney stand together, or no *R. psidioides* draw comes near the 2014 site pattern together
with the 2018 extinct share.
