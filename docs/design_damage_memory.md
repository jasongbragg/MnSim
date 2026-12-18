# Design note: damage memory (death risk that builds with the duration of damage)

Status: **built 2026-12-09; removed 2026-12-11** (notes T43, T48): it delayed deaths but could not
raise the risk above the settled damage level. Kept as a record; superseded by the proposal in
`docs/design_damage_debt.md`. Approved 2026-12-09 with the choices in section 4 (notes T42, T43). Option 1 of
the T42 options, chosen by the user 2026-12-09. In the schema `damage_memory` has default 1, so a
species without it (or at 1) keeps today's damage mode and its params list.

## 1. Purpose

The prior-predictive draws (T42) found no parameter set that reproduces the surveys of either
species. In the field, mortality speeds up over the years after rust arrives:

| Evidence | Pattern |
|---|---|
| *R. rubescens*: 8% dead per site by 2014 (42 sites), then 37% of survivors dead within two years at the five resurvey sites (Pegg et al. 2017, Table 10) | Low early deaths, then a sharp rise among plants that were still alive |
| *R. psidioides*: 44% dead by 2014 (18 sites), then 84% of 66 populations with no mature plant by 2018 (Fensham et al. 2020) | The same, over a longer window |
| Both: crowns heavily damaged while most plants are still alive (transparency 0.76 and 0.95) | A long damaged-but-alive phase |
| *M. nodosa*: more rust deaths in the second year of monitoring after fire than the first (user, 2026-12-09) | Possibly the same process on a shorter time scale, ending as the resprout flush matures |

The accumulating-damage mode (T19) was built to give rising risk among survivors. But crown
damage D settles within about 2 years, where yearly gain is balanced by recovery (the recovery
prior's floor of 0.5/yr comes from the Olney fungicide arm, T20). From then on, the death risk is
constant. Draws with the right early mortality have too few later deaths, too little patchiness
between sites and too healthy crowns.

## 2. Proposal: one state variable, one parameter

Each living plant carries a **damage memory** M in [0, 1]: a running average of its recent crown
damage. It stands for the plant's depleted reserves. Each year, after D is updated:

    M <- M + damage_memory * (D - M)

The rust death risk is then taken from **M instead of D**:

    risk = dose_response(M, damage_mortality_dose_response)

- `damage_memory` in (0, 1] is the share of the gap to the current damage closed each year. Its
  inverse is roughly the lag in years: 1 means no memory, 0.25 about 4 years.
- **At `damage_memory = 1`, M = D every year, so the model is exactly today's damage mode.** A
  species without the pattern needs no change. Runs without the setting add no column and no
  draws, and keep their run IDs, so *M. nodosa* stays bit for bit the same.
- The lag comes from the plant's own history, not from the calendar. When damage falls, because
  the flush matures, the plant ages out of the susceptible window or pressure drops, M falls too
  and the extra risk disappears. A function of "years since rust" could not do this, and could
  not handle fire cycles or sites where rust builds at different rates.
- Crown transparency and flowering keep using D, the crown as seen; only death uses M.

How it gives the field pattern: D rises within 1-2 years and crowns look damaged at once. M
follows more slowly, so few plants have died by the first survey. With a steep damage-to-death
curve, deaths then rise as M crosses the threshold. Sites and plants with less pressure cross it
later, so some sites still have no deaths at the first survey and lose plants by the resurvey.

## 3. Alternatives considered

| Option | Why not |
|---|---|
| Death risk as a function of years since rust arrived | Calendar time, not plant state: does not stop when damage falls, ignores fire and site differences |
| Separate functions per species | Two mechanisms to maintain and explain; the one-parameter form already contains today's model as a special case |
| Unbounded reserve depletion (a cumulative sum of damage, with separate depletion and refill rates) | Two or three parameters with no data to separate them. At constant damage it gives the same long-run risk as M, only reached faster or slower |
| A gradual rise in rust pressure (existing `rust_ramp_years`) | Tested in T42: lowers late deaths as well as early ones |

## 4. Details to decide

1. **Prior for `damage_memory`** (both *Rhodo-* species): uniform [0.15, 1], lags of about 1-7
   years. 1 is in range, so the fit can say "no memory needed".
2. **Fire.** Fire resets D for resprouting plants (`damage_fire_reset`, T19). M is the plant's
   reserve state, so the recommendation is that it **survives fire**: a resprout from a depleted
   plant starts depleted.
3. **New plants** (seedlings, suckers) start at M = 0. Suckers draw on the genet's roots, so they
   could inherit the genet's M; that would be a later refinement with no data now.
4. **M. nodosa** stays in instant mode, unchanged. Applying memory to it would first need it moved
   to damage mode, which would change its calibrated results and regression references. Leave it
   as a possible later step: the second-year post-fire deaths would be a test of it.
5. **Census.** Add the mean M of living plants, next to mean D, in damage mode only.

## 5. Verification

- Tests:
  - `damage_memory = 1` gives identical runs to today's damage mode;
  - unset, *M. nodosa* is unchanged (regression tests);
  - with memory, at constant pressure, survivors' annual death rate rises over the first years
    and then levels off;
  - M falls back when damage stops (rust off, e.g. fungicide).
- Olney check: the fungicide arm still recovers. The untreated arm still dies within about
  4 years.
- Then repeat the 1,000-draw prior run with `damage_memory` drawn, and check whether any draw now
  reproduces all the statistics together (T42).

## 6. Not in this note (parked)

Observation-model refinements from T42 option 2, kept for a later tidy-up if needed (user,
2026-12-09: probably little difference):
- Score the *R. rubescens* resurvey (S2) on simulated sites matched to the observed 2014 mortality
  of the five Table 10 sites. Those sites averaged 0.26 dead in 2014 against 0.08 over all 42.
- Score *R. psidioides* fruit as "any mature fruit seen", as reported. **Tried and replaced
  2026-12-09 (T44)**: fruit is the mean fruit success with years without flowering as 0, and
  "reduced to suckers" is scored as no mature stem with a living canopy.
