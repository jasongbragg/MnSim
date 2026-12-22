# Design: one fit runner and one range runner for every species (audit P1, P3, P6, P8)

Status: approved 2026-12-22 with changes to the *M. nodosa* stages (notes T70, T71). Section 3
gives the approved stages; section 8 records the decisions. The priors are in
`docs/m_nodosa_priors.md` (approved).
Build progress: step 1 done (notes T72).

## 1. Aim

Fit *M. nodosa* to the Pegg et al. (2025) plots with the same method as the Rhodo- species, and
project every species from its own fitted posterior with one range runner. Every species then
yields the same outputs:
- a posterior file;
- a fresh-stand check table;
- held-out checks;
- range runs with A4 category shares.

Constraints:
- No change to the model code, so the *M. nodosa* regression references stay exact.
- The Rhodo- stage A and B fits must reproduce: same draws, same posterior.

## 2. What is species-specific today, and where it moves

The ABC driver in `runner/fit_simple.R` is already general:
- prior draws through `run_prior_survey()`;
- rejection with local-linear adjustment (`mort_abc()`);
- the summary and the fresh-stand check.

The Rhodo-specific parts are constants and one simulator:

| Today | Moves to |
|---|---|
| `SIMPLE_KEYS`, `SIMPLE_STATS`, `SIMPLE_SEED` in `runner/simple_model.R` | a `fit` block in `species/<sp>_validation.yaml`: seed, stages (keys, statistics), simulator name, held-out checks, demographic keys for the sensitivity |
| `simple_run()`: simulated surveys of stands (`runner/survey_sites.R`) | simulator `survey` (unchanged code, renamed) |
| *(none)* | simulator `pegg`: the Pegg scenario at each plot (section 3) |
| Olney check hard-wired for *R. rubescens* | a held-out check named in the `fit` block |
| `SIMPLE_DEMOG_KEYS` | `fit$demog_keys` per species |

The Rhodo- species get validation files (`species/r_rubescens_validation.yaml`,
`species/r_psidioides_validation.yaml`) holding exactly today's constants. The `validation` layer
of `config/schema.yaml` gains the `fit` block. A test asserts that the Rhodo- fit set-up is
identical before and after: keys, statistics, seeds, spin-up cache hash.

## 3. The Pegg simulator (*M. nodosa*)

**Scenario** (as `runner/pegg_validation.R`, from `species/m_nodosa_validation.yaml`):
- spin-up from 1910, rust from 2010;
- one fire in model year 2020 that burns every plant;
- no other fire.

**Plots.** One simulated stand for each of the seven plots in
`runner/data/pegg2025_mnodosa_plots.csv`, at the plot's nearest occupied grid cell
(`pegg_plot_cells()`, existing). The cell sets the rust pressure. Each plot's stand draws its own
year-to-year rust series. There is no persistent site effect (`rust_site_sd` 0; T71). Stand size:
N0 500, scaled as the survey stands (notes T1), enough for 50 tagged trees. Stage A needs only the
Yarringully stand.

**Spin-up cache.** As in `fit_simple.R`: the stand at the end of 2009 does not depend on the
fitted parameter, so it is cached in 10 pooled sets. Each draw runs 2010-2022 only.
`resprout$max_effect` acts only after the 2020 fire, so the cache could start later; 2009 keeps the
rust years before the fire in every draw.

**Observation, as the paper sampled.** The cohort is the plants of reproductive age alive before the
fire and not killed by it, as in `runner/pegg_sites.R`.
- The model gives the cohort's survival at 12, 24 and 36 months after the fire.
- A constant within-year death rate interpolates to each plot's intervals (existing code).
- From each plot's simulated cohort, 50 trees are drawn as the tagged set. Their deaths in each
  interval are drawn binomially, conditional on survival to t1.
- The simulated statistics therefore carry the plots' sampling error, as the Rhodo- survey
  statistics do.

**Statistics** (new `calibration_target` rows in `data/m_nodosa_params.csv`, built by a `pegg`
design in `scripts/targets.R`):

| Statistic | Observed | Use |
|---|---|---|
| `Y_dead`: Yarringully, share dead by Jan 2022 (24/50) | 0.48 | fitted in stage A |
| `plots_mean_dead`: mean share dead at each plot's last visit, seven plots | 0.19 | fitted in stage B |
| `plots_share_none`: share of plots with no deaths | 3/7 = 0.43 | check (stage B) |
| `Y_flowering`: survivors flowering at Yarringully, Jan 2022 (4/26; V5) | 0.15 | check |

**Stages (user, 2026-12-22; T71).** Both fit `rust_dose_response$resprout$max_effect` alone, prior
[0, 1], with no site term.
- **Stage A, Yarringully.** Fitted to `Y_dead` alone, with the Yarringully stand only. Yarringully
  has the exact total, two visits and the exact coordinates, and is the rust anchor. Stage A is the
  *M. nodosa* base model.
- **Stage B, the average of the plots.** Fitted to `plots_mean_dead`, so the plots with no deaths
  count, each at its own cell and its own observation interval. Fitted separately, the two
  posteriors show how far the Yarringully outcome sits above the average; a joint fit would land
  between them and hide the gap.
- **Checks on stage B, not fitted.** The model already varies between plots, without lasting
  differences: each plot has its own cell pressure, its own year-to-year rust series (Beta
  concentration 20, C3) and its own 50-tree sample. The share of plots with no deaths and the
  spread of plot outcomes, under the stage B posterior, show whether that variation is enough. The
  Yarringully share under stage B, and the plots' mean under stage A, show the gap from each side.
- **Corroboration.** Projections from stages A and B are compared with the range-wide plot data
  (HAVPlot), as for the Rhodo- species (`docs/rhodo_average_decline.md` section 6). The data are
  private: numbers stay in `internal/`.
- **Later, if the checks call for it: explicit variation between sites.** Not designed yet. Any
  form gets its own design note first (rule 7). The candidates are listed in section 3a.

**Inferred zeros (audit P8).** Two of the three zero-death plots (Saltwater, McClymont Creek) are
inferred from "tree deaths in three of the five". A sensitivity run refits stage B on the five
plots with exact counts:
- `plots_mean_dead` becomes 0.27;
- in the check, `plots_share_none` becomes 1/5.

The plot coordinates are approximate except Yarringully. For each plot, the check table lists the
cell used and its rust pressure. V6 found all plots at about the same pressure (0.70), so the
approximation should matter little; the table shows it.

**Old route kept as a check.** The binomial-mixture likelihood in `runner/pegg_sites.R` stays. Its
best `max_effect` with no site term should agree with the stage A posterior median (V4: 0.53,
range 0.32-0.78).

**Known risk (V6, open).** Adult resprouters die at about 4-5% a year in the model even without the
extra resprout term. That may make zero-death plots nearly impossible.
- If the stage B check cannot reach the share of plots with no deaths, that is a finding, reported
  as such.
- It is not a reason to hand-tune background mortality.
- The demographic sensitivity (priors, P4) then shows how much lower background death would change.

## 3a. Explicit variation between sites: candidates, not proposals

The user set aside a persistent rust level per site (`rust_site_sd`) for *M. nodosa*, as for the
Rhodo- species: it makes lasting refuges. If the stage B checks show the model's own variation is
not enough, these are the forms to weigh. Each needs a design note and the user's approval.

1. **More year-to-year variation in rust** (the Beta concentration, C3). Already in the model and
   never fitted. A low concentration lets some plots meet a mild rust year or two while their
   resprouts are young, then catch up later. No new structure, and no lasting refuges. The closest
   to what the Rhodo- species adopted (episodic, not lasting).
2. **Timing of rust against the post-fire flush.** The same idea tied to the fire: deaths depend
   on rust being present while the resprouts are young. Would need new structure.
3. **Plant-side differences between populations** (tolerance or resistance). Lasting, but biological
   rather than a property of place. The resistance data needed to inform it are unpublished and
   outside this work (CLAUDE.md rule 1).
4. **Lower background mortality of adult resprouters** (the known risk above). A demographic
   question, tested through the demographic priors, not a site effect.

## 4. One range runner (audit P3)

`runner/range_species.R <slug> <n_runs> <cores> <stage> [fire_exposure] [demog] [no_lag | lag=<E50>]`:
- **Parameter draws:** from `results/fit/<slug>_<stage>/posterior.csv`, the same joint posterior
  draws as `range_simple.R` does now. A species with no posterior falls back to its
  `ensemble_draws` block, as `runner/range_ensemble.R` does now.
- **Model settings:** the species file as it is. No `simple_variant()`: the Rhodo- files carry stage
  A since T68, and applying it to *M. nodosa* would wrongly switch the lag on.
- **`demog`:** draws `fit$demog_keys` on the species file's priors (T67).
- **`stage`:** A or B for *M. nodosa*; A for the Rhodo- species (their stage B fits stay as runs).
- **`lag=<E50>`:** the *M. nodosa* lag sensitivity (audit P5). It switches `rust_lag_mode` to
  exposure_hill at the given half-time, e.g. 1.6 and 5.4 yr, the two Rhodo- medians.

## 5. Names and old entry points

| New | Replaces | Old name kept as |
|---|---|---|
| `runner/fit_species.R <slug> <stage> --sim/--abc/--check/--bench` | `runner/fit_simple.R` | wrapper calling it, writing to `results/fit_simple/` |
| `runner/range_species.R` | `runner/range_simple.R` | wrapper, writing to `results/range_simple/` |
| `runner/species_fit.R` (helpers) | `runner/simple_model.R` | sourced by the wrappers |
| `results/fit/`, `results/range/` | `results/fit_simple/`, `results/range_simple/` | earlier results stay where they are |

The wrappers go once the docs point at the new names.

## 6. Tests

- Rhodo- fit set-up identical through the new path: keys, statistics, seeds, cache hash. One
  `simple_run()` draw at a fixed seed equals the same draw through `fit_species`.
- `fit` block validation: unknown keys, keys without priors, statistics without targets.
- Pegg simulator, tiny run:
  - the cohort excludes fire-killed plants;
  - interval mortality matches `pegg_sites.R` for the same stand;
  - the 50-tree sample is conditional on survival to t1;
  - a draw with `max_effect` 0 gives fewer deaths than one at 1;
  - stage A runs the Yarringully stand only.
- Pegg targets: the observed statistics from the plot table (0.48, 0.19, 0.43; exact-only 0.27, 0.2).
- Range runner: posterior draws identical to `range_simple.R` for a Rhodo- species; fallback to
  `ensemble_draws` for a species with no posterior; `lag=` sets the mode and half-time.
- Regression harness unchanged (no model code touched).

## 7. Steps and cost

1. Fit block, validation files, generic driver and wrappers; Rhodo- identity tests.
2. Pegg simulator and targets; benchmark one draw cold and warm before planning the run.
   - Expected cost: 7 plots, 13 years after the cached spin-up, at N0 500. A few seconds per warm
     draw, so 3,000 draws on 4 cores in about an hour or less.
3. Fit *M. nodosa* stages A and B (and the exact-plots sensitivity); fresh-stand checks; the
   stage B checks; comparison with the old likelihood fit.
4. Range runner; *M. nodosa* projections:
   - stages A and B; HAVPlot corroboration (numbers in `internal/`);
   - sensitivities: demography (once the P4 priors are approved), lag (P5), fire exposure.

Each step ends with tests, a notes entry and a commit.

## 8. Decisions (user, 2026-12-22; notes T71)

1. **Statistics and base model.** Accepted, with the stages split: stage A fits Yarringully alone
   and is the *M. nodosa* base model; stage B fits the mean of the seven plots. Both fit the extra
   resprout mortality alone.
2. **Priors.** Accepted as in `docs/m_nodosa_priors.md`, written into `data/m_nodosa_params.csv`.
3. **Persistent site effect.** Not used: lasting low-rust sites are as inappropriate here as for
   the Rhodo- species. Explicit variation between sites may follow later (section 3a).
4. **Names.** Accepted.
