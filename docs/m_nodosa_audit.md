# *M. nodosa* on the shared tools: audit and proposals (PLAN.md Phase 8a)

Status: audit done 2026-12-21 (notes T69). The proposals in section 3 wait for the user's decision.
No model code has changed.

Phase 8 brings *M. nodosa* back on this branch so that every species shares one model, one file
format and one nomenclature (user, 2026-12-20/21). This note records what is already shared, where
*M. nodosa* still differs, and a proposal for each difference. Per-tree data from G. Pegg are
delayed and may not arrive (user, 2026-12-21), so every proposal works with the data in hand.

## 1. Already shared (no action)

- **Parameter names.** Every field of `species/m_nodosa.yaml` exists, under the same name, in the
  Rhodo- files. The Rhodo- files add only the clonal stage (`clonal_mode` and its fields),
  `fire_exposure` and the exposure lag (`rust_lag_mode`, `rust_lag_half`). For *M. nodosa* these
  take their schema defaults: no clonal stage, full fire exposure, no lag.
- **One general model.** *M. nodosa* is the general model with the lag off. The Rhodo- stage A model
  is the same rust hazard with the lag on (notes T66, T68).
- **Files and loader.** Species file, CSV with one cited row per value, schema, `species_config()`;
  `scripts/csv_to_yaml.R` builds all species (*M. nodosa* from `data/m_nodosa_params.csv`).
- **Spatial inputs.** `plant_ibm/spatial/` builds per-species occurrence, grid and site tables
  (`spatial/data/<sp>/`). The fire cell-year tables, the master grid and the rust anchor are shared.
- **Assessment.** `runner/iucn_a4.R` (one fixed A4 window per run, T_g from the run, 100-yr cap) and
  `runner/range_ensemble.R` serve every species; the species is chosen by `MNSIM_SPECIES`.
- **Regression harness.** `tests/reference/` freezes *M. nodosa*; unchanged throughout.

## 2. Where *M. nodosa* differs

| # | Topic | *M. nodosa* | Rhodo- species |
|---|---|---|---|
| D1 | Calibration targets | `species/m_nodosa_validation.yaml` (scenario) + plot table `runner/data/pegg2025_mnodosa_plots.csv` | `calibration_target` rows in `data/rust_species_params.csv`, read by `scripts/targets.R` |
| D2 | Fitting method | `runner/pegg_sites.R`: grid search, binomial likelihood mixed over simulated sites | `runner/fit_simple.R`: rejection ABC on summary statistics, cached spin-up, fresh-stand checks |
| D3 | Parameter fitted | `rust_dose_response$resprout$max_effect` (rust death of resprouters after fire) | `rust_dose_response$age_floor` (adult rust death) and `rust_lag_half` |
| D4 | Parameter uncertainty in projections | `ensemble_draws` in the species file: uniform band 0.32-0.78 | draws from the fitted posterior (`runner/range_simple.R`) |
| D5 | Demographic uncertainty | demography fixed values; priors only on shape terms | priors on 9 demographic and clonal parameters (T67 sensitivity) |
| D6 | Between-site variation | interim fit: persistent `rust_site_sd` preferred, best at the grid edge (V6); file value 0 | stage A none; stage B site-varying lag (T65) |
| D7 | Fruit loss to rust | off (`rust_recruit_dose_response$max_effect` 0) | on (0.95; fruit infection data) |
| D8 | Plot data quality | interim table from the paper: approximate coordinates, some zeros inferred, one split read from a figure | survey tables complete |
| D9 | Presentation | `talk/make_talk_figures.R` (*M. nodosa* talk; uses the shared range runner) | `docs/rhodo_average_decline.md` |
| D10 | Legacy code | `old/`, `plant_ibm/archive/`, `diagnostics/`, `outputs/`, root `diag_age_structure.R`; `parlib/` still used by the test fixtures | none |

## 3. Proposals

**P1 (D1, D2). One fitting route.** Express the Pegg observations as `calibration_target` rows of
`data/m_nodosa_params.csv`, with a "pegg" design in `scripts/targets.R`:
- Yarringully, the share of resprouters dead at about 2 years (24/50);
- the mean plot mortality over the seven plots;
- the share of plots with no deaths.
Fit with the same ABC as the Rhodo- species. The scenario (fire year, spin-up, every tree burnt)
stays in the validation file. `runner/pegg_sites.R` and its likelihood are kept as a check: the two
should agree on the level. *Why:* one method, one kind of output (posterior file, check table) for
every species. *Cost:* a survey runner for the Pegg scenario; most of it exists in
`runner/pegg_validation.R`. Design note before coding (rule 7).

**P2 (D3). Keep each species' fitted parameter; no change in names.** The difference is biological,
not a naming one. *M. nodosa* deaths are observed among resprouters after fire; Rhodo- deaths among
adults with no fire. Both parameters are terms of the same `rust_dose_response`. The synthesis notes
should say which parts of the shared hazard each species' data inform.

**P3 (D4). One range runner.** Generalise `runner/range_simple.R` to read a species' posterior file
when it has one, and its `ensemble_draws` otherwise. Rename the "simple" runners to say what they do,
e.g. `runner/fit_species.R` and `runner/range_species.R`. Keep the old names as thin wrappers until
the docs are updated. *M. nodosa* then projects from its fitted posterior, like the Rhodo- species.

**P4 (D5). Demographic priors for *M. nodosa*.** The T67-style sensitivity needs prior ranges on the
*M. nodosa* values now fixed: `weibull_lambda`, `R_max`, `K_half`, `age_first_flower_mean`, and the
senescence and juvenile decline levels. The user sets priors (Phase 4 convention). I can list each
current value with its CSV source and a suggested range for the user to accept or change.

**P5 (the exposure lag; PLAN 8b).** The Pegg data cannot test the lag. The plots were observed 10-12
years after rust arrived (2020-22), and the fitted Rhodo- lags reach half effect at 1.6-5.4 years,
so a similar lag would be nearly saturated by then. With n = 4, L is 0.95 at 11 years for
E50 = 5.4, and above 0.99 for E50 = 1.6. Only data from the first years after 2010 could
show it, and we have none for *M. nodosa*. Proposal: keep the lag off for *M. nodosa*, as now, and
run the projection with the Rhodo- lag values as a sensitivity. With a 100-yr window the effect on
the A4 decline should be small; the run shows how small. The PLAN item is reworded accordingly.

**P6 (D6). Between-site variation.** Without per-tree infection records the plot data cannot say
whether the site effect acts on rust pressure or on tolerance. Fit one form, the persistent
`rust_site_sd` that the interim fit preferred, under P1. Carry the stage B form (site-varying lag)
as a sensitivity only if the fit leaves room.

**P7 (D7). Fruit loss to rust.** Off for *M. nodosa* since the start (ROADMAP: "rust effects on seed
set (option, off)"). The Rhodo- species have it on from fruit-infection data. Leave it off unless the
user has evidence for *M. nodosa*. If so, it is a projection sensitivity, as recruitment matters
little within the window.

**P8 (D8). Make the interim plot table final.** Firm up what the paper allows: coordinates from
site names checked against the occurrence records, and the inferred zero-death plots flagged. Carry
the inferred zeros as a sensitivity: fit with and without them. Every approximation is listed in the
write-up as a gap the per-tree data would close.

**P9 (D9, D10). Tidy-up, after the fit.** The talk script stays as it is, a presentation script. Once
the new posterior exists, give *M. nodosa* a synthesis note in place of a talk-specific pipeline.
Move legacy folders to `old/`, or remove them, in one separate commit after checking nothing
sources them. `parlib/unittests/params.R` stays: the test fixtures use it.

## 4. Suggested order

1. P8 and P4: data and priors, mostly the user's decisions; quick.
2. P1 and P3: one design note covering both, then code. The regression harness must stay exact.
3. Fit *M. nodosa* (P1, P6); check against the old likelihood fit.
4. Projections from the posterior; sensitivity runs (P4 demography, P5 lag, P7 fruit, P8 zeros, fire).
5. Synthesis note; tidy-up (P9).
