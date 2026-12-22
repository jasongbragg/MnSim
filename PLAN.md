# PLAN.md — Generalising MnSim to multiple rust-affected species

<!-- Place at the repo root. Tick boxes as work completes. Who does each item: [agent], [you], [both]. -->

Species order: *R. rubescens* first (best calibration data), then *R. psidioides*, then
*A. beckleri* and *D. humile*. *B. leptopetala* is optional, as a low-impact contrast species with
parameters set rather than fitted. *U. australis* (added 2026-11-20, notes T16) is a clonal
rainforest species with no seedling recruitment and strong fire × rust data; it needs the clonal
stage (Phase 3) before it can run.

## Where things stand (read this first in a new session)

Updated 2026-12-23. Branch `multispecies`, pushed to GitHub (not merged into `main`, by choice:
user 2026-12-21); `main` has not moved since the branch point (2026-11-05).

- ***M. nodosa*** is behaviourally unchanged: the Phase 1 regression harness reproduces the frozen
  outputs in `tests/reference/` exactly, and its values now live in `species/m_nodosa.yaml` with
  citations in `data/m_nodosa_params.csv`. Its open items are in `ROADMAP.md` (the original
  *M. nodosa* plan, Phases 1-4), now taken over by **Phase 8** below. Next phase of work (user,
  2026-12-20/21): **return to *M. nodosa***, on this branch, with every species in the same format
  and nomenclature. Phase 8a audit done (`docs/m_nodosa_audit.md`); next, the user's decisions
  on its proposals P1-P9: approved 2026-12-22. Design (`docs/design_shared_fit.md`) and priors
  approved 2026-12-22 (notes T71): stage A fits Yarringully (base model), stage B the plots' mean,
  no persistent site term. Steps 1-3 done (notes T72-T74: one fit runner, the Pegg
  simulator, fits: stage A max_effect 0.57, B 0.34). Step 4 done (notes T75: `runner/range_species.R`;
  projections about 66% VU, 27% EN, median decline 48% for every stage). **Open for the user:** the
  decline is set by the unfitted adult rust hazard (`age_floor`), not the fitted term; how to treat
  it (PLAN 8b), and the HAVPlot comparison (data in `private/`).
- ***R. rubescens* and *R. psidioides*** are done to the point of a final formula: the
  average-decline model (*M. nodosa* disease triangle x exposure lag, 2 fitted parameters,
  demography and fire fixed), notes T64-T66. Read `docs/rhodo_average_decline.md` first, then
  `docs/knowledge_gaps.md`. Projections CR 100% for both species, robust to fire exposure and to
  demography drawn on its priors (notes T67). The stage A settings are in the species files
  (`species/r_rubescens.yaml`, `species/r_psidioides.yaml`; notes T68).
- **Open for the Rhodo- species:** post-die-off
  scenarios (`docs/design_pulse_scenario.md`, user decisions pending); fire exposure from FESM; Phase 6
  committee-mode comparison; Phase 7 independent check.
- **Not started:** *A. beckleri*, *D. humile*, *B. leptopetala*, *U. australis*.
- Running long jobs: range runs at full stand size need about 2.5 GB per R worker; use at most 4-5
  workers on a 15 GB machine (notes T63). Tests: `cd plant_ibm && /opt/R/4.3.1/bin/Rscript tests/testthat.R`.

---

## Phase 0 — Setup  [you]
- [ ] Install Claude Code; check with `claude --version`
- [ ] Create the `multispecies` branch; make `data/ private/ species/ tests/reference/ docs/`
- [ ] Add `private/` to `.gitignore`; confirm no unpublished resistance data is tracked
- [ ] Copy `rust_species_params.csv` into `data/`; add `CLAUDE.md`, `PLAN.md`, `.claude/settings.json`
- [ ] Install R packages (testthat, yaml, abc, data.table, future.apply, renv); `renv::init()`
  - Note (review, 2026-11-19): `abc` and `future.apply` are in `renv/library` but not in `renv.lock` (run `renv::snapshot()`).
    `renv` is only activated from the repo root (`.Rprofile`), not from `plant_ibm/`, where the tests run.
- [ ] Time one M. nodosa run and record wall time and peak RAM here: ________ (ROADMAP gives ~8–9 s for a full A4 run)

## Phase 1 — Regression harness  [agent writes, you check]
Goal: a safety net, so any refactor that changes M. nodosa's behaviour is caught.

Starting point (`docs/phase1_2_review.md`):
- `plant_ibm/tests/testthat/` already has 16 test files, all passing in ~25 s. They cover unit tests,
  matrix-model equivalence, IUCN A4 logic, and the Pegg, fire and ensemble runners.
- Missing: no test compares output with stored results. The suite loads `parlib/unittests/params.R`
  (everything off), so the working M. nodosa parameters in `params.R` are never run end to end.
  Phase 1 adds only that missing piece.
- Test command: `cd plant_ibm && /opt/R/4.3.1/bin/Rscript tests/testthat.R` (CLAUDE.md rule 3).

- [x] [agent] Read `plant_ibm/` and write `docs/architecture.md`: the modules, the main loop, where each parameter is used (2026-11-19)
- [x] [you] Check the architecture note is correct (2026-11-19)
- [x] [agent] Choose 3–4 small fixed-seed scenarios built from **`params.R`**, not the unit-test parameters.
  Done 2026-11-19: six scenarios in `plant_ibm/tests/regression/scenarios.R` (notes T1); references
  generated by you with `make_reference.R`.
  - Cover: no fire; fire in stand mode; high rust (anchor cell, Beta(14, 6)); low rust (a low-pressure
    cell's `annual_env_alpha/beta`).
  - Set rust level through `annual_env_alpha/beta`, not `rust_pressure`, which is not varied by site.
  - Add a shortened A4-style run (`run_iucn_a4` with a short spin-up) and a Pegg-scenario run, since
    those are the outputs used for listing.
  - Save the census, individuals and genotypes to `tests/reference/` with the R version recorded.
- [x] [you] Make the reference files read-only (`chmod -R a-w tests/reference`) (2026-11-19)
- [x] [agent] Write testthat tests that re-run each scenario and compare (exact match for the same seed).
  Done 2026-11-19: `plant_ibm/tests/testthat/test-regression.R`. For each scenario it checks that the
  frozen params reproduce the frozen output, and that `params.R` still builds the frozen params.
  - Put them in `plant_ibm/tests/testthat/`, reading from `../tests/reference/`, so the rule 3 command
    runs them.
  - Exact matching needs the same R version and RNG settings, and breaks if a refactor reorders random
    draws. `docs/architecture.md` §3.2 lists the draw order.
- [x] [agent] Add a quick test of summary statistics as a second check: mean mortality over 20 seeds, within
  tolerance. Use an existing statistic: `compute_pegg_stats()` fraction of resprouters dead, or
  `summarise_run()`.
  Done 2026-11-19 (notes T2): `tests/regression/stats.R` and `make_reference_stats.R`.
- [x] [you] Generate the statistics baseline: `cd plant_ibm && /opt/R/4.3.1/bin/Rscript tests/regression/make_reference_stats.R`. Done 2026-11-19 (summary_stats.rds md5 f0a968bd99fcfb9aa1b7d589665154af); tests/reference made read-only.
- [x] [you] Decide the procedure for deliberate reference updates.
  Done 2026-11-19: `docs/reference_updates.md` (notes T3). Comparison script built:
  `tests/regression/compare_references.R`.
- [ ] [agent] At the first reference update: add `ref_version` and md5 sums of `params.R` and `R/*.R`
  to the generators' `meta` (`docs/reference_updates.md`, decision 4).
- **Done when:** the test suite passes on unchanged code, runs in under 5 minutes, and is committed.

## Phase 2 — Refactor to species configs  [agent]
Goal: no M. nodosa constants left in the code; everything is in `species/m_nodosa.yaml`.
Starting point: all biology is already in one nested list (`get_default_params()` in `plant_ibm/params.R`).
`runner/params_utils.R` maps that list to and from flat `a__b__c` keys. `docs/architecture.md` §5 lists
where each parameter is used.

- [x] [agent] List every hard-coded biological constant (with file:line) in `docs/constants_inventory.md`.
  Done 2026-11-19. Also proposes a fourth layer (V, validation data) and lists duplicates; open
  questions in its §7.
  - Cover `runner/` and `spatial/` as well as `R/`. That includes `RUST_ANCHOR`, the
    1600/1810–1910/2010/2026/2210 phasing, the Pegg values (0.48 of 50; 2020/2022),
    `SITE_PARAMS_PATH` (`mn_site_params.csv`), `QLD_LAT`, `DEFAULT_PARAM_DRAWS`, and the structural
    constants in `docs/architecture.md` §5.4.
  - Sort each constant into one of three layers: species biology (YAML), site inputs (site table,
    anchor), assessment settings (`iucn_assess_spec`).
- [x] [you] Review the inventory: which are biology (go into YAML) and which are numerical settings (stay in code)
  Done 2026-11-19 (inventory §7; notes T4): four layers (species, landscape, assessment, validation);
  `main.R` and `02b_fire_prior_spatial.R` archived.
- [x] [agent] Warn when the spin-up or generation-time window is short relative to the run's T_g
  (proposed: gen-time window < 3 T_g, spin-up before it < 5 T_g; inventory §7, decision 3).
  Done 2026-11-20 (notes T11): thresholds 3 and 5 T_g in `config/assessment.yaml` (`window_checks`);
  `run_iucn_a4()` warns; `summarise_iucn_a4()` adds `tg_windows_ok`, and the collectors report it.
- [x] [you] Decide how `m_nodosa.yaml` meets CLAUDE.md rule 5. Done 2026-11-19 (notes T6): a separate
  `data/m_nodosa_params.csv`; 19 untraced values marked as priors.
  Was: `data/rust_species_params.csv` has no
  M. nodosa rows. Options: add them, or allow citations to `methodological_notes.md` IDs (E1, V4, D3, …).
- [x] [you] Decide what happens to `parlib/`. Done 2026-11-19 (notes T5): proposal accepted and carried out.
  - keep `unittests/` as a test fixture and add its missing fields (`resprout_delay_dist`,
    `fire_extent_mode`, `fire_size_sd`, `fire_stand_cover`, `rust_site_sd`);
  - remove or archive `diags/*` (five identical, unused, older copies);
  - adopt the `ensemble/.../param_ranges.R` format for Phase 4 priors.
- [x] [agent] Write a YAML schema and loader with validation (required fields, types, ranges).
  Done 2026-11-19 (notes T7): `config/schema.yaml`, `species/m_nodosa.yaml`, `config/landscape.yaml`,
  `config/run_defaults.yaml`, `plant_ibm/R/species_config.R`; `test-species-config.R` checks
  `identical()` to `get_default_params()` and that broken files are rejected.
  - The YAML mirrors the nested list exactly.
  - Add a test that `load_species("m_nodosa")` is `identical()` to the old `get_default_params()`
    before the old file is retired.
  - Watch types: YAML reads `10000` as integer, not double, which changes `make_run_id` hashes and
    invalidates result caches. Values computed in code (`1/50`, the anchor Beta) need a defined form.
- [ ] [agent] Move the constants into `species/m_nodosa.yaml`; the model reads them from config
  - [x] `params.R` reads `species/m_nodosa.yaml` and `config/` through the loader (2026-11-19, notes T8).
  - [x] Runner and spatial constants (`docs/constants_inventory.md` §3–4): phasing years, category
    thresholds, Pegg validation set-up (layer V), grid size, range box, file names; remove duplicates.
    Done 2026-11-19 (notes T9): `config/assessment.yaml`, species `assessment`/`spatial`/`ensemble_draws`
    blocks, `species/m_nodosa_validation.yaml`, `config/landscape.yaml` `spatial`; data in
    `spatial/data/m_nodosa/`. `QLD_BBOX` now derived from the species grids (notes T10). Cell ids:
    one Australia-wide master grid, fire tables shared over all species' cells, prior per species
    (2026-11-20, notes T13). NSW fire tables misassigned and rebuilt (notes T14); range-wide,
    Pegg-site and V4 runs redone.
- [x] [agent] Make swappable interfaces for: fire response, rust pressure, reproduction/recruitment.
  - Fire already has three modes (legacy, plant, stand).
  - Response curves are pluggable through `dose_response`.
  - `ricker()` exists but is not wired into `recruit()`.
  - Rust pressure currently comes only from the M. nodosa site table.
  - Design note: `docs/design_swappable_interfaces.md`. Approved and built 2026-11-20 (notes T12):
    registries `FIRE_RESPONSES`, `RUST_PRESSURE_MODES`, `RECRUITMENT_CURVES`; `draw_annual_env()`,
    `expected_recruits()`, `update_flowering()`; optional schema fields; M. nodosa unchanged.
- **Done when:** the Phase 1 tests pass with identical outputs, and grepping for the old constants finds nothing.

## Phase 3 — New model structure  [agent proposes, you decide]
For each item: design note in `docs/` → [you] approve → implement → add tests.
- [x] **Clonal sucker stage** (*R. psidioides*, *U. australis*, *R. rubescens*): canopy death leaves a persisting root-sucker pool with no seed input; suckers get infected at about 30 cm.
  Done 2026-11-21 (`docs/design_clonal_stage.md`; notes T17). Sucker and rootstock priors per species: Phase 4.
- [x] **Rust-pressure modes:** (a) SDM-scaled (current); (b) saturating/constant. Evidence: no climate predictor of infection for *R. psidioides* (Fensham et al. 2020); strong NSW vs SE Qld contrast for *A. beckleri* (Manea et al. 2019 vs Pegg et al. 2017)
  Done 2026-11-21 (`docs/design_rust_pressure_modes.md`; notes T18): modes `sdm`, `constant`, `sdm_gradient` (per-run latitude gradient); anchor shared by all species in `config/landscape.yaml`; species `rust_arrival_year`, `rust_ramp_years`. Per-species mode and timing values: Phase 4.
- [x] **Accumulating-damage hazard:** death risk rises with consecutive defoliation events (Olney exclusion trial: ~6-month lag, death in <4 yr; Table 10 resurveys)
  Done 2026-11-21 (`docs/design_accumulating_damage.md`; notes T19): optional `rust_hazard_mode: damage`, per-plant crown damage with recovery and a damage death risk. Per-species damage priors: Phase 4.
- [x] **Fruit-infection suppression:** fecundity → ~0 under high rust (Tucki Tucki NR; no fruit seen for *R. psidioides* since 2010).
  Done 2026-11-21 (`docs/design_fruit_infection.md`; notes T21). More than parameterisation: the
  old hooks ignored site pressure, did not change who the mothers were (no selection through
  fecundity), and never let suppression persist. Now: site pressure in both hooks; mothers weighted
  by fruit success; optional flowering driver `damage` (crown damage D); census columns. Mature
  count unchanged (A4). Per-species priors: Phase 4. **Fruit ≈ 0 is a key Phase 5 target for
  *R. psidioides* and *R. rubescens*; set these hooks up properly in their species files.**
- [x] **Fire exposure and fire-change scenarios** (rainforest species): species `fire_exposure`; a
  scenario that raises fire rate and size from a year. Done 2026-11-20
  (`docs/design_fire_exposure_and_change.md`; notes T15). Exposure priors for each species: Phase 4.
- [x] Check that M. nodosa outputs are unchanged when each new option is switched off (Phase 1 tests still pass)
  Holds: each option is optional and off by default, and the reference tests passed after every addition (T17–T21).

## Phase 4 — Species parameter files  [agent, you set priors]
- [x] [agent] Write `scripts/csv_to_yaml.R`: turns `role == parameter` rows into `species/<sp>.yaml`, each value carrying its CSV row reference
  Done 2026-11-22 (notes T22). Only rows named after model fields fill a species file; literature rows are evidence (`data/param_evidence_map.csv`). Rebuilds M. nodosa's params exactly.
- [x] [agent] List every gap (value NA, or low confidence) per species in `docs/parameter_gaps.md`
  Done 2026-11-22: all needed fields were gaps; suggested modes per species (section 2) to decide first. Mechanical rows added 2026-12-02 (notes T23): 47 gaps left per species. Modes decided and added 2026-12-02 (T24); gaps now 62 (R. rubescens, R. psidioides), 53 (U. australis), 47 (others); 60 for the two after the age-at-first-flowering priors (T25); 55 after the longevity priors (T26); 49 after juvenile decline (T27); 42 after recruitment (T28); 36 after the clonal priors (T29, with two clonal-stage corrections); 20 after rust and damage (T30); 15 after fire (T31); 7 after flowering and fruit (T32); 0 after the assessment windows and range box (T33).
- [ ] [you] Set prior ranges for the gaps, at minimum generation length, age at first reproduction and longevity, with a reason for each
  Done for R. rubescens and R. psidioides 2026-12-07 (notes T25-T33); the other four species to follow.
- [x] [agent] Build `species/r_rubescens.yaml`, then `species/r_psidioides.yaml`; the loader validates both
  Done 2026-12-07 (notes T34).
- [x] [agent] Smoke test: each species runs 50 years without errors and gives plausible output
  Done 2026-12-07: `tests/testthat/test-species-smoke.R` (notes T34).

## Phase 5 — Calibration  [agent builds, you judge]
Targets are the `role == calibration_target` rows in the CSV.
Overlap: ROADMAP Phase 2 already fits M. nodosa to the Pegg plots (`runner/pegg_sites.R`, mixture
likelihood over simulated sites). Decide whether that stays the M. nodosa route or moves into this ABC code.
- [ ] [agent] Write `scripts/targets.R`: turns each species' targets into summary statistics with tolerances. *R. rubescens* and *R. psidioides* done 2026-12-07 (`docs/design_calibration_targets.md`, approved; notes T36); site runner `runner/survey_sites.R` done 2026-12-08 (notes T38; *R. rubescens* site pressures from its site table, spatial pipeline run 2026-12-08, notes T37); next: Morris screening, then ABC
  - *R. rubescens:* 12% dead at ~3.5 yr after arrival (n=669, 43 sites) and the spread across sites; Table 10 paired resurveys 2014→2016; mean crown transparency ~0.76 (Olney, including its stand's 53% dead, is held out as validation: notes T35)
  - *R. psidioides:* 57% dead at ~3.5 yr (n=297, 18 sites) and the spread across sites; by 2018, 23% of populations extinct and 61% reduced to suckers
  - *U. australis:* post-fire stem mortality by size class (Nightcap and Mt Jerusalem quadrats, 2019–20); reshoot infection 55% (n=39) and 85%; genet impact classes 2020–21 and 2024; no fruiting since 2018
  - *A. beckleri / D. humile:* Ryans Road 2016→2017 (13→44%, 36→73%); NSW populations with little mortality (Manea et al. 2019)
- [ ] [agent] Olney SF exclusion trial (Carnegie et al. 2016; *R. rubescens* only) as a damage-mode validation (notes T19, T20; `docs/design_olney_validation.md`, approved; hooks and `runner/olney_validation.R` built 2026-11-21, to run once the *R. rubescens* species file exists; first run at prior centres 2026-12-07, notes T35; decided 2026-12-07: held out entirely, not a calibration target, checked against the fitted model), set up like the Pegg one (layer V). Data extracted 2026-11-21: `data/validation/carnegie2016_olney_crown_transparency.csv` (Fig. 3, digitised) and `carnegie2016_site_mortality.csv` (Tables 2 and 4, both species); fungicide = rust gain switched off for treated trees, so canopy recovery under protection identifies `damage_recovery` (a rare look at canopy tissue turnover), and the response after protection stopped tests the gain and lag. Needs a per-plant or per-group treatment hook in the run, and a check whether the trial's sub-annual monitoring fits an annual step
- [ ] [both] Revisit `fire_exposure` priors (*R. rubescens* and *R. psidioides* both 0.5, set for now; notes T31) with fire rates by vegetation type from the fire-rust project's analyses (FESM etc.); same for the other rainforest species
- [ ] [agent] Rejection ABC with the `abc` package; draw from the priors; distance on the summary statistics. Morris screening done 2026-12-08 (notes T40, T41: rust-damage terms lead both species; fit set 10 parameters for *R. rubescens*, 11 for *R. psidioides*). Stage 1: 1,000 prior draws per species (`runner/prior_survey.R`, notes T42), run 2026-12-08 overnight; next: prior-predictive check (damage and delayed deaths together?), then rejection with regression adjustment on the fit set. Since then (notes T42-T61): prior draws missed the lagged death pulse; damage memory (T43) and damage debt (T49-T51) tried and removed; site tolerance stage 1 kept (T52-T53); debt reopened with site tolerance (T58); calibration in waves built (T59, `runner/abc_waves.R`, `docs/design_calibration_waves.md`), paused 2026-12-15 and abandoned. Wrap-up 2026-12-17 (T61): ABC on the existing wave draws with importance weights, plant-number statistics only (`runner/fit_mortality.R`). *R. rubescens*: zero site spread, fitted on cumulative loss by 2016 + Olney stand. *R. psidioides*: episodic sparing (`docs/design_episodic_sparing.md`, `runner/fit_sparing.R`). Range projections from the posteriors (`runner/range_posterior.R`): R. rubescens CR 97%; R. psidioides CR 97% (100 runs). Sparing sensitivity for R. psidioides done 2026-12-19 (notes T63): half-life 1.5 / 6 yr CR 89% / 93%; floor 0.3 no acceptable fit. Next: precautionary pulse scenario and post-die-off scenarios merged into one proposal (`docs/design_pulse_scenario.md`, drafted 2026-12-18, notes T62; awaiting decisions). Knowledge gaps: `docs/knowledge_gaps.md` (draft). 2026-12-19 (notes T64): next is a stripped-back average-decline model on the M. nodosa form (`docs/design_average_decline_model.md`, approved and built). 2026-12-20 (notes T65): fitted (stages A and B) and projected: CR 100% / 99-100% for both species, fire exposure no effect; misses R. psidioides site extinctions and the Olney stand. 2026-12-20 (notes T66): stage A adopted as the Rhodo- projection model (user); synthesis `docs/rhodo_average_decline.md`. Next: post-die-off scenarios (T62) on stage A; demographic sensitivity; fire exposure from FESM
- [ ] [agent] Benchmark (first pass 2026-12-08, notes T38: 83 s and 170 s per draw, spin-up ~95% of it; decided: full spin-ups in every draw, so the ABC runs as a script on a multi-core machine): runs per hour on the laptop → estimate the cost of a full ABC; if it is more than about an overnight run, write it as a script to run on a larger machine
- [ ] [you] Check the posterior predictive plots: does the fitted model reproduce the between-site variance as well as the mean?
- [ ] [agent] For every parameter, report how far the data narrowed it (posterior against prior width; prior-only parameters stay at their full range). Unnarrowed parameters are the candidates for measurement: they feed the Phase 6 fieldwork-priority item. The project's aim is to learn which parameters must be measured better to tell which species are most imperilled by myrtle rust (user, 2026-12-08)
- [x] Decide whether rejection ABC is enough or whether ABC-SMC is needed. Decided 2026-12-14 (user, notes T59): waves of history matching then one rejection ABC; no SMC

## Phase 6 — IUCN comparison and sensitivity  [both]
- [ ] [agent] Implement "committee mode": a constant exponential decline from the observed 3.5-yr mortality over 3 generations (capped at 100 yr). Check it reproduces NSW TSSC 96.3–98.8% for *R. rubescens*
- [ ] [agent] For each species, the distribution of IUCN categories under: (1) committee mode, (2) IBM with an A3 window, (3) IBM with an A4 window (fixed window anchored at rust arrival in 2010).
  The A3 window is new code: `runner/iucn_a4.R` assesses A4 only, and `collect_iucn_results()` skips non-A4 results.
- [ ] [agent] Global sensitivity analysis (e.g. Sobol or PRCC) on the posterior plus prior-only parameters.
  Overlaps ROADMAP Phase 3: Morris screening already exists (`runner/morris.R`), and Sobol is planned there for M. nodosa.
- [ ] [both] **When does a living plant count as never reproducing?** (notes T21, decision 5; not
  before the main results.) The mature count stays as in notes A4. The user judges it cleaner and
  more defensible to decide when a living plant will never reproduce than to count by one year's
  fruit success. Quantify per plant the probability of reaching a reproducing state (from its
  damage, rust pressure, resprout or sucker state and survival), and treat it as not mature only
  below a threshold. Example: *R. psidioides* ramets in a phase of repeated suckering after canopy
  death. Needs a design note, and an IUCN decision by the user before it changes any count.
- [ ] [you] Interpret the results: which unmeasured parameters most change the category? These set the fieldwork priorities.
  A parameter is a fieldwork priority when the data leave it open (Phase 5) **and** it moves the IUCN category (sensitivity above). Compare the lists across species: where species' rankings depend on different unmeasured parameters, those measurements decide which species is most imperilled.

## Phase 7 — Independent check  [fresh agent session]
- [ ] Start a new Claude Code session with no history. Prompt: *"Check every value in species/*.yaml against data/rust_species_params.csv and the cited source. Report mismatches, unsourced values and priors without a reason. Do not edit anything."*
- [ ] [you] Resolve the findings; update `docs/methodological_notes.md`

## Phase 8 — Return to *M. nodosa* on the shared tools  [agent builds, you judge]

Decided 2026-12-21 (user): continue *M. nodosa* on this branch, not in the earlier browser and
GitHub workflow, so that every species shares one model, one file format and one nomenclature.
This phase takes over the open items of `ROADMAP.md` (the original *M. nodosa* plan, kept for its
history). The general model already holds *M. nodosa* as a special case: `rust_hazard_mode`
instant with `rust_lag_mode` none is the *M. nodosa* model, and the Rhodo- stage A model is the
same with the lag on (notes T66, T68).

**8a. One format** (no change to *M. nodosa* behaviour: the regression harness must stay exact)
- [x] [agent] Audit *M. nodosa*-only code paths against the shared ones and list them, with a
  proposal for each. Done 2026-12-21: `docs/m_nodosa_audit.md` (notes T69). Proposals P1-P9 await the
  user's decision. Scope as first listed: `runner/pegg_sites.R` and `runner/pegg_validation.R` (Pegg fitting) against the
  survey fit framework (`runner/fit_simple.R`, `runner/abc_waves.R`); `talk/make_talk_figures.R`
  against `runner/range_ensemble.R`; any constant still in `params.R` that is not in
  `species/m_nodosa.yaml` or `config/`. Note every name that differs between species for the same thing
- [x] [agent] Design note written 2026-12-22: `docs/design_shared_fit.md` (one fit runner, one
  range runner, the Pegg simulator; notes T70), and *M. nodosa* priors in `docs/m_nodosa_priors.md`
  (audit P4). Approved 2026-12-22 with the stages changed (notes T71); priors written into
  `data/m_nodosa_params.csv`
- [x] [agent] Make the fit runners take a species' statistics from its validation file
  (`species/<sp>_validation.yaml`) in place of the Rhodo-specific lists in `runner/simple_model.R`, so
  one fit runner serves all species. Done 2026-12-22 (notes T72): `runner/fit_species.R`, fit block
- [ ] [agent] Rename the "simple" runners to say what they are (e.g. the fit and the range runs of
  a species' file and posterior), keeping the old names as thin wrappers until the docs are updated.
  Fit runner done (T72: `runner/fit_simple.R` wraps `runner/fit_species.R`); range runner in step 4

**8b. Fitting** (ROADMAP Phase 2)
- [x] [agent] Refit *M. nodosa* to the seven Pegg plots with the shared ABC (cached spin-up,
  rejection ABC, local-linear adjustment, fresh-stand checks), in place of the grid search. Fitted:
  resprout rust mortality (`rust_dose_response$resprout$max_effect`) alone. Stage A: Yarringully
  (base model); stage B: the seven plots' mean, with the share of zero-death plots as a check; and
  the exact-plots sensitivity (notes T71). Done 2026-12-22 (notes T74)
- [ ] [both] **The exposure lag for *M. nodosa*.** The Pegg plots, observed 10-12 yr after rust
  arrived, cannot test it: a Rhodo-like lag is nearly saturated by then (audit P5). Proposed: lag off
  for *M. nodosa*, as now, with a projection sensitivity run at the Rhodo- lag values. Sensitivity
  run (notes T75): E50 1.6 and 5.4 yr leave the median decline at 48% (CR 5.8% and 4.5% vs 6.1%);
  for the user to confirm lag off
- [ ] [both] **The adult rust hazard sets the *M. nodosa* category** (notes T75). The projected
  decline comes from `rust_dose_response` `age_floor` (0.025, adult) and `age_peak` (0.3), T6
  proposals never fitted; the fitted resprout term barely moves it. Drawn on their priors: EN 54%,
  CR 25%. User to decide how to treat them (e.g. drawn on priors in the projections, fitted with
  `max_effect`, or set from other evidence)
- [x] [both] Between-site variation (ROADMAP item). Decided 2026-12-22 (user, notes T71): no
  persistent site effect and no other explicit form, as for the Rhodo- species; the data cannot
  tell the hypotheses apart. The stage B check on zero-death plots is reported as a finding
- [ ] [agent] Compare the stage A and B projections with the range-wide plot data (HAVPlot), as for
  the Rhodo- species; numbers stay in `internal/`. **Left to the user (2026-12-23, notes T75):** the
  plot data are in `private/`, which the agent does not read
- [ ] [you] Per-tree data from G. Pegg (requested Nov 2026): **delayed and may not arrive (user
  2026-12-21). Plan without them.** The fit, the projections and the write-up use the plot-level
  table already in hand. The write-up names the per-tree data as a gap: what they would resolve
  (where the site effect acts, flowering by year) and how much the result could move. If they do
  arrive, refit as an update, not a prerequisite
- [ ] [agent] Flowering target (ROADMAP): share of surviving resprouters flowering by year after
  fire, against the pre-rust ~0.7; check the flowering and fruit settings use the same names and
  meaning as the Rhodo- species (`rust_flower_dose_response`, `rust_recruit_dose_response`)

**8c. Projections and scenarios** (ROADMAP Phase 1)
- [x] [agent] Range ensemble with the new site table and the shared fire tables (ROADMAP
  `results/range_v2/`), through `runner/range_ensemble.R` with draws from the new posterior. Done
  2026-12-23 with `runner/range_species.R` (notes T75): stages A, B, Bx about 66% VU, 27% EN,
  3-6% CR, median decline 48%
- [x] [agent] Fire, fire exposure and demography sensitivity as for the Rhodo- species (notes T65, T67).
  Done 2026-12-23 (notes T75): fire exposure 0.5 gives VU 75%, CR 2%; demography drawn gives EN 36%,
  CR 8%; median decline 48% in both
- [ ] [both] Planned-burn scenarios (second fire process; ROADMAP 1a, notes D5). Shared with the
  Rhodo- species, which also need fire exposure from FESM: design once for all species
- [ ] [agent] Optional: the spread among SDM ensemble members carried into the runs (ROADMAP 1b)
- [ ] [you] Resistance (ROADMAP 1c): parked until the screening is published. Code uses
  placeholders from the species file only (rule 1)

**8d. Sensitivity and write-up** (ROADMAP Phases 3-4; overlaps Phase 6)
- [ ] [agent] Morris screen, then Sobol on the top parameters, on the A4 outputs; the ranked list
  of what to measure. Use one set-up for all species (Phase 6)
- [ ] [agent] A synthesis note like `docs/rhodo_average_decline.md`: the model, the fit, the
  projections, what the data leave open, and the research each gap needs
- [ ] [both] Final ensemble, robustness checks (flowering-only count, with and without
  resistance, no-rust counterfactual, averaging window) and the methods write-up

---

## Decisions log
| Date | Decision | Why |
|---|---|---|
| 2026-11-19 | Test command (CLAUDE.md rule 3) is `cd plant_ibm && /opt/R/4.3.1/bin/Rscript tests/testthat.R` | The old command ran the empty root `tests/` with the system R 3.4.4, which cannot load `sf` |

## Known data issues (from the literature review)
- *R. psidioides*: NSW TSSC 99% projection can't be reproduced from its stated rate; the same report also says ~10% decline in <5 yr, which conflicts with 57% mortality
- *R. rubescens*: 3 generations at 40 yr = 120 yr, above the IUCN 100-yr cap
- *D. humile* 2016 mortality: 36% (Pegg et al. 2017 PLoS ONE) vs 53.85% (PBCRC report Table 12)
- *D. humile*: the NE Qld form is rated relatively tolerant; confirm which form is being modelled
- *U. australis*: generation length unknown (committee: Criterion A Data Deficient); stems live >1,500 yr and reproduction is clonal only, so a generation is hard to define. The model's T_g needs a clonal definition, and 3 generations will exceed the 100-yr cap
- *U. australis*: most current numbers are R. Kooyman *in litt.* as cited by the NSW TSSC (2025); the SoS report cards and Kooyman 2021/2024 reports are not public. Request them
- *U. australis*: 2024 count of 3,286 ramets is from monitoring plots, not a census, so it cannot be set against the ~10,000 pre-2018 estimate as a decline
- Manea et al. 2019: a single October survey in drought with no active infection; treat as weak evidence
