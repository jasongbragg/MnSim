# Design note: calibration in waves (successive rejection ABC in a shrinking region)

Status: **approved and built 2026-12-14** (notes T59; defaults as section 5). Requested by the user: "plan a wave 2... iterate towards
the best space with successive ABCs... in general, I dislike SMC... it is potentially the perfect
method, but in application, I have always found it incredibly clunky".

## 1. Why waves

The T58 check (300 prior draws per species) suggests a region that fits all statistics together
exists, but is small (roughly 1-2% of the prior volume for *R. rubescens*, from the interim T58 draws).
Plain rejection from the prior would spend almost every simulation where we already know the fit is
poor. 100,000 prior draws would take about 100 days on 7 cores for *R. rubescens* alone.

The plan is **history matching followed by one rejection ABC**. Each wave discards the part of the
prior that clearly cannot match the data, and samples the remainder uniformly. Unlike SMC there are
no particle weights, no perturbation kernels and no tolerance schedule. Each wave is an ordinary
rejection-style run that can be inspected on its own, and the region it keeps is written down.

## 2. One wave

Inputs: all simulated draws so far (parameters on the unit scale of the prior, statistics), and the
current kept region (the "not ruled out yet" region; the full prior for wave 1).

1. **Emulate.** For each fitted statistic j, fit a GAM (`mgcv`, installed) of the statistic on the
   10 parameters. Proportions are modelled on the logit scale (clamped at 0.005 and 0.995). Terms:
   an additive smooth per parameter plus tensor smooths for the pairs that matter most (tolerance x
   site sd, tolerance x reserve, gain max x recovery). The GAM gives a prediction mu_j and its
   standard error se_j; its residual sd sigma_j measures the model's own stochasticity (sites,
   seeds) plus what the GAM misses.
2. **Implausibility.** For a parameter set x:

       I_j(x) = |mu_j(x) - z_j| / sqrt(se_j(x)^2 + sigma_j^2 + tau_j^2)

   z_j is the observed statistic (same scale). tau_j is the observation uncertainty: the field
   sampling sd of the statistic (binomial over the surveyed sites or trees, by the delta method on
   the logit scale) plus a model discrepancy term (proposed: 0.1 on the logit scale; section 5).
3. **Cut.** Keep x if the largest I_j is at most 3 (Pukelsheim's 3-sigma rule, standard in history
   matching). In wave 2 only, use the second-largest I_j, so that one poorly emulated statistic
   cannot remove good space early.
   **From wave 3 (user, 2026-12-14): a joint score.** The statistics' model noise is strongly
   correlated (T59), so the one-at-a-time cut kept most of the prior. Keep x if
   e' V^-1 e <= the chi-squared 99.5% quantile (degrees of freedom = number of statistics), with
   e = mu(x) - z and V = D C D + diag(se(x)^2 + tau^2): C the correlation of the emulators'
   residuals, D = diag(sigma).
4. **Sample.** Draw 200,000 candidates uniformly from the original prior (cheap: emulator calls
   only), keep those that pass every cut so far, and simulate a random subset of N of them (N =
   1,000 proposed). Kept candidates are uniform on the kept region, because the prior is uniform.
5. **Record.** Save the GAMs, the cut-offs, the candidate seed and the kept share of the prior, so
   the region can be rebuilt exactly.

## 3. When to stop, and the final ABC

Stop the waves when the kept region shrinks by less than about 20% from one wave to the next, or
when se_j is small against sigma_j for every statistic. At that point the model's own randomness,
not lack of samples, limits what the data can say.

**Final ABC.** Simulate M draws (5,000 proposed) uniformly in the final kept region, then rejection
ABC with local-linear regression adjustment (`abc` package, installed) on the fitted statistics,
scaled by their sd, accepting about 2-5%.

**Why this is valid.** The prior is uniform, so the prior restricted to the kept region is the same
prior up to a constant. If the region contains (almost) all of the posterior, the final rejection
gives the same posterior as rejection from the full prior, at a fraction of the cost. The cut-offs
are conservative for that reason. Checks:
- accepted draws should not crowd the boundary of the kept region (if they do, the cut was too
  tight: loosen it and re-run the final step);
- coverage on pseudo-data: take 20-50 simulated draws as if observed, run the same ABC, and check
  that the 80% and 95% credible intervals contain the true values at about those rates;
- posterior predictive check on all statistics, including the unfitted checks.

## 4. What is fitted

As T58, per species, the same procedure for both:
- *R. rubescens*: S1 (mean dead, share of sites with no deaths, share at 20% or more), S2 (2014-16
  deaths among survivors), S3 mean transparency, Olney stand mortality, untreated and treated arms
  (8 statistics).
- *R. psidioides*: P1 (three statistics), P3 mean transparency, P2 share extinct by 2018
  (5 statistics).
- Not fitted, reported as checks: *R. psidioides* suckers share, share of living trees above 90%
  transparency (T57), fruit; *R. rubescens* S2 on matched sites; the range-wide occupancy data
  (corroboration only, T58; handled outside this repo).

The priors are unchanged. Nothing here tunes a parameter by hand (CLAUDE.md rule 4): every wave is
a script with a seed, and every kept region is saved.

## 5. Choices for the user

| Choice | Proposed | Effect |
|---|---|---|
| Cut-off | 3 (second-largest I in wave 2, largest after) | Lower cuts faster but risks losing posterior mass |
| Model discrepancy tau | 0.1 on the logit scale (about +-2.5 percentage points near 0.5) | Larger keeps more space; it stands for what the model cannot represent |
| Wave size N | 1,000 | Smaller waves are quicker but emulate worse |
| Final size M | 5,000 | Sets how many accepted draws the posterior rests on |

## 6. Cost

At the T58 rate (about 90 core-seconds per *R. rubescens* draw, about 2.5 times that for *R.
psidioides*), on 7 cores:

| | Wave of 1,000 | Final 5,000 |
|---|---|---|
| *R. rubescens* | about 3.5 h | about 18 h |
| *R. psidioides* | about 9 h | about 45 h |

Two or three waves plus the final step come to about one day for *R. rubescens* and two to three
days for *R. psidioides* here. The scripts take a cores setting, so the final step can move to a
bigger machine after a benchmark there.

## 7. Implementation

- `runner/prior_survey.R`: `run_prior_survey()` gains an optional `units` matrix (draws on the
  unit scale, one row per draw) in place of `prior_unit_draw()`, a draw-number offset and a seed
  step, so that waves do not reuse seeds, and `run_fn` for the simulator. Without them, behaviour
  and results are unchanged (tested).
- `runner/fit_survey.R` (new): the fit set, the observed statistics and field sd, and the
  simulator (survey plus, for *R. rubescens*, the Olney trial).
- `runner/abc_waves.R` (new): `wave_emulate()`, `wave_implausibility()`, `wave_sample()`,
  `wave_final_abc()`, `wave_coverage()`; a script: `--init <table>` (wave 1), `--wave k --n 1000
  --cores 7` (`--dry` to cut and sample only), `--final 5000`, `--abc`.
  Output in `results/abc_waves/<slug>/wave<k>/`: the draws, the GAMs, the cut-offs, the kept share.
- Wave 1 is the T58 check (`results/focused_t58/`), re-used as it is.
- Tests (small): the implausibility formula on a toy; the region rebuilt from a saved wave gives the
  same kept candidates; `units` reproduces the default draws when given them; a toy model where the
  waves recover a known parameter.
- Notes entry per wave: kept share, best draws, and the emulators' fit (R^2 per statistic).
