# MnSim: methodological notes

A running record of the assumptions, decisions and known limitations behind
the *Melaleuca nodosa* IUCN assessment. The seed of the eventual methods
section. Add to it whenever an assumption is made or changed; give each entry
an ID so code comments and discussions can point at it, and note the date.

Status tags: **[decided]** a deliberate choice; **[assumption]** taken as true,
not tested; **[calibrated]** set from data; **[open]** known issue or gap.
Work still to do is tracked in `ROADMAP.md`.

---

## A. Assessment framing

**A1. IUCN criterion A4** [decided, Oct 2026]
Myrtle rust arrived in 2010 and the decline is ongoing, so the reduction spans
past and future. A2 (past only) would miss the projected decline; A3 (future
only, from the present) would miss the decline already under way.

**A2. One fixed window per run** [decided, Oct 2026]
Reference = mean number of mature individuals over the 11 years ending 2009
(the year before rust arrival). Comparison = mean over the 11 years ending
2009 + L, where L = max(10, 3 x T_g) rounded to whole years. Decline =
100 x (reference - comparison) / reference.
Not the worst window: searching all windows for the maximum decline picks
whichever window happens to end just after a fire, biasing declines upward
(by 7-10 points in a 40-run comparison, Oct 2026).
Details: the comparison end is capped at 100 years after the present (2026);
years after extinction count as zero; 11-year means smooth fire-driven
fluctuations.

**A3. Generation time from each run's own dynamics** [decided]
T_g = mean age of mothers of offspring born 1810-1910 (before rust),
excluding offspring of founding plants (whose ages are arbitrary) and of
mothers still alive at the end of the window. Each run's window length L
uses its own T_g, so parameter changes that alter generation time change
the window consistently. With the current calibration T_g is about 23-24 yr,
so L is about 70 yr.

**A4. Mature individuals** [decided, Oct 2026]
Counted as plants alive and of reproductive age (age >= age at first
flowering), including plants not flowering in a given year because they are
resprouting after fire or suppressed by rust. Basis: IUCN Guidelines v16 s4.3,
mature individuals are those *capable of* reproduction; temporarily
suppressed plants remain capable.
The stricter flowering-only count (`N_flowering`) is kept and assessed over
the same window in every run (`pct_decline_flowering`), for comparison.
Field illustration: at Yarringully in Jan 2022, 4 of 26 surviving trees were
flowering (Pegg et al. 2025); a flowering count would read that as an 85%
loss of mature individuals among survivors.

**A5. Reporting the ensemble** [decided, Oct 2026]
The main result is the distribution of runs across IUCN categories (LC/NT,
VU, EN, CR), not a single value. The median and quantiles of decline are
reported as the central tendency and spread.

**A6. Rust arrival** [assumption]
Rust is present from 2010 in every grid cell (first Australian detection,
NSW Central Coast, 2010). No spatial spread lag is modelled; the
distribution model governs how hard rust hits, not when it arrived.

## B. Range-wide ensemble

**B1. What a run is** [decided]
One run = one grid cell (0.1 degree) x one simulation seed (fire timing,
annual rust years, demographic chance) x one set of values for the uncertain
parameters. Each run has its own random-number stream, so adding runs never
changes earlier ones (`runner/range_ensemble.R`, which replaced
`spatial/03_range_wide_iucn.R` in Nov 2026; same cells, seeds and draws as
the October talk ensemble).

**B2. Cells drawn in proportion to abundance** [assumption]
Cells are drawn with probability proportional to `weight_n_raw`, the number of
occurrence records in the cell. Records reflect survey effort as well as
abundance. The record-density alternative (`weight_kde`) was recommended in
`02` but is not yet used. [open] Choose and justify one; ideally replace both
with an independent abundance estimate.

**B3. Parameter uncertainty** [decided, Nov 2026]
Currently one parameter is drawn per run: the extra rust mortality of
resprouting plants (`max_effect`), uniform on 0.32-0.78, the range whose Pegg
scenario medians lie in the 95% interval of the observation (V4). To be
replaced by fitted parameter sets (ROADMAP Phase 2).

**B4. Cells without inputs** [decided, Nov 2026]
Until Nov 2026, 16 cells (1.7% of abundance weight; 14 NSW, 2 Qld, all
coastal, up to 19 records each) had no SDM value: the SDM was read at the
cell centre, which fell at sea. The SDM is now averaged over the raster
cells inside each 0.1-degree cell, ignoring sea (`extract_sdm_cells()`,
`spatial/rust_pressure.R`), which gives every coastal cell a value from its
land. Cells still lacking inputs would be dropped and reported, not lost.

## C. Myrtle rust

**C1. Disease triangle** [assumption]
Each plant's effective susceptibility in a year = (1 - resistance score) x
microsite susceptibility x the year's pathogen pressure. Resistance is
genetic and inherited; microsite susceptibility is fixed at birth
(Beta(20, 5), the same distribution in every cell); pathogen pressure is one
draw per year shared by all plants in the cell (Beta, see C2).

**C2. Rust pressure anchored at one site** [calibrated + assumption, Nov 2026]
The absolute level of rust pressure is set at Yarringully NR, where field
incidence gives a mean annual pressure of 0.70 (`RUST_ANCHOR` in `params.R`,
the only place this value is set).
Each cell's mean pressure = 0.70 x (SDM in the cell / SDM in the anchor
cell), capped at 0.95; the annual draw is Beta(mean x 20, (1 - mean) x 20).
Two assumptions: (i) pressure is proportional to climatic suitability
(straight line through zero); (ii) Yarringully's field incidence sets the
level for the whole range.
Implementation: the anchor cell is the occupied cell nearest Yarringully
(cell 3623, 153.25 E, 29.15 S; the reserve's point location falls in an
unoccupied cell). (Since T18 this cell is fixed in `config/landscape.yaml`,
as `cell_lon`/`cell_lat`, for all species; its master-grid id is 100933.) Its SDM value is read from the raster every time, with the
same extraction as every other cell (mean over the cell's land since Nov
2026, B4), so it always gets exactly 0.70 whatever
SDM is supplied. A new SDM therefore changes only the relative pattern;
the level, and the Pegg calibration (V4), carry over
(`spatial/rust_pressure.R`, `spatial/02c_update_rust_pressure.R`).
Guards: a warning if the anchor cell's SDM differs from its surrounding
+/-0.15 degree by more than 10%; a count of cells at the 0.95 cap. With the
current SDM no cell exceeds the anchor (anchor SDM 0.993).
[open] Confirm and cite the field-incidence source for 0.70.

**C3. Year-to-year variability of rust pressure** [assumption, open; being fitted, V6]
The Beta concentration (alpha + beta = 20) sets how much rust pressure varies
between years. No data constrain it yet; it affects the spread among runs
(e.g. Pegg-scenario spread is wider at 20 than at 48). Candidate for fitting
(Phase 2), e.g. against year-to-year incidence at Yarringully.

**C4. No rust gradient along the coast: current SDM kept** [decided, Nov 2026]
Suitability is about 1 in almost every coastal cell, so rust pressure is
about 0.70 throughout the core range and falls only towards the arid
interior. Numbers (Nov 2026): 313 of 375 cells have suitability >= 0.9;
none exceeds the anchor cell (0.993); median pressure 0.70 in every latitude
band from 24 to 38 S. In the range ensemble, fire frequency, not rust,
explains nearly all differences between coastal cells.
Decision: keep the current SDM as the rust layer. It captures what the data
support -- a sharp decline in rust with aridity -- and treating the coast
as uniform reflects that intensity along the coast is not resolved by the
data (year-to-year variation, C3, is large).
Why the SDM saturates (`mrsdm/code/evaluate_sdm.R`, Nov 2026): pseudo-
absences are drawn 250-500 km from records, so the model contrasts the humid
coast with the dry interior; GBM and RF responses are flat across coastal
climate (e.g. max summer temperature below ~31 C, rainfall 1000-3000 mm).
Coastal climate does vary (annual mean 17-21 C, Spearman rho with latitude
0.95) but the occurrence model has no reason to pass that on. Other
diagnostics: continuous Boyce index 0.93 (P/E > 1 only above suitability
~0.83); random-CV TSS 0.95-0.99 is inflated by the distant pseudo-absences;
spatial-block CV TSS 0.47-0.60 (AUC 0.74-0.98), from only 2 of 4 folds
because the others lacked presences or absences; clamping at 3 of 358
M. nodosa cells (current), 1 (future). GLM response curves show near-
separation (step and U shapes), an SDM-level caveat, not one that affects
MnSim given the saturation.
Bias probe (`mrsdm/code/probe_sdm_bias.R`, Nov 2026): refitting with
background drawn at random within the study area (as in KarinaGuo/MQ_SDM)
does give a coastal pattern (suitability 0.64-0.92, 10th-90th percentile),
but across the 313 coastal cells it follows survey effort, not climate:
Spearman rho with log distance to the nearest city -0.40, with local rust
record density 0.55, with annual mean temperature 0.16, with latitude 0.07.
In a joint regression on coastal cells, distance to city explains R2 0.16
and temperature 0.03 (coefficients -0.30 and 0.14, standardised). So the
gradient a presence-background model produces here is largely where people
look; it is not used.
[assumption] Rust pressure is uniform along the coast at the anchor level.
[open] If incidence data across several coastal sites become available,
test this directly; a target-group background (TG_FILE in the probe) would
be a stronger effort control. A coastal gradient could also enter Phase 3
as an uncertain term (strength drawn per run, including zero) to see whether
it would matter for the listing.

**C5. Rust effects in the model** [assumption]
Rust raises death risk, most for seedlings and young plants (declining with
age), with an extra component for resprouting plants (`max_effect`, C/V4);
it lengthens the time to recover from resprouting. Effects on flowering and
seed set are implemented but switched off (no data).
Resprout delay (Nov 2026): the extra years a burnt plant spends resprouting
(Poisson mean) = 1.79 x (1 - resistance) x microsite x the site's MEAN annual
pressure, i.e. through the disease triangle, using the site mean rather than
the fire year's draw because the delay spans several years. 1.79 = 1/(0.8 x
0.70) keeps the previous mean of one extra year for a fully susceptible plant
at the anchor site; the delay now also varies between plants (microsite) and
between cells (rust pressure). [assumption] Magnitude not constrained by data.

## D. Fire

**D1. Fire records and processing** [decided, Nov 2026]
Two state records, put on one footing (`spatial/fire/`, developed in a
sandpit and moved into MnSim in Nov 2026):
- *NSW*: NPWS Fire History (agency fire perimeters, labelled wildfire or
  prescribed burn; year = first year of the season label, so 2019-20 counts
  as 2019). Used 1987-2024 (1970-2024 kept as a sensitivity check).
- *Queensland*: QRSC fire scars (Landsat/Sentinel-2 burnt-area mapping,
  annual composites, fire type not recorded), downloaded from the Qld
  government ArcGIS service for the M. nodosa area; and the QPWS fire
  history (planned burns and wildfires on QPWS and state land), used to
  separate planned burns. Used 2014-2024 (D4).
Each cell's burnt fraction in a year = area of the union of that year's
burnt polygons (overlapping fires not double counted) / the area of the
cell's land within its own state, in Australian Albers (EPSG:3577). A cell
belongs to the state containing its centre (coastal cells: nearest state).
A cell-year is a *fire year* when >= 10% of the cell's land burns.
Changes from the pre-Nov-2026 `02`: union instead of summing a year's
polygons; land base instead of the whole 0.1-degree cell (sea included);
records start 1987 instead of 1970. With the old conventions the new code
reproduced `02`'s NSW table exactly (fire-year counts 255/256 cells
identical; burnt fractions within 0.03).
Outputs: `spatial/data/fire/cell_years_<state>_<type>.csv` (state nsw/qld;
type wild/planned/all), built by `spatial/fire/02_fire_cell_years.R`. Since T13 the tables are
shared by all species; see T14 for an error in the NSW tables.

**D2. Fire frequency** [calibrated, Nov 2026]
Annual probability of a fire year per cell = posterior mean
(alpha + k) / (beta + T) for k fire years in T years observed, under a
Gamma(alpha, beta) prior on the cell's rate (Gamma-Poisson), clamped to
[0.005, 0.5]. T is the cell's own record length (38 yr NSW, 11 yr Qld).
The prior is fitted by maximum likelihood across all cells (empirical
Bayes: k is negative binomial given alpha, beta and T). This replaces
`02`'s method of moments on k/T over cells with k > 0, which ignored the
cells without fire and treated chance variation in short records as real
differences between cells.
One prior is shared by both states: fitted separately they are almost the
same (wildfire: NSW Gamma(0.68, 16.3), Qld Gamma(0.74, 19.8); likelihood-
ratio test p = 0.85). Shared prior Gamma(0.69, 16.7): mean 24 yr between
fire years, worth about 17 years of observation, so the 11-yr Qld records
lean on it (k = 0, 1, 2 in 2014-2024 -> about 40, 16, 10 yr between fires).
Burnt fraction per fire: mean and sd over the cell's fire years
(`fire_p_fimp`, `sd_frac_burned`; cells without a fire year get the median
mean burnt fraction of cells with one; sd from cells with >= 2 fire years,
else the range-wide value in `params.R`).
Fire occurrence in a run: a random draw each year with that probability.
Values (wildfire, Nov 2026): NSW 4.2 and Qld 3.7 fire years per 100
cell-years; median interval 32 yr (NSW), 40 yr (Qld); median burnt fraction
in a fire year 0.27 (NSW), 0.19 (Qld).
[assumption] Fire years are a Poisson process with a constant rate per cell
(no trend, no dependence on time since fire); 10% threshold.

**D3. Fire extent and severity** [decided + assumption, Nov 2026]
Scale: a simulated population is a stand or a few stands (~10,000 plants),
far smaller than the 0.1-degree cell (~10,000 ha) that the fire history
describes, and smaller than most fires counted (>= 10% of the cell).
Each fire in the cell has its own size f (burnt fraction of the cell),
drawn from a Beta with the cell's mean burnt fraction and between-fire sd
(`sd_frac_burned`; cells with fewer than two fire years use the range-wide
median, 0.146 in `params.R`: 105 cells with >= 2 wildfire years, NSW + Qld,
Nov 2026; previously 0.125 from the old NSW table). Then:
- *Extent*: the fire reaches the stand with probability f; if it does, each
  plant burns with probability 0.9 (`fire_stand_cover`, fixed: unburnt
  patches within the stand). Most fires miss; those that arrive burn most of
  the stand.
- *Intensity*: linked linearly to that fire's size. Burnt plants die with an
  age-dependent probability: seedlings almost always, older plants at a
  ceiling of 0.30 x f. Big fires are therefore both likelier to reach the
  stand and more lethal (extent and intensity correlated between fires,
  through one parameter).
- Survivors resprout: they do not flower, and are exposed to the extra rust
  mortality of resprouting plants, for a fixed 2 years from fire alone, plus
  a rust-dependent Poisson delay (decided Nov 2026; previously Poisson with
  mean 3, at least 1 year; `resprout_delay_dist = "poisson"` restores it).
  [assumption] Two years is a judgement, not a measured value; because it
  sets how long resprouters are exposed to rust mortality, it is fixed
  before the Phase 2 mortality fit (V6).
Over many fires the mean share of plants burnt equals the cell's mean burnt
fraction, as before; the change is that it comes as occasional whole-stand
fires rather than a scattered quarter of the stand every time, and that a
fire's lethality no longer depends on the cell's long-run average.
The Pegg scenario is the limiting case: f = 1, full cover, ceiling 0.30
(unchanged, so the V4 calibration stands; Pegg median 0.474 after the change).
The previous behaviour (every fire reaches the population; per-plant
probability and ceiling both set by the cell mean) remains available as
`fire_extent_mode = "plant"`.
Effect (60 paired range-wide runs, same cells/seeds/draws, Nov 2026): fires
reaching the stand fell from ~22 to ~5 per run (1600-2210); median decline
48.3% vs 52.7% (paired difference median -2 points), but the spread widened
(sd 12.5 vs 7.3 points; 95th percentile 78% vs 66%), giving VU 60% / EN 35% /
CR 5% vs VU 38% / EN 62% / CR 0%. Whether a large fire reaches the stand
during the rust period now drives much of the between-run variation. With
the median near the 50% EN threshold, category shares are sensitive to small
shifts; read them with that in mind.
[assumption] Linear size-intensity link; fixed within-stand cover 0.9; fire
sizes at a point follow the cell's distribution of burnt fractions.
[open] Severity data (e.g. NSW fire extent and severity mapping) could
replace the linear link; the ceiling 0.30 is not directly calibrated
(the share of trees killed outright at Yarringully is not reported).

**D4. Queensland fire record: edited years only** [decided, Nov 2026]
Only 2014-2024 of the Qld fire scars are used. Evidence (border check,
`spatial/fire/03_fire_checks.R`): over 1987-2024, Qld cells within 1 degree
of the border had 4.96 times the NSW fire-year rate (95% CI 3.43-7.41).
Year by year, 27-44% of Qld cells had a fire year in every year 1987-2013,
dropping to 0-8% from 2014 (NSW level). 31 of 119 Qld cells were marked burnt
in all 26 years 1987-2012 (and 94% of them in 2013) at burnt fractions just
above the threshold (typically 0.11-0.25), yet have fewer fire years after
2014 than other cells: repeated misclassification of the same patches in the
automated mapping (QRSC: automated before ~2013, ~80% detection and up to 30%
false scars; edited since; Sentinel-2 from 2017). 2013 still behaves like
the automated years (starting there raises the Qld rate by ~60%; test of a
shared prior p = 2.5e-5).
With 2014-2024 the records agree at the border: Qld/NSW rate 0.96
(0.52-1.72) over 2013-2024, 0.55 (0.25-1.12) in the main scenario (NSW
1987-2024). Over the common period 2014-2024 alone the ratio is 0.33
(0.14-0.76), driven by 2019 (43% of NSW border cells burnt vs 4% in Qld);
without 2019 the rates are similar (NSW ~0.03, Qld 0.021 per cell-year).
Read as one real fire season (2019-20) on the NSW side, and a reason to keep
NSW's longer record rather than cut both states to 2014-2024.
[assumption] Fire regimes are stable enough that 11 recent years describe
Qld cells (with the shared prior, D2). [open] A longer, consistent Qld record
(e.g. reprocessed Landsat burnt area) would help.

**D5. Wildfire as the default; planned burns kept separately** [decided, Nov 2026]
The default fire regime is wildfire only: NSW wildfires; Qld fire scars
minus QPWS planned burns. Planned burns matter (they are 56% of Qld fire
years at M. nodosa cells in 2014-2024, 14% in NSW over 1987-2024), but their
records are less consistent: separate agency programmes; QPWS planned burns
are mapped burn boundaries (which can include unburnt patches) and cover
QPWS and state land only, so Qld "wildfire" still contains planned and
agricultural burning elsewhere (the scars do not record fire type). The
planned share in Qld is therefore a lower bound.
All three regimes are written to `mn_site_params.csv` for every cell:
wildfire under the standard names (`fire_prob_annual`, `fire_p_fimp`,
`sd_frac_burned`, ...), all fire and planned burns with suffixes `_all` and
`_planned`. Runs choose with `fire_regime` ("wild" default, "all") and can
scale the fire probability with `fire_scale` (e.g. 0.5 = suppression
halving fire frequency) (`build_site_params()`, `run_range_ensemble()`).
Scenario ensembles reuse the default's cells, seeds and parameter draws, so
runs pair up.
Planned-burn estimates: one prior per state (agency practice differs: test
of a shared prior p < 0.001) and no rate floor (most cells are never burnt
by an agency; NSW Gamma(0.07, 10.6), Qld Gamma(0.14, 4.9)). Planned burns
burn smaller fractions than wildfire in NSW (median 0.19 vs 0.27); similar
in Qld (0.19). Wildfire + planned rates slightly exceed the all-fire rate
(both clear the threshold in some cell-years), so "all" is estimated
directly rather than summed.
NSW record types (NPWS polygons 1970-2024 within the bounding box of the NSW
cells): 18,471 wildfire, 12,084 prescribed burn, none unlabelled.
[open] Management scenarios with planned burning as its own process (e.g.
burning a target site every 8 or 15 years on top of wildfire) need a second
fire process in the model, with its own extent and possibly a lower
severity; not yet implemented (ROADMAP).

## E. Demography and genetics (current values, `params.R`)

**E1.** Background mortality is a constant annual hazard (Weibull k = 1,
scale 60 yr), plus a senescence term rising with age and a juvenile
mortality term that increases with canopy density. [assumption]
The Weibull hazard is converted to an annual probability by integrating it
over the plant's year of age: p = 1 - exp(-(H(a) - H(a - 1))),
H(x) = (x / scale)^k (Nov 2026; previously the hazard itself was used as the
probability, a small overestimate: 0.0167 vs 0.0165 per year at scale 60).
**E2.** Recruitment: Beverton-Holt seedling production from flowering plants
(R_max 1000, K_half 4000), parents sampled from flowering plants; selfing rate
0.10; mean age at first flowering 5 yr. [assumption]
Recruits enter at age 0 after the year's mortality step and first face
mortality at age 1, so there is no explicit first-year seedling mortality:
recruitment numbers are interpreted as seedlings that survive their first
year (Nov 2026, decided; adding age-0 mortality would require recalibrating
R_max and K_half, for which there are no data either).
**E2b.** Bookkeeping (Nov 2026): every plant's birth_year is a calendar year
(age = year - birth_year at year end); founding plants carry founder = TRUE
and are excluded as mothers from the generation-time estimate (A3). The
census counts all deaths, with fire deaths also given separately
(deaths_fire); previously fire deaths were missing from the yearly total.
Dead plants are archived during a run for speed and restored at the end;
this changes no result (verified identical, Nov 2026).
**E3.** Resistance: Mendelian inheritance; currently one locus
(`resist_locus_effect = 1`, `resist_dominance = 1`) at starting frequency 0
(fully susceptible) everywhere. [open, data pending]
Status (Nov 2026): range-wide seedling screening for resistance is under
way (unpublished); resistance appears rare and spatially clustered, and a
single-locus model is consistent with the work so far. Site samples are
small, so most site-level estimates will be imprecise (often zero).
Implications: the single-locus
assumption is reasonable; setting resistance to 0 is a close
approximation for most of the range, so including the data is expected to
change results modestly. Planned use (ROADMAP 1c): site prevalence ->
allele frequency (given dominance) -> per-cell `resist_freq0` through the
`RESISTANCE HOOK` in `build_site_params()`, drawn from its binomial
uncertainty. Until then, keep resistance confined to `params.R` and that
hook (no other hard-coding of resistance = 0).
**E4.** Simulation phasing: spin-up from 1600; generation time measured
1810-1910; rust from 2010; present 2026. [decided]

## V. Validation against Pegg et al. (2025)

**V1. The observation** Yarringully NR: 50 fire-affected trees, all
resprouting when monitoring began (March 2020); 24 (48%) dead at the
January 2022 follow-up; 95% binomial interval 0.34-0.63. Monthly values in
`talk/data/` are read off their Fig. 3a (approximate); only 24/50 is exact.

**V2. The model scenario** [decided, Oct-Nov 2026]
Spin-up 1910, rust from 2010, one fire in 2020 burning every tree, run at the
Yarringully anchor cell's rust pressure (C2). The cohort is plants alive at
the end of 2019 that the fire did not kill; deaths are classed by cause, so
rust or background deaths in the fire year count as post-fire deaths. The
January 2022 survey = the end of model year 2021 (two post-fire years).

**V3. What is fitted** [decided, Oct 2026]
Only the two-year endpoint. In the field, deaths accelerated in the second
year (about 10% in year 1, then about 42% of the remainder); the model's
yearly risk is roughly constant (about a third each year). Matching that
shape would mean fitting a ramp to a single 50-tree series, judged
overfitting; being in the right place after two years is the target.

**V4. Calibrated resprout rust mortality** [calibrated, Nov 2026]
`max_effect` = 0.53 reproduces a median of 48% dead (40 seeds per value,
Yarringully cell). Medians span the observation's 95% interval for values
0.32-0.78, which is the range drawn in the ensemble (B3).
History: 0.55 (Oct) -> 0.45 (tuned while the Pegg runs wrongly used rust
pressure 0.83) -> 0.53 (Nov, at the anchor cell's 0.70).

**V5. Secondary check** About 15% of surviving trees flowering in January
2022 (4 of 26) against about 13% of surviving resprouters recovered (able to
flower) in the model. Not used for fitting.

**V6. Several plots: level and spread, by interval** [in progress, Nov 2026]
Why: Yarringully alone fixes the level of resprout rust mortality but not
how much sites differ. Pegg et al. (2025) followed seven M. nodosa plots of
50 tagged resprouting trees each, all at about the same modelled rust
pressure (0.70), with very different outcomes: Yarringully 48% dead (24/50,
to Jan 2022), Bundjalung 0% (to Jan 2022, despite heavy infection and
dieback), and five mid-north coast plots (the paper's "Central Coast";
tagged Sep 2020, final assessment May 2021) Kiwarrak 56%, Wallabi Point 20%,
Knappinghat 10%, Saltwater and McClymont Creek 0% (inferred from "deaths at
three of the five"). Fitting the spread asks how much between-site
variation the model needs and of what kind (C3).
Data: `runner/data/pegg2025_mnodosa_plots.csv`, one row per observation
interval (months since fire, trees at risk, deaths). INTERIM: coordinates
approximate except Yarringully; fire months approximate; the Yarringully
split between post-fire years read off Fig. 3a; two zero plots inferred.
Per-tree, per-visit records, coordinates, fire dates and infection records
requested from G. Pegg (Nov 2026).
Observation model (`runner/pegg_sites.R`): cohort = plants of reproductive
age alive before the fire and not killed by it (tagged trees are adults;
V2 used every resprouter); the Pegg scenario at each plot's cell gives the
cohort's survival after each post-fire year; a constant death rate within a
year maps that to any observed interval. Fitting is by interval, not two-
year totals, because the windows differ (the mid-north coast plots start 10
months after the fire), and whether deaths come in year 1 or year 2 matters.
Likelihood per plot = mean over simulated sites (seeds) of the binomial
probability of its deaths in each interval, so a parameter set that never
produces a near-zero site gives the zero-death plots almost no probability.
Two sources of between-site variation are compared: year-to-year (Beta
concentration of the annual rust draw, C3) and a persistent site effect
(`rust_site_sd`: logit-normal shift in a site's mean annual pressure, drawn
once per site; 0 by default, already carried through the range ensemble).
Interim result (Nov 2026; 20 seeds per cell; resprout window 2 yr, D3):
log-likelihood (7 plots), best max_effect per structure --
current model (conc 20, no site effect) -70.5 (max_effect 0.3);
year-to-year only: conc 5 -60.5, conc 2 -50.6 (0.6);
persistent site effect sd 1 -48.9 (0.8), sd 2 -34.0 (0.8, best, at the edge
of both ranges tried). The current model predicts every plot in a narrow
band (e.g. Bundjalung 26-50% dead for a 50-tree plot) and never zero deaths.
Even at the best set the chance of a 50-tree plot with no deaths is only
0-3%: adult resprouters die at ~4-5% a year in the model even without the
extra resprout rust mortality, near the most that zero deaths in ~20 months
allows. Single-site check: at the Yarringully cell (conc 20) the new window
and adult cohort give ~41% (max_effect 0.45) and ~50% (0.6) dead over its
record, so the V4 level is roughly unchanged.
Reading (provisional): the plots favour a large persistent site effect over
year-to-year variation, with a higher max_effect to keep the level. If
confirmed this matters for the assessment: a persistent effect implies
lasting low-rust sites (refugia) across the range. Caveats: interim data,
few seeds, optimum at the grid edge. Bundjalung's heavy infection without
deaths suggests the site effect may act on tolerance (mortality given
infection) rather than on pressure; the requested infection records can
separate the two. Next: the full grid (`runscripts/pegg.sites.fit.run.code`)
with wider ranges and 60 seeds; then the per-tree data.
[open] Background mortality of adult resprouters (~4-5%/yr) may be too high
to allow zero-death plots; revisit once the data are in.

## T. Testing (multispecies branch)

**T1. Regression references for M. nodosa** [decided, 2026-11-19]
Six fixed-seed scenarios (`plant_ibm/tests/regression/scenarios.R`):
- no fire;
- fixed fire years in stand mode;
- rust at the anchor pressure, Beta(14, 6);
- the same at a low-rust cell (7006, mean 0.148);
- the Pegg scenario;
- a shortened A4 run with counterfactual.

How the references work:
- The scenarios are built from `params.R`. The outputs are frozen in
  `tests/reference/` by `tests/regression/make_reference.R`, which never
  overwrites.
- Each reference stores the exact params list it ran with. Re-running the
  frozen params tests the code. Rebuilding the params from today's
  `params.R` tests whether the calibration has changed. A ROADMAP
  recalibration therefore shows up as a params change, not a code failure.

Test scale [assumption]: `params.R` settles at ~13,000 plants, but test runs
are capped at 500 (CLAUDE.md). The density-dependent parameters are
multiplied by 0.03, giving ~400 plants:
- `R_max` and `K_half` (counts of flowering plants);
- `half_sat` of juvenile decline and of shading (counts of canopy plants).

Per-capita dynamics stay close to the full-size model: the Pegg scenario
gives 52% of resprouters dead (observed 48%), and the A4 run gives a 52%
decline (EN), with T_g 22.7 yr. These runs check the code, not the
assessment.

Exact matching holds for R 4.3.1 with the default RNG. Any change to the
order of random draws breaks it (`docs/architecture.md` §3.2).

**T2. Second check: 20-seed summary statistics** [decided, 2026-11-19]
`plant_ibm/tests/regression/stats.R`; baseline frozen in
`tests/reference/summary_stats.rds` by `make_reference_stats.R`. Three
statistics:
- the annual death rate of mature plants without fire (1950-1999);
- the Pegg fraction of resprouters dead;
- the annual death rate under anchor rust with fire off (2011-2060).

Each takes the mean over 20 seeds. The test passes if the new mean lies
within 4 x sqrt(2) x sd/sqrt(20) of the baseline.

Purpose: a refactor that only reorders random draws fails the exact match
but should pass here.

Tested by deliberately changing a scratch copy of the code:

| Change | Exact-match tests | Statistics |
|---|---|---|
| Extra unused draw each year | fail | pass |
| Rust mortality x 1.2 | fail | `rust_mortality` fails |
| Senescence x 1.5 | fail | `mature_mortality` fails |
| Background lambda 60 -> 55 | — | pass |

The lambda 60 -> 55 change shifts mature mortality by ~2.5%, while the
tolerance is ~5%.

Two candidates were dropped because they hardly respond to real changes:
the all-plant death rate (mostly juveniles, offset by recruitment) and the
2009-2060 decline (a 20% rise in rust mortality left it unchanged). This is
a coarse guard; the exact-match tests are the main check.

**T3. Procedure for updating the references** [decided, 2026-11-19]
Full procedure: `docs/reference_updates.md`.
- Which test fails says what changed, and whether an update is allowed:
  - recalibration;
  - intended behaviour change;
  - draw-order refactor;
  - R upgrade.
  An unintended behaviour change is a bug, never an update.
- The 20-seed stats baseline is kept across draw-order refactors, so small shifts cannot add up
  unseen. It is regenerated only for deliberate behaviour changes or an R upgrade.
- The agent generates candidates into scratch and compares them with
  `tests/regression/compare_references.R`. The owner logs the reason here (T4, T5, ...), installs
  the whole set and commits it with the change, prefixed `REFERENCE UPDATE vN:`. The previous set is
  tagged `ref-vN`. The current set is v1 (commit `2cf1bb8`).
- Phase 4 species get subdirectories of `tests/reference/`.

Comparison tested on scratch sets, 2026-11-19:
- A calibration change (rust resprout `max_effect` 0.53 -> 0.54) was classed row 1.
- An extra unused draw per year was classed row 3: statistics within 0.2 tolerance.
- The same draw change moved the single-seed A4 run from EN to CR. Single-seed outputs after a
  random-stream change are a new draw, not evidence of a behaviour change.

**T4. Configuration layers for species** [decided, 2026-11-19]
From the constants inventory (`docs/constants_inventory.md` §7). Values move out of the code into
four layers:
- species biology (`species/<sp>.yaml`);
- landscape (one shared file);
- assessment settings (`iucn_assess_spec`);
- validation data (per species, kept separate from the biology).

What goes where:
- Landscape holds what is the same for every species in a cell: fire regime defaults, fire
  pipeline settings, grid size, the rust SDM.
- The rust anchor stays with the species, because it is calibrated to that species' field data.
- Rust arrival is 2010 for all species [assumption].
- Spin-up and generation-time windows are species settings. They must be long relative to T_g, which
  is emergent, so a run warns when they are short relative to its own T_g. M. nodosa
  (T_g ≈ 23 yr) uses a gen-time window of ≈ 4.4 T_g and spin-up before it of ≈ 9 T_g. The proposed
  warnings are below 3 T_g and 5 T_g.
- `main.R` and `02b_fire_prior_spatial.R` moved to `plant_ibm/archive/`.

**T5. `parlib/`** [decided, 2026-11-19]
- `parlib/unittests/params.R` stays as the unit-test fixture. It now has the five fields it lacked
  (`resprout_delay_dist`, `fire_extent_mode`, `fire_size_sd`, `fire_stand_cover`, `rust_site_sd`),
  each set to the value the code fell back to when the field was absent: "poisson", "plant", 0, 1,
  0. Test behaviour is therefore unchanged. `test-params.R` now checks that its fields match
  `params.R`.
- The five identical `parlib/diags/*/params.R` (an older, unused calibration) are archived as
  `plant_ibm/archive/parlib_diags_params.R`.
- Phase 4 priors use the `parlib/ensemble/no_rust_no_fire/param_ranges.R` format: `__` keys,
  min, max, an optional correlation matrix `Sigma`, and a written rationale for each range. This
  is the format `runner/ensemble.R` reads. In the species YAML each prior carries the same fields
  (`prior: true`, min, max, reason; CLAUDE.md rule 5) and is converted to keys/mins/maxs.
  `DEFAULT_PARAM_DRAWS` (`runner/range_ensemble.R`, inventory S7) uses a different layout; it
  should move to this format when the YAML loader is written.

**T6. Sources for M. nodosa parameter values** [decided, 2026-11-19]
M. nodosa values sit in their own file, `data/m_nodosa_params.csv`. It has the same columns as
`data/rust_species_params.csv`, and CLAUDE.md rule 5 now names both files.
- It has one row per `params.R` value (69, with `RUST_ANCHOR`), using `a__b__c` parameter names,
  plus 3 calibration targets (V1, V5, V6).
- Run settings are left out: `N0`, `n_years`, `seed`, `fire_years`, `rust_start_year`.
- Sources cite the entries in this file.
- New `evidence_type` labels: calibration (fitted, e.g. V4), model_assumption, model_choice (a rule
  or form).

19 active values could not be traced to any note, README or commit. They are marked as priors
[assumption]: `source` = "prior: ... T6", and notes start `PRIOR [min, max]` (numbers) or
`PRIOR {a, b}` (alternative forms or rules), then a reason. Where the range is not taken from
`parlib/ensemble/no_rust_no_fire/param_ranges.R` it was proposed on 2026-11-19 and is open to review.
The point values are unchanged: the priors document uncertainty and nothing was refitted. The 19:
- senescence (all four);
- juvenile decline (`max_effect`, form, `half_sat`, age `half_sat` and hill);
- `age_first_flower_sd`;
- fire kill age `half_sat` and hill;
- the resprout recovery rule;
- rust hazard by age (four);
- the resprout rust curve's form and `half_sat`.

`rust_dose_response__resprout__half_sat` is confounded with the V4-calibrated `max_effect` while
`rust_pressure` = 1.

18 rows stay marked `UNTRACED`:
- 16 are inactive (switched-off terms, the legacy fire mode, shape settings the chosen form ignores);
- 2 are the single-site fire defaults, which belong to the landscape layer (T4).

**T7. YAML schema and loader** [decided, 2026-11-19]
`plant_ibm/R/species_config.R` assembles the params list from four files and validates it:
- `config/schema.yaml`: every field's layer, type, hard bounds or choices, and the list order;
- `species/<sp>.yaml`: biology and rust anchor;
- `config/landscape.yaml`: shared fire defaults (T4);
- `config/run_defaults.yaml`: `N0`, `n_years`, `seed`, `fire_years`, `rust_start_year`.

For M. nodosa, `load_species("m_nodosa")` is `identical()` to `get_default_params()`, so
`make_run_id()` hashes and result caches are unchanged. `load_rust_anchor()` is identical to
`RUST_ANCHOR`. `params.R` is not yet switched over (next PLAN item).

Defined forms:
- Every YAML number is parsed by R's `as.numeric()`, then coerced to the schema type. A YAML
  `10000` therefore becomes a double, not an integer.
- Fractions may be written as `1/3` or `1/50`, and `.inf` reads as Inf.
- `annual_env_alpha` and `annual_env_beta` are written `{derived: rust_anchor}` and computed from
  the anchor exactly as `params.R` did. This matters: `(1 - 0.7) * 20` is not exactly 6.

Rule 5 at load time:
- Each species value carries `cite: <csv>`. The loader checks that the row (species + `__` path)
  exists once and that the value matches.
- Otherwise the value is a prior (`prior: true`, min/max or choices, reason). The loader checks
  the value lies within its range and that the range matches the CSV's PRIOR note.
- Landscape values need a `source` or must be a prior. Run settings are not cited.
- Fields the schema does not know, or in the wrong file, are errors. All problems are reported
  together.

`species/m_nodosa.yaml` was generated from `data/m_nodosa_params.csv`. A test checks that every
CSV parameter row is used.

The 18 rows still `UNTRACED` after T6 are now priors:
- The 16 inactive values are fixed at their value (range [v, v]), with the reason "inactive".
  This avoids implying uncertainty about settings that have no effect.
- Shade `max_effect` is the exception: [0, 0.95], with the upper bound from `param_ranges.R`.
- The single-site fire defaults are bounded by the fire pipeline's floor and cap:
  `fire_prob_annual` [0.005, 0.5], `fire_p_fimp` [0.05, 1]. Their canonical values are in
  `config/landscape.yaml`.

**T8. `params.R` reads the species configuration** [decided, 2026-11-19]
`plant_ibm/params.R` no longer holds values. When sourced, it loads `species_config("m_nodosa")`
once and keeps its old interface:
- `get_default_params()` returns the loaded list;
- `RUST_ANCHOR` is the loaded anchor.

Every runner, diagnostic and runscript that sources it is unchanged. It finds the repo from its own
location, so it can be sourced from `plant_ibm/`, `diagnostics/`, the repo root, with `chdir`, or
by `sys.source` into an environment; `MNSIM_ROOT` overrides the location. A configuration error
stops the source.

Checked before the switch: the new and old `params.R` give identical `get_default_params()` and
`RUST_ANCHOR` in all five ways of sourcing. All regression tests pass: frozen outputs, and
"params.R still builds the frozen params".

The comments that documented values in the old file are covered by the CSV notes and sections C,
D, E and V of this file. Loading takes about 0.3 s per source.

Still to do (PLAN Phase 2): the constants in `runner/` and `spatial/` (inventory sections 3–4).
Done in T9.

**T9. Runner and spatial constants moved to the configuration** [decided, 2026-11-19]
The constants listed in `docs/constants_inventory.md` sections 3–4 now come from configuration files,
following the four layers of T4. The loader (`R/species_config.R`) reads and checks them.

| What | Was | Now |
|---|---|---|
| Rust year, present, end of run, 11-yr averaging, 100-yr cap, criterion | `iucn_a4.R` (3 copies), `range_ensemble.R` | `config/assessment.yaml` (shared) |
| Spin-up 1600, gen-time window 1810–1910 | same | `assessment:` block of `species/m_nodosa.yaml` (species settings, decision 3) |
| Category thresholds 30/50/80 | `iucn_a4.R` (5 places), `range_ensemble.R` | `config/assessment.yaml`, `categories:`; read as `IUCN_CATEGORIES` |
| Pegg years, observed 0.48 of 50, site, fire overrides, plot file, `n_post` | `pegg_validation.R`, `pegg_sites.R` (twice) | `species/m_nodosa_validation.yaml` (layer V); read as `PEGG`. The observed value is read from its CSV row; the rust year is the assessment's |
| `DEFAULT_PARAM_DRAWS` (max_effect U(0.32, 0.78)) | `range_ensemble.R` | `ensemble_draws:` block of the species file; the range must match `RANGE [0.32, 0.78]` in the notes of the parameter's CSV row |
| ALA query, range box (3 copies) | `spatial/01_…` | the species file's `species:` name and `spatial: range_box:` |
| Grid size (5 copies), NSW/Qld border latitude (2 copies), rust SDM path (3 copies) | `spatial/`, `range_ensemble.R` | `config/landscape.yaml`, `spatial:` (`MN_SDM_TIFF` still overrides the SDM path) |
| `mn_*` data files and figures | `spatial/data/mn_*.csv`, `spatial/figures/mn_*.png` | `spatial/data/m_nodosa/` and `spatial/figures/m_nodosa/` (`git mv`; names without the prefix) |
| Age at first flowering draw (2 copies) | `R/individuals.R` | one helper, `draw_age_first_flower()`, same draws |

Further rules and changes:
- **Default species.** `config/run_defaults.yaml` names it (`species: m_nodosa`). The runners and
  `params.R` use it when no species is given, so the code names no species.
- **Settings need a source.** CLAUDE.md rule 5 covers parameter values (`params`, `rust_anchor`),
  which must cite a CSV row or be priors. Settings outside the params list (assessment windows,
  range box, validation set-up, grid size) are not parameter values. Each needs a `source:` string,
  as landscape values do, or must take its value from a CSV row (`cite:` + `row:`). The schema
  (`config/schema.yaml`, new sections) declares their types and bounds. The loader also checks that
  the assessment years are in order, that the thresholds increase, and that a draw range contains
  the parameter's value.
- **Repo root.** `mnsim_root()` now searches up from the working directory for
  `config/schema.yaml`, so tests and scripts find the configuration from any folder inside the repo.

Identity: every moved value is the same number and type as before (integer years, double
thresholds), so run IDs and stored results are unchanged. Tests check:
- `iucn_assess_spec()`, `DEFAULT_PARAM_DRAWS` and the Pegg settings are `identical()` to the old
  literals;
- every regression test passes (the a4 and pegg scenarios use the defaults that moved).

Not moved (inventory: keep in code), and open points:
- numerical settings and model structure (inventory section 2; V9–V10, S8–S10, P8–P11, P14);
- the fire-pipeline settings in `spatial/fire/fire_config.R` (record years, threshold, floors,
  regimes; D1–D5): already in one shared file.
- ~~Open: `QLD_BBOX`~~ (the Qld download extent, drawn by hand around the M. nodosa cells): now
  derived from the grids, T10.
- ~~**Open: cell ids and fire tables.**~~ Decided in T13 (master grid, shared tables). Was: `cell_id`
  is the cell number in a raster spanning the species' range box. The fire cell-year tables and `spatial/data/fire/cells.rds` are built for the
  M. nodosa grid. A second species needs its own (or a common, fixed) grid before the fire tables
  can be shared.
- `talk/` keeps its M. nodosa references (talk figures); only its paths and the renamed constants
  were updated.

**T10. Queensland fire download area derived from the species grids** [decided, 2026-11-19]
The hand-set `QLD_BBOX` (147.9, −29.3, 154.2, −23.9) is replaced by `qld_bbox()` in
`spatial/fire/R/bbox.R`. It is worked out as follows:
- take the cells, over **all** species grids (`spatial/data/*/grid.csv`), that lie north of the
  border latitude minus the border band (−28.16 − 1°). Cells are assigned to a state by the state
  polygons, so this is a safe superset of the Queensland cells;
- take their extent at the cell edges;
- add a margin, `qld_bbox_margin`: 0.25° in `config/landscape.yaml`.

The Qld fire data are a shared landscape layer (T4 decision 2), so one download serves every species.
For M. nodosa the cells span 148.10, −29.20, 153.60, −24.10, inside the old box. The downloads
already made still cover them, and the old box's eastern reach to 154.2° was not needed.

A guard stops a too-small download from being used without notice:
- each finished download records its area in `<file>.bbox`;
- `download_layer()` fetches a layer again if its recorded area does not cover the cells (a
  finished download used to be skipped whatever its area);
- `02_fire_cell_years.R` stops before computing the Qld tables if a download misses part of the
  cells;
- downloads made before this change have no record. They give a warning, not an error;
  `record_download_bbox(file, c(xmin = 147.9, ymin = -29.3, xmax = 154.2, ymax = -23.9))` records
  the old box.

No model output changes: the area only selects which polygons are downloaded, and the cell-year
tables in git are untouched. Still open (T9): cell ids depend on each species' range box (decided
in T13).

**T11. Warning when a window is short relative to the run's T_g** [decided, 2026-11-20]
Carries out T4 decision 3 (inventory §7). T_g comes out of each run, so it cannot set the spin-up
or the gen-time window in advance. Each A4 run is checked afterwards instead, by
`check_tg_windows()` in `runner/iucn_a4.R`:
- gen-time window (`year_gentime_end − year_gentime_start`) must be at least **3 T_g**;
- spin-up before it (`year_gentime_start − year_spinup`) must be at least **5 T_g**.

The thresholds are assessment settings shared by all species: `window_checks` in
`config/assessment.yaml`. They are set from M. nodosa's windows, which were judged adequate: with
T_g ≈ 23 yr, its gen-time window is ≈ 4.4 T_g and its spin-up before it ≈ 9 T_g. So M. nodosa
runs pass with room to spare. A species with T_g above ≈ 33 yr would fail the 3 T_g test with
M. nodosa's 100-yr window, and one above 42 yr would also fail the 5 T_g spin-up test.

How a short window shows up:
- `run_iucn_a4()` gives one warning per short window, of class `mnsim_tg_window_warning`, so a
  caller can muffle just these. The shortened regression A4 scenario does this: its spin-up is
  100 yr ≈ 4.4 T_g on purpose.
- `summarise_iucn_a4()` adds a column `tg_windows_ok`. It is computed from the result's own T_g and
  years, so results saved before this change are checked too. It is not stored in the result,
  which keeps the result identical to the frozen reference.
- `collect_iucn_results()` and `collect_range_ensemble()` print how many runs had a short window.
  `range_ensemble.R` suppresses run warnings, so this count is where such runs are reported.

The check is a warning, not an error. The assessment still uses the run, because the window
length L = 3 T_g is itself still valid; what is in doubt is whether T_g was estimated from an
equilibrium population. No model output changes.

**T12. Swappable fire response, rust pressure and recruitment** [decided, 2026-11-20]
Design note `docs/design_swappable_interfaces.md`, approved with its recommendations. Phase 3
mechanisms will plug into fixed places, chosen per species in its YAML, rather than adding branches
to the annual loop. Each place is a named list of functions (a registry) chosen by a setting whose
schema `choices` are the registry's names; a test checks they match.
- **Fire response** (`R/fire.R`): the three branches of `apply_fire()` are now `fire_legacy`,
  `fire_plant` and `fire_stand` in `FIRE_RESPONSES`. `fire_extent_mode` still chooses, and
  `fire_p_fimp == 0` still means legacy. Recording deaths and the resprout delays stay shared.
- **Rust pressure**: per cell, `RUST_PRESSURE_MODES` in `spatial/rust_pressure.R`, chosen by an
  optional `mode` in the species' rust anchor (default `sdm`, the only option). Per year, the Beta
  draw is now `draw_annual_env()`, with no selector until a second mode is designed.
- **Recruitment** (`R/recruitment.R`): optional `recruitment_curve`, `bevholt` (default) or `ricker`.
  Ricker uses `ricker_r` and `ricker_K` (the field `K` renamed; `ricker()` was never called). No
  species uses Ricker: its scale is not comparable with `R_max`/`K_half`, so a species choosing it
  needs its own calibrated values (Phase 5). The expected-recruit count is `expected_recruits()`,
  and flowering (with rust suppression) is `update_flowering()`: the places for later fecundity and
  flowering rules.
- **Optional schema fields** (`optional: true`, with a `default` or `required_when`). Omitted, or
  set to the default, they are left out of the params list, so existing species' lists and run IDs
  are unchanged; the code falls back to the default. `required_when: {field: value}` makes a field
  required when that option is chosen and refuses it otherwise. Their values follow rule 5 like any
  other.

No new biology, and no M. nodosa change: the split moves code without adding, removing or
reordering random draws. Tests: the full suite with `tests/reference/` untouched (exact-match
regression, frozen params, 20-seed statistics); each fire response against a copy of the pre-split
`apply_fire()` over several seeds, including the number of draws; registries against the schema;
the optional-field rules; Ricker's expected recruits computed by hand.

**T13. One master grid for all species; shared fire tables; per-species fire prior** [decided, 2026-11-20]
Options were proposed in conversation and approved with the recommendations (A + X + per-species
prior).
- **Master grid.** A cell's `cell_id` is its number in one fixed 0.1° raster over all of
  Australia: 110–160 E, 45–9 S, 500 × 360 cells (`config/landscape.yaml`, `spatial$grid_extent`;
  `spatial/cell_ids.R`). The extent includes Tasmania, the Torres Strait islands and Lord Howe
  Island. It was made Australia-wide, not just eastern Australia, so that any later species fits
  without renumbering ("master list"). The loader checks that each species' range box lies inside
  it. Before T13, ids were numbers in a raster spanning each species' range box. The cell centres
  are unchanged: both grids sit on 0.1° steps.
- **Renumbering (one-off).** M. nodosa's ids were mapped from the old box raster
  (148–155 E, 38–24 S) to the master grid by cell centre. Only the `cell_id` field was rewritten,
  in `spatial/data/m_nodosa/{grid,thinned,site_params}.csv`, the six cell-year tables and
  `qld_chronic_cells.csv`; every other byte is unchanged, and row order is kept (range plans pick
  rows by position).
- **Shared tables.** The cell-year tables in `spatial/data/fire/` cover the union of all species'
  cells. `cells.csv` (in git; replaces the `cells.rds` cache) lists the cells covered, with state
  and land area. `02_fire_cell_years.R` adds only cells not yet covered. Each cell's burnt fraction
  depends only on that cell, so adding cells leaves existing rows unchanged. A table's rows for a
  batch are replaced, not duplicated, if a run is interrupted, and `cells.csv` is updated last.
- **Per-species prior.** `load_fire_cells()` returns the species' own cells. The fire regime and
  its empirical-Bayes prior (D2) are fitted over those cells only, as before, so adding a species
  does not change another species' site table. The fire checks (`03`), which are also
  per species, now write to `spatial/data/<sp>/fire_checks/` and figures to
  `spatial/figures/<sp>/fire/`.

Check: `cells.csv`, built with `load_cells()`, agrees with the site table's states and with
`qld_chronic_cells.csv`'s land fractions. Rebuilding with `02` + `02c` then reproduces
`site_params.csv` byte for byte, and `03` reproduces all four check files byte for byte. M. nodosa's
inputs are unchanged. Pegg site runs store the cell id in their params (`pegg_site_cell`), so their
run IDs and cache change once; range-ensemble run IDs do not use the id. Tests:
`tests/testthat/test-cell-ids.R`.

**T14. NSW cell-year tables: fire records attached to the wrong cells** [found and corrected 2026-11-20]
Found while checking T13's incremental build. `cell_year_fractions()` clipped the cells to NSW
land with `st_intersection()`, which drops a cell with no land in the state. One M. nodosa NSW
cell has none: id 125413, position 23 of 256 in grid order. Every later cell was then matched to
the next cell's clipped geometry, and its burnt fraction was divided by its own land area. The
committed `cell_years_nsw_wild.csv` is reproduced exactly by this shift: all 3,369 rows, values
within 3e-15. **234 of the 256 NSW cells hold another cell's fire record.** Because `grid.csv` is
not sorted by location, the "next" cell is often far away. `nsw_planned` and `nsw_all` went
through the same code. The Qld tables are not affected: `cells_on_land()` would have stopped on a
length mismatch, and the Qld pieces carry their `cell_id`.

The code is fixed: the pieces are matched back by position, and a cell with no land stays empty;
`test-cell-ids.R` covers this.

**Rebuilt (approved 2026-11-20).** The three NSW tables were recomputed with the fixed code (about
30 minutes), then `02`, `02c` and `03` were rerun.
- *Tables.* Same rows (3,369 / 1,773 / 4,355): the same fires, now on the right cells. No rows
  fall on the zero-land cell.
- *Site table.* Every NSW cell's fire values changed, with each cell's annual fire probability
  moving by a factor of 0.2–3.9 (5–95%; median ×1.12). Qld cells' records are unchanged, but their
  estimates moved slightly because the prior is pooled over both states (D2). Non-fire columns are
  identical.
- *Across the range.* The abundance-weighted mean fire probability went from 0.033 to 0.036, and
  the mean burnt fraction `fire_p_fimp` from 0.287 to 0.243.
- *Rust anchor cell (Yarringully).* Fire probability 0.067 → 0.082, `fire_p_fimp` 0.28 → 0.44.
- *Prior (wildfire, pooled).* Gamma(0.69, 16.7) → Gamma(0.82, 20.6), mean 0.041 → 0.040 per year.
- *D2 and D4 still hold.* The shared-prior test gives p = 0.85 → 0.89. The border check still
  rejects the automated Qld record: Qld/NSW rate ratio 4.96 → 4.66 (95% CI 3.25–6.88), against
  0.96 → 0.90 for the edited 2014–2024 record.

What must be rerun, because their fire inputs changed (each takes minutes to under an hour on an
8-core machine):
- range-wide ensembles and talk figures;
- the Pegg-site fit (V6);
- the Pegg anchor-cell runs behind V4. The Pegg scenario sets the 2020 fire itself, but the
  spin-up fire regime comes from the anchor cell.

No parameter was refitted here (CLAUDE.md rule 4). If V4's `max_effect` range needs revisiting, that
goes through the calibration code. The single-site regression references use `params.R` defaults,
not the site table, so they are unaffected. D1's earlier cross-check against the previous `02`
reported 255/256 cells matching; why it did not catch this has not been traced.

**Reruns with the rebuilt tables (2026-11-20, commit 105e31f; results in `plant_ibm/results/`, not
tracked).** All three ran on one 8-core machine in about 70 minutes in total.
- *Range-wide ensemble* (`talk/make_talk_figures.R`, `results/talk_v3/`; 300 runs, 128 cells):
  median decline 47.9% (IQR 45.5–54.9%; 90% 37.5–78.5%). Categories: LC/NT 1%, VU 66%, EN 29%,
  CR 4%; NSW VU 67% / EN 28% / CR 5%, Qld (25 runs) VU 56% / EN 40% / CR 0%. Median T_g 23.7 yr,
  window 71 yr. Close to the earlier stand-mode result (60 runs: median 48.3%, VU 60% / EN 35% /
  CR 5%). The median still sits near the 50% EN threshold, so shares stay sensitive to small shifts.
- *Pegg scenario at the anchor cell* (100 runs, max_effect drawn from the B3 range): median 51.9%
  of resprouters dead by Jan 2022 (90% 36.3–65.7%), against 48% observed (24/50).
- *V4 sweep* (`max_effect` 0.2–0.9, 40 seeds each, Yarringully cell): the median reaches 48% at
  max_effect ≈ 0.49, against 0.53 before; medians inside the observation's 95% interval
  (0.35–0.62) for 0.35–0.70, against 0.32–0.78 before. The level moved little; the range narrowed
  slightly. Nothing is changed here (rule 4): `max_effect` = 0.53 and the B3 range
  U(0.32, 0.78) stay until the calibration code refits them.
- *V6 full grid* (`results/pegg_sites_t14/`; 12 grid points × 5 cells × 60 seeds): best
  log-likelihood −31.0 at site_sd 4, max_effect 1.0, then sd 4 / 1.2 (−31.6) and sd 3 / 1.0
  (−31.9). Year-to-year variation alone fits worse. The optimum is again at the edge of the
  site_sd range, so the V6 reading stands (a large persistent site effect), and the grid needs to
  go wider. At the best set the model still predicts every plot in a broad band (each plot's
  90% range 0–62% or 4–92% dead) with a 1–6% chance of a zero-death plot.

**T15. Species fire exposure and fire-change scenarios** [decided, 2026-11-20]
Design note `docs/design_fire_exposure_and_change.md`, approved with its recommendations. It is
aimed at the rainforest species, whose habitat burns far less than the ~10 km cell it sits in, and
at the question of whether more fire, together with rust, changes their category.
- **`fire_exposure`** (species, optional, 0–1, default 1) multiplies the cell's fire probability
  for the whole run, spin-up included. It is habitat biology, so it goes in the species YAML under
  rule 5: it either cites a CSV row or is a prior with a reason (e.g. how rarely rainforest patches
  burn in the NSW record). It can be drawn over its range with `ensemble_draws`. Fire off =
  exposure 0. The runner's `fire_scale` stays separate, as a management or sensitivity scenario;
  the two multiply.
- **Fire-change scenario** (`fire_change_year`, `_rate`, `_size`, `_ramp`; set by runners, e.g.
  `run_range_ensemble(..., fire_change = list(year = 2026, rate = 2, size = 1.5))`). From the change
  year, the fire probability is multiplied by `rate` and the mean burnt fraction `fire_p_fimp` by
  `size` (kept below 1), so stand fires reach the stand more often and kill more (D3). A `ramp`
  > 0 makes the rise linear over that many years; 0 is a step.
  - The settings are written into params, so they are hashed into run IDs.
  - Cells, seeds and parameter draws do not depend on the scenario, so scenario ensembles pair run
    by run with the baseline.
  - A run is identical to the baseline, draw for draw, before the change year.
  - `run_iucn_a4()` refuses a change year at or before the end of the gen-time window, so T_g
    describes the pre-rust population.
  - The suggested year is 2026. The cell records (to 2024) already include 2019–20, so the scenario
    means "more fire than the recent record".
- **Code.** `fire_prob_at()` and `fire_params_at()` in `R/fire.R`, called each year by
  `run_simulation()`. When the settings are absent they return exactly the old values, so
  M. nodosa is unchanged.

These are scenarios, not predictions: the size of a future fire increase in these vegetation types
is not estimated from data. They are reported as the change in the category distribution against
the paired baseline. The fire *response* of the rainforest species (kill, resprouting) is species
biology and needs Phase 4 priors. Tests: `tests/testthat/test-fire-change.R`.

**T16. *Uromyrtus australis* added** [decided, 2026-11-20]
Added at the user's request: 37 rows in `data/rust_species_params.csv`. Sources: NSW TSSC
conservation assessment (Saunders 2025) and final determination (8 May 2026, Critically
Endangered, B1ab(iii,v)); EPBC Conservation Advice (2021); Pegg et al. (2025) Austral Ecol;
Pegg et al. (2017) CRC2063 Table 13; Makinson (2018). Much of the recent monitoring is
R. Kooyman *in litt.* (2024–25), as cited by the committee. The primary reports (Kooyman 2005 MSc
thesis; Kooyman 2021 and 2024 SoS reports; DPE/DCCEEW SoS report cards 2021–23) were not found
online.
Why it fits this project:
- *Fire × rust.* It is the clearest case of the interaction. Its refugial rainforest
  rarely burns, but 2019–20 burnt ~30% of the range and 29% of monitored genets. Stem kill by
  size class is measured in three quadrats. Rust then infected 55–85% of reshoots, and no
  significant fruiting has occurred since 2018. This is the case `fire_exposure` and the
  fire-change scenario (T15) were built for.
- *Criterion A is open.* The committee found Criterion A Data Deficient because generation length
  is unknown, so a model-based A4 assessment would fill a stated gap.
What it needs before it can run (not built; rule 7):
- *Clonal stage.* Reproduction is by root suckers only: no wild seedling seen in >40 yr, and seed
  viability is ~20 weeks. The mature individual is the ramet (IUCN), but genets carry
  persistence. The current IBM recruits from seed, so the Phase 3 clonal-stage design note must
  cover genet → ramet structure.
- *Generation length.* Stems live >1,500 yr and age at first suckering is unknown, so T_g from the
  run's age structure needs a clonal definition. Any 3-generation window will hit the 100-yr cap.
- *Rust timing.* Rust was first seen on the species in 2018–19, eight years after it reached NSW.
  The rust start year is a species setting, not 2010.
- *Spatial.* EOO is 89 km²; the range (~13 × 11 km) covers a few master-grid cells, so range-wide
  draws reduce to one or two cells' fire and rust.

**T17. Clonal stage: genets, ramets and root suckers** [decided, 2026-11-21]
Design note `docs/design_clonal_stage.md`, approved with its recommendations. Needed by
*U. australis* (suckering only), *R. psidioides* (populations reduced to root suckers) and
*R. rubescens* (clonal clumps). Code in `R/clonal.R`; it is optional (`clonal_mode: genet`), and
absent it makes no draws, so M. nodosa is unchanged (regression passes).
- **Structure.** Each row is a ramet, the IUCN mature individual, with `genet_id` and `origin`.
  Ramets share their genet's genotype and microsite (decision 3: suckers stay beside the parent).
  Founders are grouped into `clonal_founder_genets` genets; each seedling starts a genet.
- **Suckering.** Each living genet produces Poisson suckers each year from its mature ramets
  (`sucker_rate`), from ramets killed the year before (`sucker_pulse`: response to fire, rust
  dieback or slashing), and, with no mature ramet, from the bare rootstock
  (`sucker_rate_rootstock`). Suckers face the existing hazards, so rust's young-plant peak kills
  them early.
- **Rootstock.** It survives a fire that leaves the genet with no ramet with
  P = `rootstock_fire_survival`, and dies with P = `rootstock_hazard_no_canopy` in each year
  without a mature ramet, taking its remaining ramets with it. That hazard sets how long a
  "living dead" sucker pool lasts.
- **Generation length** (decision 4a). T_g is the mean age of the parents of all new
  individuals, seed and sucker; a sucker's parent is a ramet of its genet (a mature one if any).
  Without suckers this is the old calculation exactly.
- **Census.** Adds `N_genets`, `N_rootstock_only` and `births_sucker`, reported alongside
  `N_IUCN` (ramets), not assessed.
Two refinements, found in smoke runs before any species used the code:
- *Suckers saturate with the recruitment curve.* The design limited suckers by canopy
  shading only. With M. nodosa's shading (never full suppression) a mixed seed + sucker run grew
  from 1,500 to ~260,000 stems in 250 years. Suckers are now also multiplied by the recruitment
  curve's per-capita saturation at the current canopy (`sucker_density_factor()`: Beverton-Holt
  K_half / (K_half + N); Ricker exp(−r N / K)). This reuses the species' own K, adds no
  parameter, and makes seed and suckers compete for the same space. The same run then settles
  near 21,000 stems.
- *Only established genets keep a bare rootstock.* A genet keeps a rootstock with no living ramet
  only once it has had a mature ramet (founders count). Otherwise every seedling that died young
  left a persisting rootstock (~12,000 in the same run).
[assumption] Pollination between ramets of one genet counts as outcrossing in `sample_parents()`
(within-genet selfing is not distinguished). [open] Stem age stands in for stem size (fire kill,
maturity); U. australis quadrat data are by height class. Smoke runs (illustrative values, not
priors): a clonal-only run (150 genets) holds ~1,000 mature stems for 250 years and declines
under rust; T_g ≈ 23 yr from sucker parents. Tests: `tests/testthat/test-clonal.R`.

**T18. Rust-pressure modes; the anchor as a property of place; rust timing per species** [decided, 2026-11-21]
Design note `docs/design_rust_pressure_modes.md`, approved with its recommendations (all five
decisions). Needed by *R. psidioides* (no climate predictor of infection), *A. beckleri* (a
possible north–south gradient, C4) and *U. australis* (rust first seen on it in 2018–19). All new
settings are optional; M. nodosa is unchanged (its site table is byte-identical after rerunning
the rust step; params, run IDs and the regression tests are unchanged).
- **The anchor is a property of place** (decision 1). The `rust_anchor` block (site, level 0.70,
  concentration 20, cap 0.95) moved from `species/m_nodosa.yaml` to `config/landscape.yaml`, with
  the same values; they still come from the `rust_anchor__*` rows of `data/m_nodosa_params.csv`
  (a test checks that they agree). A species file may set only the mode. Every species therefore
  sees the same yearly pressure in a cell; species differ through their host terms
  (`rust_dose_response`, `rust_pressure`, resistance), fitted in Phase 5.
  [assumption] The 0.70 was inferred from M. nodosa incidence, so it mixes host and place.
  Calling it place is a convention: other species' host terms are fitted on M. nodosa's scale.
- **A fixed anchor cell** (found while building, not in the note). The anchor cell had been "the
  occupied cell nearest the anchor site", which depends on the species. It is now a fixed
  master-grid cell, `cell_lon`/`cell_lat` = 153.25, −29.15 (cell 100933, the cell M. nodosa has
  always used; new CSV rows `rust_anchor__cell_lon`, `rust_anchor__cell_lat`). A species that
  does not occupy it normalises to the SDM read from the raster for that cell, with the same
  extraction, so a shared cell gets the same pressure whichever species it is computed for
  (tested). Without the raster, such a species' table cannot be re-normalised (error).
- **Modes** (decision 2; `RUST_PRESSURE_MODES`, chosen by `rust_anchor$mode`):
  `sdm` (default, unchanged); `constant` (μ in every cell, SDM or not; `sdm_rel` kept for
  reference); `sdm_gradient` (the `sdm` table, plus a per-run latitude shift).
- **The gradient** (decision 3). `apply_rust_gradient()` (`runner/site_params.R`) shifts the
  cell's logit mean pressure by g × (lat_anchor − lat) / 10, keeping the Beta concentration:
  g is the change in logit pressure per 10° **south** of the anchor cell (g < 0: less rust to the
  south; g = −1 roughly divides the odds by e ≈ 2.7 at 10° south). This corrects the sign in the
  design note's formula, which with its example range U(−1, 0) would have raised pressure to the
  south. The anchor cell's latitude keeps its mean exactly, so V4 and the Pegg calibration are
  untouched. g = `rust_gradient`, an optional run setting (default 0, left out of the list, so
  g = 0 gives the `sdm` run and its run ID exactly). It is drawn per run by listing it in a
  species' `ensemble_draws` (the schema now allows drawing run settings marked `drawable`), or
  fixed for every run with `run_range_ensemble(rust_gradient = g)`, which still makes the draw so
  plans pair up. A non-zero gradient with any other mode is refused. The plan table gets a
  `rust_gradient` column for `sdm_gradient` species only.
- **Timing** (decisions 4, 5). Optional species settings `rust_arrival_year` (default −Inf) and
  `rust_ramp_years` (default 0 = step). At the start of a run, `apply_rust_timing()` sets
  `rust_start_year` to the later of the run's rust year and the species' arrival, so every rust
  term (hazards, flowering, recruitment, resprout delay, the census's `rust_active`) starts
  together, and a counterfactual with no rust stays rust-free. The ramp multiplies the year's
  draw by min(1, (t − start + 1) / ramp), the same convention as `fire_change_ramp`, with no extra
  random numbers. It also scales the mean pressure used for the resprout delay. The A4 window is
  not moved.
Not done: year-to-year structure, a new SDM, host susceptibility per species (Phase 4/5).
Tests: `tests/testthat/test-rust-modes.R`.

**T19. Accumulating rust damage** [decided, 2026-11-21]
Design note `docs/design_accumulating_damage.md`, approved with its recommendations. Why: the
rust hazard had no memory, so under steady pressure survivors' death rate stays flat or falls
(selection removes the most susceptible first). The data show it rising: *R. rubescens* paired
resurveys 2014 → 2016 (Pegg et al. 2017, Table 10) rose at 4 of 5 sites (Bongil Bongil ~3%/yr to
2014, ~25%/yr after); *R. psidioides* ~21%/yr to 2014, ≥ 32%/yr among survivors to 2016; at Olney
trees lost their crowns, stopped flushing and died. No parameter values of the old hazard give
that. Optional (`rust_hazard_mode: damage`); in the default `instant` mode nothing new runs, so
M. nodosa is unchanged (regression passes).

Decisions required by the note, and what was decided:
1. *How damage is represented.* Options: a continuous damage state, or a counter of consecutive
   high-pressure years (PLAN's "consecutive defoliation events"). **Decided: a continuous state**
   D in [0, 1], the share of the crown lost. The counter resets abruptly after one light year
   and needs a "defoliation event" threshold that no data give; D is in effect a smoothed counter.
2. *Whether the existing (instant) rust hazard stays.* Options: keep it alongside damage, or
   damage only. **Decided: keep it.** It carries the quick death of seedlings and young suckers
   that the *R. rubescens* and *R. psidioides* data report; adults die mainly by damage. A species
   that dies mainly by damage sets a low `age_floor`.
3. *What fire does to damage.* Options: reset it for a top-killed plant that resprouts, or carry
   it through as depleted reserves. **Decided: reset** (`damage_fire_reset: reset`, the default;
   `keep` is available). The resprouting canopy is new; the existing resprout term carries its
   extra risk ("resprouting gives no escape", *R. psidioides*).
4. *Whether damage can recover.* Options: a recovery rate, or damage that only accumulates.
   **Decided: include recovery** (`damage_recovery`, whose prior range must include 0). Evidence:
   *A. beckleri* at Knorrit had seedlings without dieback after the last infection event, and
   pressure varies between years.
5. *Effects of damage on flowering and fruit.* Options: here, or in the fruit-infection note.
   **Decided: the fruit-infection note.** D is kept as a column so that note can read it.

Implementation (`R/mortality.R`, `R/fire.R`, `R/census.R`, `R/simulate.R`):
- Each year, after fire and flowering and before mortality (`update_rust_damage()`):
  D ← D (1 − `damage_recovery`); then D ← D + (1 − D) × gain, with
  gain = `dose_response(rust_pressure × eff_susc, damage_gain_dose_response)`, capped at 1, and
  eff_susc = (1 − resist) × microsite × that year's pressure. Deterministic: no random numbers.
- Death risk `dose_response(D, damage_mortality_dose_response)`, combined as one more independent
  risk with the existing union. The mortality draw is unchanged (one Bernoulli per plant).
- Founders, seedlings and suckers start at D = 0; a run continued from an instant-mode state
  starts every plant at 0.
- Census adds `mean_damage` and `share_damaged` (mature plants with D ≥ 0.6,
  `DAMAGE_REPORT_THRESHOLD`, a reporting setting) in damage mode only, for crown transparency and
  dieback targets (transparency includes a healthy baseline of 0.30–0.35).
[assumption] Damage gain does not depend on age or on D itself (damaged plants flushing more
and so more exposed is not modelled; no data separate it). [open] The ~6-month lag at Olney is
below the annual step; only the multi-year lag is represented. [open] Test against the Olney exclusion
trial (Carnegie et al. 2016): canopy recovery of fungicide-treated trees is the best available
evidence on `damage_recovery` (canopy tissue turnover with rust removed), and the untreated and
partially treated trees test gain, lag and the damage death risk (PLAN Phase 5). All settings are Phase 4 priors,
fitted in Phase 5 (targets: Table 10 conditional mortality, Olney 53% in < 4 yr, *R. psidioides*
57% at 3.5 yr, crown transparency). Check (test, illustrative values): under constant pressure
survivors' annual death rate stays ~11% in instant mode and climbs from 17% to 50–60% in damage
mode. Tests: `tests/testthat/test-damage.R`.

**T20. Olney exclusion trial as a validation of accumulating damage** [decided, 2026-11-21]
Design note `docs/design_olney_validation.md`, approved with its recommendations. The Olney SF
disease exclusion trial (Carnegie et al. 2016; *R. rubescens* only) separates the damage-mode
processes (T19) that field mortality alone cannot: fungicide switches rust off, so treated trees
show recovery alone, untreated trees the full chain, partially treated trees damage rebuilding
from a near-healthy crown.
Data (extracted 2026-11-21, `data/validation/`): crown transparency per arm and date, Aug 2011 –
Oct 2014, digitised from the plotted means in Fig. 3 (± ~1 point); percentage dead per site for
*R. rubescens* (43 sites, Table 2) and *R. psidioides* (18 sites, Table 4); summary and pointer
rows in `data/rust_species_params.csv`, with healthy crown transparency (0.30–0.35 and 0.25–0.35).
The existing Olney 53% row was corrected: it is a separate count of the stand (Table 2, "Olney
SF 1"), not the trial trees. Reading of the treated arm: damage (baseline 0.30) fell from ~0.51 to
~0.20 in 4 months and ~0.02 by mid 2013, an annual recovery share of ~0.8–0.95.

Decisions required by the note, and what was decided:
1. *How treatment arms are run.* Options: one run per arm with run-level protection, or one run
   with a per-plant protection flag. **Decided: one run per arm**, each continued from the same
   stand at the trial's start; the trial trees do not interact in any way that matters over three
   years, and no new column is needed.
2. *Yearly pressure across arms.* Options: the same series for all arms, or independent draws.
   **Decided: the same series** (`annual_env_series`), plus the same seed per year, so arms differ
   only by treatment (they shared the weather).
3. *Time resolution.* Options: annual comparison, or a sub-annual step. **Decided: annual**, at the
   trial's August values (model years start in August; the end of model year t is compared with
   August t + 1). The ~6-month lag and seasonal dips are not targets.
4. *Damage to crown transparency.* Options: T = b + (1 − b) D with b a prior, or b fixed at 0.30.
   **Decided: b a prior in [0.30, 0.35]**; dead trees count as 1; the arm's value is the mean over
   its trees.
5. *R. psidioides recovery.* Options: its prior taken from the *R. rubescens* posterior, or a wide
   independent prior. **Decided: from the R. rubescens posterior**, logged here as an
   [assumption]: both are evergreen rainforest-margin Myrtaceae and similarly susceptible, and
   *R. psidioides*' own data (nearly all trees near full damage) cannot identify recovery. Its gain
   and damage death risk are fitted to its own survey and site data.
6. *Order of work.* Options: build the hooks and runner now with toy tests, or wait for Phase 5.
   **Decided: build now**; run the validation once the *R. rubescens* species file exists (Phase 4).

Implementation:
- `rust_protection` (runner setting): protected periods (start, end pairs, in model years). The
  year's pressure is multiplied by the unprotected share of the year, in `draw_annual_env()`
  after the draw (no extra random numbers), and the same factor scales the mean pressure in the
  resprout delay. The note proposed applying it to damage gain and the instant hazard only;
  scaling the year's pressure is simpler and also covers rust effects on flowering and
  recruitment, as fungicide would.
- `annual_env_series` (runner setting): a pressure per year, named by year, used instead of the
  Beta draw (no rbeta). Both settings are set by runners only, not by config files, so they are
  not in the schema (like `rust_site_z`); absent, runs are unchanged.
- `runner/olney_validation.R`: stand simulated to the end of model year 2010 (one rust year), 20
  living trees in a given age range drawn as the trial trees (10 untreated, 5 treated to Oct 2014,
  5 treated to Jun 2013), each arm then continued year by year to 2013; outputs mean transparency
  per arm and year, and stand mortality (untreated run) by the end of model year 2013 (target
  53%). The trial trees' age range is an argument, because the age-height link is a species
  prior; it goes into `species/r_rubescens_validation.yaml` (block `olney`) with the species file.
[open] Ask the authors (NSW DPI) for tree-level data and the incidence, severity and flush
series (Supplementary Fig. 1), which would allow a tree-level likelihood.
Tests: `tests/testthat/test-olney.R`.

**T21. Rust suppression of flowering and fruit** [decided, 2026-11-21]
Design note `docs/design_fruit_infection.md`, approved with its recommendations, except that the
alternative mature count is not built (decision 5). Evidence: *R. rubescens* fruit on untreated
branches all infected, none matured (Tucki Tucki NR); *R. psidioides* no mature fruit, flowering
or seed since 2010; *U. australis* no significant fruiting since 2018 (seed recruitment ~0 even
before rust). Checking the existing hooks (T12) found three gaps: they ignored the cell's rust
pressure; fruit failure shrank the number of recruits but not who the mothers were, so there was
no selection for resistance through fecundity; and flowering suppression was redrawn every year,
so it never persisted.

Decisions required by the note, and what was decided:
1. *Site pressure in the hooks.* Options: include the cell's `rust_pressure`, or leave it out.
   **Decided: include it**, as in the hazard and damage terms (T18): both hooks now use
   `rust_pressure × eff_susc`. No effect on *M. nodosa*, whose hooks are off.
2. *Who fruit failure acts on.* Options: weight mothers by fruit success; weight mothers and
   fathers; weight neither. **Decided: mothers only.** Pollen comes from flowers, which exist; the
   evidence is about fruit.
3. *What drives flowering suppression.* Options: an optional `damage` driver (crown damage D) with
   fruit maturation on the year's pressure; both stages on D; or a separate reproductive state
   with its own recovery rate. **Decided: optional driver**, `rust_flower_driver: damage`
   (default `pressure`); fruit maturation stays on the year's pressure, because fruit is infected
   directly in the season it develops. A separate state would add a parameter no data identify.
   [assumption] Buds are set on last season's crown: flowering in year t reads D at the end of
   year t − 1 (flowering comes before the damage update in the year's order).
4. *Phenology.* Options: in each species' priors, or a sub-annual step. **Decided: in the priors**
   (whether fruiting falls in the rust season goes into the fruit dose-response priors, with the
   reason recorded).
5. *Reporting and the mature count.* Options: census columns plus an alternative count
   `N_fruiting_capable` (mature plants with fruit success above a threshold), or census columns
   only. **Decided: census columns only; the IUCN mature count is unchanged (A4).** The user
   considered this question earlier and judged it cleaner and more defensible to decide when a
   living plant will never reproduce, rather than counting by this year's fruit success. That is
   a later item: quantify, per plant, the probability of reaching a reproducing state, and treat a
   plant as not mature only when it falls below a threshold. Example: *R. psidioides* ramets in a
   phase of repeated suckering after canopy death, which may stay alive for years with little
   chance of ever fruiting again. [open] (PLAN.md, Phase 6.)
6. *Order of work.* Options: build now with toy tests, or wait for the species files. **Decided:
   build now**; per-species priors in Phase 4. Fruit ≈ 0 is a key Phase 5 target for
   *R. psidioides* and *R. rubescens*.

Implementation:
- `fruit_success()` (`R/recruitment.R`): each flowering plant's weight,
  1 − `dose_response(rust_pressure × eff_susc, rust_recruit_dose_response)`; NULL when off.
  `expected_recruits()` sums the weights; `recruit()` passes them to `sample_parents()` as mother
  weights. When the hook is off, no weights are passed and draws are unchanged.
- `update_flowering()` (`R/simulate.R`): driver `pressure` or `damage` (`rust_flower_driver()`,
  `RUST_FLOWER_DRIVERS`). The `damage` driver works in years of no pressure as well, so
  suppression persists while the crown stays damaged; it needs damage mode (a loader error
  otherwise). Probabilities are capped at 1, now that site pressure can exceed 1.
- Census (`repro_census()`, only when either hook is on): `share_flowering_suppressed` (share of
  eligible plants kept from flowering by rust, counted at flowering, before mortality) and
  `fruit_success` (mean weight over flowering plants).
- Change in behaviour when the hooks are on: earlier runs with the hooks on (diagnostics only; no
  species uses them) would differ, through site pressure and mother weights.
Tests: `tests/testthat/test-fruit.R`.

**T22. Species files built from the CSV; literature evidence kept apart from model fields** [decided, 2026-11-22]
PLAN.md Phase 4. `scripts/csv_to_yaml.R <species>` writes `species/<sp>.yaml` from the species'
rows in `data/rust_species_params.csv`, so the CSV stays the single source (CLAUDE.md rule 5), as
for *M. nodosa*. Structural choices made in building it (no design note: tooling, not model
structure):
- *A model field is filled only by a row named after it* (schema path joined with `__`, role
  `parameter`): a cited value, a prior (`PRIOR [min, max]: reason` in the notes, as in
  `data/m_nodosa_params.csv`), or `derived` from the anchor. Settings outside params use rows
  named `rust_anchor__mode`, `assessment__<field>` and `spatial__range_box__<field>` (cited as
  `cite` + `row`).
- *Literature rows under other names are evidence, not fields.* Most literature values (longevity,
  generation length, seed fill, susceptibility class) do not map one to one onto a model field;
  generation length is not a parameter at all (T_g is inferred, A3). `data/param_evidence_map.csv`
  links each literature parameter name to the fields it bears on. Turning evidence into a field
  row (a prior range and its reason) is the user's judgement, recorded in the row; the script never
  does it.
- *Modes decide which fields are needed* (schema `required_when`); optional fields with a default
  are written only when they have a row.
- *A species with any gap is not written*; the script lists the gaps. `--gaps` regenerates the
  table part of `docs/parameter_gaps.md` (between markers; the rest is hand-written).
- *Range-wide draws* (`ensemble_draws`) are not generated; they are set when a species' range runs
  are planned.
- Prior bounds are copied from the note's text, so exact forms such as `1/3` survive.
Check: rebuilding *M. nodosa*'s params and rust anchor from its CSV gives an identical parameter
list and prior table (`tests/testthat/test-csv-to-yaml.R`). Its `species/m_nodosa.yaml` is not
regenerated: its assessment and spatial blocks cite methodological notes, not CSV rows.
State on 2026-11-22: none of the six species has a field row, so all needed fields are gaps
(`docs/parameter_gaps.md`, with suggested modes per species for the user to decide).

**T23. Mechanical field rows for the six rust-affected species** [decided, 2026-12-02]
Drafted 2026-11-22 and approved by the user. 20 rows per species (120 in all), added to
`data/rust_species_params.csv`, each citing this entry. They copy *M. nodosa*'s reasoning for
fields that are model machinery rather than species biology, so all species share them:
- *Rust level from the shared anchor* (C2, T18): `rust_pressure` = 1 (neutral multiplier);
  `annual_env_alpha` = 14 and `annual_env_beta` = 6, derived from the anchor (0.70 × 20).
- *Resprout delay from rust* (C5): `delay__max_effect` = 1.79 = 1 / (0.8 × 0.70), from the shared
  microsite mean and anchor level (recompute if either changes); `delay__form` linear; its
  `half_sat` and `hill` fixed at 1 (no effect under the linear form).
- *Fixed forms* (T6): senescence `sigmoid` (the only bounded rising form); rust-resprout
  `saturating`, its `hill` fixed at 1 (no effect).
- *Fire machinery* (D3, T13): `fire_extent_mode` stand; `resprout_delay_dist` fixed;
  `resprout_recovery` countdown; `resprout_prob_recovery` 1/3 and `fire_kill_prob` 0.35, both with
  no effect under the current settings.
- *Resistance placeholders* (CLAUDE.md rule 1; E3): one locus, effect 1, dominance 1, starting
  frequency 0.
- *Microsite* (C1): Beta(20, 5) in every species. [assumption] No data for any species; kept the
  same so species differ only where evidence says they do.
Judgement calls within these, accepted: microsite Beta(20, 5) for all species; `resprout_recovery`
fixed at countdown (M. nodosa had a choice prior); rust-resprout form fixed at saturating (the
M. nodosa reason holds exactly only at the anchor's pressure); `delay__max_effect` is a formula,
not data.
Left out, pending the user's decisions: mode choices, shade on or off, forms of the flowering,
fruit and juvenile terms, `fire_stand_cover`, `selfing_rate`, `rust_site_sd`. Gaps per species
fall from 67 to 47 (`docs/parameter_gaps.md`).

**T24. Modes per species** [decided, 2026-12-02]
The user approved the suggested modes in `docs/parameter_gaps.md` section 2. 25 rows
(`model_choice`, one field rust_arrival_year from a field observation) added to
`data/rust_species_params.csv`, each citing this entry and its evidence row:

| Species | clonal_mode | rust_hazard_mode | rust_anchor mode | rust_flower_driver | Other |
|---|---|---|---|---|---|
| *R. rubescens* | genet | damage | sdm | damage | |
| *R. psidioides* | genet | damage | constant | damage | |
| *U. australis* | genet | instant | sdm | pressure | rust_arrival_year 2018 |
| *A. beckleri* | none | instant | sdm_gradient | pressure | |
| *D. humile* | none | instant | sdm | pressure | |
| *B. leptopetala* | none | instant | sdm | pressure | |

- Defaults are recorded as rows too, so each species' choice is explicit.
- *U. australis* hazard: no recommendation was made (impact distributions 2020-21 and 2024 could
  support damage mode); the default `instant` is kept. [open] Revisit before calibration.
- *U. australis* arrival: rust first detected on the species 2018-2019; the earlier year is taken.
- *A. beckleri* `sdm_gradient`: the gradient itself is a run-level draw (`rust_gradient`); its
  range is set when the species' range runs are planned.
- Not modes, still priors: *U. australis* low `fire_exposure` ("very rarely burns") and the
  exposure of the other rainforest species (T15).
Effect on gaps: the clonal and damage modes add their fields, so needed fields with no row are 62
(*R. rubescens*, *R. psidioides*), 53 (*U. australis*) and 47 (the other three).

**T25. Age at first flowering prior for R. rubescens and R. psidioides** [decided, 2026-12-02]
`age_first_flower_mean`: prior [2, 8] yr for both species, set by the user (value 5, the midpoint).
Evidence (web search and the listing documents, 2026-12-02):
- No source gives an age at first reproduction for either species: not the NSW TSSC conservation
  assessments or final determination, nor the EPBC Conservation Advice. The listings give only
  generation length: *R. rubescens* at least 30-40 yr, inferred from tree height (Floyd 2008);
  *R. psidioides* up to 20 yr (B. Makinson in litt. 2016).
- *R. psidioides* in cultivation: flowering and fruit/seed set within two years of propagation in
  the ex situ metacollection (Makinson et al. 2026, supplement; Viler & Offord 2020); "flowering
  freely at an early age" (Brisbane rainforest database). [assumption] Many of those plants came
  from cuttings of wild adults, which flower early, so two years is a lower bound for clonal
  nursery material, not a wild seedling's juvenile period.
- *R. rubescens*: nothing found; the same range is used.
For comparison, *M. nodosa* uses a fixed mean of 5 yr (E2, an assumption with no data).
New evidence rows: `age_first_reproduction[cultivated]` and `age_first_reproduction[descriptive]`
(*R. psidioides*).
`age_first_flower_sd`: the *M. nodosa* prior [0.5, 3] yr (value 1.5) for both species, set by the
user "for now": no data on the between-plant spread for either.

**T26. Longevity and senescence priors for R. rubescens and R. psidioides** [decided, 2026-12-04]
Priors set by the user 2026-12-04 (values are the centres):

| Field | *R. rubescens* | *R. psidioides* | *M. nodosa* |
|---|---|---|---|
| `weibull_lambda` | 40 [20, 80] | 15 [8, 30] | 60 (E1) |
| `weibull_k` | 1, fixed | 1, fixed | 1 |
| senescence `max_effect` | 0.1 [0, 0.6] | 0.1 [0, 0.6] | same (T6) |
| senescence `half_sat` | 100 [40, 200] | 30 [15, 60] | 40 [15, 60] |
| senescence `hill` | 8 [2, 12] | 8 [2, 12] | same (T6) |

Evidence (web search and the listing documents, 2026-12-04): no source gives a lifespan or
longevity for either species. The only related evidence is the listings' generation lengths:
*R. rubescens* at least 30-40 yr, inferred from tree height (Floyd 2008); *R. psidioides* up to
20 yr (expert opinion), a fast-growing pioneer; longevity of its root suckers also unknown.
[assumption] The priors are centred so that the implied generation length (mean age of
flowering plants under background and senescence mortality, first flowering at 5 yr, no rust,
no fire) falls within the listing's figure: about 34 yr for *R. rubescens* (18-48 yr across the
`weibull_lambda` range with `half_sat` fixed at its centre) and about 15 yr for *R. psidioides*
(10-25 yr). Calculated by hand outside the model; the model's own inferred generation length
will differ once rust, fire and clonal growth act.
Consequences:
- Each A4 run infers its generation length, and so its window, from these priors. Centring them
  on the committees' figures means the model will roughly reproduce the committees' windows; it
  cannot test them. The generation-length rows stay evidence (`constrains` in
  `data/param_evidence_map.csv`), not calibration targets (rule 4).
- Both species are `clonal_mode: genet` (T24). These hazards apply to stems; a genet can outlive
  its stems through suckers.
Rows: `weibull_lambda`, `weibull_k` and the three senescence rows per species; the `longevity`
gap rows point here.

**T27. Juvenile decline priors for R. rubescens and R. psidioides** [decided, 2026-12-04]
The *M. nodosa* priors (T6, T7) for both species, set by the user 2026-12-04:
`juv_decline_dose_response` max_effect 0.5 [0.3, 0.99], form saturating {saturating, sigmoid},
half_sat 5000 [1000, 20000] canopy plants (scaled to N0 = 10000), hill 2 (inactive under the
saturating form); `juv_decline_age_half_sat` 2 [1, 8] yr; `juv_decline_age_hill` 2 [1, 4].
- No data on canopy suppression of juveniles for either species. A higher centre for
  *R. psidioides* (a light-demanding pioneer) was considered and declined: if the two differ from
  *M. nodosa*, they likely differ together, and the prior ranges already cover it.
- [assumption] Juvenile decline counts only the species' own canopy (`canopy_density()`).
  *M. nodosa* often forms dense single-species stands, where that fits. The two Rhodo- species
  usually grow among other rainforest plants, so shading by other species is left out and the
  conspecific density dependence is a simplification. Accepted by the user to keep the framework
  simple, given the parameters stay underdetermined anyway.
- `half_sat` is a count tied to N0, a shared run setting rather than a property of either species
  (*R. psidioides* now survives in patches of a few dozen plants). Revisit with `R_max` and
  `K_half`.
- Evidence map corrected: the seedling rust evidence (*R. psidioides*
  `seedling_survival_infected`, seedlings die at the cotyledon stage; *R. rubescens*
  `seedling_sucker_survival`, all seedlings and suckers killed by rust) was linked to
  `juv_decline_dose_response`. It is rust mortality, so it now targets `rust_dose_response` (its
  juvenile age terms); the *R. rubescens* row also informs `sucker_rate`. Using it for juvenile
  decline as well would count the same deaths twice.

**T28. Recruitment priors for R. rubescens and R. psidioides** [decided, 2026-12-04]
Set by the user 2026-12-04:

| Field | *R. rubescens* | *R. psidioides* | *M. nodosa* |
|---|---|---|---|
| `R_max` | 1000 [500, 2000] | 2000 [1000, 4000] | 1000 (E2) |
| `K_half` | 4000 [2000, 8000] | 4000 [2000, 8000] | 4000 (E2) |
| `shade_dose_response` | off (max_effect 0 [0, 0.95]) | off | off (T7) |
| `selfing_rate` | 0.05 [0, 0.2] | 0.05 [0, 0.2] | 0.10 (E2) |

- No recruitment data for either species. With the T26 longevity priors and the *M. nodosa*
  recruitment values, 300-yr runs with no rust and no fire from N0 = 10000 (one seed each, run
  2026-12-04): *M. nodosa* ~10,800-13,000 plants; *R. rubescens* ~14,000; *R. psidioides* ~4,400.
  *R. psidioides* at R_max 2000: ~11,000; at 3000: ~17,500. [assumption] `R_max` for
  *R. psidioides* is doubled so the pre-rust stand holds near N0, because its stems turn over about
  four times as fast. This scales to stand size (a run setting); it is not a fit to a calibration
  target (rule 4).
- Shade suppression off: juvenile decline already acts through the species' own canopy (T27);
  turning both on would add a second density effect with no data for either.
- Selfing: no breeding-system data for either species. *R. psidioides* is visited by a diverse
  assemblage of small generalist insects (Williams 2018); outcrossing is probably widespread in
  Myrtoideae, though some species self. The user set 0.05 [0, 0.2], a little below *M. nodosa*,
  with reference to their *M. nodosa* mating-system estimates; to update later.
- Later items: (1) pollen moved between stems of one genet is in effect selfing (geitonogamy),
  and `selfing_rate` does not count it for clonal species; (2) `R_max`, `K_half` and the canopy
  `half_sat` values are scaled to a shared N0 of 10000, while *R. psidioides* now survives in
  patches of a few dozen plants. Decide stand size per species before the range runs.

**T29. Two corrections to the clonal stage; clonal priors for R. rubescens and R. psidioides** [decided, 2026-12-04]
*Corrections* (found in no-rust, no-fire test runs while setting the priors; approved by the user
2026-12-04). Both change T17 behaviour in clonal mode only; *M. nodosa* is unaffected.
1. **The rootstock hazard applied to seedlings.** `clonal_rootstock_step()` applied
   `rootstock_hazard_no_canopy` to every genet without a mature ramet, including each seedling's
   own genet before it first flowered, and killed its stems with the rootstock. That was an extra
   juvenile hazard (about 40% more deaths before first flowering at 5 yr with a hazard of 0.1):
   with all sucker rates 0, an *R. psidioides* clonal stand settled at ~7,000 stems against
   ~11,000 without clonal mode. The hazard stands for reserves running down after the canopy is
   lost (design note 3.3), which a never-matured seedling does not have. It now applies only to
   established genets (those that have had a mature ramet; founders count), the same rule T17
   already used for keeping a bare rootstock. After the fix the two runs agree (~11,000).
2. **The sucker pulse followed every stem death.** `n_killed` counted all of a genet's ramets that
   died the year before, including juveniles and young suckers. Each sucker that died young then
   spawned more, so a pulse near 1 nearly refilled itself (no-rust *R. psidioides* stands of
   24,000-31,000). The design describes the pulse as a response to canopy loss (fire, rust
   dieback, slashing); suckering from a canopy-less rootstock is already covered by
   `sucker_rate_rootstock`. Only mature ramets killed now count.
Code `R/clonal.R`; tests in `tests/testthat/test-clonal.R`; design note and architecture amended.

*Priors* (set by the user 2026-12-04). No species has rate data for any of these; all are priors
for Phase 5 to fit or check, and each row's note gives its reason.

| Field | *R. rubescens* | *R. psidioides* |
|---|---|---|
| `clonal_founder_genets` | 5000 [1000, 10000] | 2000 [500, 10000] |
| `sucker_rate` | 0.01 [0, 0.05] | 0.02 [0, 0.1] |
| `sucker_pulse` | 0.5 [0, 2] | 0.5 [0, 2] |
| `sucker_rate_rootstock` | 0.2 [0, 1] | 0.5 [0.1, 2] |
| `rootstock_fire_survival` | 0.8 [0.5, 0.95] | 0.8 [0.5, 0.95] |
| `rootstock_hazard_no_canopy` | 0.1 [0.02, 0.3] | 0.2 [0.05, 0.5] |

Reasons:
- **The two species differ in how clonal they are.** *R. rubescens* recovers mainly from seed,
  with a few suspected clonal clumps (2 of 3 persist; Fensham et al. 2025) and suckers that rust
  kills (A. Carnegie in litt. 2016). So it has many genets (2 stems each on average) and low
  sucker rates. *R. psidioides* grows in patches of a few dozen plants. By 2018, 61% of 66
  populations persisted only as root suckers and 23% were gone (Fensham et al. 2020). So it has
  fewer, larger genets (5 stems each) and a stronger rootstock floor.
- **Pulse below 1.** With the pulse at or above ~1, each lost mature stem is about replaced by
  suckers. That would make both species near-immune to stem loss, which contradicts the observed
  declines.
- **Fire.** Both resprout after fire (Pegg et al. 2025; *R. psidioides* n = 1). After the 2019/20
  fires, 17 of 79 *R. rubescens* trees were dead in walkthrough surveys. That is whole plants, not
  rootstocks after total stem loss, so it informs the prior rather than sets it. The upper bound
  0.95 sits above the ~0.85 implied for *U. australis* (>= 5 of 34 burnt genets lost).
- **Rootstock persistence.** A hazard h means a mean persistence of 1/h years without a mature
  stem: ~10 yr (3-50) for *R. rubescens*, ~5 yr (2-20) for *R. psidioides*. The *R. psidioides*
  rate and hazard are the parameters the 2018 sucker-population figures will fit (Phase 5), so
  their ranges are wide.
- **Effect on the pre-rust stand** (300-yr runs, no rust, no fire, N0 = 10000, one seed each,
  T26-T28 priors): *R. rubescens* ~15,000-17,000 stems (~14,000 without suckers);
  *R. psidioides* ~17,000-19,000 (~11,000 without). Suckers add to seed, and each mature stem
  that dies leaves a rootstock that suckers for a while. The rates were chosen as low values
  consistent with the evidence, not tuned to a stand size. The larger stand is accepted; stand
  size per species is decided before the range runs (T28).
Evidence map: `rootstock_fire_survival` also linked to `post_fire_mortality`;
`clonal_founder_genets` to `local_population_size` and `surviving_clonal_clumps`;
`sucker_rate_rootstock` to `root_sucker_height_before_infection`; `rootstock_hazard_no_canopy`
targets `populations_reduced_to_suckers_2018`.

**T30. Rust and damage priors for R. rubescens and R. psidioides** [decided, 2026-12-07]
Set by the user 2026-12-07. The same priors for both species: they are more alike than either is
to *M. nodosa*, and Phase 5 fits each to its own data (T20, decision 5). Each row's note gives its
reason and evidence rows.

| Field | Prior | *M. nodosa* |
|---|---|---|
| `rust_site_sd` | 1 [0, 3] | 0 (interim fit ~2, V6) |
| `rust_dose_response` age_peak | 0.9 [0.5, 1] | 0.3 [0.1, 0.6] |
| age_floor | 0.01 [0, 0.05] | 0.025 [0, 0.1] |
| age_half_sat | 2 [1, 5] yr | 2 [1, 8] |
| age_hill | 4 [1, 8] | same |
| resprout max_effect | 0.5 [0.2, 0.9] | 0.53 (V4, 0.32-0.78) |
| resprout half_sat | 0.2 [0.05, 1] | same |
| `damage_gain_dose_response` | saturating; max_effect 0.9 [0.5, 1]; half_sat 0.2 [0.05, 1]; hill 1 (inactive) | (instant mode) |
| `damage_recovery` | 0.85 [0.5, 0.95] | (instant mode) |
| `damage_mortality_dose_response` | sigmoid; max_effect 0.6 [0.2, 0.95]; half_sat 0.8 [0.6, 0.95]; hill 8 [2, 16] | (instant mode) |

Reasons:
- **Young plants.** Seedlings die at the cotyledon stage, and all seedlings and suckers are killed
  (Pegg et al. 2014; Carnegie in litt. 2016); suckers are infected by ~30 cm. Both are rated
  Extremely Susceptible. Hence a high `age_peak` that falls within the first few years.
- **Adults die by damage.** In damage mode the memoryless hazard is kept for young plants (T19,
  decision 2), and adults die mainly through crown loss, so `age_floor` is low.
- **Resprouts.** Post-fire reshoots were 66-100% infected (Pegg et al. 2025); for *R. psidioides*
  resprouting gives no escape. Centred on the *M. nodosa* calibration, with the upper bound raised.
  This is the term through which fire modulates rust impacts; it is revisited with the fire block.
- **Damage gain.** Untreated Olney trees held damage at ~0.76-0.83 (transparency 0.83-0.88 with a
  0.30 baseline) against recovery of ~0.85, which needs an annual gain of ~0.8 at the anchor. A
  linear form cannot reach that (max_effect <= 1, mean effective susceptibility ~0.56), so the
  gain saturates.
- **Recovery.** The fungicide-treated Olney trees recovered ~0.8-0.95 of their damage per year
  (T20), the best evidence for any parameter here. [decision] The range is [0.5, 0.95], from these
  data. This replaces T19's condition that the range include 0, which was written before the Olney
  data were extracted.
- **Damage death.** Fully defoliated Olney trees stopped flushing and were dead within ~8 months;
  hence a threshold-like (sigmoid) risk, halfway at 80% crown loss.
- **Site spread.** Deaths at only 18 of 43 *R. rubescens* sites; *R. psidioides* sites ~50-100%
  dead. Fitted to the per-site tables (Carnegie et al. 2016, Tables 2 and 4).
Check (one run each, all priors to T30, rust from a stand at its no-rust level, pressure 1, the
anchor level; run 2026-12-07): mature stems dead after ~3.5 yr ~41% (*R. rubescens*) and ~45%
(*R. psidioides*); mean crown damage ~0.7 (transparency ~0.78). Observed: Olney stand 53% in < 4 yr,
*R. rubescens* range-wide 12% (many sites at lower pressure), mean transparency 0.76;
*R. psidioides* 57% at 3.5 yr, transparency 0.95. The right order of magnitude, somewhat low;
nothing was adjusted to match (rule 4); fitting is Phase 5.

**T31. Fire priors and fire exposure for R. rubescens and R. psidioides** [decided, 2026-12-07]
Set by the user 2026-12-07. The fire machinery is the *M. nodosa* one (D3; T23): a fire reaches the
stand with probability f (its size), burns a share `fire_stand_cover`, kills older plants up to a
ceiling `fire_kill_scalar` × f, and survivors resprout for `resprout_yrs_base` years plus a
rust-dependent delay.

| Field | *R. rubescens* | *R. psidioides* | *M. nodosa* |
|---|---|---|---|
| `fire_kill_scalar` | 0.3 [0.1, 0.6] | same | 0.30 (fixed) |
| `fire_stand_cover` | 0.9 [0.5, 1] | same | 0.9 (fixed) |
| `fire_kill_half_sat` | 2 [1, 5] yr | same | 2 [1, 5] |
| `fire_kill_hill` | 2 [1, 4] | same | 2 [1, 4] |
| `resprout_yrs_base` | 2 [1, 4] yr | same | 2 (fixed) |
| `fire_exposure` | 0.5 [0.2, 1] | 0.5 [0.2, 1] | (absent: 1) |

Evidence: the 2019/20 fires only (Pegg et al. 2025). *R. rubescens*: 17 of 79 trees dead in
walkthrough surveys (Lamington 2/20, Mt Barney 1/10, Main Range 14/49), reshoots 66-100% infected;
*R. psidioides*: one resprouting plant, reshoots all infected. These are one-off counts, not rates.
A tree counted dead combines fire kill of the stem, rootstock loss (T29) and rust deaths of the
resprouts (T30), so the counts are a Phase 5 target, not the value of any one parameter.
Reasons:
- Kill and cover: centred on *M. nodosa*, whose values were fixed judgements (D3). The ranges are
  wider: thin-barked rainforest trees may be killed more easily, and rainforest margins burn
  patchily.
- `resprout_yrs_base` also sets how long resprouts carry the extra rust risk (T30). This is where
  fire modulates rust impacts: a longer window means more post-fire rust deaths.
- Fire exposure (T15): the cell fire rates come from the whole cell's fire history, mostly drier
  sclerophyll forest. Both species grow in littoral, warm temperate and subtropical rainforest and
  wet sclerophyll forest (NSW BioNet profiles), which burn less often. New evidence rows
  `habitat`. [assumption] 0.5 is a judgement, set by the user for now; the range reaches 1.
  The same value for both: *R. psidioides* was first given 0.3, then set equal to *R. rubescens*
  because little evidence motivates a difference. It is a pioneer of rainforest margins and
  regrowth (NSW TSSC 2019), where fire may reach more often than in rainforest interiors, which
  argues against a lower value.
[open] Revisit both exposure priors with vegetation-specific fire rates: the user's separate
fire-rust project is analysing fire frequency by vegetation type (FESM fire extent and severity
mapping, etc.). PLAN.md Phase 5 item.

**T32. Flowering and fruit suppression priors for R. rubescens and R. psidioides** [decided, 2026-12-07]
Set by the user 2026-12-07; the same for both species. Flowering is driven by crown damage D
(`rust_flower_driver: damage`, T21, T24), so suppression persists while the crown stays damaged;
fruit loss on flowering plants is driven by the year's rust pressure, and mothers are weighted by
fruit success (T21).

| Hook | Form | max_effect | half_sat | hill |
|---|---|---|---|---|
| `rust_flower_dose_response` (x = D) | sigmoid | 0.95 [0.5, 1] | 0.5 [0.3, 0.8] | 4 [2, 8] |
| `rust_recruit_dose_response` (x = pressure × eff_susc) | saturating | 0.95 [0.5, 1] | 0.1 [0.02, 0.5] | 1 (inactive) |

Evidence: *R. psidioides* no mature fruit since rust arrived and no flowering or seed since 2010
(Fensham et al. 2020; Carnegie et al. 2016 pers. comms). *R. rubescens*: at Tucki Tucki all fruit
on untreated branches was infected and none matured (G. Pegg in litt. 2016); severe decline in fruit
production since 2012 (low confidence); the Olney trial trees produced no flowers or fruit (weak:
possibly below reproductive size). Both fruit in summer, the warm, wet rust season; per the design
note (4.4) phenology is absorbed into these priors, and it supports strong fruit loss for both.
Reasons: buds form on healthy growth, so flowering suppression stays low until much of the crown is
lost, then becomes near-total (sigmoid in D). Fruit is infected directly and fails even on trees
that keep their crowns, so loss saturates at moderate pressure (low half_sat).
Check (one run each, all priors to T32, pressure 1; run 2026-12-07): once crowns are damaged
(mean D ~0.7), ~70-77% of eligible plants are kept from flowering and flowering plants keep ~20% of
their fruit; recruits fall from ~820 to 50-130 a year (*R. rubescens*) and ~1,550 to 50-300
(*R. psidioides*), before rust kills most seedlings. Strong, but short of the observed "no fruit"
for *R. psidioides*; fitting is Phase 5 (targets in the design note, 4.5). The mature count is
unchanged (A4).

**T33. Assessment windows and range box for R. rubescens and R. psidioides; settings cited by CSV row** [decided, 2026-12-07]
Set by the user 2026-12-07.
- **Windows.** The T11 checks want the generation-time window >= 3 T_g and the spin-up before it
  >= 5 T_g. *R. psidioides* (expected T_g ~15 yr, 10-25 across the T26 priors) keeps the
  *M. nodosa* windows (E4): spin-up from 1600, window 1810-1910, i.e. >= 4 T_g and >= 8 T_g at
  25 yr. *R. rubescens* (expected ~34 yr, 18-48) needs longer ones: spin-up from 1300, window
  1660-1910 (250 yr), i.e. >= 5 T_g and >= 7.5 T_g at 48 yr. The *M. nodosa* window would be only
  ~2 T_g at the top of its range. Each run still checks its own windows (T_g also counts sucker
  parents, T17).
- **Range box** (occurrence download only): 148-155 E, 38-23 S for both, the *M. nodosa* box with
  the northern edge moved from 24 S to 23 S to pass Bundaberg. Distributions (NSW BioNet profiles;
  new `distribution` evidence rows): *R. rubescens* from Batemans Bay (~35.7 S) to inland of
  Bundaberg (~24.9 S); *R. psidioides* from Broken Bay (~33.6 S) to Maryborough (~25.5 S).
- **Loader fix.** The schema allows a setting as `{cite, row}` (value from that CSV row), and
  `scripts/csv_to_yaml.R` writes the assessment and range-box settings that way (T22), but
  `species_config()` read those two blocks without the CSV lookup (only the validation file had
  it), so a cited setting failed with "cited file not found". *M. nodosa* writes them inline, so
  this never showed. Both blocks now get the lookup (`R/species_config.R`); a test builds both
  Rhodo- species files from the CSV and loads them.
With these rows neither species has a gap left: both files build and pass the loader (not yet
written to `species/`; the next PLAN item).

**T34. Species files for R. rubescens and R. psidioides; smoke test** [done, 2026-12-07]
`species/r_rubescens.yaml` and `species/r_psidioides.yaml` written by `scripts/csv_to_yaml.R`
(55 parameters each; every value cites its CSV row or is a prior with its range and reason). Do
not edit them by hand: change the CSV rows and regenerate.
Smoke test (`tests/testthat/test-species-smoke.R`): each species loads, runs 50 years at a small
stand (N0 400, with R_max, K_half, the canopy half_sat values and founder genets scaled from
N0 10000, notes T1), persists without rust, loses mature plants once rust arrives (year 20),
shows crown damage and flowering suppression, survives a forced fire (fire kill, resprouting and
rootstock paths), and writes the clonal, damage and reproduction census columns.
Full-size check (N0 10000, rust from year 20, one seed each; 2 s per run): no-rust stands grow
from ~8,700 to ~10,800 mature stems (*R. rubescens*) and ~7,000 to ~10,500 (*R. psidioides*) over
19 years, towards the larger clonal equilibria of T29. With rust, mean crown damage ~0.7 within a
year, 61-77% of eligible plants kept from flowering, flowering plants keep ~20% of their fruit,
seed recruits fall from ~700-1,400 to under 10 a year by year 40, and mature stems fall ~98% in
30 years (both species). Sucker pools persist: rootstock-only genets peak at ~3,100
(*R. rubescens*) and ~3,100 (*R. psidioides*) a few years after rust, then decline. A forced fire
10 years after rust kills ~1,350-1,700 stems; suckering rises the next year. No stochastic fire
occurred in 50 years at the default exposure (yearly chance ~1%). These are smoke checks, not
calibrated results: Phase 5 fits the priors.

**T35. First Olney validation run (R. rubescens, priors only)** [done, 2026-12-07]
Fix first: `runner/olney_validation.R` predated the clonal stage and carried only the plants and
genotypes from year to year, so a clonal species stopped with "clonal run continued from a state
without genets". It now carries the clone table too (`OLNEY_STATE`); a test runs the runner in
clonal mode.
Run: `species/r_rubescens.yaml` at its prior centres, 20 replicates, rust pressure 1 (the shared
anchor level; the Olney cell's own SDM pressure is not yet computed, as the species has no site
table), trial trees aged 3-15 yr (an assumption standing in for the 0.5-4 m height range; the
age-height link is a species prior), healthy baseline 0.32 (within [0.30, 0.35], T20). Mean crown
transparency, model median (10-90% over replicates) against the trial's August values:

| Arm | Aug 2011 | Aug 2012 | Aug 2013 | Aug 2014 |
|---|---|---|---|---|
| Untreated, model | 0.77 (0.75-0.79) | 0.83 (0.80-0.87) | 0.85 (0.83-0.88) | 0.87 (0.81-0.92) |
| Untreated, observed | 0.66 | 0.84 | 0.88-0.90 | 0.93 |
| Treated, model | 0.77 | 0.41 (0.38-0.51) | 0.36 (0.33-0.46) | 0.37 (0.32-0.46) |
| Treated, observed | 0.66 | 0.36 | 0.30-0.34 | 0.44 |
| Partially treated, model | 0.77 | 0.41 | 0.55 (0.50-0.63) | 0.83 (0.76-0.88) |
| Partially treated, observed | 0.66 | 0.36 (pooled with treated) | 0.31-0.33 | 0.66 |

Stand mortality by Oct 2014 (untreated run): median 0.48 (0.43-0.50); observed 0.53.
Reading: with no fitting, the untreated trajectory, the treated arm's recovery and stand mortality
are close. Three differences:
1. The start (Aug 2011) is too damaged (0.77 against 0.66): one full model year of rust before the
   trial, where rust was detected in Oct 2010 and so acted for under a year.
2. The partially treated arm rises a year early (0.55 against ~0.32 in Aug 2013). Protection ended
   in Jun 2013, two months before the end of model year 2012, and the model applies that
   unprotected share at once. The trial showed no change for ~6 months. This is the sub-annual lag
   T19 left open; an annual step cannot show it.
3. The partially treated arm overshoots in Aug 2014 (0.83 against 0.66).
Not adjusted (rule 4).
[decision, 2026-12-07, user] **Olney is held out entirely as a validation** in Phase 5: none of its
arms, nor its stand mortality, is a calibration target. The fit uses the other targets (site
mortality tables, Table 10 resurveys, *R. psidioides* declines and sucker populations), and the
fitted model is then checked against all of Olney. If that check is poor, fitting to Olney will be
reconsidered; doing so would cost its value as an independent test. Caveat: the T30 priors already
used Olney to set the `damage_recovery` range ([0.5, 0.95], from the treated arm) and to centre
`damage_gain` (from the untreated level). Olney is therefore not wholly independent of the priors;
it remains independent of the fit.

**T36. Calibration targets for R. rubescens and R. psidioides** [done, 2026-12-07]
Design: `docs/design_calibration_targets.md` (approved by the user, all recommended options).
Code: `scripts/targets.R` (`observed_targets()`, `survey_stats()`); tests in `test-targets.R`.
- Statistics. *R. rubescens*: per-site % dead in 2014 (mean, share with none, share ≥ 20%),
  share of 2014 survivors dead by 2016 at the 5 Table 10 sites, mean crown transparency.
  *R. psidioides*: per-site % dead (mean, share with none, share ≥ 90%), 2018 shares of 66
  populations extinct or reduced to suckers, mean crown transparency, fruit success after 2012.
  Observed values are read from the calibration_target rows and
  `data/validation/carnegie2016_site_mortality.csv`, not typed in.
- Olney held out (T35) includes Olney SF 1 in Table 2 (the trial stand, 53.3%): S1 uses 42 sites,
  mean 8.1%. With it gone only one site is ≥ 50%, so the tail statistic is ≥ 20% (6/42).
- Observation model: one small simulated stand per survey site; 20 stems sampled per site among
  those alive when rust arrived and aged ≥ 3 yr at the survey; survey = end of model year 2013,
  resurvey 2015, population status 2017. The simulated statistics are computed from the same
  numbers of sites, trees and populations as the surveys, so they carry the same sampling error.
- [prior] **Age 3 yr [2, 5] stands in for "over 0.5 m"**: the surveys sampled trees over 0.5 m and
  the model has no height. 3 yr is the lower end of the Olney tree-age assumption (T35); the
  range spans fast and slow early growth of rainforest shrubs. To vary in the sensitivity analysis.
- Decisions (user): *R. rubescens* site pressures drawn from the SDM pressures of the species'
  occupied cells (needs its spatial pipeline run); about 200 plants per survey site and a few dozen
  mature plants per *R. psidioides* population, stand-size values scaled to each; Morris screening
  first, then 8–12 parameters fitted by rejection ABC, the rest at prior centres until Phase 6.

**T37. Spatial pipeline for R. rubescens** [done, 2026-12-08]
For the Phase 5 site pressures (T36, decision 2a).
- `MNSIM_SPECIES` (environment variable) overrides `config/run_defaults.yaml`'s species, so the
  spatial scripts run for another species without editing that file
  (`MNSIM_SPECIES=r_rubescens Rscript spatial/01_...`). The ALA email is read from `ALA_EMAIL`
  instead of being written in the scripts.
- Occurrences (ALA, 2026-12-07): 17,176 records, 13,625 after cleaning, 583 occupied 0.1° cells,
  Batemans Bay to Gympie (the three ACT records are at Jervis Bay).
- Fire tables: 439 new cells added (814 in total); the existing rows are unchanged (the tables only
  gained rows). The Queensland fire downloads are an earlier copy whose area (147.9, -29.3, 154.2,
  -23.9) covers the cells that need them (148.1, -29.2, 153.7, -24.1); they carry no recorded area,
  hence the warning.
- Site table (`spatial/data/r_rubescens/site_params.csv`): median fire interval 30 yr (3-59),
  wildfire in 58% of cells.
- **Rust pressure is nearly uniform across the range.** The SDM is close to saturated in the
  species' coastal range (median suitability 0.990, anchor cell 0.993): 381 of 583 cells are
  within 1% of the anchor pressure (0.70), and 35 (6%) are below 0.65 (minimum 0.33, at the
  inland and southern edges). Drawing survey-site pressures from occupied cells (T36) therefore
  puts most sites at about the anchor level; the persistent site effect (`rust_site_sd`, T30)
  carries most of the between-site spread in the fit.

**T38. Survey-site runner and first benchmark (Phase 5)** [done, 2026-12-08]
Code: `runner/survey_sites.R` (`simulate_survey()`), tests in `test-survey-sites.R`. It builds the
inputs of `survey_stats()` (T36) for one parameter set.
- Each survey site, and each *R. psidioides* status population, is its own stand with its own
  seed: a 100-yr spin-up before rust, then the survey years (rust from model year 2010).
- Site pressure and fire: each site draws a cell from the species' site table, weighted by
  records as in the range ensemble (T37, T39). The cell sets the fire regime for both species.
  In mode sdm (*R. rubescens*) it also sets the rust pressure; in mode constant (*R. psidioides*,
  T24: no climate predictor of infection) the species' anchor-level pressure is kept
  (`cell_rust = FALSE`). Then the persistent site effect. (A first version gave *R. psidioides*
  the species' default fire values, as it had no site table; changed so both species take fire
  from real cells.)
- Surveyable stems: alive at the end of 2009, and aged ≥ 3 yr at the survey (or at death, if they
  died), so a dead stem counts only if it had reached 0.5 m. Seedlings and suckers that start
  after rust are not surveyed.
- [assumption] **Stand sizes** (decision 3):
  - Survey sites: N0 = 100, which settles at about 130-260 plants before rust (median ~190).
  - Status populations: N0 = 30, about 30-50 mature plants before rust ("a few dozen").
  - Stand-size values are scaled to N0, as in the smoke test (`scale_stand()`, moved here from
    the test).
- [assumption] **Healthy crown transparency 0.32 for both species**, as in the Olney run (T20,
  [0.30, 0.35]). No baseline is reported for *R. psidioides*. Its observed mean (0.949) is
  dominated by dead trees scored 1, so the baseline matters little there.
- First look at the prior centres (one draw, not a fit):
  - *R. rubescens*, 42 sites: mean dead per site 0.42 against 0.08 observed; no site without
    deaths (0.60 observed).
  - *R. psidioides*, 18 sites and 66 populations: mean dead per site 0.59 against 0.44; no
    population extinct or reduced to suckers (0.23 and 0.61 observed); fruit success 0.22
    against 0.

  The *R. rubescens* priors put far more mortality at 3.5 yr than the surveys show (as the T30
  check runs suggested). The fit has to move the damage terms or the site effect a long way.
- **Benchmark** (laptop, one core):
  - One draw takes about 83 s (*R. rubescens*) and about 170 s (*R. psidioides*).
  - 10,000 draws would take about 230 and 480 core-hours: 1-2.5 days on 8 cores.
  - The 100-yr spin-up is ~95% of the time (2.7 s per site, 0.13 s without it). Sharing
    spin-ups across draws (as `runner/pegg_sites.R`) would cut this about twentyfold, at the
    cost of holding the pre-rust stand at the prior centres.
  - [decision, 2026-12-08, user] **Every draw runs its own full spin-ups**, to keep the fit
    clean: no stand is shared between draws, so every drawn parameter acts on the stand before
    rust too. The ABC is therefore a multi-day job on a multi-core machine.

**T39. Spatial pipeline for R. psidioides** [done, 2026-12-08]
Run as for *R. rubescens* (T37), so that its survey sites take fire regimes from real cells
(T38).
- Occurrences (ALA, 2026-12-08): 3,037 records, 1,975 after cleaning, 279 occupied cells, about
  Gympie to the Central Coast.
- [open] A few isolated southern and inland records (near Sydney, Kiama, the upper Hunter) may
  be plantings. They are kept for now; check before the range runs.
- Fire tables: 21 new cells (835 in total; the ranges overlap almost entirely). The existing rows
  are unchanged.
- Site table: built in mode constant, so the pressure is 0.70 in every cell. Fire is milder than
  the species' default values (annual probability 0.02, burnt fraction 0.6): median annual
  probability 0.021 (0.012-0.265), median burnt fraction 0.23, fire interval median 48 yr.
  Wildfire is recorded in 43% of cells.

**T40. Morris screening of the calibration statistics** [done, 2026-12-08]
Code: `runner/morris_survey.R`; tests in `test-morris-survey.R`. Design note decision 4 (T36).
- Each design point is a whole simulated survey (`simulate_survey()`, T38: every site with its own
  full spin-up), scored with `survey_stats()`.
- Factors: the 44 numeric priors with a range per species. Left out:
  - choice priors (dose-response forms);
  - `fire_prob_annual` and `fire_p_fimp`, which each site takes from its cell.
- Morris OAT design on the unit scale (r = 10, 4 levels; 450 surveys per species), mapped to each
  prior's [min, max]. Each elementary effect is the change over a step of the full prior range,
  so effects compare across parameters. Integer fields are rounded.
- Common random numbers: every design point uses the same master seed (same cells, site-effect
  normals and stem samples), so differences come from the parameters.
- Ranking: per statistic, mu* divided by the statistic's sd over all runs; the score is the
  mean over statistics. Output `results/morris_survey/<sp>/` (not in git): `morris_ee.csv`,
  `morris_rank.csv`, `morris_runs.csv`.
- Phase 5 approach discussed with the user:
  - Stage 1: about 1,000 prior draws per species, run locally (prior-data conflict, informative
    statistics, tolerances).
  - Stage 2: ABC-SMC from those draws on a bigger machine, with regression adjustment.
  - With 5-7 statistics, some fitted parameters will stay near their priors; those, where they
    move the IUCN category, are the fieldwork priorities (PLAN Phases 5-6).

**T41. Survey unit: clumps, whole-plant death; background mortality too high** [decided, 2026-12-08]
- Morris (T40) result: no draw in the priors reproduces the *R. rubescens* surveys. 60% of sites
  had no dead tree among 20 (model at most 12%), and the lowest simulated mean dead per site was
  0.098 against 0.081 observed. *R. psidioides* also has too few sites without deaths (0.17 observed,
  model at most 0.06).
- Check: one survey at the prior centres with rust switched off (`rust_arrival_year = Inf`). Mean
  dead per site, 2009-2013: *R. rubescens* 0.11 (stems aged >= 3 yr) and 0.12 (>= 10 yr);
  *R. psidioides* 0.28. Background death alone exceeds the observed total for *R. rubescens*. The
  cause is the constant stem hazard 1/`weibull_lambda` (`weibull_k` = 1): 2.5%/yr at lambda 40,
  6.7%/yr at lambda 15. Sites with no dead among 20 trees at the observed 60% need about 2.5%
  dead per tree over the 4 yr, about 0.6%/yr from all causes.
- [decision, user] **The surveyed unit of a clonal species is the clump (genet), and it is dead
  only when the whole plant is dead** (`clump_survey()` in `runner/survey_sites.R`): a clump is
  surveyable if it has a surveyable stem (T38), dead when it has no living stem aged >= 3 yr
  (stems started after rust count; a bare rootstock is not visible), and its transparency is
  the mean over its surveyable stems. Applies to both species.
- Effect: small. After a 100-yr spin-up nearly every genet has one stem (about 170 clumps among
  about 180 stems per site): seedlings start genets, and suckering is rare at the prior centres.
  No rust: mean dead 0.11 (*R. rubescens*), 0.24 (*R. psidioides*). So the counting unit does not
  explain the gap; the background death rate does.
- [decision, user, 2026-12-08] **Raise the `weibull_lambda` priors** (rather than score only
  rust-caused deaths): *R. rubescens* 150 yr [40, 400] (was 40 [20, 80]); *R. psidioides* 20 yr
  [10, 60] (was 15 [8, 30]). Rows in `data/rust_species_params.csv`; species files rebuilt.
- Check, no rust, 42 *R. rubescens* sites: mean dead per site 0.049 and 0.035 at lambda 150 and
  400, sites with no dead 0.40 and 0.50 (0.60 observed with rust). The rest of the background
  death (~3.5% in 4 yr) is senescence, shading and juvenile decline. At lambda 150 the stand
  settles at ~290 plants before rust (~180 at lambda 40), as R_max was set with the old lambda
  (T28); it is a prior, left to the fit. With rust at the prior centres, mean dead is still 0.41.
- [open] Longer lambda lengthens the generation length: *R. rubescens* only has a lower bound
  (>= 30-40 yr), but *R. psidioides* upper values may exceed the committee's <= 20 yr. Check the
  posterior's generation lengths.

**T42. Stage 1 of the fit: prior-predictive survey draws** [run, 2026-12-09; misfit found]
Code: `runner/prior_survey.R`; tests in `test-prior-survey.R`. Decided with the user after the
Morris re-run (T40, T41; summary page shared with the user 2026-12-08).
- Morris re-run (clumps, raised lambda): the rust-damage terms still lead both species (damage
  gain half-saturation first); fire and resprout terms are last. *R. psidioides* fruit success is
  driven by rust on recruitment, extinct and sucker-only populations by `sucker_rate_rootstock`.
  Every observed statistic is now inside the simulated range except *R. psidioides* fruit success
  (0 observed, lowest 0.04). Failed runs: 0 of 450 (*R. rubescens*), 6 of 450 (*R. psidioides*).
- [open] Tension in both species: the observed crowns are heavily damaged while only part of the
  plants have died (deaths lag damage). The Morris runs with the right mortality have healthier
  crowns. The prior draws test whether any parameter set gives both; if none does, the damage-
  to-death structure is revisited with the user before fitting.
- Fit set (Morris): both species damage gain (half_sat, max_effect), damage-to-death (half_sat,
  hill, max_effect), `rust_site_sd`, senescence max_effect, `damage_recovery`; plus
  `age_first_flower_mean` and `R_max` (*R. rubescens*), rust on recruitment (half_sat,
  max_effect) and `sucker_rate_rootstock` (*R. psidioides*).
- Draws: all 44 ranged priors, uniform on their ranges (the parameters outside the fit set are
  drawn too, so their uncertainty is carried into the reference table rather than fixed at the
  centres). Each draw has its own RNG stream and survey seed, so draws are independent and the
  table can be extended. Draws that cannot be scored (stands lost before rust) are kept with
  their message and rejected.
- 1,000 draws per species on 8 cores (about 2.5 h and 5 h). The `abc` package is installed
  (Matrix 1.6-5 from the CRAN archive, as current Matrix needs a newer R).
- **Result (2026-12-09): no draw reproduces the surveys.** 999 of 1,000 draws scored per species;
  none is within 0.2 of the observed value on every statistic.
  - *R. rubescens*: the observed share of sites with no dead (0.595) is above every draw (max
    0.548), and the observed 2014-2016 deaths among survivors (0.371) are in the top 10%. Among
    the 146 draws with mean dead < 0.12, deaths among survivors reach at most 0.157.
  - *R. psidioides*: fruit success 0 is below every draw (min 0.07); extinct populations (0.23)
    and sucker-only populations (0.61) are above 98-99% of draws; sites with no dead (0.167)
    above all.
  - Common pattern: the field shows mortality accelerating over the years after arrival (*R.
    rubescens* 8% dead by 2014, then 37% of survivors in two years at the resurvey sites; *R.
    psidioides* 44% dead by 2014, then 84% of populations without a mature plant by 2018). In
    the model, damage reaches its balance of gain and recovery within ~2 yr (recovery >= 0.5/yr,
    from the Olney fungicide arm), so the death rate plateaus instead of rising.
  - Checked and not enough: a rust ramp (`rust_ramp_years` 3 or 6, existing T18 setting) lowers
    early deaths but also later ones; choosing the simulated resurvey sites to match the observed
    2014 mortality of the five Table 10 sites (mean 0.26, against 0.08 over all 42 sites, so they
    were not typical) raises deaths among survivors only from ~0.05 to ~0.12.
  - [open] Options for the user: a structural change so death risk builds with the duration of
    damage (hazard accumulation; needs a design note, CLAUDE.md rule 7), and changes to the
    observation model (resurvey sites matched on 2014 mortality; *R. psidioides* fruit as "any
    mature fruit" rather than mean success of flowering plants).

**T43. Damage memory: death risk that builds with the duration of damage** [built 2026-12-09; removed 2026-12-11, see T48]
Design note `docs/design_damage_memory.md`, approved by the user 2026-12-09 with its section 4
choices (prior [0.15, 1] for both Rhodo- species; M survives fire; new plants start at 0; M. nodosa
unchanged in instant mode; census mean_memory). Code: `R/mortality.R` (`has_damage_memory()`,
`update_rust_damage()`, `nominate_deaths()`), new rows in `R/recruitment.R` and `R/clonal.R`,
census in `R/census.R`; schema default 1 (left out of the list). Tests: `test-damage-memory.R`. Chosen by the user from the T42
options (option 1). Each plant carries a running average M of its crown damage
(`damage_memory`, the share of the gap closed each year); rust death risk is taken from M
instead of D. At `damage_memory = 1` it is today's damage mode exactly; *M. nodosa* (instant
mode) unchanged.
- [parked, user 2026-12-09] T42 option 2 (observation-model refinements: resurvey sites matched
  on 2014 mortality; *R. psidioides* fruit as "any mature fruit seen") is noted in the design
  note's section 6 for a later tidy-up; expected to make little difference.
- First check on earlier draws: memory lowers early deaths, as intended. In draws whose damage-
  to-death threshold sits above the damage plants reach (e.g. *R. rubescens* draw 708: half_sat
  0.87, mean D 0.56), there are few rust-damage deaths and memory changes little. The joint fit
  is left to the repeated prior run: 1,000 draws per species with `damage_memory` drawn
  (`results/prior_survey_t43/`), started 2026-12-09.
- Result (2026-12-09): memory changes the fit very little. Still no draw within 0.2 of every
  statistic. *R. rubescens*: among draws with 2014 mortality < 0.12, the resurvey deaths among
  survivors (S2) reach 0.29 at most (90th percentile 0.09; observed 0.371). *R. psidioides*:
  populations lost by 2018 at most ~0.5, 0 in most draws (observed 0.84); fruit success at least
  0.09 (observed 0). Reason: M converges to D, so memory delays deaths but cannot raise the risk
  above what the settled damage gives; surviving mature plants sit at settled D of 0.2-0.5.
- Feasibility check (diagnostic, no values taken): 300 draws per species over the fit set plus
  `damage_memory` only, all else at species-file values (`results/focused_t43/`). Same result:
  *R. rubescens* share of sites without deaths at most 0.38 (observed 0.595) and S2 90th
  percentile 0.11 among low-mortality draws; *R. psidioides* populations lost at most 0.36. The
  misfit is structural, not a sampling gap.
- Matched resurvey sites (parked option above), checked on the 12 *R. rubescens* draws closest on
  the other statistics: S2 rises from ~0.04 to ~0.11 on average. Helps, does not close the gap.

**T44. Observation scoring: canopy-dead populations and "any mature fruit seen"** [built, 2026-12-09]
Agreed with the user 2026-12-09 after T43 ("proceed with this plan"). Two scoring changes for
*R. psidioides*, to match how the field records were taken:
- Population status 2018: a population counts as "reduced to suckers" when it has living stems
  but none of reproductive age with a living canopy. A stem's canopy counts as dead at crown
  damage D >= `SURVEY$canopy_dead_damage` = 0.9 (transparency ~0.93 at baseline 0.32). Before, a
  mature stem with a 90% defoliated crown still counted as a mature plant. Field definition:
  "canopy dead; persisting as root suckers" (populations_reduced_to_suckers_2018, Fensham et al.
  2020). The 0.9 is an assumption (no measure of when a surveyor records a canopy as dead); a
  candidate for a sensitivity check. `n_canopy` in `simulate_status_population()`.
- Fruit: the site statistic is the mean over years >= 2012 of `fruit_score`, the yearly mean
  fruit success of flowering plants, with a year in which no plant flowered counted as 0 (1 in a
  year with flowering and the fruit hook inactive). Before, years without flowering were left
  out, so near-total flowering failure still scored the success of the few plants that flowered.
  New census column `fruit_score` (reproduction hooks on only; *M. nodosa* has them off, so its
  outputs are unchanged).
  - First tried (2026-12-09) as `fruit_any`, the chance that at least one flowering plant matured
    fruit (1 - product of (1 - fruit success)). On 727 prior draws it gave a median of 1.0: with
    many flowering plants, even 5% success each makes some fruit near certain, and it assumes
    every fruit on every plant in every year was seen. Replaced (user, 2026-12-09: "choose 1 ...
    more analogous to the way it would be recorded for other species ... important to have some
    equivalence in the parameters, even if they push to boundaries ... count years with no
    flowering as 0").
- *R. rubescens* statistics are unaffected. The 1,000 *R. psidioides* prior draws are repeated
  with this scoring (`results/prior_survey_t44/`; the first attempt, with `fruit_any`, stopped
  at 727 draws). On those 727 draws the canopy rule changed little: share reduced to suckers
  95th percentile 0.07 (observed 0.61), as settled damage reaches 0.9 only at yearly gain above
  ~0.8.
- Result of the repeated run (`results/prior_survey_t44/`, 999 draws, 2026-12-10): still no draw
  within 0.2 of every statistic (closest 0.23). Fruit score median 0.53, minimum 0.09 (observed
  0): years without any flowering are rare, so fruit stays near the fruit-loss curve's floor
  (1 - max_effect) and can reach 0 only with both rust flower and fruit max_effect near 1. Sites
  without deaths: share > 0 in 60 of 999 draws (observed 0.167). Populations extinct >= 0.15 in
  12 draws (observed 0.23).
- Canopy-dead threshold check (`canopy_threshold_check.csv`), 10 closest draws, 66 status
  populations re-simulated: 0.9 reproduces the saved shares exactly; 0.95 gives the same shares
  in all 10; 0.85 raises the share in 3 of 10 (e.g. 0.26 to 0.73). In most draws, sucker-only
  populations come from mature stems dying, not from crowns counted dead. The threshold matters
  little at 0.9-0.95.
- Rejection step on the nearest 2% (20 draws, statistics scaled by their prior-draw sd): little
  narrowing (best 90% intervals span ~55% of the prior: damage gain max_effect, median toward
  the top). The accepted draws do not match the data (fruit 0.47, suckers 0.35, no sites
  without deaths), so this is not a posterior.

**T45. Test: more variable rust years (chance runs of good and bad years)** [done, 2026-12-10]
User, 2026-12-10: populations "appear healthy for a while, and then a few years later are
completely wiped ... one way I could make sense of this is if it is the effect of a couple or
three chance good years or bad years". In the model, yearly pressure is Beta with concentration
20 (anchor, from *M. nodosa*, notes C3): sd ~0.1 around 0.7, so nearly every year is middling and
damage memory (T43) has no runs of bad years to turn into a delayed collapse. Diagnostic, no new
model code and no values taken: the focused check (fit set + `damage_memory`, 300 draws, same
parameter draws as `results/focused_t43/`) with concentration 5 (sd ~0.19), in two versions
(user: "run the test with both versions"):
- **site**: each site draws its own years (more spread between sites);
- **shared**: one series of year quantiles per draw (2010-2020), mapped through each site's own
  Beta (regional weather: shared timing, site-level means kept).
Runner overrides only, in a scratch script; output `results/years_test/`. The anchor
concentration is a shared landscape value calibrated on *M. nodosa*; any change from this test
would apply to the *Rhodo-* survey fits only, and needs the user's decision. *R. psidioides*
caveat: the focused_t43 baseline was scored before T44 (fruit, suckers).

*R. rubescens* result (300 draws each, no failures; same parameter draws in all three runs):

| Run | Share no deaths: median / 90% / max | S2 when S1 < 0.15: median / 90% / max | Draws with share none >= 0.45 and S2 >= 0.25 | Closest draw (Euclidean, 5 stats) |
|---|---|---|---|---|
| Baseline (conc 20) | 0.12 / 0.24 / 0.38 | 0.05 / 0.11 / 0.37 | 0 | 0.39 |
| Site years (conc 5) | 0.12 / 0.24 / 0.40 | 0.05 / 0.11 / 0.26 | 0 | 0.40 |
| Shared years (conc 5) | 0.12 / 0.24 / 0.45 | 0.05 / 0.11 / 0.28 | 0 | 0.41 |

Observed: share none 0.595, S2 0.371. More variable years, per site or shared, leave the
distributions unchanged. Shared years move a single draw's statistics by about +/-0.1
(paired sd: S2 0.06, share none 0.07), but the two shifts are unrelated (correlation 0.02;
both up by more than 0.05 in 10 of 300 draws), so a lucky series does not give quiet sites
in 2014 and heavy deaths after. No draw gets near both observed values.
Chance runs of years, at this level of variability, do not explain the *R. rubescens* pattern.

*R. psidioides* result (300 draws each, no failures). The focused_t43 baseline was scored before
T44, so the extinct-plus-suckers share is also compared with the 999-draw T44 prior run (all
priors drawn):

| Run | Share no deaths: median / 90% / max | Extinct + suckers: median / 90% / max | Fruit: min / median | Closest draw (7 stats) |
|---|---|---|---|---|
| Baseline focused_t43 (conc 20, pre-T44 scoring) | 0 / 0 / 0.06 | 0 / 0 / 0.36 | 0.05 / 0.54 | - |
| T44 prior run (conc 20, 999 draws) | 0 / 0 / 0.17 | 0 / 0.03 / 0.89 | 0.09 / 0.53 | 0.46 |
| Site years (conc 5) | 0 / 0 / 0.11 | 0 / 0 / 0.52 | 0.06 / 0.55 | 0.53 |
| Shared years (conc 5) | 0 / 0 / 0.06 | 0 / 0 / 0.38 | 0.05 / 0.55 | 0.49 |

Observed: share none 0.167, extinct + suckers 0.84 (0.23 + 0.61), fruit 0. The status
populations hardly respond to the year series (paired sd shared - site: suckers 0.03,
extinct 0.001): by 2018 they have had eight years of rust, and the year-to-year noise averages
out. No draw comes within 0.3 of the observed values.

**Conclusion (both species).** More variable rust years, whether they are drawn per site or
shared, do not produce the field pattern of healthy-looking populations that collapse a few
years later, or the spread between sites. Together with T43 (memory) and T44 (scoring), the
remaining misfit is not in the timing of rust pressure. Recommendation, for the user's decision:
- stop adding structure for this;
- fit to the statistics the model can reach;
- report the unexplained variation between sites as a finding.
The anchor concentration stays at 20 (no change proposed).
- Rust arrival spread between survey sites (`docs/design_rust_arrival_spread.md`): **declined
  by the user 2026-12-09**. Rust arrives at every site in 2010: "probably not correct, but also
  not far from correct ... not worth the complexity of more parameters". Carnegie et al. (2016)
  put all sites at ~3-3.5 yr after establishment, consistent with this.
- Canopy-dead threshold: discussed with the user 2026-12-09. Crown damage approaches its settled
  level g / (g + r - r g) (gain g, recovery r) and reaches 1 only at gain 1, so a threshold of
  exactly 1 would almost never be met and would undo the change. 0.9 stands in for "damage near
  its ceiling"; it is reached when the gain is above ~0.8 (recovery 0.5) to ~0.9 (recovery 0.95).

**T46. Background mortality among surveyed stems is too high (diagnostic)** [2026-12-10]
Found while explaining T45: with rust off, the model's survey sites already show deaths that the
field rules out. Method: 300 draws per species from the 1,000-draw prior runs (T43
*R. rubescens*, T44 *R. psidioides*), 3 sites each, all rust hazards off (damage gain, direct
rust hazard, resprout term). Deaths among surveyable stems (alive in 2009, age >= `min_age` at
the 2014 survey) were tallied by recorded cause. Deaths from the "mortality" step were split by
each stem's yearly hazards at its 2009 age. Scratch script; output `results/bgcause_<sp>.csv`.

| | *R. rubescens* | *R. psidioides* |
|---|---|---|
| Stems dead by 2014, no rust: 10% / median / 90% | 0.03 / 0.075 / 0.16 | 0.15 / 0.23 / 0.38 |
| Fire / rootstock deaths | ~0 / ~0 | ~0 / ~0 |
| Yearly hazard share: juvenile decline / baseline (Weibull) / senescence | 0.66 / 0.15 / 0.19 | 0.57 / 0.30 / 0.14 |
| Surveyed stems that are juveniles (median) | 8% | 25% |
| Chance a 20-tree site has no background death (median / 90%) | 0.19 / 0.50 | 0 / 0.03 |
| Field limit implied by the share of sites with no deaths (rust included) | <= ~0.6%/yr (0.595 of sites) | <= ~2.2%/yr (0.167 of sites) |

Causes:
1. **Juvenile decline** among surveyed saplings (older than `min_age`, not yet flowering).
   This is most of the background hazard. It is larger when flowering starts later and when
   juvenile decline lasts longer (Spearman with background deaths: `age_first_flower_mean`
   0.32-0.35, `juv_decline_age_half_sat` 0.24-0.29).
2. **Adult background death** from the priors:
   - *R. psidioides*: `weibull_lambda` [10, 60], about 1.7-10%/yr;
   - both species: senescence (`senescence_dose_response__half_sat` is the strongest single
     correlate, -0.45 to -0.56).

Consequences:
- Sites with no deaths are nearly impossible, whatever the rust parameters.
- For *R. psidioides*, background deaths take up about half of the observed 2014 mortality, so
  a fit to 2014 leaves too little room for rust and no 2018 collapse (T45).
- Rust variation between sites is drowned. One draw with `rust_site_sd` 2.6 had site pressures
  0.08-0.97 but 2014 deaths of only 0.20-0.58.

The earlier rust-off figures in the T45 discussion (13-44% dead) left the direct rust hazard on
and are superseded by this table. Not yet decided (user): the observation model (which stems
count as surveyed "trees > 0.5 m") and the priors on juvenile decline and adult lifespan. The
*R. psidioides* tension: low adult death conflicts with the committee's generation length
<= 20 yr, unless genets outlive stems.

Decisions (user, 2026-12-10):
1. **Survey rule**: a stem counts as a surveyed tree when it is past the juvenile stage
   (age >= its own `age_first_flower`) at the survey, or at death if it died. That can be as
   little as two years. Replaces `min_age` for stem selection (`runner/survey_sites.R`).
   `min_age` (0.5 m) still decides whether a clump has a visible living stem.
2. **Juvenile decline is a first-year process**: steep (Hill >= 4) and centred on 0.5 yr or a
   little more. New priors, both *Rhodo-* species (CSV rows, YAMLs regenerated):
   - `juv_decline_age_half_sat` [0.5, 1], was [1, 8];
   - `juv_decline_age_hill` [4, 8], was [1, 4].
   Recruits enter at age 0, so the canopy-density brake still acts in their first year. Side
   effect: juvenile decline had been doing much of the density regulation. In the
   *R. psidioides* smoke stand without rust (N0 400), plants alive at year 50 rose from 914
   to 1,643. Recruitment's own saturation (`K_half`) still bounds the stand.
3. **Adult mortality** may be lowered "a bit". The user rates monitoring data (under
   fungicide) as more reliable than the lifespan guesses. The Olney rows give only crown
   transparency (the number of trees dead in the trial is not reported), so those counts are
   still to come from the user. Prior values are not changed yet.

Check after 1 and 2 (same 300 draws, juvenile parameters redrawn from the new priors, rust off;
`results/bgcause_t46_<sp>.csv`):

| | *R. rubescens* before / after | *R. psidioides* before / after |
|---|---|---|
| Stems dead by 2014, no rust (median) | 0.081 / 0.055 | 0.237 / 0.191 |
| Juvenile-decline yearly hazard (median) | 0.020 / 0.003 | 0.049 / 0.009 |
| Chance a 20-tree site has no deaths (median / 90%) | 0.19 / 0.50 -> 0.32 / 0.67 | 0.00 / 0.03 -> 0.01 / 0.06 |
| Draws within the field limit (4-yr dead <= 0.025 / 0.086) | 44 of 300 | 1 of 300 |

What remains is adult death:
- *R. rubescens*: baseline about 0.4%/yr and senescence about 0.7%/yr. Senescence half-age is
  the strongest correlate (Spearman -0.66); the draws within the limit have a median of 163 yr
  (prior [40, 200]).
- *R. psidioides*: baseline about 2.7%/yr (`weibull_lambda` [10, 60]) and senescence about
  1.5%/yr. The one draw within the limit has lambda 59 and no senescence.

Candidate adult priors (rust-off check, same 300 draws, other priors as drawn; diagnostic only,
CSV unchanged; `results/bgcause_cand<X>_<sp>.csv`). The user agrees mortality without rust is
still likely too high. The field limits include rust deaths, so the true background must be
below them. "Within limit" = draws with 4-yr background deaths at or below the limit.

| Candidate | *R. rubescens* lifespan / senescence half-age (yr) | 4-yr dead median | Within limit (<= 0.025) | *R. psidioides* lifespan / senescence half-age (yr) | 4-yr dead median | Within limit (<= 0.086) |
|---|---|---|---|---|---|---|
| Current (after T46 1-2) | [40, 400] / [40, 200] | 0.055 | 44 / 300 | [10, 60] / [15, 60] | 0.19 | 1 / 300 |
| A (widen) | [40, 400] / [60, 300] | 0.035 | 110 | [20, 150] / [30, 120] | 0.10 | 107 |
| B (shift) | [150, 600] / [100, 300] | 0.020 | 182 | [50, 200] / [40, 120] | 0.080 | 170 |
| C (*R. psidioides* only) | - | - | - | [50, 200] / [60, 150] | 0.069 | 233 |

Under C, *R. psidioides* background is about 0.75%/yr baseline and 0.75%/yr senescence
(the senescence curve with a low Hill exponent still acts on young stems). Proposed to the
user: B for *R. rubescens*, C for *R. psidioides*. **Approved by the user 2026-12-10** and
applied to the CSV (rows `weibull_lambda`, `senescence_dose_response__half_sat`; YAMLs
regenerated):
- *R. rubescens*: lifespan [150, 600], senescence half-age [100, 300];
- *R. psidioides*: lifespan [50, 200], senescence half-age [60, 150].

**Generation length: the expert view conflicts with the survey data (user, 2026-12-10).**
1. *What we tried.* The first *R. psidioides* priors (2026-12-04, raised a little 2026-12-08)
   followed the committee's view of a short-lived, fast-growing pioneer. That view gives a
   generation length of up to 20 yr ("suspected to be up to 20 years", NSW TSSC 2018,
   B. Makinson in litt.; row `generation_length`), and with it a short IUCN window. So the
   priors set high adult death:
   - lifespan 10-60 yr;
   - senescence half-age 15-60 yr.
   For *R. rubescens*, the earlier priors also allowed adult death that the surveys rule out,
   although its committee generation length (>= 30-40 yr) was only a lower bound.
2. *What the data say.* Surveyed adults barely die without rust: 17% of *R. psidioides* sites
   and 60% of *R. rubescens* sites had no dead stem among 20 about four years after rust
   arrived. That bounds background death at about 2.2%/yr and 0.6%/yr from all causes. With the
   pioneer priors, *R. psidioides* lost 19% of surveyed stems in 4 yr without rust (median).
   Only 1 of 300 draws met the bound. **The model could not satisfy the expert view of
   generation length and the survey data together**, so the priors now follow the data.
3. *A possible reconciliation (user's interpretation, not tested).* The pioneer view may come
   from deaths with a different cause: **habitat change**. As the vegetation around a pioneer
   develops (canopy closure, less disturbance), the plant is shaded out or outcompeted. Without
   that change it could live much longer. If so:
   - lower senescence is appropriate for stems in a stable habitat;
   - the short lives seen in the field need an extrinsic driver acting on the wider vegetation
     community.
   Modelling community succession or habitat change is beyond the scope of this model. The
   model's sites have a fixed habitat, so they carry intrinsic death only.
4. *Consequences to report with the results.*
   - The model's generation length for *R. psidioides* will likely exceed the committee's 20
     yr, which lengthens the three-generation window. The fit reports it; where it differs from
     20 yr, the IUCN results should state both, and why.
   - Clonal persistence (genets outliving stems through root suckers) may partly reconcile the
     two views. Still to check: how generation length is computed for a clonal species.
   - The bound on background death comes from a fit target (sites with no deaths), so the
     priors borrow from the data the fit uses. This only rules out impossible values; the fit
     still places the value within the range.

*Results: 1,000-draw prior runs with the T46 priors* (2026-12-10; `plant_ibm/results/prior_survey_t46/`,
no draw failed). Compared with the T44 prior run:

| Statistic | Observed | T44: median / max | T46: median / max | T46: draws > 0 |
|---|---|---|---|---|
| *R. rubescens* S1 share of sites with no deaths | 0.595 | - / ~0.40 | 0.167 / 0.81 | 60 draws >= 0.5 |
| *R. rubescens* S2 deaths among survivors, draws with share none >= 0.45 | 0.371 | 90th pct 0.11 | max 0.11 (87 draws) | |
| *R. psidioides* P1 mean dead 2014 | 0.435 | 0.331 / 0.99 | 0.153 / 0.97 | |
| *R. psidioides* P1 share of sites with no deaths | 0.167 | 0 / 0.17 | 0.056 / 0.56 | 609 |
| *R. psidioides* P1 share of heavy-loss sites | 0.222 | 0 / 0.94 | 0 / 0.94 | 36 (T44: 53) |
| *R. psidioides* P2 populations reduced to suckers | 0.61 | 0 / 0.85 | 0 / 0.65 | 24 (T44: 148) |
| *R. psidioides* P2 populations extinct | 0.23 | 0 / 0.49 | 0 / 0.29 | 3 (T44: 66) |
| *R. psidioides* P4 fruit success | 0 | 0.53 | 0.53 (min ~0.15) | |

- *R. rubescens*: lower background death removed the ceiling on sites without deaths, but the
  conflict remains in another form. Draws reproduce few early deaths or the 2014-16 surge among
  survivors, not both. The resurvey sites averaged 0.26 dead in 2014 (0.08 over all 42), so the
  parked observation-model refinement (score S2 on simulated sites matched to that 2014 mortality;
  docs/design_damage_memory.md section 6) is the next thing to test.
- *R. psidioides*: the 2014 mortality is now more patchy (sites with no deaths are reachable), but
  the 2018 collapse has nearly gone. In T44 part of the collapse came from background death, which
  the surveys do not support. Every draw with a collapse (suckers > 0.2) has 2014 mortality of
  0.41-0.97 and no site without deaths. Fruit success stays far above the observed 0 in every
  draw, as in T44: a separate misfit.
- **Generation length** (100 draws per species, no rust, 600 yr at N0 400, `compute_gen_time()`
  over years 240-360: mean age of dead, simulation-born mothers at offspring birth):

  | | All offspring (as A4 runs compute it) | Seedlings only |
  |---|---|---|
  | *R. rubescens* (10th / 50th / 90th pct) | 37 / 59 / 84 yr | 41 / 64 / 90 yr |
  | *R. psidioides* | 21 / 32 / 46 yr | 26 / 38 / 50 yr |

  *R. psidioides* exceeds the committee's 20 yr in about 90% of draws, as expected from the
  conflict logged above. For clonal species `compute_gen_time()` counts suckers as offspring and
  uses ramet age, not genet age; suckers come from younger mothers, so it gives the shorter value.
  Which definition the A4 window should use for a clonal species is still open (IUCN uses the
  age of parents of the current cohort; ramet versus genet age is not settled there).

**T47. Flush escape years (diagnostic)** [2026-12-11]
Carnegie et al. (2016, Olney trial) report that "occasionally, a new flush of leaves did not
coincide with conditions optimal for disease, resulting in little infection and a cohort of
leaves surviving to maturity". They found no effect of region (Köppen class, seasonal rainfall)
on disease across survey sites. The user suggested that such escapes (an incomplete disease
triangle from misaligned timing) could give the variation between sites. Quick test with existing
settings, no model change: the yearly pressure Beta made U-shaped (concentration 1 instead of 20,
same mean; 15% of years below 0.25 against none), each site drawing its own years. *R. rubescens*,
200 draws over the T45 fit set, same seeds, T46 priors, against a paired baseline at 20
(`plant_ibm/results/escape_test/`).

| | Baseline (conc 20) | Escape years (conc 1) |
|---|---|---|
| Share none: median / max | 0.38 / 0.69 | 0.38 / 0.69 |
| S2 among draws with share none >= 0.45: median / max | 0.021 / 0.12 | 0.021 / 0.11 |
| Draws with share none >= 0.35 and S2 >= 0.2 | 1 | 0 |
| Correlation of 2014 mortality and S2 across draws | 0.84 | 0.86 |

No effect (paired median differences <= 0.02 on every statistic). Death risk follows the damage
memory M, a running average over several years, so independent yearly luck averages out before it
can separate sites; and the gain is saturating, so an escape year still gives some damage. Across
draws the 2014 mortality and the later rise are set by the same parameters (r ~0.85): the model
has no way to hold crowns heavily damaged for years before death. Matched resurvey scoring
(T43) raised S2 from ~0.04 to ~0.11 only. Not pursued as a parameter.

**T48. Consolidation of the Phase 5 calibration attempts; damage debt proposed** [2026-12-11]
Asked by the user (2026-12-11): record every route tried since the first prior run, take the
ones that did not help out of the working model, and make the case for cumulative damage.

*What was tried, and where it stands* (both *Rhodo-* species unless stated):

| Entry | What | Why | Result | In the model now |
|---|---|---|---|---|
| T40 | Morris screening of the survey statistics | Find the informative parameters | Rust-damage terms lead; fit set chosen | Runner kept |
| T41 | Survey unit = clump, dead only when the whole plant is dead | Clonal species are surveyed as plants | Small effect; kept as the correct unit | Kept |
| T41 | Lifespan priors raised (lambda) | Background death too high | Partly; superseded by T46 | Superseded by T46 |
| T42 | 1,000 prior draws per species | Prior-predictive check | No draw fits; field mortality accelerates, model plateaus | Runner kept |
| T42 | Rust ramp (`rust_ramp_years` 3, 6; existing T18 setting) | Slower start | Lowers early and late deaths alike | Not used (setting predates Phase 5) |
| T42-T43 | Resurvey scored on simulated sites matched to the 2014 mortality of the five Table 10 sites | They were hard-hit sites (0.26 dead vs 0.08) | S2 from ~0.04 to ~0.11; does not close the gap | Not built (scratch only) |
| T43 | Damage memory: death risk from a running average M of damage | Death risk building with the duration of damage | Delays deaths but cannot raise risk above the settled level; little change | **Removed 2026-12-11** (code, schema, CSV rows, tests) |
| T44 | Fruit as "any mature fruit seen" (`fruit_any`) | Field record | Median 1.0; unrealistic | Replaced the same day by `fruit_score` |
| T44 | `fruit_score` (years without flowering = 0); canopy-dead rule for "reduced to suckers" (D >= 0.9) | Match the field definitions | Little change to the fit; correct scoring | Kept |
| T44 | Rust arrival spread between sites (design note) | Sites not yet affected in 2014 | Declined by the user (rust reached the range within about a year) | Never built |
| T45 | More variable rust years (concentration 5, per site or shared) | Runs of good and bad years | No improvement | Scratch only |
| T46 | Survey counts stems past the juvenile stage; juvenile decline a first-year process; lower adult background death (lifespan and senescence priors) | Background death alone exceeded the field limits | Fixed: sites without deaths now reachable | Kept |
| T46 | Generation-length conflict (*R. psidioides* > 20 yr in ~90% of draws) | Consequence of T46 | Logged; habitat-change interpretation, outside scope | Open (for reporting) |
| T47 | Flush escape years (U-shaped yearly pressure, concentration 1) | Carnegie et al.: flushes that miss conducive weather | No effect | Scratch only |

*What has been learned*
- Background death was a real error (T46) and is fixed.
- The remaining misfit is one conflict, the same in both species: the field shows crowns heavily
  damaged for years with few deaths, most sites without deaths early, and then decline nearly
  everywhere. The model cannot give both the low early and the high later mortality; across draws
  they are correlated at 0.85 (T47).
- Changes to pressure (ramp, variance, escapes) and to scoring do not break this, because the
  death risk depends on the settled damage level, which decides whether a plant dies. Spared
  sites stay spared.

*Proposal* (`docs/design_damage_debt.md`; built as an optional switch, T49): death risk from
accumulated damage above a tolerance, C <- max(0, C + D - theta), risk min(1, C / K). Settled damage
then decides when a plant dies, not whether. Two parameters replace four (the damage-to-death curve
and memory). A toy model (not the IBM) fits the 2014 mortality, the share of sites without deaths
and the later deaths at hard-hit sites together at a moderate site spread, where the level-based
risk falls short even at extreme spreads.

*Housekeeping:* memory's design note is kept as a record (status updated). The full test suite
passes after the removal (`plant_ibm/results/tests_t48.log`). `lit/` (published papers, local
reading copies) is git-ignored.

**T49. Damage debt built as an optional switch, off by default** [built, 2026-12-11]
Approved by the user 2026-12-11, with conditions (design note section 0):
- "In a way I am tempted not to add complexity": the current form already comes fairly close in
  the toy check, so the debt must not become part of every species' model. **The important thing
  is a ready parameterisation that gives exactly the model we have now**: `damage_debt` unset or
  `none` (the default) runs nothing, adds no column and draws no random numbers; tested identical
  death for death. *M. nodosa* and all species files stay off.
- Tolerance and reserve can be fitted only where exclusion data exist (for *R. rubescens*, the
  Olney fungicide trial); "we will rarely have that luxury", so for most species it stays off.
- Purpose: to illustrate, where the data exist, what understanding cumulative impact adds (runs
  with and without the debt).
- Recorded alongside: the toy values the user cited for the current form (sites without deaths
  0.52, later deaths 0.25-0.30) needed very large site differences (sd 2-3), and in the full IBM
  the current form reached later deaths of at most 0.12 among draws with many sites without
  deaths (T43, T47).

Built: schema `damage_debt` (`none` | `accumulate`; not off/on, which YAML reads as booleans),
`damage_tolerance` [0, 1] and `damage_reserve` (required only when on); `R/mortality.R`
(`has_damage_debt()`, `rust_debt_hazard()`, debt updated after damage in
`update_rust_damage()`, risk min(1, C / reserve) added to the union in `nominate_deaths()`);
plant column `rust_debt` (new plants 0, kept through fire); census `mean_debt`; refused outside
damage mode. The existing damage-level risk stays in the union; to use the debt alone its
`max_effect` is set to 0. Tests: `test-damage-debt.R`.

[superseded by T50] Olney is held out as validation (T35). Fitting tolerance and reserve to it, as the
user's point implies, would reverse that decision for *R. rubescens*. Priors for the two
parameters (suggested [0.2, 0.8] and [0.5, 6] damage-years) are not yet set.

**T50. Olney fitted for the damage debt; priors; paired check with and without debt** [done, 2026-12-11: stop rule met]
[decision, 2026-12-11, user] Fit to Olney if it identifies tolerance and reserve better than the
surveys do; otherwise keep it as validation. If Olney is fitted, the range-wide decline in the
HAVPlot data becomes the validation. Priors as suggested, "as a start": `damage_tolerance`
uniform [0.2, 0.8], `damage_reserve` uniform [0.5, 6] damage-years.

Check of identifiability (rough toy, not the IBM; `scratchpad ident.R`, not kept): the debt risk
with the plant-level spread of damage, a grid over the two priors, Olney's untreated damage path
(D 0.50, 0.75, 0.82, 0.90 at the ends of model years 2010-13, from the transparency series at
baseline 0.32) against stand mortality 0.53, and the surveys' mean path (D rising to ~0.65) with a
site spread against 2014 mortality 0.08.
- Olney alone fits along a ridge: theta 0.2 with K ~6, theta 0.5 with K 2.4-3.6, theta 0.7 with K
  0.75-1.1. It fixes the rate (D - theta) / K at one damage level, not theta and K apart.
- The surveys' 2014 mortality alone fits along another ridge (theta 0.55 with K 4.5-6 to theta 0.75
  with K 0.5-1.4), at a lower damage level.
- The two ridges cross (theta ~0.68-0.75, K ~0.5-1.25): only the two damage levels together
  separate tolerance from reserve. Olney adds what the surveys cannot: damage measured on the same
  trees whose deaths are counted, at a known start of rust, and at a higher damage than the
  survey mean.
Conclusion: Olney is fitted for *R. rubescens* (reverses T35's hold-out for this species; T35's
caveat that the priors already drew on Olney stands). Fitted: the untreated arm (transparency Aug
2014, 0.93), the treated arm (Aug 2013, 0.30-0.34) and the stand's mortality (Table 2 Olney SF 1,
0.533, scored as a survey site). Not fitted: the partially treated arm, whose six-month lag an
annual step cannot show (T35); it stays a check. Validation moves to the range-wide decline
(HAVPlot), not yet in the repo.
Toy caveats: the crossing lies near the top of the tolerance prior, close to typical damage, as
design note section 7 warned; and the toy's resurvey deaths stay low (S2 <= 0.17), because it has
no hard-hit resurvey sites. Only the IBM check below decides.

Paired focused check (diagnostic; `scratchpad debt_check.R`; `results/focused_t50/{debt,level}`):
300 draws each over the fit set (damage gain max and half-saturation, recovery, site sd,
senescence max, age at first flowering, R_max) plus either tolerance and reserve (debt alone,
level curve max_effect 0) or the three level-curve terms (the current model). Each draw adds the
Olney statistics: one Olney site effect at the nearest site-table cell (120913), stand mortality
over 3 seeds, trial arms over 2 replicates (trees aged 3-15 yr, as T35). Stop rule as in the
design note, section 8.

Result (2026-12-11, 300 draws each, none failed). **Stop rule met**: the debt does not improve the
fit, and no priors were widened.

| | Current model | With debt | Observed |
|---|---|---|---|
| Draws with 2014 dead < 0.12 and share without deaths > 0.45 | 63 | 84 | |
| Their S2, max (90th percentile) | 0.17 (0.05) | 0.17 (0.05) | 0.371 |
| Correlation of S1 mean dead and S2 over draws | 0.92 | 0.92 (interim) | |
| Draws within 50% (relative) of every statistic | 0 | 0 | |
| Draws matching Olney (stand dead > 0.35, untreated transparency > 0.85) | 49 | 52 | |
| Highest share of sites without deaths among those | 0.19 | 0.31 | 0.595 |

Tolerance and reserve among the 30 closest debt draws (interim, 269 draws): 0.62 (10-90%
0.41-0.75) and 2.6 damage-years (1.1-5.0).

Why (diagnostics, no values taken; `scratchpad trace50.R`, `rescore50.R`, `cause50.R`):
- No bug found. Damage, then debt, then death run in that order; the debt alone gives a rising
  death rate among survivors (an average site: 4, 7, 12, 14, 17, 19, 22, 25% a year).
- Not the scoring. Re-scoring the 6 closest debt draws per site: resurvey sites matched to the
  Table 10 sites' 2014 mortality give S2 <= 0.15; stems instead of clumps change little.
- The cause: **in the model, sites hardly differ in crown damage.** The site effect shifts the
  logit of a pressure bounded by 1, and damage gain saturates, so site effects of -1, 0 and +1
  give settled damage of 0.60, 0.70 and 0.73, with an sd of 0.02 between plants within a site.
  Any death rule driven by damage (level or debt) then treats all sites alike: when damage is
  high enough for the observed crowns, every site dies; when many sites are spared, damage is low
  everywhere (one traced draw: D ~0.3, tolerance 0.64, debt 0) and the few hard-hit sites are
  fire or chance, which do not continue. Matching Olney (heavy damage, half dead at a site of
  ordinary modelled pressure) therefore means few spared sites (table).
- The toy (above, and design note section 4) put the site spread directly on damage (D ~0.4-0.85
  across sites), three to four times wider than the IBM produces. That made the case for the debt
  look stronger than it is (an error in the toy, not in the model).
- The field data show the same uniform damage (mean transparency 0.763, SE 0.008; 79% of trees
  above 0.60) with site mortality from 0 to 73%. The variation between sites is in how plants
  respond to damage, not in how much damage they get, and the model puts all site variation into
  rust pressure.
[open, user] Proposal, not built: let the tolerance vary between sites (one parameter, its spread),
in place of or beside the pressure site effect. Needs a design note and approval (rule 7).

**T51. Damage debt removed; site tolerance proposed** [done / proposed, 2026-12-11]
[decision, 2026-12-11, user] "For simplicity": document the debt and its result, and remove it from
the working code. Removed: the `damage_debt`, `damage_tolerance` and `damage_reserve` schema fields;
`has_damage_debt()`, `rust_debt_hazard()` and the debt lines in `R/mortality.R`, `R/simulate.R`,
`R/census.R`, `R/clonal.R` and `R/recruitment.R`; `test-damage-debt.R`. No species file had
used it. Code, tests and the T50 diagnostic scripts are archived locally, outside the tracked tree;
the record is `docs/design_damage_debt.md` (sections 0-9) and T49-T50. `required_when` in the
loader predates the debt and stays. Full test suite passes after removal (exit 0; with the
*M. nodosa* regression references).
Kept from the debt work: the diagnosis (T50) that modelled sites hardly differ in crown damage,
while field sites differ greatly in deaths at uniformly high damage; and the decision to fit Olney
for *R. rubescens*, with the HAVPlot range-wide decline as validation.

[proposed] `docs/design_site_tolerance.md`. Sites differ in how lethal a given damage is: a
persistent site effect u ~ N(0, `damage_tolerance_site_sd`) shifts the logit of the damage-to-death
curve's half-saturation point. It is idealised rather than mechanistic, standing for site stress
(water, soil, exposure; the user's analogy is Phytophthora, and both species are "susceptible to
drought and frost", Carnegie et al. 2016). One parameter, prior [0, 2], and runner-only. Stage 2,
only if the resurvey still fails: a yearly stress shift shared by all sites (one parameter).
Waiting for approval (rule 7).

**T52. Site tolerance, stage 1, built; focused check** [built, checked, 2026-12-11]
[decision, 2026-12-11, user] "approved, please build stage 1 and run the check"
(`docs/design_site_tolerance.md`). The user's framing: sites differ in the probability of death at
a given rust damage. As for Phytophthora, plants can carry heavy infection through benign
conditions but not through stressful ones. Idealised, not mechanistic.
Built:
- schema `damage_tolerance_site_sd` (species layer, optional, default 0);
- `runner/site_params.R` `draw_damage_tolerance_effect()` and `apply_damage_tolerance_effect()`:
  u ~ N(0, sd) shifts the logit of `damage_mortality_dose_response$half_sat`. It is drawn after
  the rust site effect, so existing streams are unchanged; with sd 0 there is no draw; refused
  outside damage mode;
- called in `survey_site_params()` and `range_ensemble.R`. Recorded as `damage_tolerance_z` (site
  info; a range-ensemble column only when drawn). `pegg_sites.R` (*M. nodosa*, instant mode) is
  untouched;
- CSV rows for both *Rhodo-* species: prior [0, 2], value 1 (centre), with evidence-map links; YAML
  regenerated. *M. nodosa* does not set it, so its runs are unchanged;
- tests `test-site-tolerance.R`.
Check (diagnostic; `scratchpad tol_check.R`; `results/focused_t52/tol`): 300 draws over the T50 fit
set (current damage curve) plus `damage_tolerance_site_sd`, with the same draw seed as T50. Fitted
to the surveys plus Olney (one rust and one tolerance draw shared by the trial and the stand). S2 is
scored both on random open sites and on sites matched to the Table 10 sites' 2014 mortality. The
baseline is the T50 "current model" arm.

Result (2026-12-11, 300 draws, none failed; full test suite passes, exit 0). Stop rule **not** met:
draws now combine spared sites, hard-hit sites and Olney.

| | Current model (T50) | Site tolerance | Observed |
|---|---|---|---|
| Draws matching Olney (stand dead > 0.35, untreated transparency > 0.85) | 49 | 52 | |
| Highest share of sites without deaths among those | 0.19 | **0.52** | 0.595 |
| Draws within 50% (relative) of every statistic except S2 | 0 | 4 | |
| Draws with 2014 dead < 0.12 and share without deaths > 0.45 | 63 | 35 | |
| Their S2, max (90th percentile) | 0.17 (0.05) | 0.12 (0.05) | 0.371 |
| Their S2 on matched sites, max | - | 0.23 | 0.371 |
| Correlation of S1 mean dead and S2 over draws | 0.92 | 0.83 | |

Examples of draws matching Olney: share without deaths 0.52, at least 20% dead at 0.19 of sites,
Olney stand 0.75, S2 0.09 (matched 0.30), mean transparency 0.59 (draw 188); 0.52 / 0.10 / 0.90 /
0.03 (matched 0.19) / 0.62 (draw 197).
Among the 30 closest draws, `damage_tolerance_site_sd` has a median of 1.43 (10-90%: 0.20-1.89),
in the upper part of its [0, 2] prior, and `rust_site_sd` a median of 2.24 (0.21-2.80).
Remaining misfits:
1. **S2.** The resurvey deaths stay low on random sites (at most about 0.14 in the close draws)
   and reach 0.2-0.3 on matched sites. As the design note predicted, a constant rate per site
   cannot give Bongil Bongil or Tallebudgera 2. This is what stage 2 (stressful years) is for.
2. **Mean transparency.** The close draws give 0.58-0.73 against 0.763. Draws reach many spared
   sites partly through lower damage.
3. The site tolerance sd leans to the top of its prior. Not widened (stop rule); for the user.

**T53. Site tolerance, stage 2 (stressful years), built, switchable** [built, checked, turned off 2026-12-12]
Before deciding, the user asked whether stage 1 alone was close enough, and was wary of adding a
parameter "just to hit one data point". Checks on the T52 draws (`scratchpad ppc52.R`):
- the observed S2 (0.371, the mean of 5 sites x 20 trees) is uncertain: resampling sites and trees
  gives a 90% range of 0.20-0.56;
- the 30 draws closest on every other statistic give S2 medians of 0.05 (random sites) and 0.12
  (matched), at most 0.30 and 0.33. None reaches 0.371, so the gap is systematic, about half the
  observed rate;
- matched S2 levels off at about 0.16-0.17 once the tolerance sd is above 0.5, so widening the
  tolerance prior would not close it. At sd 2 the site thresholds already span about 0.07-0.99;
- S2 and the transparency misfit are unrelated over the close draws (correlation 0.04).
S2 is the only target on the ongoing death rate, which the projections extrapolate. Without stage 2
spared sites stay spared, which biases projections towards less decline.
[decision, 2026-12-11, user] "ok, go ahead an add stage 2... leave the capacity to turn it off...
we will see if it is necessary or not necessary to hit the marks in the havplot 2 data later". So
stage 2 is built and fitted, with `damage_tolerance_year_sd = 0` turning it off. Whether it is
needed is to be judged against the HAVPlot decline. The tolerance site prior stays [0, 2].
Built (`docs/design_site_tolerance.md` section 3.2):
- schema `damage_tolerance_year_sd` (species layer, optional, default 0);
- model core, `R/mortality.R`: `rust_damage_hazard(D, params, t)` shifts the logit of
  `damage_mortality_dose_response$half_sat` by v_t from `params$damage_tolerance_year_series`
  (named by model year), through `damage_tolerance_year_shift()`. There is no shift when the series
  is absent or before rust, and an error for a missing post-rust year. `nominate_deaths()` passes
  t. Without a series the hazard is unchanged, so *M. nodosa* and the references are unchanged;
- `runner/site_params.R` `draw_damage_tolerance_years(p, years)` (v_t ~ N(0, sd); no draw, NULL,
  when sd is 0; refused outside damage mode) and `apply_damage_tolerance_years()`;
- survey runner: `survey_tolerance_years()` draws one series per simulated survey (seed
  master_seed + 77777, years 2010-2030) and gives it to every site and status population.
  `simulate_survey()` returns it as `tolerance_years`;
- range ensemble: each run is a single population, so each run draws its own series from rust
  arrival to `year_end`. Assumption: the weather correlation between populations is not
  represented (the runs are independent replicates);
- CSV rows for both *Rhodo-* species: prior [0, 1.5], value 0.75 (midpoint), with evidence-map
  links to the per-site and other-site mortality tables. YAML and gaps regenerated;
- tests in `test-site-tolerance.R`: off means no draw and the same hazard; the shift applies in
  its year only and not before rust; a missing year is an error; a stressful year kills more that
  year; one series per survey. Full suite passes (exit 0).
Check (`scratchpad tolyr_check.R`; `results/focused_t53/tolyr`): as T52 plus
`damage_tolerance_year_sd` [0, 1.5]. Same draw seed, so the first 11 parameters of each draw match
T52 and the arms are paired. The survey sites and Olney share the draw's series. The output adds the
mean v over 2010-13 and over 2014-15.

Result (2026-12-12, 300 draws, none failed; `scratchpad tolyr_an.R`). "Closest 30" means the 30
draws nearest on every statistic except S2.

| | Stage 1 (T52) | Stage 2 | Observed |
|---|---|---|---|
| Draws matching Olney | 52 | 66 | |
| Highest share of sites without deaths among those | 0.52 | 0.43 | 0.595 |
| Draws within 50% of every statistic except S2 / of all | 4 / 0 | 1 / 0 | |
| Draws within 30% of all | 0 | 0 | |
| Closest 30: S2 random, median (max) | 0.05 (0.30) | 0.05 (0.76) | 0.371 |
| Closest 30: S2 matched, median (max) | 0.12 (0.33) | 0.12 (0.88) | 0.371 |
| Closest 30: share with S2 matched >= observed | 0 | 0.10 | |
| Closest 30: mean transparency, median | 0.64 | 0.67 | 0.763 |
| Correlation of S1 mean dead and S2 | 0.83 | 0.60 | |

Reading:
- Stage 2 can produce the resurvey deaths, but only in draws whose 2014-15 years happen to be
  stressful. Over the closest 30, matched S2 correlates -0.61 with the mean v over 2014-15. The
  typical draw (median) is unchanged.
- `damage_tolerance_year_sd` is not identified: in the closest 30 its median is 0.70 (10-90%:
  0.19-1.39), almost the prior. The data constrain the particular years, not the spread.
- It costs some of the stage 1 gain: bad years before 2014 also kill at spared sites, so the
  highest share without deaths among the draws matching Olney falls from 0.52 to 0.43.
- The site sd is unchanged (median 1.33, 10-90% 0.22-1.89).
- Correction (2026-12-12): the first version of this table gave 3 / 1 for stage 2 and 1 draw within
  50% of all statistics for stage 1. The analysis script divided the errors by the observed values
  recycled along rows instead of columns. Recomputed (`scratchpad within_fix.R`); the T50 and T52
  counts were unaffected.
So the fit explains the resurvey by inferring that 2014-15 were stressful years. That is
testable against observed weather. Kept switchable (user's decision); the HAVPlot decline is still
to judge it.
The 2015-16 El Nino (one of the strongest on record) fell in the resurvey interval, but its effect
on coastal NSW and SE Queensland was mixed. Only local weather records could test the link.
[decision, 2026-12-12, user] "still a bit concerned about fitting statistical distributions, etc,
around one event... feels about as useful to ascribe it to unexplained variation as to some
anomalous weather years... I think our working version of the model should be Stage 1, with Stage 2
turned off... Lets move to Rhodomyrtus psidioides... we can revisit stage 2 if both species require
it to explain results". So the working model is stage 1 only. `damage_tolerance_year_sd` is 0 for
both *Rhodo-* species: a fixed value (model_choice) citing this entry, not a prior. The code and
tests stay, and the prior for any later test is [0, 1.5]. The S2 misfit of *R. rubescens* is
carried as unexplained variation (a known bias towards less decline, see above).

**T54. Site tolerance, stage 1, for *R. psidioides*: focused check** [checked, 2026-12-12]
Following T53 (working model is stage 1 only) and `docs/design_site_tolerance.md` section 6. The
*R. psidioides* problem mirrors that of *R. rubescens*. In 2014 mortality was high on average but
uneven (mean 0.435; no deaths at 0.17 of the 18 sites; at least 90% dead at 0.22). By 2018, 61% of
66 populations had been reduced to suckers and 23% were extinct or not found. In the T46 prior run
every draw with a collapse (suckers > 0.2) had 2014 mortality of 0.41-0.97 and no site without
deaths. The question is whether site tolerance lets spared sites and collapsing populations occur
together.
Check (`scratchpad rp_tol_check.R`; `results/focused_t54/{level,tol}`): two paired arms of 300
draws, seed 20261212. Fit set as in T52: damage gain half_sat and max_effect, `rust_site_sd`,
senescence max_effect, `damage_recovery`, `age_first_flower_mean`, `R_max`, and the damage-to-death
half_sat, hill and max_effect. Arm "level" has `damage_tolerance_site_sd` fixed at 0; arm "tol"
adds it with prior [0, 2]. Stage 2 is off in both. Scored with `survey_stats()` (P1-P4). There is no
Olney trial for this species. The fruit misfit (P4, observed 0) is a separate, known issue (T46).

Result (2026-12-12, 300 + 300 draws, none failed; `scratchpad rp_an*.R`):

| | Observed | No tolerance: median / max | Tolerance: median / max |
|---|---|---|---|
| P1 mean dead 2014 | 0.435 | 0.14 / 0.87 | 0.23 / 0.79 |
| P1 share of sites without deaths | 0.167 | 0.06 / 0.50 | 0.06 / 0.50 |
| P1 share of sites at least 90% dead | 0.222 | 0 / 0.61 | 0 / 0.56 |
| P2 populations reduced to suckers 2018 | 0.61 | 0 / 0.24 | 0 / 0.45 |
| P2 populations extinct or not found 2018 | 0.23 | 0 in every draw | 0 in every draw |
| P3 mean transparency | 0.949 | 0.68 / 0.98 | 0.70 / 0.97 |
| P4 fruit success | 0 | 0.23 / 0.42 | 0.23 / 0.41 |
| Draws within 50% of P1 and P3 (within 30%) | | 1 (0) | 13 (1) |
| Their P2 suckers, max | | 0.02 | 0.29 |

- Tolerance helps the 2014 pattern. It adds heavy-loss sites (paired mean +0.05 in the tail share)
  without losing spared ones, and 13 draws against 1 come within 50% of every 2014 statistic and
  transparency. Among the 30 closest, the tolerance sd has median 1.01 (10-90%: 0.20-1.69), inside
  the prior.
- Neither arm reaches the 2018 collapse. No draw loses a population (observed 0.23), and suckers
  stay at most 0.45 (observed 0.61). The five draws with suckers > 0.3 all have high 2014 mortality
  (0.56-0.72), and only one has spared sites.
- So site tolerance is consistent with both species, but the *R. psidioides* collapse is a
  separate gap. Extinction needs rootstock death, and no clonal or rootstock parameter was in this
  fit set (copied from *R. rubescens*). The field category "extinct or not found" may also include
  populations that were not relocated.
- Correction to the interim report: its worst-error ranking used the faulty division noted in T53.
  The counts here are recomputed.

**T55. *R. psidioides*: rootstock and sucker parameters added to the fit set** [checked, 2026-12-13]
[decision, 2026-12-13, user] "yes, go ahead with the rootstock check". T54 reached no extinction
in any draw. Extinction of a clonal population needs its rootstocks to die, and none of the
clonal parameters were fitted in T54. This check changes only the fit set, not the model
structure.
Check (`scratchpad rp_root_check.R`; `results/focused_t55/root`): 300 draws, the T54 "tol" set (site
tolerance on, stage 2 off) plus `rootstock_hazard_no_canopy` [0.05, 0.5], `sucker_rate` [0, 0.1],
`sucker_rate_rootstock` [0.1, 2] and `sucker_pulse` [0, 2] (YAML priors, T29). Same seed as T54, so
the first 11 parameters of each draw match T54 "tol" and the two are paired.

Result (2026-12-13, 300 draws, none failed; pairing confirmed; `scratchpad rp_root_an*.R`):

| | Observed | T54 tol | T55 (plus rootstock and suckers) |
|---|---|---|---|
| Draws with any population extinct | | 0 | 5 (max 0.045) |
| Populations extinct or not found, max | 0.23 | 0 | 0.045 |
| Populations reduced to suckers, max | 0.61 | 0.45 | 0.42 |
| Draws with suckers + extinct > 0.5 | | 0 | 0 |
| Draws within 50% of P1 and P3 | | 13 | 11 |
| Their suckers + extinct, max | | 0.29 | 0.15 |

- The four clonal parameters do not move the collapse. Their correlations with suckers plus extinct
  are -0.09 to 0.04, and with extinct alone 0.13 for the rootstock hazard. The damage terms matter
  more (site tolerance sd 0.29, damage-death half_sat -0.22, gain max_effect 0.14).
- The binding constraint is the canopy status, not rootstock death. Even in draws with mean
  transparency above 0.94 (6 draws), the median share reduced to suckers is 0.08 (max 0.30). A
  population counts as reduced to suckers only when no mature stem has crown damage below 0.9
  (T44). In the model, settled damage stays below 0.9 unless the yearly gain is about 0.9 nearly
  every year (fixed point D = g / (1 - (1 - r)(1 - g))). Candidate reason, not yet checked: sucker
  stems mature quickly (age at first flowering, prior [2, 8]) and carry lower damage than the old
  crowns, so a population keeps "mature stems with canopy".
Diagnostic (2026-12-13, user: "yes, run the diagnostic"; `scratchpad rp_canopy_diag*.R`). It
re-ran the 66 status populations of 8 T55 draws with their exact seeds, and the reproduced shares
match the stored ones. Findings:
- The candidate reason is wrong. 86-98% of the stems that keep a population out of "reduced to
  suckers" are stems from before rust, not new suckers.
- In 3 of the 4 draws examined closely (19, 49, 161), nearly every surviving mature stem keeps its
  canopy in 2017 (share with damage < 0.9: median 1.00; mean damage 0.47-0.87). This includes
  draws whose 2014 mean transparency is 0.97. That high transparency comes from dead stems (scored
  1); the survivors are not stripped. Survivors have slightly lower microsite susceptibility
  (0.78 against 0.82).
- Only in draw 291 does damage sit at the threshold (mean 0.89). There the any-stem rule matters:
  it gives 0.30 reduced to suckers, while a rule of "fewer than half of the mature stems with a
  canopy" would give 0.61.
- In the field, about 82% of trees surveyed in 2014 had transparency above 90%, counting dead
  trees as 100% (`mean_crown_transparency` row). With about 44% dead, about two thirds of the
  living trees were above 90%. In the model the survivors settle below 0.9, at a fixed point set
  by the yearly gain and recovery, and stems in low-susceptibility microsites escape.
So the main gap is that living crowns are not stripped enough. The any-stem scoring rule adds to it
only where damage is near the threshold. The share of trees above 90% transparency (0.82) is
recorded but not yet used as a target.

**T56. Share of bare crowns as a target; the species kept parallel** [checked, 2026-12-13]
[decision, 2026-12-13, user] "run option 1... any detailed fiddling with suckers feels a bit
trivial... it would be gaining a model fit, but to a biological phenomenon that counts little
towards conservation, as we suspect these suckers will not last... so I am not too concerned with
fitting the model to sucker numbers (save for confusion about what is a dead versus live
individual, etc)". Then, after an outline of the differences between the two species, the user
said to go ahead on that basis: "the diffs mainly reflect slightly different available data, which
seems highly appropriate". The model should stay as general and simple as possible.
The differences, for the record:
- structure: the same, except the rust anchor mode (*R. rubescens* sdm, the default; *R.
  psidioides* constant, because there is no climate predictor of infection, Fensham et al. 2020);
- priors: the same 64 keys. Six ranges differ, all set by the user: background lifespan, senescence
  half_sat, R_max, founder genets, sucker rates and rootstock hazard;
- targets: whatever each species has. *R. rubescens* has 42 sites in 2014, the 2014-16 resurvey
  and Olney. *R. psidioides* has 18 sites in 2014, the 2018 status of 66 populations and fruit. The
  heavy-loss cuts differ (20% and 90%).
Changes:
- New calibration-target rows: `share_trees_transparency_over_90` 0.82 (*R. psidioides*) and
  `share_trees_transparency_over_60` 0.79 (*R. rubescens*), both from Carnegie et al. (2016), dead
  trees scored 100%, approximate. `survey_stats()` adds `P3_share_over_90` and `S3_share_over_60`
  over the sampled clumps (dead = 1). Tests added. For *R. rubescens* the statistic is scored from
  now on, and parallel scoring is the reason for adding it.
- The *R. psidioides* fit set is the same as for *R. rubescens* (the 11 parameters of T52/T54).
  Sucker and rootstock parameters stay at their prior values (T55: no effect). The suckers and
  extinct shares are kept only as a loose check on what counts as alive, not as fit targets.
Check (`scratchpad rp_t56_check.R`; `results/focused_t56/tol`): the T54 "tol" arm with the same
seed, so the same draws, re-run to score the new statistic.
Result (300 draws, none failed; the P1 statistics reproduce T54 exactly):

| | observed | simulated median | 90% | max |
|---|---|---|---|---|
| share of trees above 90% transparency (dead = 1) | 0.82 | 0.23 | 0.57 | 0.99 |

- Draws within 50% of all five fit statistics (P1 x3, mean transparency, share above 90%): 1
  (13 without the new statistic); within 30%: 0. The best draw has 0.43 above 90%, against 0.82.
- **The share above 90% is the share dead.** Correlation with P1 mean dead 0.993; the two are equal
  in most draws. Living plants almost never reach 90% transparency: the damage-to-death curve kills
  a plant before its crown gets that bare. In the field, with 0.435 dead in 2014, mean transparency
  0.949 means living trees average about 91%, and the share above 90% means about two thirds of
  living trees are above 90%.
- Only 13 draws have more than 5% of living trees above 90%. All have a very low gain half_sat
  (0.06-0.18, so damage saturates fast) and most a high death threshold (half_sat 0.85-0.89).
  The same draws kill at every site: share of sites without deaths 0 (observed 0.167). Across the 46
  draws with gain half_sat < 0.2: mean dead 0.45, share none 0.04, mean transparency 0.85.
- Reading: in the current model a plant can be alive or bare, rarely both. The field shows many
  plants that are both. The fit set cannot supply it within the priors. Stop rule: reported, priors
  not widened. Suckers + extinct in the 30 closest: median 0.02, max 0.41 (loose check only).

**T57. Bare living crowns: field definitions checked; misfit accepted** [decision, 2026-12-13]
[decision, 2026-12-13, user] Check the field definitions behind the T56 misfit (option 3), make
careful notes, then accept the misfit for now (option 2): no new structure.
What Carnegie et al. (2016) measured (Methods and Results, re-read 2026-12-13):
- At each site, the 20 trees nearest a central point, excluding individuals under about 0.5 m;
  surveyed January-October 2014, about 3-3.5 years after rust established.
- Crown transparency after Schomaker et al. (2007). "Dead trees were classed as 100 % crown
  transparency"; such trees "might produce epicormic growth or re-shoot, but ... this foliage
  subsequently became infected and died". So a dead stem with epicormic or basal shoots was scored
  dead and 100%, not alive.
- *R. psidioides*: mean transparency 94.88% (SE 0.53), 82% of trees above 90%, normal transparency
  about 25-35%. Overall 57% of the 297 trees were dead (pooled over trees), while the mean of the 18
  site percentages (Table 4) is 0.435. Per-site n is not reported: the heavily killed sites had more
  trees. Transparency was not correlated with any other variable for this species.
- *R. rubescens*: 76.29% (SE 0.81), 79% above 60%, 12% of 669 trees dead.
What this means for the scoring:
1. **The transparency statistics are pooled over trees; the model pools over sites with equal n.**
   The field pool contains 57% dead trees, the model's about P1 mean dead (target 0.435). Removing
   the dead from both sides, the field's *living* trees have mean transparency about 0.88 and about
   58% of them are above 90% (not two thirds, as estimated in T55-T56 from the site mean).
2. **Recomputed on living trees only (T56 draws):** the model's living mean transparency has median
   0.61 (90% 0.74); the share of living trees above 90% has median 0 (95% 0.04). Among the 13 draws
   within 50% of all three P1 statistics: living mean 0.48-0.66, living share above 90% at most
   0.004. So the misfit survives the weighting correction: smaller than T56 suggested, but large.
3. **The model's sucker scoring is, if anything, generous.** A clump counts as alive if any stem of
   at least 0.5 m is alive, including suckers started after rust, and its transparency is the mean
   of its surveyed (pre-rust, mature) stems, dead = 1. The field would score a dead stem with live
   epicormic shoots as dead. The model can therefore put a living clump above 90%, but rarely does:
   the bare-crowned stems themselves die first.
4. Baseline transparency 0.32 is inside the reported healthy range for both species (25-35%).
Conclusion: the definitions do not explain the misfit. Living *R. psidioides* in 2014 carried crowns
that the model's damage-to-death curve kills: plants persisted for a while with almost no crown.
**Accepted as a known misfit (user, 2026-12-13):** the share above 90% stays recorded as a
calibration target, but is not used in the fit; the fit statistics for *R. psidioides* are P1
(x3) and P3 mean transparency, with P2 as a loose check. Option 1 of T56 (death depending on how
long a crown has been bare) stays on the list, for both species, if a later check needs it. If the
transparency statistics are used again, score them on living trees only, or reweight the model's
sites to the field's tree-pooled dead share (0.57), so that site weighting does not enter.

**T58. Taking stock: lagged pulse and site spread; the debt reopened with site tolerance** [built, 2026-12-14; checked]
[decision, 2026-12-14, user] "the model is underpredicting canopy thinning in both species. It is
also underpredicting death. There are two reasons. first, death comes in a bigger pulse than we
expected, following a lag. And second, there is heterogeneity across space in death." An
independent range-wide data source (private; not described here) corroborates the decline that the
survey targets S2 and the 2018 status describe, which the current model under-predicts. "previously
i felt like we were overfitting to one episodic pulse of deaths... but [these data] change this...
we have been influenced by this. it is no longer a 'validation'... it is helpful corroboration,
though I still think it might be best not to fit to it explicitly... I am happy to proceed with
damage debt." The user asked whether site variation could be put into the debt parameters, drawn
from a distribution, rather than kept as a separate mechanism.
Consequences:
- The range-wide data are no longer a validation for these two species. They were seen before any
  parameters were frozen, and they shaped this structural choice. They are kept as corroboration:
  not fitted, compared after the fit, and reported as seen beforehand.
- The T50 objection to the debt (fitting one episodic pulse) is withdrawn.
Proposal (`docs/design_damage_debt.md` section 10; awaiting approval): the debt with its tolerance
varying between sites (logit-normal, the stage 1 site draw routed to the debt's threshold), the
level curve off; one mechanism with 10 fitted parameters instead of 11. Stage 1 alone (T52) gives a
constant death rate per site; the debt alone (T50) gives the lag but not the site spread.
[decision, 2026-12-14, user] "approved, both species, theta up to 0.9, fit extinct share".
Built:
- The debt code restored from `internal/archive/debt_2026-12-11` (schema, `R/mortality.R`,
  `simulate.R`, `census.R`, `clonal.R`, `recruitment.R`; unchanged from T49).
- `apply_damage_tolerance_effect()`: with `damage_debt: accumulate` the site draw u shifts the
  logit of `damage_tolerance`; otherwise the level curve's half_sat, as in T52. Stage 2 refuses
  to run with the debt on (defined on the level curve only; it is off anyway, T53).
- CSV rows for both species: `damage_debt` accumulate (model_choice), `damage_tolerance` PRIOR
  [0.2, 0.9], `damage_reserve` PRIOR [0.5, 6]; `damage_mortality_dose_response` max_effect 0
  (model_choice), half_sat and hill kept but inactive; the site sd row re-described. Evidence-map
  links for the two new fields. YAML and gaps regenerated.
- Tests: `test-damage-debt.R` restored (the "no species file switches it on" test now checks that
  both *Rhodo-* species do and *M. nodosa* does not), plus routing tests and a stressed-site test.
  Full suite passes.
- Fit statistics: *R. rubescens* S1 x3, S2, S3 mean, Olney x3 (as T52); *R. psidioides* P1 x3,
  P3 mean and P2 extinct share (now fitted); suckers and the share above 90% (living trees only,
  T57) as checks.
Check (`scratchpad debt_rr_check.R`, `debt_rp_check.R`; `results/focused_t58/{rr,rp}`): 300
draws each over the 10-parameter fit set, the same seeds as T52 and T56, so the unchanged keys
match those runs draw for draw only where the key order agrees (not relied on). Compared with the
stage-1 runs T52 (*R. rubescens*) and T56 (*R. psidioides*). Stop rule as in the design note.
Results, *R. rubescens* (300 draws, none failed):
- Draws within 50% of all 8 statistics: 1 (T52: 0); within 30%: 0 (T52: 0).
- Draws with few 2014 deaths (mean dead < 0.12 and share of sites without deaths > 0.45): 61 (T52:
  35). Their S2 maximum is 0.32 and 90% quantile 0.13 (T52: 0.12 and 0.05); observed 0.37. The debt
  makes a later pulse possible, but too rarely and too small. S1 dead and S2 still correlate at 0.80
  across draws (T52: 0.83).
- Among draws within 0.2 of the Olney stand mortality, the share of sites without deaths reaches
  0.55 (T52: 0.45); observed 0.60.
- Best draw (worst relative error 0.37): S1 dead 0.07, share none 0.43, share tail 0.10, S2 0.24,
  transparency 0.60, Olney stand 0.34, untreated 0.82, treated 0.38.
- 30 closest draws, 10/50/90%: tolerance 0.44/0.61/0.85, reserve 1.9/3.2/5.7, tolerance site sd
  0.46/1.17/1.90; none crowd a prior edge. Mean transparency stays low (best draws 0.53-0.75;
  observed 0.76), as in every check since T52.
Stop rule: a better fit than T52, not a full one, and no prior edge reached. Go on to the waves
(T59), with no prior widened.
Results, *R. psidioides*: see T60 (the extinct share as first computed was 0 in every draw, a
definition error).

**T59. Calibration in waves: history matching, then one rejection ABC** [built, 2026-12-14; wave 2 running]
[decision, 2026-12-14, user] "plan a wave 2... iterate towards the best space with successive
ABCs... in general, I dislike SMC... it is potentially the perfect method, but in application, I
have always found it incredibly clunky". Interim T58 (*R. rubescens*, 239 draws): the pairs of
observed features occur together in some draws, the triples rarely (4 loose matches); mean
transparency and the share of sites without deaths correlate at -0.7 across draws; the near-misses
lie inside the priors. Prior rejection at 100,000 draws would take about 100 days on 7 cores.
Plan (`docs/design_calibration_waves.md`): per wave, GAM emulators of each fitted statistic,
implausibility cut at 3, uniform sampling of the kept region, 1,000 simulations; stop when the
region stops shrinking; final rejection ABC with regression adjustment in the kept region
(valid because the priors are uniform), with boundary, coverage and posterior predictive checks.
Wave 1 is the T58 check. No priors changed.
[decision, 2026-12-14, user] "yes, defaults are fine, build it" (cut-off 3, discrepancy 0.1 logit,
waves of 1,000, final 5,000).
Built:
- `runner/fit_survey.R`: the fit set (`FIT_KEYS`, the 10 parameters of T58), the fitted statistics
  with their observed values and field sd (`fit_targets()`), and the simulator `fit_survey_run()`
  (the survey; for *R. rubescens* also S2 on matched sites and the Olney trial, moved from the T58
  scratch script unchanged). Field sd: site means, sd of the per-site values over sqrt(sites);
  site shares and the 2018 status, binomial over sites or populations; mean transparency, binomial
  over sites; Olney stand, binomial over 20 trees; Olney arms, assumed 0.03 (untreated) and 0.02
  (treated). The simulated statistics already carry the survey's sampling noise, so adding the
  field sd counts it twice: conservative, on purpose.
- `runner/abc_waves.R`: GAM emulators (`mgcv`, REML; a smooth per parameter plus three tensor
  interactions), implausibility, the cut (rank 2 in wave 2, 1 after), the region rebuilt from
  saved cuts, uniform sampling (200,000 candidates), a 90/10 hold-out check of the emulators, the
  final `abc::abc` (loclinear, parameters on the logit of their prior range) and a coverage check.
- `run_prior_survey()` takes `units`, `offset`, `seed_step` and `run_fn`; the defaults leave
  earlier runs unchanged (tested). Waves use draw numbers after those of earlier waves and survey
  seeds base + 250000 + i x 2e5, which never equal a wave-1 seed (base + i x 1e6).
- Tests (`test-abc-waves.R`): the formula, the region rebuilt exactly from a saved cut, a toy where
  two waves shrink the region and keep the truth, the units option, the fit set-up. Full suite
  passes.
Wave 1 = the T58 draws (*R. psidioides*: T60 rescore), in `results/abc_waves/<slug>/wave1/`.
Wave 2 cut (emulators on the 300 wave-1 draws):
- *R. rubescens*: emulator R^2 0.87 (S1 dead), 0.70 (share none), 0.81 (tail), 0.59 (S2), 0.87
  (transparency), 0.29 / 0.39 / 0.25 (Olney stand / untreated / treated). Residual sd on the logit
  scale (the model's own noise per draw) 0.2-1.7, larger than the field tau (0.14-0.47) for most
  statistics. Hold-out standardised errors have sd 0.6-0.9 (the emulators' error bars are, if
  anything, too wide) and almost none beyond 3. Kept share of the prior: 0.81 (rank 2).
- *R. psidioides*: kept share 0.63 (rank 2).
- Probe (not used; scratchpad `wave_probe.R`): with rank 1 the kept shares would be 0.63 (*R.
  rubescens*) and 0.14 (*R. psidioides*). The emulators' residuals are strongly correlated across
  statistics (the three Olney statistics 0.6-0.9; S1 dead with transparency 0.73; *R. psidioides*
  P1 dead with transparency 0.86), so one-at-a-time cuts waste information. A multivariate
  implausibility (the residual correlation applied to the summed variances, chi-squared cut-off at
  99.5%) would keep 0.23 and 0.17. Not adopted: a change to the approved rule; put to the user.
[decision, 2026-12-14, user] "yes, use the joint score from wave 3". Built: `wave_cut_joint()`,
`wave_resid_cor()`, `wave_implausibility_joint()`. Score e' V^-1 e, e the emulators' predictions
minus the observed values (logit), V = D C D + diag(se^2 + tau^2), with C the correlation of the
emulators' residuals over the training draws (draws with every statistic; forced positive
definite) and D = diag(sigma). The model's own noise is taken as correlated between statistics;
the emulator and field terms as independent. Cut at the chi-squared 99.5% quantile (8 statistics:
21.95; 5: 16.75). Wave 2 keeps its rule (second-largest I at most 3); a region intersects every
wave's cut. Tests: the formula, and that with no correlation the score equals the sum of the
squared one-at-a-time scores.
Wave 2 done for *R. rubescens* (1,000 draws, none failed): within 50% of all 8 statistics 0
(wave 1: 1 of 300); within 75%, 21 (wave 1: 6); best worst relative error 0.51 (wave 1: 0.37).
Wave 3 cut (*R. rubescens*, joint, emulators on 1,300 draws): kept share 0.56 (wave 2: 0.81; the
probe on 300 draws had suggested 0.23, with the correlation applied to every variance term). 827
of the 1,300 earlier draws lie inside. Emulator R^2 0.83 / 0.57 / 0.74 (S1), 0.50 (S2), 0.89
(transparency), 0.25 / 0.35 / 0.23 (Olney); hold-out standardised errors now have sd about 1.0-1.1
(well calibrated). Only the tolerance narrows (unit-scale 10% quantile 0.30). Reading: the
model's own noise per draw (sigma up to 1.5 on the logit scale; S2 1.17, Olney stand 1.55)
dominates both the emulator error and the field tau, so the observed statistics are plausible
over much of the prior. This is the design note's stop signal (section 3: model noise, not
samples, limits what the data say), reached early.
*R. psidioides* wave 2 cut: kept share 0.64; emulator R^2 0.78 (P1 dead), 0.32 (share none), 0.63
(tail), 0.82 (transparency), 0.59 (extinct).
*R. psidioides* wave 2 done (1,000 draws, none failed): within 50% of all 5 statistics 12 (wave
1: 1 of 300); within 75%, 57 (wave 1: 10); best worst relative error 0.33. The extinct share is
above 0 in 37% of draws (90% quantile 0.14; observed 0.23).
*R. psidioides* wave 3 cut (joint, 1,300 draws): kept share 0.24 (wave 2: 0.64); 428 of the 1,300
earlier draws inside. Emulator R^2 0.80 (P1 dead), 0.31 (share none), 0.70 (tail), 0.83
(transparency), 0.68 (extinct); hold-out standardised errors sd 0.9-1.15. Kept region on the unit
scale, 10/50/90%: reserve 0.03/0.16/0.52 (values about 0.67/1.4/3.4; prior [0.5, 6]), tolerance
0.07/0.36/0.77, site sd 0.22/0.66/0.94, gain half-sat 0.06/0.32/0.79. The reserve presses on the
lower edge of its prior (T58 had flagged it); to be checked at the final step (boundary check),
not widened now (stop rule).
*R. rubescens* wave 3 done (1,000 draws, none failed): within 50% of all 8 statistics 1; within
75%, 22; best worst relative error 0.46. Across the wave-3 draws the kept region still misses three
statistics systematically: S2 median 0.10 (90% quantile 0.34; observed 0.37), Olney stand median
0.04 (90% 0.44; observed 0.53), Olney untreated 90% 0.85 (observed 0.93). They pass the cut only
because the model's noise in them is large (sigma 1.17, 1.47, 0.78 on the logit scale).
Wave 4 cut (dry run, 2,300 draws): kept share 0.49 against 0.56 at wave 3, a 12% shrink. Stop rule
(design note section 3, under 20%): no wave 4 simulated; the final 5,000 draws sampled uniformly
in the wave-4 region (`results/abc_waves/r_rubescens/final/`; 4 cores while *R. psidioides* wave 3
runs). The posterior predictive check must show whether the accepted draws reach S2 and the Olney
stand, or only approach them.

**T60. The 2018 extinct share counts only visible stems** [fixed, 2026-12-14]
The T58 *R. psidioides* check gave a simulated extinct share (P2) of 0 in all 300 draws, even in
draws where every surveyed tree died. Cause: `survey_stats()` called a population extinct when it
had no living plant (`n_alive == 0`), counting seedlings and new sprouts of any size. A diagnostic
(the 8 highest-mortality T58 draws, 20 status populations each) found tens to hundreds of
living plants under 3 years old in every population, so none was ever extinct. Counted as visible
stems (age >= `SURVEY$min_age`, standing for 0.5 m, as for the site survey: T36, T46), 31% of
those populations had none; observed 23%. A field survey in 2018 would not find a population
of seedlings only.
Fix: `simulate_status_population()` adds `n_visible`; P2 extinct = no visible stem; suckers =
visible stems but none with a canopy (T44, otherwise unchanged). Tests updated (a population
of seedlings only counts as extinct). This is a correction of the statistic's definition, not a
change to the model. The T58 draws are rescored by re-running only their status populations with
the same seeds (`results/focused_t58/rp/p2_rescored_T60.csv`; the old sucker share is reproduced
as a check).
Rescored (82 min on 7 cores; the old sucker share reproduced exactly in all 300 draws;
`results/focused_t58/rp/prior_draws_T60.csv`): the extinct share now has median 0 and mean 0.02,
with a maximum of 0.98, and correlates with P1 dead at 0.56.
Results, *R. psidioides* T58 (rescored):
- Within 50% of all 5 fitted statistics: 1 draw (T56, 4 statistics: 0). Within 50% of P1 alone:
  6 (T56: 13).
- Best draw (worst relative error 0.28): P1 dead 0.53, share none 0.17, share tail 0.22,
  transparency 0.80 (observed 0.95), extinct 0.17 (observed 0.23); suckers 0.18 (check; observed 0.61).
- 30 closest, 10/50/90%: tolerance 0.27/0.40/0.70, reserve 0.65/1.44/2.46, tolerance site sd
  0.59/1.43/1.87. The best 10 draws have site sd 0.6-1.9 (7 of them above 1.5; prior [0, 2]) and
  reserve 0.5-2.3 (prior [0.5, 6]): both lean towards a prior edge. Not widened (stop rule); to be
  watched in the waves' boundary check.
- Mean transparency stays low (best draws 0.65-0.88), as in T56; the suckers share stays far
  below the field (T44 check).

**T61. Wrap-up: a mortality-only fit for the projections; gaps reported, not modelled** [decided, 2026-12-17]
Stock-take (`results/abc_waves/`; the user paused both runs on 2026-12-15): after three waves the
fit still misses, for both species, the same pattern. In the field, plants carry nearly bare crowns
for years with few deaths, then die in a later pulse that is uneven between sites. In the model,
damage settles within about two years, and the same high damage that thins crowns fills the debt,
so thin-crowned plants and dying plants are the same plants. Independent range-wide data (private)
are used as corroboration only (not fitted).
Diagnostic: a steeper death risk from the debt [scratch only; not model code]. Death risk
max * C^n / (C^n + C50^n) (Hill) in place of min(1, C / reserve), with the other fitted parameters
frozen at the 10 best wave draws of *R. rubescens*, and the 100-year pre-rust spin-up cached
(the debt is 0 before rust, so the spin-up does not depend on the rule; the control reproduced the
original draw exactly). On the draws' own seeds the best Hill settings looked much better than the
current rule (best rms relative error over 6 mortality and crown statistics 0.19 against 0.29). On
fresh seeds (7 draws x 25 settings, n 2-8, C50 0.05-0.5, max 0.5-1) the gain vanished: no setting
reached S2 >= 0.3 on average (best 0.25), lower C50 raised 2014 deaths without raising S2, and the
same draws under the current rule fitted far worse than on their own seeds (2014 dead 0.14, S2
0.07, Olney stand 0.07). So (1) the best wave draws were partly the luckiest seeds; (2) the shape of
the per-plant curve does not make the pulse: the debt grows at very different rates between sites
(site tolerance, site rust effect), so a sharp threshold kills fast sites before 2014 and slow sites
after 2016, and the pulse is smeared out. A pulse that is synchronous across sites needs something
shared between sites (hypotheses: a shared environmental trigger such as the 2015-16 drought; the
timing of rust arrival). Not built.
Decisions (user, 2026-12-17):
- The aim is the best projection of mature individuals for IUCN Criterion A (as *M. nodosa*), plus
  a report of the knowledge gaps the model has exposed, with hypotheses and a research programme.
- Fit only the statistics about numbers of plants: *R. rubescens* S1 x 3, S2, Olney stand;
  *R. psidioides* P1 x 3, P2 extinct. Crown statistics (S3, P3, Olney transparency arms) and the
  sucker share are dropped from the fit and kept as checks. This removes the crown-versus-death
  conflict; damage becomes a hidden driver of death, and the damage parameters are weakly identified.
- No new simulation for the fit: ABC on the draws the waves already ran (`runner/fit_mortality.R`).
  The paused runs (*R. rubescens* final 76/5,000, *R. psidioides* wave 3 174/1,000) are abandoned;
  their finished draws are used.
- The range-wide data stay corroboration only and stay out of the repo.
- The model cannot make the lagged pulse, so the fitted projections are expected to understate the
  decline; they will be reported as a lower bound, beside a precautionary pulse scenario (design
  note first).
Method (`runner/fit_mortality.R`): waves 2 on sampled uniformly inside regions cut with all
statistics, crowns included, so the pooled draws are not a prior sample. Each draw gets the
importance weight 1/q(x), q the mixture of the sampling stages, q(x) = sum_s (n_s/N) 1[x in R_s]/v_s,
regions rebuilt from the saved cuts and v_s the recorded kept shares. Then rejection (nearest 10%,
statistics on the logit scale scaled by their MAD, Epanechnikov kernel x importance weight) and a
weighted local-linear adjustment of logit-transformed parameters within the prior bounds. Tests:
`tests/testthat/test-fit-mortality.R`.
Results (`results/abc_mortality/<slug>/summary.txt`):
- *R. rubescens*: 2,375 draws (300/1,000/1,000/76 by stage), importance ESS 1,079; 238 accepted,
  posterior ESS 160. Accepted draws' own statistics, weighted median (10-90%) against the field:
  S1 dead 0.14 (0.07-0.23; 0.08), share none 0.36 (0.29-0.50; 0.60), tail 0.24 (0.12-0.38; 0.14),
  S2 0.15 (0.03-0.35; 0.37), Olney stand 0.43 (0.27-0.67; 0.53). Share none and S2 are still missed:
  the lag-then-pulse, as above.
- *R. psidioides*: 1,474 draws (300/1,000/174), importance ESS 659; 148 accepted, posterior ESS 115.
  P1 dead 0.43 (0.30-0.61; 0.435), share none 0.11 (0.06-0.17; 0.17), tail 0.28 (0.17-0.44; 0.22),
  extinct 0.17 (0.08-0.32; 0.23): a fair fit. The reserve sits at the lower edge of its prior
  (unit-scale median 0.06; posterior 0.56-1.41 against prior [0.5, 6]), as flagged in T58 and T59;
  not widened (stop rule); reported.
- Posterior predictive check with fresh seeds (50 draws resampled by weight, one new seed each,
  seed 20261217; `results/abc_mortality/<slug>/check.txt`), median (10-90%) against the field:
  - *R. rubescens*: S1 dead 0.08 (0.04-0.16; 0.08), share none 0.45 (0.31-0.57; 0.60), tail 0.12
    (0.02-0.24; 0.14) fit; S2 0.03 (0.01-0.23; 0.37) and Olney stand 0.04 (0.02-0.18; 0.53) do not.
    The accepted draws' S2 and Olney values were largely the luck of their seeds. The posterior
    reproduces 2014 and almost none of the later deaths, so projections from it will understate
    decline badly for this species.
  - *R. psidioides*: P1 dead 0.54 (0.36-0.66; 0.435), share none 0.06 (0-0.17; 0.17), tail 0.42
    (0.22-0.56; 0.22), extinct 0.24 (0.11-0.35; 0.23). Usable: mortality slightly high and more
    uneven between sites than observed; the extinct share matches.
*R. rubescens* refit on the 2016 state (user, 2026-12-17: the last survey word at a site should
count most). The v1 fit missed the 2016 loss because three of its five statistics describe the
2014 snapshot (few dead, many spared sites), which selects draws that cannot make the later deaths.
New derived statistic: cumulative loss of surveyed trees by the 2016 resurvey,
cum_dead_2016 = 1 - (1 - S1 dead)(1 - S2); field 1 - (1 - 0.081)(1 - 0.371) = 0.42. 21% of the
wave draws (2,300) lie in 0.32-0.52, reaching it with about 22% dead by 2014.
- v2: weights on the squared distance terms cum_dead_2016 2, Olney stand 1, the three 2014
  statistics 0.5 each. Fresh-seed check: cum_dead_2016 0.13 (0.06-0.35): still held down by 2014.
- v3 (adopted): cum_dead_2016 (weight 2) and Olney stand (1) only; the 2014 statistics kept as
  checks. Fresh-seed check (50 draws): cum_dead_2016 0.44 (0.28-0.59; 0.42), within 50% in 92% of
  draws; S2 0.23 (0.04-0.42; 0.37); Olney stand 0.06 (0.02-0.62; 0.53; bimodal, set by the one draw
  of the Olney site's effects). The cost: deaths come early and evenly, S1 dead 0.25 (0.15-0.35;
  0.08), share none 0.25 (0.16-0.36; 0.60), tail 0.44 (0.28-0.60; 0.14). For a Criterion A window of
  decades the loss by 2016 matters more than its timing within 2010-16; the missing timing and
  spatial pattern (lag, pulse, spared sites) is reported as a gap.
  `results/abc_mortality/r_rubescens/` (v1, v2 kept in subfolders).
Projection plan: both species by the model posterior (v3 for *R. rubescens*), through the
range-wide ensemble with joint posterior draws, generation length inferred per run as for
*M. nodosa* (user, 2026-12-17). For *R. rubescens*, scenarios from the field rates after 2016
(losses stop; rate slowing; rate constant) as a sensitivity check on the post-2016 part, where the
model runs on its own rate.
Projection runs (`runner/range_posterior.R`; `run_range_ensemble(..., param_draws = list(),
posterior = load_posterior(...))`, `runner/range_ensemble.R`): each run draws a cell by abundance
weight (its fire regime and rust pressure, as *M. nodosa*), then one joint posterior row by weight.
Benchmark, 2 runs each at full stand size (N0 10,000): *R. rubescens* about 9.5 min per run,
T_g 56-59 yr, decline 99.6-100%; *R. psidioides* about 4 min per run, T_g 35-38 yr, decline 100%.
The *R. psidioides* T_g is well above the ~15 yr expected (T26, T33), so its 1810-1910 gen-time
window failed the T11 check (>= 3 T_g); run setting changed to the *R. rubescens* windows (spin-up
1300, gen-time window 1660-1910; `rust_species_params.csv`). 100 runs per species launched
(`results/range_post/<slug>/`). In the model the debt keeps building under persistent damage, so
decline does not level off; the post-2016 part of the projection is not constrained by data.
*R. psidioides* result (2026-12-17): 92 of 100 runs collected (one worker process died without
returning; its 8 runs are missing, not failed fits). Category shares CR 76%, EN 12%, VU 3%,
LC/NT 9%; median A4 decline 99.6% (10-90%: 44-100%); T_g median 36 yr (10-90%: 32-48);
all windows pass the T11 check. NSW 61 runs (CR 79%), Qld 31 runs (CR 71%).
Low-decline runs (2026-12-17): the 8 LC/NT runs are core-range cells (lon ~153, lat -27.8 to
-30.6), all at the constant pressure 0.70; their pressure was cut to 0.01-0.14 by the persistent
random site effect (z -2.7 to -5.7; rust_site_sd posterior median ~2). Decline tracks the site
draw (Spearman 0.53), not the cell's SDM value (0.14). A range run is one population with one
site draw, so a persistent site effect fitted to between-site spread in the surveys makes the
whole species a lucky stand, and extrapolates spared stands indefinitely. User 2026-12-17: such
persistent refuges are not seen over the longer record; try no between-site variation.
Zero-spread fit (`fit_mortality.R --nosite 0.75`): ABC on the existing draws with both site
spreads < 0.75 (rr 211, rp 110 draws), spreads then set to 0. Fresh-seed checks (50 draws):
*R. rubescens* (fitted cum16, Olney) cum16 0.44 (10-90%: 0.28-0.75; field 0.42), Olney 0.25
(0.14-0.45; field 0.53) -- fitted statistics hold (Olney better than with spread, 0.06); the
unfitted 2014 site spread is lost (share none 0 vs 0.60). *R. psidioides* fails: mean dead 0.11
(field 0.44), share tail 0, share extinct 0 (field 0.23) -- extinct and surviving populations in
the same survey need sites to differ. Decision pending (user): rr range projection relaunched with
the zero-spread posterior (`results/range_post_nosite/`); rp needs a non-persistent form of site
variation (episodic sparing proposed by the user: jumps to a sparing maximum at some frequency,
relaxing with a half-life drawn around 3 yr; design note to follow).
Mean-only fits (user 2026-12-17: fit plant numbers on the mean, both species, for generality):
`fit_mortality.R --nosite 0.75 --stats <stat>` with *R. psidioides* on P1_mean_dead only (accepted
draws 0.42 vs field 0.435) and *R. rubescens* on cum_dead_2016 only (0.36 vs 0.42). Fresh-seed
checks (50 draws): *R. psidioides* mean dead 0.44 (10-90%: 0.21-0.54; field 0.435), but share none
0, share tail 0, share extinct 0 (field 0.17, 0.22, 0.23); *R. rubescens* cum16 0.34 (0.12-0.49;
field 0.42), Olney 0.18 (field 0.53). For *R. rubescens* the zero-spread fit on cum16 + Olney fits
both better (0.44, 0.25) and stays the zero-spread choice. A look at the private range-wide data
(scratchpad only, corroboration) follows.
Zero-spread *R. rubescens* range projection (cum16 + Olney fit, 100 runs): CR 97%, EN 3%, median
decline 100%.
Episodic sparing built (`docs/design_episodic_sparing.md`, approved by the user 2026-12-17): new
fields `sparing_rate` (prior [0, 0.5], fitted), `sparing_floor` 0.1, `sparing_half_life` 3 yr,
`sparing_half_life_sd` 0.5 (assumptions; CSV rows for both species, schema defaults 0 / no
sparing). The runner draws a per-site multiplier series (`draw_sparing_series()`,
`runner/site_params.R`, 20-yr burn-in from the stationary state) for survey sites, the Olney site
and range runs; the simulator multiplies the year's rust pressure by it (`rust_sparing_series`,
`R/simulate.R`; also the mean pressure in `rust_resprout_delay()`). Rate 0 draws nothing, so all
earlier runs are unchanged. Tests: `test-episodic-sparing.R`. Fit: `runner/fit_sparing.R`, 300
draws uniform on the priors of the 8 fitted parameters plus `sparing_rate`, site spreads fixed at
0; ABC (tol 0.15) on *R. rubescens* cum_dead_2016 (weight 2), Olney, S1_share_none and on *R.
psidioides* P1 mean dead, share none, share tail, share extinct; fresh-seed checks (50 draws);
then range projections (`results/range_post_sparing/`).
Sparing fits (2026-12-18, 300 draws each, 45 accepted). *R. psidioides* (ESS 20): sparing_rate
0.38 (10-90%: 0.29-0.47), a new spell every 2-3 yr, so sites are partly spared most of the time
(mean pressure about a third of the unspared value, offset by stronger damage terms). Fresh-seed
check (50 draws): mean dead 0.51 (0.33-0.74; field 0.435), share tail 0.25 (0.06-0.51; field
0.22), share extinct 0.06 (0-0.24; field 0.23), share none 0 (0-0.11; field 0.17). First fit to
give heavily hit, extinct and surviving populations in the same survey without persistent site
effects; extinct and spared shares still low. Range projection run on it. *R. rubescens* (ESS 33):
sparing_rate 0.32 (0.12-0.48); check cum16 0.25 (0.09-0.67; field 0.42), Olney 0.055 (field
0.53), share none 0.33 (field 0.60): the gain in spared sites costs the fitted means, worse than
the zero-spread fit (0.44, 0.25). Not projected; 300 more draws (301-600, same sequence) and a
refit before projecting; first fit kept in `results/abc_sparing/r_rubescens/first300/`.
*R. psidioides* sparing range projection (`results/range_post_sparing/r_psidioides`, 89 of 100
runs; one worker died, 11 runs to be filled by a rerun): CR 96.6%, EN 3.4%, no VU or LC/NT;
median decline 99.8%, lowest 79%. The lucky-stand LC/NT runs of the persistent-spread fit are gone.
*R. rubescens* 600-draw refit (90 accepted, ESS 65): sparing_rate 0.36 (0.20-0.48); accepted
draws' own statistics still short of the field (cum16 0.32, Olney 0.23, share none 0.24), so the
trade-off between spared sites and the means holds with more draws. Its first check reused the
cached check runs of the 300-draw fit (the runner skips draws already on disk); rerun with fresh
runs: cum16 0.28 (0.10-0.52; field 0.42), Olney 0.057 (0.02-0.32; field 0.53), share none 0.36
(0.16-0.52; field 0.60). Sparing improves the spared-site share but under-predicts mortality, so the
zero-spread fit (cum16 + Olney) stays the *R. rubescens* choice; its sparing projection is run as a
comparison only (it should understate decline).
*R. rubescens* sparing range projection (comparison, 100 runs): CR 80%, EN 14%, VU 6%, no LC/NT;
median decline 92%, lowest 36%. The runs below 80% decline have ordinary sparing states (mean state
0.26-0.73 against a median 0.35), so the milder outcome comes from the weaker fitted mortality, not
from sites escaping.
Sensitivity runs queued (user 2026-12-18), *R. psidioides*: half-life 1.5 and 6 yr, floor 0.3,
one at a time, each refitted on the same 300 draws (`fit_sparing.R --set k=v`, output
`results/abc_sparing/r_psidioides_<k><v>`; the fixed values are written into the posterior so the
projections use them), then 100-run range projections (`results/range_post_sens/`).
Knowledge gaps: `docs/knowledge_gaps.md` (draft; user 2026-12-17).

**T62. Precautionary pulse scenario reconsidered; scenarios after the die-off proposed** [proposed, 2026-12-18]
Design note `docs/design_pulse_scenario.md` (draft, awaiting the user's decisions in its section 8).
The T61 plan treated the fitted projections as a lower bound, because the v1 *R. rubescens* posterior
missed the 2014-16 deaths. The posteriors now used (R. rubescens zero-spread cum16 + Olney; R.
psidioides episodic sparing) give CR 97% and 96.6% with median decline 100% and 99.8%: they bring
deaths forward rather than missing them, and keep killing after the last survey. A pulse can then
change only the few EN runs. The category depends on whether losses continue after the die-off (gap
4.5), which no data constrain. Proposed: one optional mechanism, `rust_death_series` (a yearly
multiplier on the rust-caused death hazards, shared by all sites of a run, default absent =
unchanged), giving S1 losses stop, S2 slowing (half-life 10 yr) and S3 recurring shared pulses
(precautionary), from the year after the last fitted survey, paired with the existing S0 plans. A
pulse fitted inside 2010-16 (two more parameters) is proposed for later, when annual site data exist.
Nothing built.

**T63. Episodic sparing sensitivity for *R. psidioides*; base projection completed** [result, 2026-12-19]
Runs as queued in T61 (`fit_sparing.R --sim 300 6 --set k=v`, same draw sequence as the base fit,
then `--abc --tol 0.15 --check 50 6`, then 100 range runs, `results/range_post_sens/`; 6 cores).
Base sparing projection filled to 100 of 100 runs: CR 97%, EN 3%, no VU or LC/NT (NSW 67 runs CR
98.5%, Qld 33 runs CR 93.9%); median A4 decline 99.8% (10%: 94%, lowest 73%); T_g median 35 yr
(10-90%: 32-54); all windows pass the T11 check.

| Fixed setting | sparing_rate (10-90%) | ESS | check: mean dead, share tail, extinct (field 0.435, 0.22, 0.23) | runs | CR / EN / VU / LC-NT | median decline (10%, lowest) |
|---|---|---|---|---|---|---|
| base (half-life 3, floor 0.1) | 0.38 (0.29-0.47) | 20 | 0.51, 0.25, 0.06 | 100 | 97 / 3 / 0 / 0 | 99.8 (94, 73) |
| half-life 1.5 yr | 0.44 (0.38-0.47) | 18 | 0.60, 0.28, 0.06 | 100 | 89 / 5 / 6 / 0 | 99.7 (62, 34) |
| half-life 6 yr | 0.40 (0.22-0.48) | 23 | 0.50, 0.22, 0.06 | 100 | 93 / 4 / 1 / 2 | 99.8 (89, 27) |
| floor 0.3 | 0.40 (0.30-0.48) | 22 | **0.10, 0, 0** | 90 | 4 / 43 / 51 / 1 | 49 (39, 28) |

- Half-life: either way 4-8% of runs leave CR; the median decline does not move. None of the fits
  gives spared sites (check share none 0 against 0.17), as in the base fit.
- Floor 0.3: **no acceptable fit**. No draw came close (smallest distance 4.3 against about 2 for the
  other fits); the local-linear adjustment then pushed several parameters to their prior edges
  (gain max_effect near 0.5, senescence max_effect near 0.6, age at first flowering near 2), and the
  fresh-seed check kills a quarter of the observed share with no between-site spread. Its projection
  describes that under-killing model, so its milder categories are not a sensitivity result. Read
  as: with a floor of 0.3, sparing within these priors is too weak to give extinct and surviving
  populations in one survey. Not refitted (user 2026-12-19: no new runs); possible later: more
  draws, or rejection without the adjustment.
- Lost runs: one R worker (about 2.5 GB resident at N0 10,000) was killed by the kernel's
  out-of-memory killer (dmesg), as in the earlier 92/100 and 89/100 runs. With 15 GB RAM, 6 workers
  plus other programs are too many; use at most 4-5 workers on such a machine, or check memory first.

**T64. Direction: a stripped-back average-decline model, on the M. nodosa form** [decided in principle; design proposed, 2026-12-19]
User 2026-12-19: the mechanisms tried for site spread and timing (T43-T63) did not improve the average
fits and none reconciled average death rates with spared sites; they are reported as good-faith
attempts, and work moves to the best model of the average decline. Decided (user): (1) where the
model is simplified, go back to the M. nodosa form; the Rhodo- species illustrate the generality of
that model, so depart from it only where their biology or decline demands; (2) build simple first
and add complexity only when a comparison shows it is needed; (3) the clonal stage stays (biology;
generality, e.g. U. australis); (4) the damage chain is replaced by rust death with a lag (Hill in
cumulative exposure time; site-varying lag a possible later step, for abrupt deaths and site
heterogeneity, consistent with few remaining sites with healthy trees); (5) non-rust parameters
fixed, fire left out of the fit, far fewer statistics (means); zero between-site variation run as
the comparison ("if it does just as well, it is in"). Design note `docs/design_average_decline_model.md`
(draft, decisions in its section 9). Supersedes the pulse-scenario proposal's fitting context
(T62); the post-die-off scenarios there still apply to whatever model is projected.

**T65. Average-decline model: fits and projections against the current model** [result, 2026-12-20]
Runs as set out in T64 and `docs/design_average_decline_model.md` sections 7 and 9:
`runner/fit_simple.R` (3,000 draws, tolerance 0.05, then a 100-draw check on fresh stands) and
`runner/range_simple.R` (100 range runs, 4 workers; output in `results/fit_simple/` and
`results/range_simple/`, git-ignored). Stage A has no between-site variation; stage B adds a
per-site lag, E50 x exp(z), z ~ N(0, `rust_lag_site_sd`).

Departures from the *M. nodosa* form, logged here. (1) Rust death is multiplied by the exposure lag
L(E) = E^n / (E^n + E50^n), where E is years since rust arrival at the site (shared clock, E = 1 in
2010, not weighted by pressure; Hill n = 4 fixed). (2) Flowering suppression is off rather than
driven by pressure. Fruit suppression and the clonal stage are kept. (3) Demographic parameters are
fixed at the species-file values, so the pre-rust spin-up is cached (10 stands per site); fire is
fixed (fire_exposure 0.5 placeholder).

Fitted (adjusted posterior median, 10-90%):

| | stage | age_floor | E50 (yr) | lag site sd | smallest distance |
|---|---|---|---|---|---|
| R. rubescens | A | 0.42 (0.33-0.48) | 5.4 (4.8-5.8) | - | 0.12 |
| R. rubescens | B | 0.40 (0.31-0.48) | 9.1 (8.2-9.9) | 1.11 (0.82-1.39) | 0.40 |
| R. psidioides | A | 0.34 (0.24-0.47) | 1.6 (0.6-2.5) | - | 4.08 |
| R. psidioides | B | 0.43 (0.34-0.48) | 2.3 (1.2-4.3) | 1.43 (1.19-1.49), at prior edge | 4.09 |

Checks on fresh stands (median, 10-90%), against the field and the current model (T61 / T63 checks):

| statistic | field | current | A | B |
|---|---|---|---|---|
| rr S1 mean dead | 0.081 | 0.25 (0.15-0.35) | 0.090 (0.07-0.11) | 0.11 (0.07-0.15) |
| rr cum. dead by 2016 | 0.42 | 0.44 (0.28-0.59) | 0.28 (0.23-0.35) | 0.21 (0.13-0.34) |
| rr share none | 0.60 | 0.25 (0.16-0.36) | 0.17 (0.07-0.26) | 0.45 (0.38-0.55) |
| rr Olney stand | 0.53 | 0.06 (0.02-0.62) | 0.09 (0.07-0.11) | 0.04 (0.01-0.39) |
| rp P1 mean dead | 0.435 | 0.51 (0.33-0.74) | 0.43 (0.39-0.49) | 0.38 (0.26-0.48) |
| rp share none | 0.17 | 0 (0-0.11) | 0 | 0.06 (0-0.17) |
| rp extinct by 2018 | 0.23 | 0.06 (0-0.24) | 0 in every draw | 0 in every draw |

Projections, 100 runs each (A4 window, 3 T_g capped at 100 yr; the cap binds in every run):

| | current | A | A, fire 0.2 | A, fire 1.0 | B |
|---|---|---|---|---|---|
| R. rubescens | CR 97, EN 3 | CR 100 | CR 100 | CR 100 | CR 99, EN 1 |
| R. psidioides | CR 97, EN 3 | CR 100 | CR 100 | CR 100 | CR 100 |

Decline (min / 10% / median): rr A 99.93 / 99.93 / 99.99; rr B 53.6 / 99.96 / 99.96; rp A
99.66 / 99.66 / 99.82; rp B 99.39 / 99.39 / 99.99; current rr 77 / 93 / 99.98, rp 72 / 94 / 99.8.
T_g (10-50-90%): rr 63-66-66 yr, rp 38-39-40 yr (current rr 54-57-69, rp 32-35-54).

Reading. (a) The average-decline model fits the mean death rates as well as, or better than, the
current model (rr survey mean far better; rr loss by 2016 low, 0.28 against 0.42) and gives the same
IUCN category, CR in essentially every run: by the user's rule ("if it does just as well, it is in")
it replaces the damage-chain model for the Rhodo- projections. (b) The runs are more uniform than the
current model's: no between-site rust variation and fixed demography remove the tail of 72-94%
declines; parameter uncertainty in demography is no longer carried into the projection, which should
be stated with the result. (c) Fire exposure 0.2-1.0 changes neither category nor decline: rust
drives the result, so fixing fire is safe for the listing (design note section 6). (d) Stage B
recovers the rr share of sites with no deaths and gives Olney-like stands in the upper tail, at a
cost to the loss by 2016; for rp its site sd sits at the prior edge and still yields no extinct
sites. (e) What the model misses, to be stated plainly: whole-site loss of rp by 2018 (23% of sites;
neither stage produces any), the rr Olney stand (A never; B rarely), the rr loss by 2016 (low), and
the spared sites of rp. Choice between A and B left to the user; A is the simpler and gives the same
category. (Decided 2026-12-20: stage A; T66.)

**T66. Stage A adopted as the Rhodo- projection model; synthesis written** [decided, 2026-12-20]
User 2026-12-20, after the T65 comparison and a look at the range-wide data (HAVPlot; private,
scratchpad only): stage A "is fitting quite nicely... fit on one dataset, compares quite nicely to
HAVPlot... can present the simplest model... use more detailed available data to show where it now
misses, and light a path for future research... we have iterated close to a final formula for
moving forward".
Decided: (1) Stage A, the *M. nodosa* disease-triangle hazard times an exposure lag with no
between-site variation and two fitted parameters per species, is the *Rhodo-* projection model. It
replaces the damage-chain fits of T61-T63, whose projections are kept as the record of the earlier
model. (2) Stage B, the site-varying lag, is reported as the first test of between-site variation.
It stays built for when site-level data can fit it. (3) Presentation: the simplest model, fitted
to the survey means only; the more detailed data (2014 site spread, Olney, 2018 extinctions,
crowns, range-wide timing) show where it misses, and each miss is tied to a hypothesis and a
research need. Synthesis: `docs/rhodo_average_decline.md`.
Range-wide look (corroboration, not validation; the data were seen before this model was built,
T58): 30 posterior draws x 20 populations, paired runs with and without rust, 2005-2019, model
abundance converted to plot occupancy with the Poisson link and survey-year weights used before
(T58, T61). Stage A comes closer than any earlier version for both species. It sits at the edge of
the data's plausible range with somewhat less decline. For *R. rubescens* it shows the delay and
then the drop after 2014. For *R. psidioides* the modelled decline still starts too early. Stage B
is further from the data than A, because long-lag sites delay the range-wide decline. Numbers
are not recorded in the repository (private data).
Open, carried forward: post-die-off scenarios on stage A (`docs/design_pulse_scenario.md`, T62);
a demographic sensitivity run, because the fixed demography makes the projection runs nearly
uniform; fire exposure from vegetation-type fire rates (FESM).

**T67. Demographic sensitivity of the stage A projections** [result, 2026-12-20]
Question (T65, T66): with demography fixed, the stage A projection runs are nearly uniform. Does
the category depend on the demographic values? Run: `runner/range_simple.R 100 4 A demog`. Each run
draws the nine demographic and clonal parameters held fixed in the fit (`SIMPLE_DEMOG_KEYS`,
`runner/simple_model.R`: weibull_lambda, senescence max_effect and half_sat, juvenile decline
max_effect, R_max, K_half, age_first_flower_mean, sucker_rate, rootstock_hazard_no_canopy)
uniformly on the species file's priors. The rust parameters come from the stage A posterior, which
was fitted with demography fixed, so this tests the projection's robustness and is not a joint refit.
Output: `results/range_simple/<slug>_A_demog/`.

| | CR | decline: lowest / 1% / 10% / median | T_g, 10-50-90% |
|---|---|---|---|
| R. rubescens | 100% | 99.15 / 99.30 / 99.85 / 100.0 | 48 / 77 / 100 yr |
| R. psidioides | 100% | 98.04 / 98.42 / 99.56 / 99.96 | 28 / 41 / 54 yr |

The strongest driver of decline is `rootstock_hazard_no_canopy` (Spearman with decline 0.83 rr, 0.47
rp). Every other parameter is at |0.23| or below. Generation length now varies widely, but the
100-yr window cap binds whenever T_g > 33 yr, which is nearly every run. In 55 rr runs (1 rp run)
the T_g estimation window was short relative to the run's T_g (`check_tg_windows()`). That affects
the T_g estimate, not the capped A4 window.
Reading: the category does not depend on the demographic values within their priors. Demographic
uncertainty widens generation length but moves the decline by at most 2 points, against a margin of
about 18 points above the CR threshold. The uniformity of the stage A runs (T65) is not hiding a
category risk. What remains category-relevant is the post-die-off trajectory (T62).

**T68. Stage A written into the Rhodo- species files; M. nodosa phase planned** [decision, 2026-12-21]
User 2026-12-21: every species in the same format and nomenclature, each defined by its own species
file, and work returns to *M. nodosa* on this branch (PLAN.md Phase 8). Until now the stage A
settings were applied by `simple_variant()` on top of species files that kept the damage-mode
settings (T64, T66). Changed in `data/rust_species_params.csv`, both Rhodo- species, files
regenerated by `scripts/csv_to_yaml.R`:
- `rust_hazard_mode` damage -> instant; `damage_debt` accumulate -> none; `rust_flower_driver`
  damage -> pressure; `rust_lag_mode` none -> exposure_hill (model_choice rows, source T66, T68).
- `rust_flower_dose_response$max_effect` 0.95, PRIOR [0.5, 1] -> 0, fixed (flowering suppression off,
  as *M. nodosa*). Fruit loss on flowering plants (`rust_recruit_dose_response`) is unchanged.
- `rust_site_sd` and `damage_tolerance_site_sd` 1 -> 0. Their prior ranges are kept, for stage B and
  the earlier fits.
- `rust_dose_response$age_floor` and `rust_lag_half` take the stage A posterior medians as their
  values: R. rubescens 0.42 and 5.4 yr, R. psidioides 0.34 and 1.6 yr (T65). Their prior ranges are
  kept. Fits sample the range and projections sample the posterior, so the values serve single runs only.
With the damage mode no longer selected, the generator leaves the damage-chain rows
(damage_gain, damage_recovery, damage_mortality, damage_tolerance, damage_reserve) out of the files.
The rows stay in the CSV. The damage-mode fits and screens (T40-T63: `runner/fit_survey.R`,
`runner/abc_waves.R`, `runner/morris_survey.R`) need the earlier files. `damage_mode_root()`
(`runner/fit_survey.R`) rebuilds them in a temporary root, from a copy of the CSV that holds the
pre-T68 values (`DAMAGE_MODE_SET`). Its parameters are identical to the earlier files, and its priors
differ only in the dropped flowering prior and in the reason text. The tests of those runners use it.
The command-line damage-mode runs (set `MNSIM_ROOT` to such a root) have not been tried end to end.
Check: for each species, a 40-yr run from the old file with `simple_variant()` is identical to a run
from the new file (same seed, rust on). A test now asserts that `simple_variant()` changes nothing on
the new files (`tests/testthat/test-fit-simple.R`). `simple_variant()` is kept so the fit and range
runners state the model they assume. The fit's spin-up cache key (`simple_hash`) changes with the
files, so a refit rebuilds the spin-ups; the stands are the same, as the pre-rust years do not depend
on the changed settings. *M. nodosa* is untouched (regression references unchanged).
*M. nodosa* is the general model with the lag off: `rust_hazard_mode` instant with `rust_lag_mode`
none. PLAN.md Phase 8 takes over the open items of `ROADMAP.md` on the shared tools. It starts with
an audit of the *M. nodosa*-only code paths (8a), then a refit to the Pegg plots with the shared
ABC that tests whether *M. nodosa* needs the lag (8b).

**T69. *M. nodosa* audit for Phase 8** [result, 2026-12-21]
Audit of *M. nodosa* against the shared tools: `docs/m_nodosa_audit.md`. The names are already
common: every *M. nodosa* field exists under the same name in the Rhodo- files. *M. nodosa* is the
general model with the clonal stage and the exposure lag off. It differs in its targets and fitting
route (validation file and plot table with a binomial-mixture grid search, against CSV target rows
and ABC). It also differs in projecting from a uniform `ensemble_draws` band rather than a posterior,
in its fixed demography, its between-site term, and fruit loss to rust (off).
Proposals P1-P9 await the user. One reading changes the plan. The Pegg plots were observed 10-12
years after rust arrived, so they cannot test an exposure lag: L is 0.95 or more by then for the
Rhodo- lag values (n = 4). Proposed: keep the lag off for *M. nodosa*, with a sensitivity run.
Per-tree data from G. Pegg may not arrive (user, 2026-12-21). The plan proceeds on the interim
plot-level table (P8), with its approximations listed as gaps.

**T70. Shared fit design and *M. nodosa* priors proposed** [proposal, 2026-12-22]
The user approved audit proposals P1-P9 (T69) and asked for the priors table and the design note.
- `docs/m_nodosa_priors.md`: prior ranges for the eight *M. nodosa* demographic and fire values now
  fixed. Check: no-rust stands at each range end, 250 yr, 2 seeds. Every stand persisted, and
  generation time stayed within 21-26 yr (base 23.9).
  - The *M. nodosa* window (3 T_g, 63-78 yr) is never capped at 100 yr, so demographic uncertainty
    reaches the window length. That cap took this effect away for the Rhodo- species (T67).
  - Also proposed: priors for the fitted parameters, resprout `max_effect` [0, 1] and `rust_site_sd`
    [0, 4].
- `docs/design_shared_fit.md`: one ABC driver for all species, configured per species by a `fit`
  block in `species/<sp>_validation.yaml`.
  - Two simulators: `survey` (Rhodo-, unchanged) and a new `pegg`, which samples 50 tagged trees per
    plot as the paper did.
  - Stage A fits resprout `max_effect` alone to the Yarringully and seven-plot means. Stage B adds
    `rust_site_sd`, fitted to the share of plots with no deaths.
  - A sensitivity refits on the five plots with exact counts.
  - One range runner projects from the species' posterior, with `ensemble_draws` as the fallback.
    It does not apply `simple_variant()`, which would wrongly switch the lag on for *M. nodosa*.
- Open for the user: the statistics and stages, the priors, and whether a persistent site effect
  (lasting low-rust sites) is acceptable for *M. nodosa* when the Rhodo- species set lasting refuges
  aside. Also the runner names.

**T71. *M. nodosa* fit decisions: Yarringully and the plots' mean, no persistent site term** [decided, 2026-12-22]
User, on the T70 design: "1 Yes, accept these targets with resprout rust mortality alone as M nodosa
base model. 2 yes, 3. no... I think this is likely inappropriate here, too, as for Rhodamnia /
Rhodomyrtus... 4. new runner names fine"; stage A models Yarringully, "perhaps part B could be
relaxing this, to model the average of outcomes across plots, including those where no mortality
was recorded... this could be compared to havplot outcomes... then, we could try something with
explicit heterogeneity across sites".
- **Stages.** Both fit resprout `max_effect` alone, prior [0, 1], with no site term.
  - Stage A, the base model: Yarringully alone (24/50 dead by Jan 2022).
  - Stage B: the mean share dead over the seven plots (0.19), each at its own cell and interval.
  - Fitting them separately shows the gap between Yarringully and the average; a joint fit (as T70
    proposed) would sit between them and hide it.
  - The share of plots with no deaths is a check on stage B, not a target. It shows whether the
    variation already in the model is enough: cell pressure, year-to-year rust (C3) and the
    50-tree sample.
  - Projections from both are compared with the range-wide plot data (HAVPlot, private; numbers in
    `internal/`), as corroboration.
- **No persistent site effect.** `rust_site_sd` stays 0 for *M. nodosa*: lasting low-rust sites
  are refuges, set aside as for the Rhodo- species (T66). Row recorded as a model choice.
- **Explicit variation between sites** is not pursued (user, 2026-12-22, on the follow-up): "in
  the rhodos, this was not a very profitable exercise... not because we don't have good hypotheses,
  but we don't have enough data to meaningfully distinguish among hypotheses". If the stage B check
  misses the zero-death plots, that is reported as a finding.
- **Priors.** Written into `data/m_nodosa_params.csv` and `species/m_nodosa.yaml` as approved:
  - eight demographic and fire values;
  - resprout `max_effect` [0, 1], keeping its RANGE note for `ensemble_draws` until the fit.
  - Values are unchanged, so model runs are unchanged (params identical; 37 -> 46 priors).
- **Names.** `fit_species.R`, `range_species.R`, `species_fit.R` accepted.

**T72. Shared fit, step 1: the fit block and one fit runner** [done, 2026-12-22]
Built as approved (`docs/design_shared_fit.md` sections 2, 5 and 7, step 1; T71).
- **Set-up.** The `validation` layer of `config/schema.yaml` gains a `fit` block:
  - simulator (`survey` or `pegg`) and check seed;
  - the demographic keys;
  - stages A, B and Bx (B and Bx optional), each with seed, fitted keys and statistics;
  - held-out checks with their observed values.
  The loader accepts optional settings and string vectors.
- **Rhodo- validation files.** New `species/r_rubescens_validation.yaml` and
  `species/r_psidioides_validation.yaml` hold the constants of `runner/simple_model.R` unchanged:
  seeds (stage B = A + 7, as `fit_simple.R` did), keys, statistics and demographic keys. The Olney
  check value (0.533, T50) moves from code to the *R. rubescens* file.
- **Code.**
  - `runner/species_fit.R`: the generic helpers moved from `simple_model.R`, renamed
    (`survey_run`, `fit_hash`, `fit_sites_table`, `fit_site_params`), plus `fit_spec()`,
    `fit_config()`, `fit_observed()` and `fit_run_fn()`. `fit_spec()` refuses an unset stage;
    `fit_config()` refuses keys without priors; `fit_observed()` refuses statistics without targets.
  - `runner/fit_species.R`: the driver (--sim, --abc, --check, --bench), writing to `results/fit/`,
    with no variant on the species file.
  - `runner/fit_simple.R` is now a wrapper: the same driver, writing to `results/fit_simple/`
    with `simple_variant()`, so the cache hash is as before. `simple_model.R` keeps its constants
    and the old function names as aliases.
- **Identity, checked.**
  - Tests (`test-species-fit.R`): the files equal the constants, and the old-path config, priors and
    cache hash equal the old `simple_config()`.
  - Outside the suite: `--abc` on the saved draws gives posteriors identical to the saved ones, for
    both species and stages, by the old and new paths. Saved draw 1 of *R. psidioides* stage A,
    re-simulated by both paths, gives identical statistics (56 s cold).
- **Not yet.** The `pegg` simulator and the *M. nodosa* fit block (step 2), and the range runner
  (step 4). `range_simple.R` is unchanged.

**T73. Shared fit, step 2: the Pegg simulator** [done, 2026-12-22]
Built as designed (`docs/design_shared_fit.md` section 3; T71), in `runner/pegg_fit.R`.
- **Scenario and cache.** The V2 scenario (spin-up 1910, rust 2010, one fire in model year 2020
  burning every plant, no other fire), one stand per plot at N0 500, at the plot's nearest occupied
  cell. The stand at the end of 2009 is cached per pool set and plot; each draw runs 2010-2022 with
  its own seeds. No persistent site effect.
- **Cells.** Yarringully falls in the rust anchor cell (pressure 0.700). The other plots' cells are
  at 0.699-0.700; Wallabi Point, Knappinghat and Saltwater share one cell, each with its own stand.
- **Observation.** The cohort is mature plants alive before the fire and not killed by it. Each
  plot's 50 tagged trees die binomially interval by interval, those at risk being the previous
  interval's survivors, at the plot's own months (constant rate within a year, as V6).
- **Statistics, computed from the plot table** (`pegg_targets()`): Y_dead 0.48, plots_mean_dead
  0.191, plots_share_none 0.429, the exact-plot versions 0.268 and 0.2, and each plot's share
  dead. Yarringully's total is checked against its CSV row (V1).
  - Small change from the design: computed in `runner/pegg_fit.R` from
    `runner/data/pegg2025_mnodosa_plots.csv` (cited by the row `pegg_plots_interval_mortality`), not
    as new rows through `scripts/targets.R`, which reads only the Rhodo- CSV. No values were copied.
  - The plot table gains a `total_exact` column: FALSE for the two inferred zeros (Saltwater,
    McClymont Creek). Yarringully's split between visits is read by eye, but its total is exact.
- **Fit block** in `species/m_nodosa_validation.yaml`:
  - stage A: Y_dead;
  - stage B: plots_mean_dead;
  - stage Bx: plots_mean_dead_exact.
  Each fits resprout `max_effect` on [0, 1]. The demographic keys are the eight approved priors
  plus the senescence and juvenile-decline terms. Y_flowering is a held-out check.
- **Y_flowering is structurally 0** with the fixed two-year resprout window (D3). Resprouts from a
  fire in model year 2020 recover in 2022 at the earliest, so none can be recovered by Jan 2022
  (observed 4 of 26 flowering). V5's 13% predates the fixed window. Kept as a check and reported;
  `resprout_yrs_base` [1, 4] is in the demographic sensitivity.
- **Benchmark** (1 core): stage A 0.6-0.9 s cold and 0.1 s warm; seven plots 3.0 s cold and 0.4 s
  warm. 3,000 draws take minutes, not the hour estimated.

**T74. *M. nodosa* fitted with the shared ABC: stages A, B and Bx** [results, 2026-12-22]
Run: `runner/fit_species.R m_nodosa <stage> --sim 3000 6`, then `--abc --check 300 6` (tolerance
0.05; results in `results/fit/m_nodosa_<stage>/`). One fitted parameter, resprout `max_effect`, on
[0, 1]. Simulating took 2 min (A) and 9 min (B, Bx) on 6 cores.

| Stage | Fitted to | max_effect, 10/50/90% | Accepted (ESS) |
|---|---|---|---|
| A (base) | Yarringully, 0.48 | 0.42 / 0.57 / 0.72 | 192 (94) |
| B | seven plots' mean, 0.19 | 0.28 / 0.34 / 0.43 | 157 (131) |
| Bx | five exact plots' mean, 0.27 | 0.39 / 0.47 / 0.55 | 175 (119) |

- **Agreement with the old route.** Stage A agrees with the V4 Yarringully calibration (0.53,
  range 0.32-0.78), now with a narrower posterior.
- **The gap between Yarringully and the average.** Fresh-stand checks, 300 posterior draws on fresh
  stands, medians with 10-90%:
  - stage A predicts a plots' mean of 0.29 (0.21-0.37) against 0.19 observed;
  - stage B predicts Yarringully at 0.34 (0.24-0.44) against 0.48 observed.
  - Bx lies between: Yarringully 0.42, plots' mean 0.24.
- **Plots with no deaths are not reproduced.**
  - In every stage, fewer than 1% of check draws give any plot without deaths (observed 3 of 7).
  - The model's plots differ only by binomial sampling of 50 trees and small year-to-year rust
    variation. Stage B, for example, gives every plot 0.06-0.40 dead (10-90%), against observed
    0-0.56.
  - Kiwarrak (0.56) is above the model's range in every stage.
  - Reported as a finding, as decided (T71). No other between-site form is pursued.
- **Background death (V6 risk), measured.** With almost no extra resprout mortality (`max_effect` <
  0.05, 130 prior draws), deaths are 4% at the mid-north coast plots (18 months) and 10% at
  Yarringully and Bundjalung (25-26 months). 11% of plots then have no deaths. So background death
  alone does not rule out zero-death plots. They are lost because one rust level must also give the
  plots with many deaths.
- **Pattern by region.** Within a stage, the model gives Yarringully and Bundjalung (followed to
  25-26 months) more deaths than the mid-north coast plots (18 months), because they are followed
  longer at the same pressure. Observed, Bundjalung had none and Kiwarrak the most.
- **Y_flowering** is 0 in every draw (structural; T73).
- Next: projections from stages A and B through the range runner (design step 4), with HAVPlot
  corroboration (numbers in `internal/`).

**T75. Range runner; *M. nodosa* projections from stages A, B and Bx; what drives them** [results, 2026-12-23]
Design step 4 (`docs/design_shared_fit.md` section 4).
- **Runner.** `runner/range_species.R <slug> <n_runs> <cores> <stage> [fe=<x>] [demog] [lag=<E50>]`.
  - It takes joint draws from `results/fit/<slug>_<stage>/posterior.csv` (or `results/fit_simple/`);
    stage `ensemble` uses the species file's `ensemble_draws` instead.
  - The species file is used as it is. `demog` draws the fit block's `demog_keys` on their priors,
    with `resprout_yrs_base` drawn so each whole year is equally likely. `fe` sets fire exposure,
    and `lag` switches on the exposure lag.
  - Output goes to `results/range/<slug>_<stage>[...]/`, with a `summary.txt`. For the Rhodo-
    species the run plans are identical to `range_simple.R` (test). `range_simple.R` is kept as the
    old entry point.
- **Bug found and fixed: single-key posteriors were ignored.** In `plan_range_run`
  (`runner/range_ensemble.R`), a posterior with one key lost its name (`posterior[j, pk]` dropped
  to an unnamed number). `vec_to_params` then set nothing, so every run kept the species file's
  value.
  - Only *M. nodosa* has a single-key posterior. Every Rhodo- and abc posterior has 2-12 keys
    (checked), so no earlier result is affected.
  - Fixed with `drop = FALSE`; a test was added. The first set of runs (all at the interim 0.53)
    is kept as `results/range/m_nodosa_A_fixed053`.
- **Projections.** 1,000 runs each, 7 cores, about 35 min each. The posterior draws were checked in
  the run plans: max_effect medians A 0.57, B 0.34, Bx 0.47.

| Ensemble | LC/NT | VU | EN | CR | Decline, 10/50/90% | T_g (yr) |
|---|---|---|---|---|---|---|
| A (base) | 1.4 | 66.1 | 26.4 | 6.1 | 40 / 48 / 74 | 23.7 |
| B | 1.6 | 67.3 | 28.3 | 2.8 | 40 / 48 / 68 | 23.7 |
| Bx | 1.6 | 66.5 | 27.4 | 4.5 | 40 / 48 / 71 | 23.7 |
| A, all at 0.53 (pre-fix) | 1.4 | 66.0 | 27.8 | 4.8 | 40 / 48 / 73 | 23.7 |
| A, demography drawn | 4.4 | 51.4 | 36.1 | 7.9 | 35 / 48 / 78 | 20.3 (12.8-29) |
| A, lag E50 1.6 yr | 1.6 | 63.2 | 29.4 | 5.8 | 41 / 48 / 73 | 23.7 |
| A, lag E50 5.4 yr | 1.4 | 67.3 | 26.8 | 4.5 | 40 / 48 / 73 | 23.7 |
| A, fire exposure 0.5 | 1.9 | 75.0 | 21.1 | 2.0 | 42 / 48 / 64 | 23.7 |

  - NSW (895 runs) and Qld (105) are close, with Qld slightly more LC/NT (about 6%). The window
    is 70-72 yr, except under drawn demography (38-87 yr; 55 runs short relative to T_g).
  - The flowering-only decline is within 1-3 points of the mature-plant decline in every ensemble.
- **Stage choice barely matters.** A and B differ by 0.23 in max_effect, but the median decline is
  48% in both. Only the upper tail moves (CR 6.1% vs 2.8%). Across the 2,000 A and B runs, decline
  rises about 7 points per unit of max_effect, with no trend across bins. The lag (audit P5) and
  fire exposure 0.5 also leave the median unchanged.
- **What sets the decline: the age-dependent rust hazard.** A diagnostic decomposition used 140
  paired runs on the stage A plans, with each rust term switched off in turn (ad hoc script, not
  committed). Median decline:
  - base 47.7%; no rust at all -0.5%;
  - resprout `max_effect` 0: 47.2%;
  - rust delay 0: 47.4%;
  - age hazard off (`age_peak` and `age_floor` 0): 0%;
  - adult floor alone 0: 28%.
  The whole projected decline therefore comes from `rust_dose_response` `age_peak` (0.3, juvenile)
  and `age_floor` (0.025 per year, adult). Both are T6 proposals carried over from the original
  `params.R`, `prior: true` and not fitted. The fitted resprout term adds deaths only around fires.
- **Sensitivity to those two.** 400 runs drew `age_peak` on [0.1, 0.6] and `age_floor` on [0, 0.1]
  (their priors), with the stage A posterior:
  - Median decline 69% (37-87%). LC/NT 6.5%, VU 14.5%, EN 54%, CR 25%.
  - The category follows the adult floor:
    - floor ≤ 0.0125: VU or EN (30% LC/NT);
    - 0.025-0.05: 73% EN;
    - above 0.075: 59% CR.
  - In a linear model, decline rises 4.6 points per 0.01 of floor and 4.7 per 0.1 of peak.
    max_effect is not significant once these are in.
- **Consequence.** The *M. nodosa* category rests on an unfitted adult rust hazard. The Pegg fit
  constrains a term that hardly moves the projection. The Pegg deaths also include `age_floor`
  deaths (part of the background death measured in T74), so the two are not separable from
  Yarringully alone. This is a question for the user; nothing is changed here (rule 7).
- **HAVPlot corroboration** (2026-12-23, at the user's request). Stages A and B, and A with the
  age hazard on its priors, were compared with the range-wide plot data. The comparison covered
  overall occupancy and the post-fire contrast, using the method of the Rhodo- comparison. Private:
  scripts and numbers are in `internal/` only. HAVPlot is used as corroboration, not validation:
  the targets were known before the run. (An earlier draft of this entry said the data were in
  `private/`. They are not.) In place of a fit to HAVPlot (user, 2026-12-23), a bracket with
  `max_effect` fixed at 0 and 1 was run the same way, to see what the model can reach; results
  in `internal/` only.

## Decision log

| Date | ID | Decision |
|---|---|---|
| Oct 2026 | A1 | Criterion A4 (switched from A3) |
| Oct 2026 | A2 | One fixed window per run; no worst-window search |
| Oct 2026 | A4 | Count all mature individuals; keep flowering-only alongside |
| Oct 2026 | A5 | Report category distribution across runs |
| Oct 2026 | V2 | Pegg: deaths by cause; survey = end of model year 2021 |
| Oct 2026 | V3 | Fit the two-year endpoint only |
| Nov 2026 | C2 | Single rust anchor; SDM normalised at the anchor cell |
| Nov 2026 | V4 | `max_effect` 0.53; ensemble range 0.32-0.78 |
| Nov 2026 | D3 | Fire: per-fire size; stand reached with P = size; cover 0.9; kill ceiling linear in size |
| Nov 2026 | C5, E1, E2 | Resprout delay via the disease triangle; Weibull hazard -> annual probability; recruits = first-year survivors |
| Nov 2026 | D1 | NSW + Qld fire records on one footing: union of a year's fires, land base, fire year >= 10% of land; NSW 1987-2024 |
| Nov 2026 | D2 | Fire-rate prior by maximum likelihood over all cells, shared by both states |
| Nov 2026 | D4 | Qld fire scars 2014-2024 only; automated 1987-2013 mapping rejected (border check) |
| Nov 2026 | D5 | Wildfire-only default; all fire and planned burns kept per cell for comparison and management scenarios |
| Nov 2026 | B4, C2 | SDM averaged over each cell's land, not read at the centre: fills the 16 coastal cells |
| Nov 2026 | C4 | Current SDM kept; rust uniform along the coast; random-background gradient shown to follow survey effort |
| Nov 2026 | D3 | Fire-only resprout window fixed at 2 years (was Poisson, mean 3), set before the Phase 2 fit |
| 2026-11-20 | T16 | *Uromyrtus australis* added to the species set; needs the clonal stage before it runs |
| 2026-11-21 | T17 | Clonal stage: ramets in genets, root suckering, rootstock survival; optional, off for M. nodosa |
| 2026-11-21 | T20 | Olney exclusion trial as damage-mode validation: one run per arm, shared yearly pressures, annual comparison; R. psidioides recovery prior from R. rubescens |
| 2026-11-21 | T19 | Accumulating rust damage: per-plant crown damage with recovery, death risk from damage, reset by fire; optional, off for M. nodosa |
| 2026-11-21 | T18 | Rust anchor is a property of place (landscape file, fixed anchor cell); modes constant and sdm_gradient; species arrival year and ramp |
| Nov 2026 | V6 | Phase 2: fit level and between-plot spread of post-fire mortality at seven Pegg plots, by interval |
| 2026-11-19 | T1 | Six fixed-seed regression scenarios from `params.R` at test scale (density parameters x 0.03); references store their params |
| 2026-11-19 | T2 | Second check: mature mortality, Pegg fraction dead and rust mortality over 20 seeds, tolerance 4 sd of the difference |
| 2026-11-19 | T3 | Reference-update procedure (docs/reference_updates.md); stats baseline kept across draw-order refactors; owner installs references |
| 2026-11-19 | T4 | Four config layers (species, landscape, assessment, validation); rust arrival 2010 for all species; windows are species settings with T_g-relative warnings |
| 2026-11-19 | T5 | parlib: unittests fixture completed (schema test added), diags archived, param_ranges format for Phase 4 priors |
| 2026-11-19 | T6 | M. nodosa values in data/m_nodosa_params.csv (rule 5 names both CSVs); 19 untraced active values marked as priors |
| 2026-11-19 | T7 | YAML schema + loader (config/, species/m_nodosa.yaml, R/species_config.R); identical to get_default_params(); rule 5 checked at load; remaining 18 untraced rows made priors |
| 2026-11-19 | T8 | params.R switched to the loader (same interface, identical output) |
| 2026-11-19 | T9 | Runner and spatial constants moved to config (assessment.yaml, species assessment/spatial/ensemble_draws blocks, m_nodosa_validation.yaml, landscape spatial); default species in run_defaults.yaml; data in spatial/data/m_nodosa/ |
| 2026-11-19 | T10 | Qld fire download area derived from all species grids (cells north of border − band, + 0.25° margin); downloads record their area; coverage checked |
| 2026-11-20 | T11 | A4 runs warn when the gen-time window < 3 T_g or the spin-up before it < 5 T_g (config/assessment.yaml); summaries flag them (`tg_windows_ok`) |
| 2026-11-20 | T12 | Swappable parts: registries for fire response, cell rust pressure and recruitment curve (Ricker wired in, unused); `draw_annual_env()`, `expected_recruits()`, `update_flowering()`; optional schema fields keep existing species unchanged |
| 2026-11-20 | T13 | One Australia-wide master grid (110–160 E, 45–9 S, 0.1°) for cell ids; fire tables shared over all species' cells and built incrementally; fire prior fitted per species |
| 2026-11-20 | T14 | Error found and corrected: NSW cell-year tables were shifted by one cell after a zero-land cell (234/256 NSW cells held another cell's record); tables, site table and fire checks rebuilt; D2/D4 still hold; range, Pegg-site and V4 runs to redo |
| 2026-11-20 | T15 | Species `fire_exposure` (optional, habitat share of cell fire rate); fire-change scenario (from a year: rate and fire size multiplied, optional ramp), set by runners, paired with baseline |
| 2026-11-21 | T21 | Rust suppression of flowering and fruit: site pressure in both hooks; mothers weighted by fruit success; optional flowering driver `damage` (crown damage D); census columns; mature count unchanged, a prospective "will never reproduce" test left for later |
| 2026-11-22 | T22 | Species files generated from the CSV by `scripts/csv_to_yaml.R`; only rows named after model fields fill them; literature rows are evidence linked by `data/param_evidence_map.csv`; gaps in `docs/parameter_gaps.md` |
| 2026-12-02 | T23 | Mechanical field rows (anchor-derived rust level, fixed forms, fire machinery, resistance placeholders, microsite) added for the six species, as for M. nodosa |
| 2026-12-02 | T24 | Modes per species: clonal genet for R. rubescens, R. psidioides, U. australis; damage mode and damage-driven flowering for the two Rhodo- species; constant pressure for R. psidioides, latitude gradient for A. beckleri; U. australis rust from 2018 |
| 2026-12-02 | T25 | Age at first flowering prior [2, 8] yr (sd as M. nodosa, [0.5, 3]) for R. rubescens and R. psidioides (set by the user); R. psidioides flowers within 2 yr in cultivation (lower bound) |
| 2026-12-04 | T26 | Longevity priors (set by the user): `weibull_lambda` 40 [20, 80] (R. rubescens), 15 [8, 30] (R. psidioides), k = 1; senescence half_sat 100 [40, 200] and 30 [15, 60], max_effect and hill as M. nodosa; centred on the listings' generation lengths, so the A4 window follows them |
| 2026-12-04 | T27 | Juvenile decline priors as M. nodosa for R. rubescens and R. psidioides (set by the user); conspecific-only canopy accepted as a simplification for mixed rainforest; seedling rust evidence relinked to `rust_dose_response` |
| 2026-12-04 | T28 | Recruitment priors (set by the user): R_max 1000 (R. rubescens) and 2000 (R. psidioides, faster turnover; holds the no-rust stand near N0), K_half 4000; shade off; selfing 0.05 [0, 0.2] for both |
| 2026-12-04 | T29 | Clonal corrections: rootstock hazard only for established genets (it had also killed seedling genets); sucker pulse counts mature ramets killed only. Clonal priors for R. rubescens (mostly seed, low suckering) and R. psidioides (sucker pools; rootstock floor and hazard to fit to the 2018 figures) |
| 2026-12-07 | T30 | Rust and damage priors, the same for R. rubescens and R. psidioides: high young-plant hazard, low adult floor (adults die by damage), saturating damage gain, Olney-based recovery [0.5, 0.95] (replaces T19's include-0 condition), sigmoid damage death; site sd 1 [0, 3] |
| 2026-12-07 | T31 | Fire priors for R. rubescens and R. psidioides as M. nodosa with wider ranges; fire exposure 0.5 [0.2, 1] for both for now (rainforest habitat; no evidence for a difference), to revisit with FESM-based fire rates by vegetation type |
| 2026-12-07 | T32 | Flowering (sigmoid in crown damage) and fruit (saturating in pressure) suppression priors, the same for R. rubescens and R. psidioides; strong, from Tucki Tucki and no fruit since rust |
| 2026-12-07 | T33 | Assessment windows: R. psidioides as M. nodosa, R. rubescens longer (1300; 1660-1910) for a T_g up to ~48 yr; range box 148-155 E, 38-23 S for both; loader resolves settings cited by CSV row. No gaps left for either species |
| 2026-12-07 | T34 | Species files written for R. rubescens and R. psidioides; smoke test (50 yr, small stand, rust and forced fire) passes |
| 2026-12-07 | T35 | Olney runner carries the clone table (clonal species); first Olney validation of R. rubescens at prior centres: untreated, treated and stand mortality close; start too damaged and the partially treated arm early (annual step, no lag). Decided: Olney held out entirely as validation in Phase 5 |
| 2026-12-07 | T36 | Calibration targets for R. rubescens and R. psidioides (`scripts/targets.R`): per-site mortality (Olney SF 1 held out; tail ≥ 20% for R. rubescens), Table 10 resurveys, transparency, 2018 population status, fruit; survey sampled as in the field (20 stems aged ≥ 3 yr per site); site pressures from occupied SDM cells; Morris then 8-12 parameters |
| 2026-12-08 | T37 | Spatial pipeline run for R. rubescens: 583 occupied cells, 439 cells added to the shared fire tables, site table written; SDM rust pressure nearly uniform over the range (381/583 cells within 1% of the anchor), so site spread rests mainly on `rust_site_sd`; `MNSIM_SPECIES` and `ALA_EMAIL` environment variables |
| 2026-12-08 | T38 | Survey-site runner (`runner/survey_sites.R`): one stand per site and population, stems alive before rust and aged >= 3 yr; N0 100 per site, 30 per status population; transparency baseline 0.32 for both species. At prior centres R. rubescens mortality far above the surveys (0.42 vs 0.08). Benchmark: 83 s and 170 s per draw, spin-up ~95% of the time |
| 2026-12-08 | T39 | Spatial pipeline run for R. psidioides (279 cells, 21 added to the fire tables); its survey sites take fire from cells and keep constant pressure. Decided (user): every ABC draw runs its own full spin-ups (T38) |
| 2026-12-08 | T40 | Morris screening of the survey statistics (`runner/morris_survey.R`): 44 factors, r = 10, unit-scale design, common random numbers, full spin-ups. Phase 5 to run in stages (1,000 prior draws locally, then ABC-SMC elsewhere); parameters the data leave open feed the fieldwork priorities |
| 2026-12-08 | T41 | Morris: no prior draw reproduces the R. rubescens surveys (60% of sites without deaths). Background stem death (1/weibull_lambda) alone exceeds the observed mortality. Decided (user): survey clumps (genets), dead only when the whole plant is dead; effect small, as nearly all genets have one stem. Decided (user): weibull_lambda priors raised, R. rubescens 150 [40, 400], R. psidioides 20 [10, 60] |
| 2026-12-08 | T42 | Morris re-run after T41: rust-damage terms lead, fire last; fit set 10-11 parameters. Stage 1: 1,000 prior draws per species (`runner/prior_survey.R`), all priors drawn, independent seeds; result 2026-12-09: no draw reproduces the surveys; field mortality accelerates after arrival, model death rate plateaus within ~2 yr; options (hazard accumulation, observation changes) with the user |
| 2026-12-09 | T43 | Chosen (user): damage memory, death risk from a running average of crown damage (one parameter, nests the current damage mode); design note approved and built (prior [0.15, 1], M survives fire); prior run repeated with it. Observation-model refinements (T42 option 2) parked |
| 2026-12-09 | T43 | Result: memory barely changes the fit (memory delays deaths but cannot exceed the settled damage's risk); a focused 300-draw check over the fit set shows the misfit is structural |
| 2026-12-09 | T44 | Agreed (user): R. psidioides scored as recorded: "reduced to suckers" = no mature stem with a living canopy (D < 0.9); fruit = mean fruit success of flowering plants with years without flowering as 0 (census `fruit_score`; "any fruit" tried and dropped). Rust arrival spread between sites proposed and declined (user): arrival in 2010 everywhere |
| 2026-12-10 | T45 | Variable rust years (conc 5, per site or shared) tested for both *Rhodo-* species: no improvement; anchor conc kept at 20 |
| 2026-12-10 | T46 | Background death without rust too high for the surveys. Survey counts stems past the juvenile stage; juvenile decline a first-year process (half-age [0.5, 1], Hill [4, 8]); adult priors shifted to lower death (R. rubescens lifespan [150, 600], senescence [100, 300]; R. psidioides [50, 200], [60, 150]). Conflict with the committee's short generation length for R. psidioides logged; habitat change as a possible explanation, outside scope |
| 2026-12-11 | T47 | Flush escape years (U-shaped yearly pressure, conc 1) tested for R. rubescens: no effect on the conflict between sites without deaths in 2014 and the 2014-16 rise; not pursued |
| 2026-12-11 | T48 | Phase 5 attempts consolidated; damage memory (T43) removed from the model; damage debt (accumulated damage above a tolerance) proposed in docs/design_damage_debt.md |
| 2026-12-11 | T49 | Damage debt built as an optional switch (`damage_debt`, default none = the model as before, tested identical); off for M. nodosa and all species files; for use where exclusion data allow fitting it (R. rubescens, Olney), as an illustration of cumulative impact |
| 2026-12-11 | T50 | Olney fitted for R. rubescens damage debt (two damage levels, Olney and surveys, separate tolerance from reserve; Olney alone does not); partially treated arm stays a check; HAVPlot range-wide decline becomes validation; priors tolerance [0.2, 0.8], reserve [0.5, 6] (user). Result: stop rule met, debt no better than the current model (sites barely differ in modelled damage; site variation is in response, not damage). Open: site-varying tolerance (proposal) |
| 2026-12-11 | T51 | Damage debt removed from the code (documented in design_damage_debt.md section 9 and T49-T50); site tolerance proposed (design_site_tolerance.md): a persistent site shift of the damage-to-death threshold, one parameter, with optional shared stressful years |
| 2026-12-11 | T52 | Site tolerance stage 1 built (`damage_tolerance_site_sd`, logit shift of the damage-death half-saturation per site; default 0 = unchanged; Rhodo- prior [0, 2]); focused check against T50 |
| 2026-12-11 | T53 | Site tolerance stage 2 built at the user's request (`damage_tolerance_year_sd`, yearly logit shift of the damage-death half-saturation shared by the sites of a run; 0 turns it off; Rhodo- prior [0, 1.5]); whether it is needed to be judged against the HAVPlot decline; tolerance site prior not widened |
| 2026-12-12 | T53 | Working model is stage 1 only: `damage_tolerance_year_sd` fixed at 0 for both Rhodo- species (user); revisit only if both species need it; R. rubescens S2 misfit carried as unexplained variation; next R. psidioides |
| 2026-12-12 | T54 | R. psidioides check of site tolerance (stage 1): helps the 2014 per-site pattern (13 vs 1 draws within 50%), sd inside prior; 2018 collapse not reached in either arm (no extinctions); clonal/rootstock parameters are the next candidates |
| 2026-12-13 | T55 | R. psidioides: rootstock and sucker parameters fitted; no effect on the 2018 collapse (extinct max 0.045, suckers max 0.42); binding constraint is canopy status (mature stems with damage < 0.9); next: trace which stems keep populations out of the 'suckers' class |
| 2026-12-13 | T56 | Share of trees above 90% (R. psidioides, 0.82) and 60% (R. rubescens, 0.79) transparency added as targets; the same 11-parameter fit set for both species; sucker counts only a loose check (user: suckers count little for conservation); species differences reflect available data |
| 2026-12-13 | T57 | Bare living crowns (R. psidioides): field definitions checked (dead = 100%, epicormic shoots on dead stems scored dead; transparency pooled over trees, 57% dead); misfit survives on living trees; accepted, share above 90% not fitted; no new structure |
| 2026-12-14 | T58 | Stock-take (user): lagged death pulse plus site spread, corroborated by independent range-wide data (now corroboration, not validation; not fitted). Debt reopened, with site-varying tolerance, as one mechanism; approved for both species, theta [0.2, 0.9], R. psidioides 2018 extinct share fitted |
| 2026-12-14 | T59 | Calibration in waves (history matching with GAM emulators, then one rejection ABC); no SMC (user) |
| 2026-12-14 | T59 | Waves built; from wave 3 a joint implausibility (residual correlation, chi-squared 99.5%) in place of the one-at-a-time cut (user) |
| 2026-12-14 | T60 | R. psidioides 2018 extinct share counts visible stems only (age >= min_age), not seedlings; was 0 in every draw |
| 2026-12-17 | T61 | Wrap-up (user): fit only plant-number statistics (crowns dropped), ABC on existing wave draws with importance weights; projections as a lower bound beside a precautionary pulse scenario; knowledge-gaps report; paused runs abandoned; range-wide data corroboration only |
| 2026-12-17 | T61 | R. rubescens fitted on cumulative loss by the 2016 resurvey and the Olney stand only (v3); 2014 snapshot statistics kept as checks; projections from the model posterior for both species, generation length inferred per run (user) |
| 2026-12-18 | T62 | Pulse scenario reconsidered (proposal): fitted projections no longer a lower bound; one yearly multiplier on rust-caused death for scenarios after the die-off (losses stop, slowing, recurring pulses); docs/design_pulse_scenario.md, awaiting decisions |
| 2026-12-19 | T63 | R. psidioides sparing: base projection 100/100 runs CR 97%; half-life 1.5 and 6 yr give CR 89% and 93%; floor 0.3 has no acceptable fit (check mean dead 0.10), its projection not used; lost runs were out-of-memory kills |
| 2026-12-19 | T64 | Direction (user): stripped-back average-decline model on the M. nodosa form; simple first; clonal stage kept; rust death with an exposure lag replaces the damage chain; demographic and fire parameters fixed; means only; docs/design_average_decline_model.md proposed |
| 2026-12-20 | T65 | Average-decline model fitted (stages A, B) and projected: means fitted as well as or better than the current model; CR 99-100% for both species (current CR 97%); fire exposure 0.2-1.0 no effect; misses rp site extinctions by 2018 and the rr Olney stand; A vs B pending user |
| 2026-12-20 | T66 | Stage A (exposure lag, no site variation, 2 fitted parameters) adopted as the Rhodo- projection model (user); stage B reported as the test of site variation; closest of all versions to the range-wide data (corroboration, numbers private); synthesis docs/rhodo_average_decline.md |
| 2026-12-20 | T67 | Demographic sensitivity of stage A (9 demographic/clonal parameters drawn on priors, rust from posterior): CR 100% both species, lowest decline 99.2% rr / 98.0% rp; rootstock hazard the main driver; category robust to demography |
| 2026-12-21 | T68 | Stage A settings written into the Rhodo- species files (CSV rows, regenerated); identical runs to simple_variant(); damage-mode files rebuilt on demand (damage_mode_root) for the earlier fits; M. nodosa to continue on this branch as PLAN.md Phase 8, taking over ROADMAP.md (user) |
| 2026-12-21 | T69 | M. nodosa audit (docs/m_nodosa_audit.md): names already common; differences in targets, fitting route, projection draws, demographic priors; Pegg plots cannot test the exposure lag; plan proceeds without per-tree Pegg data (user) |
| 2026-12-22 | T70 | Audit P1-P9 approved (user); shared fit design (docs/design_shared_fit.md) and M. nodosa priors (docs/m_nodosa_priors.md) proposed; no-rust range-end check: all persist, T_g 21-26 yr (window never capped) |
| 2026-12-22 | T71 | M. nodosa fit: stage A Yarringully (base model), stage B plots' mean, both resprout max_effect alone; no persistent site term (user); share of zero-death plots a check; HAVPlot corroboration; demographic priors written (values unchanged) |
| 2026-12-22 | T72 | Shared fit step 1: fit block in species/<sp>_validation.yaml (schema), Rhodo- validation files, runner/species_fit.R and runner/fit_species.R; fit_simple.R a wrapper; posteriors and a re-simulated draw identical to the saved ones |
| 2026-12-22 | T73 | Shared fit step 2: Pegg simulator (runner/pegg_fit.R), M. nodosa fit block (stages A Y_dead, B plots_mean_dead, Bx exact plots); Yarringully in the anchor cell; Y_flowering structurally 0 under the fixed resprout window; 0.4 s per warm 7-plot draw |
| 2026-12-22 | T74 | M. nodosa fitted by ABC: resprout max_effect A 0.57 (0.42-0.72; agrees with V4 0.53), B 0.34 (0.28-0.43), Bx 0.47; zero-death plots not reproduced (<1% of checks); background death alone allows them |
| 2026-12-23 | T75 | Range runner (runner/range_species.R); single-key posterior bug in plan_range_run fixed (M. nodosa only); HAVPlot corroboration done (private, internal/ only); M. nodosa A/B/Bx about 66% VU, 27% EN, 3-6% CR, median decline 48%, insensitive to stage, lag and fire exposure; decline set by the unfitted age-dependent rust hazard (age_floor, age_peak): drawn on priors, 54% EN, 25% CR; question to the user |
