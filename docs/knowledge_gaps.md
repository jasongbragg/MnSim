# Knowledge gaps exposed by modelling myrtle rust decline in *Rhodamnia rubescens* and *Rhodomyrtus psidioides*

Status: draft, 2026-12-17; revised 2026-12-20 for the adopted average-decline model (methodological notes T40-T66;
synthesis `docs/rhodo_average_decline.md`). Written to support future research
proposals. It contains no unpublished data: the range-wide comparison is referred to only as
"independent range-wide data (private)".

## 1. Why this document exists

MnSim is an individual-based model of a myrtle population under myrtle rust (*Austropuccinia
psidii*), fire and demography, built to project numbers of mature individuals for IUCN Criterion A.
For *R. rubescens* and *R. psidioides* it was fitted to the published field data on rust damage
and tree death (2014 site surveys, a 2016 resurvey, a fungicide exclusion trial, a 2018 status
survey of *R. psidioides* populations).

The model adopted for the IUCN projection (notes T66) is the *M. nodosa* model with rust death
switched on gradually after arrival (an exposure lag), fitted to the mean death rates only
(section 3). It was reached after many richer model versions, including ones where crown damage
drives death, had failed to reproduce a set of field patterns (notes T42-T63). The adopted model
does not reproduce them either. These failures are informative. Each points to a process that matters for
how these species decline, and that is currently unmeasured. This document lists them, states
hypotheses that could explain them, and outlines a monitoring and measurement programme that
would test those hypotheses.

The single most consequential unknown for the IUCN assessment is section 4.5: whether populations
keep declining after the observed die-off, or level off.

## 2. The data the model was fitted to

| Data | Species | What it records | Source |
|---|---|---|---|
| 2014 site survey | *R. rubescens*: 42 sites; *R. psidioides*: 18 sites; 20 trees > 0.5 m per site | Share of trees dead per site; crown transparency | Carnegie et al. 2016 |
| 2016 resurvey | *R. rubescens*: 5 sites | Share of the 2014 survivors dead by 2016 | NSW TSSC 2018 (Carnegie) |
| Fungicide exclusion trial, Olney State Forest | *R. rubescens* | Stand mortality; crown transparency with and without fungicide | Carnegie et al. 2016 |
| 2018 status survey | *R. psidioides*: 66 populations | Populations extinct or not found; populations reduced to root suckers | Fensham et al. 2020 |
| Range-wide data (private) | both | Occurrence across the range | used as corroboration only, not fitted |

Every row is small: one survey per species in 2014, one resurvey of 5 sites, one exclusion trial at
one site, one status survey. Several gaps below are as much about what was not measured as about
what the model gets wrong.

## 3. What the model reproduces

The adopted model (notes T64-T66) fits two parameters per species, the adult rust hazard and the
lag, to mean death rates. Fresh-seed checks (median, 10-90%):

- **Mean share of trees dead per site in 2014.** *R. rubescens* 0.090 (0.07-0.11; field 0.081);
  *R. psidioides* 0.43 (0.39-0.49; field 0.435). The damage-driven model it replaces gave 0.25 for
  *R. rubescens*.
- **Delay, then rising death, in *R. rubescens*.** The fitted lag (half the full hazard reached
  about 5 years after arrival) gives few deaths by 2014 and a steep rise after. The loss by 2016 is
  low: 0.28 (0.23-0.35) against 0.42.
- **Range-wide decline.** Compared with independent range-wide data (private) as corroboration, the
  adopted model comes closer than any earlier version for both species. It still shows somewhat
  less decline, and for *R. psidioides* an earlier start. The comparison depends on an assumed link
  between plant numbers and plot occupancy, so it is not a validation, and its numbers are not
  reported here.

## 4. What the model cannot reproduce

Each gap is stated with the evidence from the calibration (notes T-numbers in
`docs/methodological_notes.md`) and why it matters.

### 4.1 Delay, then a pulse of deaths

**Field.** *R. rubescens* in 2014, four years after rust arrived: crowns heavily damaged (mean
transparency 0.76; 79% of trees above 60%), but only 8% of trees dead. Over the next two years,
37% of the survivors died.

**Model.** In the damage-driven versions, damage settled within about two years of arrival and the
death risk then rose steadily, so deaths spread out: matched to the loss by 2016, they gave 25% dead
by 2014 instead of 8% (T61). The adopted model puts the delay in directly, as a lag on rust death
since arrival, shared by all sites. It reproduces the 2014 mean and most of the rise, but the lag is
fitted, not explained: the model does not say what the plants are doing during the delay.

**Why it matters.** The rate of decline in the first years after rust arrived understates later
loss. An early survey can make a species look less threatened than it is.

### 4.2 Spared sites next to devastated sites

**Field.** In 2014, 60% of *R. rubescens* sites had no dead trees, while 14% had more than 20%
dead, under damage that was heavy almost everywhere.

**Model.** The adopted model has no between-site variation and gives 17% of sites without deaths.
It also gives 9% mortality at the Olney trial stand (field 53%) and no *R. psidioides* population
extinct by 2018 (field 23%). Earlier versions with site tolerance (T52) or episodic sparing (T63)
did no better on the spared sites, and the persistent site effects carried lucky refuges into the
projections. Letting the lag vary between sites (notes T65, stage B) gives 45% of sites without
deaths, but no *R. psidioides* extinctions and a worse fit to the average loss.

**Why it matters.** What makes one site survive and another collapse is the basis of any targeted
protection or translocation. It also bears on the synchrony question in 4.1: why sites spared in
2014 lost so many trees by 2016.

### 4.3 Bare crowns on living trees

**Field.** *R. rubescens* mean crown transparency 0.76 in 2014; *R. psidioides* 0.95, with most
living trees almost leafless (T57). Plants persist for years with very little canopy.

**Model.** In the damage-driven versions, crowns that thinned needed high damage every year, and the
same damage drove death: no tested setting produced bare but long-lived plants (T42-T58). The
adopted model does not link crowns to death at all, and is not fitted to crown condition.

**Why it matters.** Bare plants may be functionally dead (no flowering, no fruit) long before they
die, so counts of living plants overstate the reproductive population. How long a bare plant can
survive, and whether it can recover, sets how fast numbers fall.

### 4.4 *R. psidioides* reduced to root suckers

**Field.** By 2018, 61% of surveyed *R. psidioides* populations had only root suckers left, with
no canopy stems.

**Model.** The share of populations reduced to suckers stays at or below about 0.18 (T44, T56).
The model's resprouting does not keep a population alive as suckers for long.

**Why it matters.** A population of suckers is alive but produces no fruit. Whether sucker
populations persist, recover or fade out decides whether they count as a reservoir or as
populations already lost.

### 4.5 What happens after the die-off

**Field.** No data after 2016 (*R. rubescens*) or 2018 (*R. psidioides*) at the population level.

**Model.** Once the lag has passed, the rust hazard stays at its full level under persistent rust,
so in the model the death rate never settles and populations decline to near extinction within a
few generations. Nothing in the data
constrains this part of the projection. In the model nothing levels the decline off: there is no
recovery, no build-up of resistance in the population, and no refuge sites.

**Why it matters.** This is the part of the projection that decides the IUCN category. Whether
decline continues, slows or stops after the pulse is the most important unknown, and it can only
be answered by following populations over time.

### 4.6 Small and noisy data

- The 2016 resurvey covers 5 sites. The single most informative statistic for the fit rests on
  about 100 trees.
- The fungicide trial is at one site. Simulated stand mortality there depends strongly on the
  site's own conditions: across model runs it is bimodal (most runs about 5%, some about 60%;
  field 53%).
- The model's own run-to-run variation in these statistics is large: many apparently good fits in
  the calibration turned out to be lucky random draws (T61).
- The surveyed sites were not chosen to represent the range, so their death rates may not apply
  range-wide.

### 4.7 Generation length of a clonal species

The model infers generation length from each run. For *R. psidioides*, which resprouts from roots
and suckers, the inferred value (about 35-38 years) is well above the 15 years expected beforehand
(T26, T61). How generation length should be defined for a clonal plant, whose genets outlive their
stems, affects the length of the IUCN window and needs agreement.

### 4.8 Recruitment under rust

There are no field data on seedling or sucker survival under rust beyond small trials (NSW TSSC
2018, citing Pegg et al. 2014). The model assumes new plants are infected like established ones.
Whether recruitment fails completely, partly or not at all decides whether lost plants are
replaced.

## 5. Hypotheses

Each hypothesis could explain one or more of the gaps. They are not exclusive.

| # | Hypothesis | Explains | Prediction that distinguishes it |
|---|---|---|---|
| H1 | **A shared environmental trigger.** Drought, heat or frost stress in particular years (for example the 2015-16 El Nino) turns chronic damage into death across many sites at once. | 4.1, 4.2 | Deaths cluster in time across sites and follow measured stress (soil moisture deficit, heat or frost days), not time since rust arrival. |
| H2 | **Delayed exhaustion of reserves.** Plants live on stored carbohydrate after losing their canopy and die when reserves run out, after a lag set by reserve size and damage history. | 4.1, 4.3 | Reserves (non-structural carbohydrate in roots and lignotuber) fall over successive years in bare plants and predict which plants die next. Death follows the date of crown loss by a consistent lag. |
| H3 | **Site differences in tolerance.** Soil water, aspect, canopy cover, host density or stand age make some sites tolerate damage that kills others. | 4.2 | Site covariates predict site mortality at similar damage; spared sites stay spared. |
| H4 | **Uneven rust arrival and inoculum load.** Rust reached sites over several years and in different amounts, so some sites were only starting to decline in 2014. | 4.1, 4.2 | Time since first infection and spore load differ between sites and predict mortality better than the regional arrival date. |
| H5 | **Persistence as suckers and resprouts.** Rootstocks survive canopy loss and keep resprouting, until infection of new shoots or exhaustion ends them. | 4.3, 4.4, 4.7 | Sucker populations persist for years; their decline tracks infection of new shoots. |
| H6 | **Recruitment failure.** Seedlings and suckers are killed before maturity, so losses are not replaced. | 4.5, 4.8 | Seedling and sucker cohorts in rust-affected sites do not reach maturity; populations age. |
| H7 | **Variation in resistance within populations.** A minority of resistant plants survive and the decline levels off as susceptible plants are removed. | 4.5 | Survivors are more resistant than the original population; the death rate falls over time at each site. |

The model can be used to test these hypotheses once data exist. For example, H1 needs a shared
year effect, H2 a reserve that recovery depends on, and H7 a resistance trait. Each is a structural
addition that would need its own design note and data to fit.

## 6. A research programme

The aim is to collect the time series and covariates that can tell these hypotheses apart, at
enough sites to separate shared from site-level effects.

### 6.1 A network of monitored sites

- **Sites.** 20-30 sites per species across the range, covering gradients in rust pressure
  (the SDM layer used in the model), rainfall, temperature and fire history. Include sites spared
  and sites devastated in earlier surveys, and resurvey the published 2014 sites where they can
  be found.
- **Marked plants.** 20-50 tagged plants per site, all size classes including suckers and seedlings.
- **Frequency.** Annual census for at least 5 years: alive or dead, crown transparency, new shoots,
  flowering and fruiting, infection severity on new growth. Annual rather than two-yearly visits are
  what reveals pulses and lags (4.1).
- **Exclusion plots.** Paired fungicide-treated and untreated plots at a subset of sites, extending
  the single Olney trial (4.6) and separating the effect of rust from the effect of weather.

### 6.2 Environmental measurements

- Weather at or near each site: temperature (including frost and heat days) and rainfall; soil
  moisture loggers at a subset (H1, H3).
- Inoculum: spore traps or standardised infection scoring through the seasons; the date of first
  infection at newly affected sites (H4).
- Site covariates: soil, aspect, canopy cover, density of host plants (H3).

### 6.3 Plant-level studies

- Reserves: non-structural carbohydrate in roots and lignotubers of bare and leafy plants, repeated
  over years (H2, H5).
- Recruitment: marked seedling and sucker cohorts followed to maturity or death (H6).
- Resistance: screening survivors against plants from before the decline, or seedlings of known
  parents, to test whether populations are changing (H7).

### 6.4 How the data feed back into the model and assessment

- Annual site series replace the single 2014 snapshot and 2016 resurvey as fitting targets, and can
  separate a shared year effect (H1) from site tolerance (H3).
- The post-die-off trajectory (4.5) becomes data rather than assumption. It is the part of the
  projection that decides the IUCN category.
- Simulated surveys from the model can set the design before fieldwork: how many sites and visits
  are needed to detect a shared year effect or a levelling-off of decline. The model already
  simulates the published survey designs (`runner/survey_sites.R`), so this needs no new code.

## 7. Implications for the IUCN assessments

- The projections rest on the fitted mean death rates, not on the model reproducing every pattern.
- How the decline continues after the observed die-off is unconstrained by data. The model
  projection, in which decline continues, should be read beside scenarios in which losses stop or
  slow (notes T61). Where all scenarios give the same category, the listing does not depend on this
  gap. Where they differ, the range of categories is the honest result.
- Projection results from the adopted model (notes T65, T66; range-wide runs at full stand size,
  cells drawn by abundance with their fire regime and rust pressure, parameters drawn from the
  fitted posterior), 100 runs each:
  - *R. rubescens*: CR 100%; decline over the A4 window 99.93% in the lowest run; generation length
    66 years (the 100-year window cap binds).
  - *R. psidioides*: CR 100%; decline 99.66% in the lowest run; generation length 39 years (cap
    binds).
  - Unchanged with fire exposure 0.2 or 1.0; with the lag varying between sites, CR 99-100%.
  - The earlier damage-driven fits (T61, T63) gave CR 97%, EN 3% for both species, with a tail of
    runs at 72-94% decline.
- With demography fixed and no site variation, the runs are nearly uniform. With the demographic
  and clonal parameters drawn on their priors (notes T67), CR stays at 100% for both species (lowest
  decline 98.0%). The death rate of rootstocks without a canopy (4.4, H5) is the main driver.
- These projections are the model's continuing-decline case (4.5). Because the model keeps killing
  plants after the last survey, they are not a lower bound. The open question is the optimistic
  side: scenarios in which losses stop or slow after the die-off are proposed
  (`docs/design_pulse_scenario.md`) but not yet run.

## References

Full citations to be checked against the papers before this document is circulated.

- Carnegie AJ, Kathuria A, Pegg GS, Entwistle P, Nagel M, Giblin FR (2016) Impact of the invasive rust
  *Puccinia psidii* (myrtle rust) on native Myrtaceae in natural ecosystems in Australia. *Biological
  Invasions* 18: 127-144.
- Fensham RJ, Carnegie AJ, Laffineur B, Makinson RO, Pegg GS, Wills J (2020) Imminent extinction of
  Australian Myrtaceae by fungal disease. *Trends in Ecology & Evolution* 35: 554-557.
- NSW Threatened Species Scientific Committee (2018) Final determinations for *Rhodamnia rubescens*
  and *Rhodomyrtus psidioides*.
- Pegg GS, Giblin FR, McTaggart AR, Guymer GP, Taylor H, Ireland KB, Shivas RG, Perry S (2014)
  *Puccinia psidii* in Queensland, Australia: disease symptoms, distribution and impact. *Plant
  Pathology* 63: 1005-1021.
