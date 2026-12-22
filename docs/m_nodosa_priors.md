# *M. nodosa* priors for the shared fit and sensitivity runs (audit P4)

Status: approved by the user 2026-12-22 (notes T70, T71). The ranges in sections 1 and 2 are in
`data/m_nodosa_params.csv` as `PRIOR [min, max]: reason`, citing T71; the current values are
unchanged, so runs are unchanged. `rust_site_sd` is not fitted (section 2).

## 1. Fixed values that need a range (demographic sensitivity, as T67)

The current value stays the central value. Suggested ranges follow the Rhodo- priors the user set
where the parameter has the same meaning, adjusted for a short-lived shrub.

| Parameter | Now | Source of current value | Suggested prior | Reason |
|---|---|---|---|---|
| `weibull_lambda` | 60 yr | E1: "no data or reason given" | [30, 120] | Background death ~1/lambda: 0.8-3.3%/yr. A shrub, shorter-lived than the Rhodo- trees ([150, 600]). V6 flags adult resprouter death of ~4-5%/yr as perhaps too high for zero-death plots, so the upper end allows lower mortality |
| `R_max` | 1000 | E2: no data | [500, 2000] | As the Rhodo- species (T28) |
| `K_half` | 4000 | E2: no data | [2000, 8000] | As the Rhodo- species (T28) |
| `age_first_flower_mean` | 5 yr | E2: no data cited | [3, 8] | A shrub reaching flowering size in a few years; Rhodo- [2, 8] |
| `resprout_yrs_base` | 2 yr | D3: judgement | [1, 4] | As the Rhodo- species (T31). Pegg: 4 of 26 survivors flowering 2 yr after fire (V5), a check on it |
| `fire_kill_scalar` | 0.30 | D3: not calibrated | [0.1, 0.6] | As the Rhodo- species (T31) |
| `fire_stand_cover` | 0.9 | D3: not measured | [0.7, 1] | Heath burns more evenly than rainforest margins (Rhodo- [0.5, 1]) |
| `selfing_rate` | 0.10 | E2: no data cited | [0, 0.2], or the user's mating-system estimate | The user holds *M. nodosa* mating-system estimates (T28) |

The senescence and juvenile-decline levels already have priors (T6), and are kept.

**Check (scratchpad only, not a fit).** I ran no-rust stands at each end of these ranges, one
parameter at a time, 250 yr, N0 10000, 2 seeds each, at the default fire regime.
- Every stand persisted: the lowest mature count after the first 20 years was 2,900-11,000 (base 6,400).
- The mature count over the last 50 years ran from 4,500 (`R_max` 500) to 20,800 (`R_max` 2000);
  base 10,200.
- Generation time stayed within 21-26 yr (base 23.9). The window, 3 T_g of 63-78 yr, is never
  capped at 100 yr for *M. nodosa*, unlike the Rhodo- species. So uncertainty in T_g carries
  straight into the window length, and the demographic sensitivity matters more here than in T67.
- The widest generation-time spread came from `weibull_lambda` (21.1 to 25.5 yr) and
  `age_first_flower_mean` (22.9 to 26.0 yr).

## 2. The parameters to fit (design note `docs/design_shared_fit.md`)

| Parameter | Now | Suggested prior | Reason |
|---|---|---|---|
| `rust_dose_response$resprout$max_effect` | 0.53 (V4, Yarringully alone) | [0, 1] | The full range. V4 range 0.32-0.78. With a site effect, V6's best was 0.8 |
| `rust_site_sd` | 0 | *not fitted* (proposed [0, 4]) | Set aside by the user (T71); stays 0 |

**Decision (user, 2026-12-22; T71).** A persistent `rust_site_sd` gives sites that keep low rust for
good, which amounts to refuges across the range. The user judged that as inappropriate for
*M. nodosa* as for the Rhodo- species. `rust_site_sd` stays 0. Stage A fits Yarringully, stage B
the plots' mean; explicit variation between sites may follow later
(`docs/design_shared_fit.md` sections 3 and 3a).
