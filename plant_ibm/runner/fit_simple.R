# runner/fit_simple.R
#
# Old entry point of the average-decline fit (notes T64-T66), kept as a wrapper until the docs point
# at runner/fit_species.R (docs/design_shared_fit.md section 5; notes T72). It runs the shared fit
# with the old output directory (results/fit_simple/) and simple_variant() on the params, so the
# spin-up cache hash and every draw are as before. The stage set-up is now read from
# species/<sp>_validation.yaml (the same values as runner/simple_model.R's constants).
#
# Usage (from plant_ibm/): as runner/fit_species.R.
#   Rscript runner/fit_simple.R <slug> <stage A|B> --sim <n> <cores>
#   Rscript runner/fit_simple.R <slug> <stage> --abc [--tol 0.05] [--check <n> <cores>]
#   Rscript runner/fit_simple.R <slug> <stage> --bench <cores>

source("runner/fit_species.R")

if (sys.nframe() == 0L) fit_species_cli(commandArgs(TRUE), out_root = "results/fit_simple", variant = simple_variant)
