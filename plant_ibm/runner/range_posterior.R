# runner/range_posterior.R (notes T61): range-wide IUCN ensemble with joint draws from the fitted posterior.
# Usage (from plant_ibm/, MNSIM_SPECIES set): Rscript runner/range_posterior.R <n_runs> <cores> <out_dir> [posterior.csv]
#   posterior default: results/abc_mortality/<slug>/posterior.csv
suppressMessages({ source("params.R"); for (f in list.files("R", full.names = TRUE)) source(f)
  source("runner/params_utils.R"); source("runner/iucn_a4.R"); source("runner/range_ensemble.R") })
a <- commandArgs(TRUE); n <- as.integer(a[1]); cores <- as.integer(a[2]); out <- a[3]
slug <- Sys.getenv("MNSIM_SPECIES")
post <- load_posterior(if (length(a) >= 4L) a[4] else file.path("results/abc_mortality", slug, "posterior.csv"))
t0 <- Sys.time()
run_range_ensemble(n, out, n_cores = cores, param_draws = list(), posterior = post)
message("elapsed ", round(difftime(Sys.time(), t0, units = "secs")), " s")
R <- collect_range_ensemble(out)
print(R$runs[, intersect(c("run", "region", "T_g", "pct_decline", "category", "tg_windows_ok"), names(R$runs))])
print(range_category_shares(R$runs))
