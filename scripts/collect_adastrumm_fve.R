## Collect scalar metrics after running all three FVE preliminary studies.
## Requires the raw .Rout files produced by prepare_adastrumm_fve.R.
## Run from repository root. Does not overwrite the archived paper metrics.
stopifnot(file.exists("DESCRIPTION"))
suppressPackageStartupMessages(library(tidyverse))
devtools::load_all(".", quiet = TRUE)
subcases <- tibble::tribble(
    ~n_clusters, ~n_obs_per_cluster,
    50L, 2L, 50L, 10L, 200L, 5L, 500L, 2L, 500L, 10L
) |> mutate(subcase_id = row_number())
metrics <- bind_rows(lapply(c("2re", "3re", "sitar"), function(case) {
    run_dir <- file.path("instances", case, "pilot_adastrumm_fve", "main_run")
    runs <- read_simstudy_iridis(run_dir)
    stopifnot(nrow(runs) == 40L,
              all(runs$case == case),
              all(runs$fit_status == "ok"), all(runs$pred_status == "ok"),
              all(runs$gp_status == "ok"), all(runs$k_status == "ok"))
    summarise_fit(runs, emp_error = TRUE) |>
        add_chosen_gp_method() |>
        filter(chosen) |>
        left_join(subcases, by = "subcase_id")
}))
stopifnot(nrow(metrics) == 120L,
          !anyDuplicated(metrics[c("case", "subcase_id", "method", "seed")]))
output <- file.path("instances", "pilot_adastrumm_fve", "output",
                    "adastrumm_fve_run_metrics_rerun.csv")
readr::write_csv(metrics, output)
message("Wrote rerun metrics to ", output)
