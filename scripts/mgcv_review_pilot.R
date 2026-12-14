## Additional factor-smooth pilot.
## Includes smooth-only terms, their global-only variants (-NOINT), and
## additional global models with random group intercepts.
## Run from the simpleclustsim repository root, with the modified simpleclust
## package installed (or loaded into the session).
##
##   Rscript scripts/mgcv_review_pilot.R prepare 2re --small
##   # cd instances/2re/pilot_mgcv_review/small_run; sbatch simstudy_run.slurm
##   Rscript scripts/mgcv_review_pilot.R analyse 2re --small
##
## Replace 2re by 3re or sitar. Omit --small to use all five original pilot
## subcases. Add --include-id to include the fourth, expected-equivalent, fs
## specification (on a fresh run directory). Nothing here changes the original
## pilot_method runs or the full simulation method list.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
    stop("Usage: Rscript scripts/mgcv_review_pilot.R ",
         "<prepare|analyse> <2re|3re|sitar> [--small] [--include-id]")
}

phase <- match.arg(args[[1L]], c("prepare", "analyse"))
case_name <- match.arg(args[[2L]], c("2re", "3re", "sitar"))
small <- "--small" %in% args
include_id <- "--include-id" %in% args

if (!file.exists("DESCRIPTION")) {
    stop("Run this script from the simpleclustsim repository root.")
}

suppressPackageStartupMessages(library(tidyverse))
devtools::load_all(".", quiet = TRUE)

subcases <- tibble::tribble(
    ~n_clusters, ~n_obs_per_cluster,
     50L,          2L,
     50L,         10L,
    200L,          5L,
    500L,          2L,
    500L,         10L
) |>
    dplyr::mutate(subcase_id = dplyr::row_number())

methods <- mgcv_review_methods(include_fs_id = include_id)
subcase_ids <- if (small) 1:2 else subcases$subcase_id
setup <- tidyr::expand_grid(
    case = case_name,
    subcase_id = subcase_ids,
    method = methods,
    seed = 1:2
)

pilot_dir <- file.path("instances", case_name, "pilot_mgcv_review")
run_name <- if (small) "small_run" else "main_run"
if (include_id) run_name <- paste0(run_name, "_with_id")
run_dir <- file.path(pilot_dir, run_name)

if (phase == "prepare") {
    dir.create(pilot_dir, recursive = TRUE, showWarnings = FALSE)
    write_simstudy_iridis(
        setup, subcases, run_simstudy_each,
        time_each = 45, mem = 8, iridis_dir = run_dir
    )
    message("Created jobs in: ", run_dir)
    message("Submit from that directory: sbatch simstudy_run.slurm")
    message("Check whether 45 min/8 GB per task is sufficient on your cluster.")
} else {
    setup_file <- file.path(run_dir, "setup.Rda")
    subcases_file <- file.path(run_dir, "subcases.Rda")
    if (!file.exists(setup_file) || !file.exists(subcases_file)) {
        stop("No prepared pilot run found at ", run_dir)
    }
    load(setup_file)       # uses the *actual* submitted setup, not a new guess
    load(subcases_file)
    simstudy <- read_simstudy_iridis(run_dir)
    if (nrow(simstudy) == 0L) {
        stop("No completed runs found yet in ", run_dir)
    }

    status <- make_complete_run_status(setup, simstudy)
    summary_agg <- find_summary_tab(
        summarise_fit(simstudy, emp_error = TRUE), subcases
    )
    performance <- make_pilot_performance_tab(summary_agg, status)
    metrics <- make_pilot_metric_table(performance)

    # The archived CSV includes the oracle RMISE for the *same* subcases.
    # It avoids needing the original large .rds/.Rout files simply to compare
    # newly fitted methods against the already completed pilot results.
    baseline_file <- file.path(
        "instances", case_name, "pilot_methods",
        paste0("relative_metric_tab_", case_name, ".csv")
    )
    if (!file.exists(baseline_file)) {
        stop("Missing existing pilot summary: ", baseline_file)
    }
    baseline <- readr::read_csv(baseline_file, show_col_types = FALSE)
    reference <- baseline |>
        dplyr::distinct(case, subcase_id, oracle_RMISE)
    if (anyDuplicated(reference[c("case", "subcase_id")])) {
        stop("Baseline has conflicting oracle_RMISE values within subcases.")
    }
    metrics <- metrics |>
        dplyr::left_join(reference, by = c("case", "subcase_id")) |>
        dplyr::mutate(
            rel_RMISE = dplyr::if_else(
                is.finite(RMISE) & is.finite(oracle_RMISE) &
                    oracle_RMISE > 0,
                RMISE / oracle_RMISE, NA_real_
            ),
            rel_rmw2_emp_bound = dplyr::if_else(
                is.finite(rmw2) & is.finite(rmw2_emp) & rmw2_emp > 0,
                rmw2 / rmw2_emp, NA_real_
            )
        )

    output_dir <- file.path(pilot_dir, "output")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    suffix <- if (small) "small" else "main"
    if (include_id) suffix <- paste0(suffix, "_with_id")
    readr::write_csv(
        metrics,
        file.path(output_dir, paste0("new_metrics_", suffix, ".csv"))
    )
    readr::write_csv(
        dplyr::bind_rows(baseline, metrics),
        file.path(output_dir, paste0("comparison_", suffix, ".csv"))
    )
    readr::write_csv(
        summarise_complete_run_status(status),
        file.path(output_dir, paste0("run_status_", suffix, ".csv"))
    )
    saveRDS(
        list(setup = setup, subcases = subcases,
             summary_tab_agg = summary_agg,
             complete_status = status, relative_metric_tab = metrics),
        file.path(output_dir, paste0("pilot_results_", suffix, ".rds"))
    )
    message("Saved method metrics and comparison to: ", output_dir)
    if (nrow(simstudy) < nrow(setup)) {
        message("WARNING: Only ", nrow(simstudy), " of ", nrow(setup),
                " runs were read. Missing jobs appear in run_status_", suffix,
                ".csv.")
    }
}
