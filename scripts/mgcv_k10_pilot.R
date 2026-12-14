## HGAM basis-dimension sensitivity pilot: k = 10 for three new variants.
## Run from the simpleclustsim repository root, e.g. on Iridis:
##
##   Rscript scripts/mgcv_k10_pilot.R prepare 2re
##   cd instances/2re/pilot_mgcv_k10/main_run
##   sbatch --time=02:00:00 --mem=16G simstudy_run.slurm
##   cd ~/simpleclustsim
##   Rscript scripts/mgcv_k10_pilot.R analyse 2re
##
## Replace 2re with 3re or sitar. Use --small for the first two subcases.
## This uses the SAME subcases and seeds as mgcv_review_pilot.R, but writes
## to a separate directory. It does not refit or overwrite the k = 5 runs.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || any(!args[-(1:2)] %in% "--small")) {
    stop("Usage: Rscript scripts/mgcv_k10_pilot.R ",
         "<prepare|analyse> <2re|3re|sitar> [--small]")
}
phase <- match.arg(args[[1L]], c("prepare", "analyse"))
case_name <- match.arg(args[[2L]], c("2re", "3re", "sitar"))
small <- "--small" %in% args

if (!file.exists("DESCRIPTION")) {
    stop("Run this script from the simpleclustsim repository root.")
}

suppressPackageStartupMessages(library(tidyverse))
devtools::load_all(".", quiet = TRUE)

subcases <- tibble::tribble(
    ~n_clusters, ~n_obs_per_cluster,
     50L,           2L,
     50L,          10L,
    200L,           5L,
    500L,           2L,
    500L,          10L
) |>
    dplyr::mutate(subcase_id = dplyr::row_number())

methods <- mgcv_k10_methods()
subcase_ids <- if (small) 1:2 else subcases$subcase_id
setup <- tidyr::expand_grid(
    case = case_name,
    subcase_id = subcase_ids,
    method = methods,
    seed = 1:2
)

pilot_dir <- file.path("instances", case_name, "pilot_mgcv_k10")
run_dir <- file.path(pilot_dir, if (small) "small_run" else "main_run")
suffix <- if (small) "small" else "main"

if (phase == "prepare") {
    dir.create(pilot_dir, recursive = TRUE, showWarnings = FALSE)
    write_simstudy_iridis(
        setup, subcases, run_simstudy_each,
        time_each = 45, mem = 8, iridis_dir = run_dir
    )
    message("Created ", nrow(setup), " jobs in: ", run_dir)
    message("Submit from that directory: ",
            "sbatch --time=02:00:00 --mem=16G simstudy_run.slurm")
    message("Resource override is prudent for k=10 at 500 clusters. ",
            "Adjust it if cluster accounting indicates otherwise.")
} else {
    if (!file.exists(file.path(run_dir, "setup.Rda")) ||
        !file.exists(file.path(run_dir, "subcases.Rda"))) {
        stop("No prepared pilot found at ", run_dir)
    }

    load(file.path(run_dir, "setup.Rda"))
    load(file.path(run_dir, "subcases.Rda"))
    simstudy <- read_simstudy_iridis(run_dir)
    if (nrow(simstudy) == 0L) {
        stop("No completed runs found in ", run_dir)
    }

    status <- make_complete_run_status(setup, simstudy)
    summary_agg <- find_summary_tab(
        summarise_fit(simstudy, emp_error = TRUE), subcases
    )
    performance <- make_pilot_performance_tab(summary_agg, status)
    metrics <- make_pilot_metric_table(performance)

    # Retrieve the oracle bound for the SAME simulated subcases. This does
    # not require the original raw simulation output files.
    baseline_file <- file.path(
        "instances", case_name, "pilot_methods",
        paste0("relative_metric_tab_", case_name, ".csv")
    )
    if (!file.exists(baseline_file)) {
        stop("Missing original pilot summary: ", baseline_file)
    }
    baseline <- readr::read_csv(baseline_file, show_col_types = FALSE)
    reference <- baseline |>
        dplyr::distinct(case, subcase_id, oracle_RMISE)
    if (anyDuplicated(reference[c("case", "subcase_id")])) {
        stop("Conflicting oracle_RMISE within original pilot subcases.")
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

    # Match the new k=10 methods to k=5 versions fitted with the same
    # bam(discrete=TRUE) option. HGAM-GS-DISC is the existing TP k=10 fit.
    k5_file <- file.path(
        "instances", case_name, "pilot_mgcv_review", "output",
        paste0("new_metrics_", suffix, ".csv")
    )
    if (!file.exists(k5_file)) {
        stop("Missing previous k=5 pilot summary: ", k5_file,
             ". Run mgcv_review_pilot.R analyse first.")
    }
    k5_methods <- c(
        "HGAM-GS-DISC", "HGAM-GS-FS-TP-K5",
        "HGAM-GS-FS-CR-K5", "HGAM-GS-BY-CR-K5",
        "HGAM-GI-BY-CR-K5"
    )
    k5 <- readr::read_csv(k5_file, show_col_types = FALSE) |>
        dplyr::filter(method %in% k5_methods, subcase_id %in% subcase_ids)
    if (!setequal(unique(k5$method), k5_methods)) {
        warning("Some reference k=5 methods are missing from ", k5_file)
    }

    comparison <- dplyr::bind_rows(
        baseline |>
            dplyr::filter(method == "HGAM-GS",
                          subcase_id %in% subcase_ids),
        k5,
        metrics
    ) |>
        dplyr::arrange(subcase_id, method)

    output_dir <- file.path(pilot_dir, "output")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(
        metrics, file.path(output_dir, paste0("new_metrics_", suffix, ".csv"))
    )
    readr::write_csv(
        comparison,
        file.path(output_dir, paste0("comparison_", suffix, ".csv"))
    )
    readr::write_csv(
        summarise_complete_run_status(status),
        file.path(output_dir, paste0("run_status_", suffix, ".csv"))
    )
    saveRDS(
        list(setup = setup, subcases = subcases,
             summary_tab_agg = summary_agg, complete_status = status,
             relative_metric_tab = metrics),
        file.path(output_dir, paste0("pilot_results_", suffix, ".rds"))
    )

    message("Saved k=10 and comparison results to: ", output_dir)
    if (nrow(simstudy) < nrow(setup)) {
        warning("Only ", nrow(simstudy), " of ", nrow(setup),
                " results were read; check run_status_", suffix, ".csv")
    }
}
