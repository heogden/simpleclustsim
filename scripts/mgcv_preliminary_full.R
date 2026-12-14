## Controlled HGAM preliminary study: four constructions x k={5,10} x
## discrete={FALSE,TRUE}, with global smooths throughout.
##
## The existing pilot CSVs already cover all eight discrete=TRUE models,
## plus the original HGAM-GS (fs, tp, k=10, discrete=FALSE).  This script
## fits ONLY the seven missing non-discrete combinations, using the original
## five subcases and two seeds for each of 2re, 3re and sitar.
##
## From the repository root, on Iridis:
## Rscript scripts/mgcv_preliminary_full.R check
## Rscript scripts/mgcv_preliminary_full.R prepare 2re
## ... cd instances/2re/pilot_mgcv_nondisc/main_run; sbatch ...
## Rscript scripts/mgcv_preliminary_full.R analyse 2re
## ... repeat for 3re and sitar, then:
## Rscript scripts/mgcv_preliminary_full.R combine
##
## Does NOT change existing pilot studies or final_methods().

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) {
    stop("Usage: Rscript scripts/mgcv_preliminary_full.R ",
         "<check|prepare|missing|analyse|combine> [2re|3re|sitar]")
}
phase <- match.arg(args[[1L]], c("check", "prepare", "missing", "analyse", "combine"))
if (phase %in% c("prepare", "missing", "analyse") && length(args) != 2L) {
    stop("Supply one case: 2re, 3re or sitar")
}
if (phase %in% c("check", "combine") && length(args) != 1L) {
    stop("No case argument is needed for check/combine")
}
case_name <- if (length(args) == 2L) {
    match.arg(args[[2L]], c("2re", "3re", "sitar"))
} else NULL

if (!file.exists("DESCRIPTION")) {
    stop("Run from the simpleclustsim repository root")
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

## One row per actual source method.  'source' specifies where its original
## results are saved; the catalog prevents double-counting aliases.
catalog <- tibble::tribble(
    ~construction, ~k, ~discrete, ~method, ~source,
    "FS-TP",  5L, TRUE,  "HGAM-GS-FS-TP-K5",          "review",
    "FS-TP", 10L, TRUE,  "HGAM-GS-DISC",              "review",
    "FS-TP",  5L, FALSE, "HGAM-GS-FS-TP-K5-NODISC",   "nondisc",
    "FS-TP", 10L, FALSE, "HGAM-GS",                   "baseline",
    "FS-CR",  5L, TRUE,  "HGAM-GS-FS-CR-K5",          "review",
    "FS-CR", 10L, TRUE,  "HGAM-GS-FS-CR-K10",         "k10",
    "FS-CR",  5L, FALSE, "HGAM-GS-FS-CR-K5-NODISC",   "nondisc",
    "FS-CR", 10L, FALSE, "HGAM-GS-FS-CR-K10-NODISC",  "nondisc",
    "BY-SHARED-CR",  5L, TRUE,  "HGAM-GS-BY-CR-K5",           "review",
    "BY-SHARED-CR", 10L, TRUE,  "HGAM-GS-BY-CR-K10",          "k10",
    "BY-SHARED-CR",  5L, FALSE, "HGAM-GS-BY-CR-K5-NODISC",    "nondisc",
    "BY-SHARED-CR", 10L, FALSE, "HGAM-GS-BY-CR-K10-NODISC",   "nondisc",
    "BY-SEPARATE-CR",  5L, TRUE,  "HGAM-GI-BY-CR-K5",           "review",
    "BY-SEPARATE-CR", 10L, TRUE,  "HGAM-GI-BY-CR-K10",          "k10",
    "BY-SEPARATE-CR",  5L, FALSE, "HGAM-GI-BY-CR-K5-NODISC",    "nondisc",
    "BY-SEPARATE-CR", 10L, FALSE, "HGAM-GI-BY-CR-K10-NODISC",   "nondisc"
) |>
    dplyr::mutate(specification = paste0(construction, "/K", k,
                                          ifelse(discrete, "/D1", "/D0")))

stopifnot(nrow(catalog) == 16L,
          !anyDuplicated(catalog[c("construction", "k", "discrete")]),
          !anyDuplicated(catalog$method),
          setequal(catalog$method[catalog$source == "nondisc"],
                   mgcv_nondiscrete_methods()))

check_specs <- function() {
    for (i in seq_len(nrow(catalog))) {
        entry <- catalog[i, ]
        if (entry$source == "baseline") next
        spec <- get_method_spec(entry$method)
        expected_model <- switch(
            entry$construction,
            "FS-TP" = "fs", "FS-CR" = "fs",
            "BY-SHARED-CR" = "by_shared", "BY-SEPARATE-CR" = "by_separate"
        )
        expected_bs <- if (entry$construction == "FS-TP") "tp" else "cr"
        expected_intercept <- if (grepl("^BY-", entry$construction)) {
            "random"
        } else "none"
        stopifnot(
            identical(spec$family, "mgcv"),
            identical(spec$model, expected_model),
            identical(spec$group_bs, expected_bs),
            isTRUE(spec$group_k == entry$k) ||
                (entry$method == "HGAM-GS-DISC" && is.null(spec$group_k)),
            identical(spec$discrete, entry$discrete),
            identical(spec$global_smooth, TRUE),
            identical(spec$group_intercept, expected_intercept),
            identical(spec$bam, TRUE)
        )
    }
    ## The old HGAM-GS code path was not a method_specs() entry.
    stopifnot(identical(find_package("HGAM-GS"), "mgcv"),
              identical(find_nbasis("2re", "HGAM-GS"), 10))
    message("All 16 catalog entries checked; 7 methods require new fits.")
    invisible(TRUE)
}

run_dir <- function(case) {
    file.path("instances", case, "pilot_mgcv_nondisc", "main_run")
}
output_dir <- function(case) {
    file.path("instances", case, "pilot_mgcv_nondisc", "output")
}

## File paths are deliberately explicit: a result is reused only from the
## correct previous preliminary study, not guessed from naming patterns.
source_path <- function(case, source) {
    switch(source,
           baseline = file.path("instances", case, "pilot_methods",
                        paste0("relative_metric_tab_", case, ".csv")),
           review = file.path("instances", case, "pilot_mgcv_review",
                        "output", "new_metrics_main.csv"),
           k10 = file.path("instances", case, "pilot_mgcv_k10",
                        "output", "new_metrics_main.csv"),
           nondisc = file.path(output_dir(case), "new_metrics_main.csv"),
           stop("Unknown source: ", source))
}

read_existing <- function(case, source) {
    path <- source_path(case, source)
    if (!file.exists(path)) stop("Required results are missing: ", path)
    tab <- readr::read_csv(path, show_col_types = FALSE)
    required <- c("case", "subcase_id", "method", "RMISE", "coverage",
                  "CI_width", "rmw2", "rmw2_emp", "n_expected", "n_read",
                  "rel_RMISE", "rel_rmw2_emp_bound", "mean_time_fit")
    if (!all(required %in% names(tab))) {
        stop("Missing columns in ", path, ": ",
             paste(setdiff(required, names(tab)), collapse = ", "))
    }
    if (!all(tab$case == case)) stop("Case mismatch in ", path)
    tab |>
        dplyr::mutate(source = source) |>
        dplyr::semi_join(catalog, by = c("source", "method"))
}

combine_case <- function(case) {
    tab <- dplyr::bind_rows(lapply(
        c("baseline", "review", "k10", "nondisc"),
        function(src) read_existing(case, src)
    ))
    tab <- tab |>
        dplyr::left_join(catalog, by = c("source", "method"))
    if (anyDuplicated(tab[c("case", "subcase_id", "specification")])) {
        stop("Duplicate method/subcase rows for ", case)
    }
    expected <- tidyr::expand_grid(
        case = case,
        subcase_id = seq_len(nrow(subcases)),
        spec_index = seq_len(nrow(catalog))
    ) |>
        dplyr::left_join(
            catalog |>
                dplyr::mutate(spec_index = dplyr::row_number()),
            by = "spec_index"
        ) |>
        dplyr::select(-spec_index)
    out <- expected |>
        dplyr::left_join(tab,
            by = c("case", "subcase_id", "construction", "k",
                   "discrete", "method", "source", "specification")) |>
        dplyr::mutate(
            complete = !is.na(n_read) & !is.na(n_expected) &
                n_read == 2L & n_expected == 2L &
                is.finite(RMISE) & is.finite(rel_RMISE) &
                rel_RMISE > 0 & is.finite(rel_rmw2_emp_bound) &
                rel_rmw2_emp_bound > 0 &
                (is.na(fit_fail) | fit_fail == 0) &
                (is.na(pred_fail) | pred_fail == 0) &
                (is.na(CI_fail) | CI_fail == 0)
        ) |>
        dplyr::arrange(subcase_id, construction, k, discrete)
    out
}

if (phase == "check") {
    check_specs()
} else if (phase == "prepare") {
    check_specs()
    setup <- tidyr::expand_grid(
        case = case_name,
        subcase_id = subcases$subcase_id,
        method = mgcv_nondiscrete_methods(),
        seed = 1:2
    )
    dir.create(dirname(run_dir(case_name)), recursive = TRUE,
               showWarnings = FALSE)
    write_simstudy_iridis(
        setup, subcases, run_simstudy_each,
        time_each = 45, mem = 8, iridis_dir = run_dir(case_name)
    )
    message("Prepared ", nrow(setup), " new jobs in ", run_dir(case_name))
    message("Consider --time=02:00:00 --mem=16G for larger models, ",
            "and monitor actual resource use.")
} else if (phase == "missing") {
    rundir <- run_dir(case_name)
    if (!file.exists(file.path(rundir, "setup.Rda"))) {
        stop("No prepared run at ", rundir)
    }
    e <- new.env(parent = emptyenv())
    load(file.path(rundir, "setup.Rda"), envir = e)
    ids <- if ("process_id" %in% names(e$setup)) {
        e$setup$process_id
    } else seq_len(nrow(e$setup))
    missing <- ids[!file.exists(file.path(rundir, "storage",
                                      paste0(ids, ".Rout")))]
    if (length(missing)) {
        message("Missing .Rout task IDs: ", paste(missing, collapse = ","))
        message("From ", rundir, " run: sbatch --array=",
                paste(missing, collapse = ","),
                " --time=02:00:00 --mem=16G simstudy_run.slurm")
    } else message("All ", length(ids), " .Rout files are present.")
} else if (phase == "analyse") {
    rundir <- run_dir(case_name)
    if (!file.exists(file.path(rundir, "setup.Rda")) ||
        !file.exists(file.path(rundir, "subcases.Rda"))) {
        stop("No prepared run at ", rundir)
    }
    load(file.path(rundir, "setup.Rda"))
    load(file.path(rundir, "subcases.Rda"))
    simstudy <- read_simstudy_iridis(rundir)
    if (nrow(simstudy) == 0L) stop("No readable results at ", rundir)
    status <- make_complete_run_status(setup, simstudy)
    summary_agg <- find_summary_tab(
        summarise_fit(simstudy, emp_error = TRUE), subcases
    )
    performance <- make_pilot_performance_tab(summary_agg, status)
    metrics <- make_pilot_metric_table(performance)
    baseline <- read_existing(case_name, "baseline")
    reference <- baseline |>
        dplyr::distinct(case, subcase_id, oracle_RMISE)
    if (anyDuplicated(reference[c("case", "subcase_id")])) {
        stop("Conflicting oracle_RMISE references")
    }
    metrics <- metrics |>
        dplyr::left_join(reference, by = c("case", "subcase_id")) |>
        dplyr::mutate(
            rel_RMISE = dplyr::if_else(
                is.finite(RMISE) & is.finite(oracle_RMISE) &
                    oracle_RMISE > 0, RMISE / oracle_RMISE, NA_real_
            ),
            rel_rmw2_emp_bound = dplyr::if_else(
                is.finite(rmw2) & is.finite(rmw2_emp) &
                    rmw2_emp > 0, rmw2 / rmw2_emp, NA_real_
            )
        )
    dir.create(output_dir(case_name), recursive = TRUE,
               showWarnings = FALSE)
    readr::write_csv(metrics, source_path(case_name, "nondisc"))
    readr::write_csv(summarise_complete_run_status(status),
                     file.path(output_dir(case_name), "run_status_main.csv"))
    combined <- combine_case(case_name)
    readr::write_csv(combined,
                     file.path(output_dir(case_name), "comparison_16_main.csv"))
    message("Saved all 16 variants in ", output_dir(case_name))
    if (!all(combined$complete)) {
        warning(sum(!combined$complete),
                " of 80 variant/subcase cells are incomplete")
    }
} else if (phase == "combine") {
    combined <- dplyr::bind_rows(lapply(
        c("2re", "3re", "sitar"), combine_case
    ))
    outdir <- file.path("instances", "pilot_mgcv_preliminary", "output")
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(combined,
                     file.path(outdir, "hgam_all_16_by_cell.csv"))
    summary <- combined |>
        dplyr::group_by(construction, k, discrete, specification) |>
        dplyr::summarise(
            cells_complete = sum(complete),
            cells_expected = dplyr::n(),
            geom_rel_RMISE = if (all(complete)) {
                exp(mean(log(rel_RMISE)))
            } else NA_real_,
            geom_rel_cov_error = if (all(complete)) {
                exp(mean(log(rel_rmw2_emp_bound)))
            } else NA_real_,
            mean_abs_coverage_error = if (all(complete)) {
                mean(abs(coverage - .95))
            } else NA_real_,
            min_coverage = if (all(complete)) min(coverage) else NA_real_,
            mean_fit_minutes = if (all(complete)) {
                mean(mean_time_fit)
            } else NA_real_,
            max_fit_minutes = if (all(complete)) {
                max(mean_time_fit)
            } else NA_real_,
            .groups = "drop"
        ) |>
        dplyr::arrange(discrete, geom_rel_RMISE)
    readr::write_csv(summary,
                     file.path(outdir, "hgam_all_16_summary.csv"))
    print(summary, n = Inf)
    if (!all(combined$complete)) {
        warning("Comparison incomplete: ", sum(!combined$complete),
                " of ", nrow(combined), " cells are incomplete; summaries for incomplete specifications ",
                "are reported as NA. In the archived paper results, 10 cells ",
                "are incomplete for non-discretized separate-smoothing-parameter ",
                "factor-by models; the selected cubic factor smooth is complete.")
    } else {
        message("All 240 cells complete (16 methods x 5 subcases x 3 cases).")
    }
    message("Saved combined preliminary comparison to ", outdir)
}
