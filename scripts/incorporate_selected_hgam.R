## Local-only incorporation of the selected HGAM into the paper outputs.
## Run from repository root. No fitting, SLURM submission, or checkpoint writes.
## check [case|all] | incorporate [case|all] | feasibility
args <- commandArgs(trailingOnly = TRUE)
cases <- c("2re", "3re", "sitar")
if (!length(args) || length(args) > 2L ||
    !args[1] %in% c("check", "incorporate", "feasibility") ||
    (length(args) == 2L && !args[2] %in% c(cases, "all"))) {
    stop("Usage: Rscript scripts/incorporate_selected_hgam.R <check|incorporate|feasibility> [2re|3re|sitar|all]")
}
root <- normalizePath(getwd(), mustWork = TRUE)
stopifnot(file.exists(file.path(root, "R", "methods_specs.R")))
devtools::load_all(root)
library(dplyr)
old <- "HGAM-GS"
selected <- "HGAM-GS-FS-CR-K10"
keys <- c("case", "subcase_id", "method")
run_keys <- c(keys, "seed")
stopifnot(all(vapply(cases, function(x) selected %in% final_methods(x) &&
                         !old %in% final_methods(x), logical(1))),
          identical(method_label(selected), "HGAM"))

## Always use the original pre-replacement summaries on subsequent invocations.
## Each original file is backed up before its first replacement.
backup_suffix <- ".before_selected_hgam"
original <- function(path) {
    backup <- paste0(path, backup_suffix)
    if (file.exists(backup)) backup else path
}
require_file <- function(path) {
    if (!file.exists(path)) stop("Required local file is missing: ", path, call. = FALSE)
    path
}
read_csv <- function(path) readr::read_csv(require_file(path), show_col_types = FALSE)
read_rds <- function(path) readRDS(require_file(path))
old_csv <- function(path) read_csv(original(path))
old_rds <- function(path) read_rds(original(path))
backup_once <- function(path) {
    target <- paste0(path, backup_suffix)
    if (file.exists(path) && !file.exists(target)) {
        if (!file.copy(path, target, overwrite = FALSE)) stop("Backup failed: ", path)
    }
    invisible(NULL)
}
write_output <- function(x, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    backup_once(path)
    tmp <- tempfile(pattern = ".selected-hgam-", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    if (grepl("\\.rds$", path)) saveRDS(x, tmp) else readr::write_csv(x, tmp)
    if (!file.rename(tmp, path)) stop("Could not replace ", path)
    invisible(NULL)
}
write_outputs <- function(xs, dir) {
    for (nm in names(xs)) write_output(xs[[nm]], file.path(dir, nm))
}
read_setup <- function(dir) {
    e <- new.env(parent = emptyenv())
    load(require_file(file.path(dir, "setup.Rda")), envir = e)
    if (is.null(e$setup)) stop("No setup in ", dir)
    e$setup
}
check_unique <- function(x, cols, label) {
    if (!all(cols %in% names(x)) || anyNA(x[cols]) || anyDuplicated(x[cols])) {
        stop("Missing/duplicated keys in ", label, call. = FALSE)
    }
}
check_ids <- function(actual, expected, label) {
    if (!setequal(actual, expected)) {
        stop(label, ": ", length(setdiff(expected, actual)), " missing, ",
             length(setdiff(actual, expected)), " unexpected IDs. Check local downloads.",
             call. = FALSE)
    }
}
replace_method <- function(original_data, new_data) {
    stopifnot("method" %in% names(original_data), "method" %in% names(new_data),
              all(new_data$method == selected))
    ## Drop the old method, never rename its run IDs to the new method.
    bind_rows(filter(original_data, !method %in% c(old, selected)), new_data)
}

case_design <- function(case_name) {
    e <- new.env(parent = globalenv())
    sys.source(file.path(root, "instances", case_name, "design.R"), envir = e)
    stopifnot(identical(e$case_name, case_name), nrow(e$subcases) == 24L)
    e
}
selected_decisions <- function(case_name, stage = "final") {
    x <- read_csv(file.path(root, "instances", case_name, "feasibility", "selected_hgam",
                            "output", paste0("decisions_", stage, ".csv")))
    check_unique(x, keys, "selected HGAM feasibility decisions")
    stopifnot(nrow(x) == 24L, all(x$case == case_name), all(x$method == selected),
              all(x$fit_cutoff_minutes == 30), !any(x$decision %in% c("borderline", "manual_review")))
    excluded <- if (case_name == "sitar") c(23, 24) else numeric()
    stopifnot(setequal(x$subcase_id[x$decision != "include"], excluded),
              all(x$decision[x$subcase_id %in% excluded] == "exclude_resource"))
    x
}

## Build a fresh, local checkpoint index. Old absolute Iridis paths are never used.
## Keep the original fitted-SITAR addition (including recovery, if present).
prepare_case <- function(case_name) {
    design <- case_design(case_name)
    full <- file.path(root, "instances", case_name, "full")
    out <- file.path(full, "output")
    analysis <- file.path(root, "instances", case_name, "analysis", "output")
    require_file(original(file.path(out, "run_status_from_checkpoints.rds")))
    legacy_status <- old_rds(file.path(out, "complete_status_full.rds"))
    check_unique(legacy_status, "run_id", "original complete status")
    stopifnot(any(legacy_status$method == old), !any(legacy_status$method == selected))
    retained_status <- filter(legacy_status, method != old)
    legacy_primary <- file.path(full, "iridis")
    legacy_dirs <- c(legacy_primary, paste0(legacy_primary, "_recovery"))
    if (case_name == "sitar") {
        extra <- file.path(full, "iridis_sitar_method")
        stopifnot(dir.exists(extra), any(retained_status$method == "SITAR"))
        legacy_dirs <- c(legacy_dirs, extra, paste0(extra, "_recovery"))
    }
    legacy_dirs <- legacy_dirs[dir.exists(legacy_dirs)]
    legacy_index <- checkpointed_result_file_index(legacy_dirs, prefer = "last") |>
        filter(run_id %in% retained_status$run_id)
    check_ids(legacy_index$run_id,
              retained_status$run_id[!retained_status$missing_from_simstudy],
              paste(case_name, "retained checkpoint files"))
    primary <- file.path(full, "iridis_selected_hgam")
    recovery <- paste0(primary, "_recovery")
    setup <- read_setup(primary)
    check_unique(setup, "run_id", "selected HGAM setup")
    check_unique(setup, run_keys, "selected HGAM simulation keys")
    decisions <- selected_decisions(case_name)
    cells <- decisions |> filter(decision == "include") |> select(all_of(keys))
    expected <- tidyr::crossing(cells, seed = 1:100)
    stopifnot(nrow(setup) == nrow(expected),
              nrow(anti_join(expected, setup, by = run_keys)) == 0L)
    index <- checkpointed_result_file_index(c(primary, recovery), prefer = "last")
    check_unique(index, "run_id", "selected HGAM index")
    check_ids(index$run_id, intersect(setup$run_id, index$run_id), "selected HGAM index")
    missing_ids <- setdiff(setup$run_id, index$run_id)
    ## These five isolated eight-hour timeouts were verified on Iridis.
    ## Recheck the copied local logs, rather than attributing packed-process
    ## failures to individual runs or assuming every absent file timed out.
    expected_timeout <- if (case_name == "sitar") {
        setup |> filter((subcase_id == 14 & seed %in% c(18, 49, 77)) |
                        (subcase_id == 22 & seed %in% c(20, 52))) |> pull(run_id)
    } else character()
    check_ids(missing_ids, expected_timeout, paste(case_name, "missing selected HGAM checkpoints"))
    if (length(missing_ids)) {
        timeout <- find_timeout_run_ids_iridis_checkpointed(
            recovery, min_time_minutes = 480, time_limit_if_missing_minutes = 480)
        oom <- find_oom_run_ids_iridis_checkpointed(
            recovery, min_mem_gb = 8, mem_limit_if_missing_gb = 8)
        check_ids(intersect(timeout, missing_ids), missing_ids, "isolated timeout logs")
        stopifnot(!any(missing_ids %in% oom))
    }
    message(case_name, ": retained ", nrow(legacy_index), ", selected ", nrow(index),
            "/", nrow(setup), " checkpoints; ", length(missing_ids), " definitive timeouts")
    list(case = case_name, subcases = design$subcases, out = out, analysis = analysis,
         legacy_status = retained_status, legacy_index = legacy_index, setup = setup,
         new_index = index, timeout = missing_ids)
}

## Reuse the existing scalar summaries for all unchanged methods if possible.
## A missing/incompatible cache triggers re-summarisation of retained checkpoints,
## never a new simulation fit.
retained_metrics <- function(p) {
    cache <- original(file.path(p$analysis, "run_metrics.rds"))
    analysis_cache <- original(file.path(p$analysis, "analysis_results.rds"))
    metrics <- if (file.exists(cache)) readRDS(cache) else if (file.exists(analysis_cache)) {
        readRDS(analysis_cache)$run_metrics
    } else NULL
    if (!is.null(metrics) && all(c("run_id", "method", "W2_bar_emp") %in% names(metrics))) {
        metrics <- filter(metrics, !method %in% c(old, selected))
        if (setequal(metrics$run_id, p$legacy_index$run_id)) {
            message("Reusing existing scalar metrics for unchanged methods.")
            return(metrics)
        }
    }
    message("No complete compatible scalar metric cache; summarising retained local checkpoints.")
    summarise_checkpointed_run_metrics(p$legacy_index)
}

## Read the new checkpoints using the package's original scalar status reader.
## Rebase all checkpoint metadata onto the local file index.
incorporate_case <- function(p) {
    raw_new <- read_checkpointed_run_status(p$new_index, verbose = TRUE)
    check_ids(raw_new$run_id, p$new_index$run_id, "read selected HGAM checkpoints")
    new_status <- make_complete_run_status_checkpointed(
        setup = p$setup, simstudy = raw_new, timeout_run_ids = p$timeout)
    stopifnot(sum(new_status$missing_from_simstudy) == length(p$timeout),
              sum(new_status$timeout_fail) == length(p$timeout),
              !any(new_status$unknown_missing | new_status$pending_recovery |
                   new_status$worker_fail | new_status$sim_fail | new_status$fit_fail |
                   new_status$pred_fail | new_status$gp_fail | new_status$k_fail | new_status$ci_fail))
    status <- bind_rows(p$legacy_status, new_status)
    check_unique(status, "run_id", "combined complete status")
    check_unique(status, run_keys, "combined simulation keys")
    stopifnot(setequal(status$method, final_methods(p$case)),
              !any(status$unknown_missing | status$pending_recovery))
    index <- bind_rows(p$legacy_index, p$new_index) |> arrange(run_id)
    check_unique(index, "run_id", "combined index")
    check_ids(index$run_id, status$run_id[!status$missing_from_simstudy], "combined index")

    ## Preserve existing scalar statuses of the retained methods, updating paths.
    raw_old <- old_rds(file.path(p$out, "run_status_from_checkpoints.rds")) |>
        filter(run_id %in% p$legacy_index$run_id)
    check_ids(raw_old$run_id, p$legacy_index$run_id, "retained scalar statuses")
    raw <- bind_rows(raw_old, raw_new) |>
        select(-any_of(c("checkpoint_file", "checkpoint_source_dir", "checkpoint_mtime", "checkpoint_source_rank"))) |>
        left_join(index |> rename(checkpoint_file = file), by = "run_id")
    check_unique(raw, "run_id", "combined scalar statuses")
    check_ids(raw$run_id, index$run_id, "combined scalar statuses")

    metrics_old <- retained_metrics(p)
    check_ids(metrics_old$run_id, p$legacy_index$run_id, "retained run metrics")
    metrics_new <- summarise_checkpointed_run_metrics(p$new_index)
    check_ids(metrics_new$run_id, p$new_index$run_id, "selected HGAM run metrics")
    stopifnot(all(metrics_new$method == selected))
    ## The empirical population bound depends only on the dataset. Check the
    ## pairing before aggregation; use the existing reference for harmless
    ## floating-point differences so distinct() cannot double-count a seed.
    dataset_keys <- c("case", "subcase_id", "seed")
    reference <- metrics_old |> select(all_of(dataset_keys), W2_bar_emp) |>
        filter(is.finite(W2_bar_emp)) |> distinct()
    check_unique(reference, dataset_keys, "existing empirical population bounds")
    metrics_new <- metrics_new |>
        left_join(rename(reference, reference_W2 = W2_bar_emp), by = dataset_keys)
    if (any(!is.finite(metrics_new$reference_W2) | !is.finite(metrics_new$W2_bar_emp) |
            abs(metrics_new$W2_bar_emp - metrics_new$reference_W2) >
                1e-8 * pmax(1, abs(metrics_new$reference_W2)))) {
        stop("Population oracle differs between methods on the same dataset; inspect before incorporating.")
    }
    metrics_new <- metrics_new |> mutate(W2_bar_emp = reference_W2) |> select(-reference_W2)
    metrics <- bind_rows(metrics_old, metrics_new)
    check_ids(metrics$run_id, index$run_id, "combined run metrics")
    result <- summarise_case_simstudy_from_run_metrics(metrics, status, p$subcases, p$case)
    stopifnot(!any(result$method_plot_data$method == old),
              all(result$method_plot_data$method_label[result$method_plot_data$method == selected] == "HGAM"))
    status_summary <- summarise_complete_run_status(status) |>
        left_join(p$subcases, by = "subcase_id") |>
        relocate(case, subcase_id, n_clusters, n_obs_per_cluster, method)
    worker <- raw |> filter(coalesce(checkpoint_worker_status == "error", FALSE)) |>
        select(run_id, process_id, case, subcase_id, method, seed, checkpoint_worker_error)
    id_cols <- intersect(c("case", "subcase_id", "method", "seed", "n_successful_trials",
                           "median_time", "max_time", "allowed_time", "process_id", "run_order", "run_id"), names(status))
    counts <- tibble::tibble(case = p$case, n_expected = nrow(status), n_checkpointed = nrow(index),
                            n_oom = sum(status$oom_fail), n_timeout = sum(status$timeout_fail),
                            n_worker_error = nrow(worker), n_unresolved = sum(status$unknown_missing))
    ## Original scheduling setups and process-level logs are historical and stay
    ## untouched; a new manifest describes the selected methods' actual run IDs.
    outputs <- list("checkpointed_result_index.rds" = index,
                    "checkpointed_result_index.csv" = index,
                    "run_status_from_checkpoints.rds" = raw,
                    "complete_status_full.rds" = status,
                    "full_status_summary.csv" = status_summary,
                    "oom_runs.csv" = status |> filter(oom_fail) |> select(all_of(id_cols)),
                    "timeout_runs.csv" = status |> filter(timeout_fail) |> select(all_of(id_cols)),
                    "unresolved_runs.csv" = status |> filter(unknown_missing) |> select(all_of(id_cols)),
                    "worker_error_runs.csv" = worker,
                    "full_run_final_counts.csv" = counts,
                    "selected_full_run_manifest.csv" = status |> select(all_of(id_cols)),
                    "selected_full_run_cells.csv" = status |> distinct(case, subcase_id, method))
    ## Backup all pre-revision paper summaries (including figures and prose files)
    ## before the normal analysis/plot scripts replace them.
    old_analysis_files <- list.files(p$analysis, full.names = TRUE, recursive = TRUE)
    old_analysis_files <- old_analysis_files[!endsWith(old_analysis_files, backup_suffix)]
    invisible(lapply(old_analysis_files, backup_once))
    write_outputs(outputs, p$out)
    write_case_simstudy_analysis(result, p$analysis)
    print(counts)
    print(filter(status_summary, method == selected), n = Inf)
    message("Updated full-study and analysis outputs for ", p$case)
}

## Update the global feasibility summaries with the actual new HGAM trials.
## Do not reselect the 30-minute cutoff or reconsider any other method's decision.
incorporate_feasibility <- function() {
    out <- file.path(root, "instances", "feasibility_analysis", "output")
    initial_new <- bind_rows(lapply(cases, selected_decisions, stage = "initial"))
    final_new <- bind_rows(lapply(cases, selected_decisions, stage = "final"))
    read_selected_status <- function(stage) {
        bind_rows(lapply(cases, function(case_name) {
            read_rds(file.path(root, "instances", case_name, "feasibility", "selected_hgam",
                               "output", paste0("complete_status_", stage, ".rds")))
        }))
    }
    new_initial_status <- read_selected_status("initial")
    new_final_status <- read_selected_status("final")
    stopifnot(nrow(new_initial_status) == 360L, nrow(new_final_status) == 360L,
              all(new_initial_status$method == selected), all(new_final_status$method == selected))
    initial_status <- replace_method(old_rds(file.path(out, "complete_status_initial_all_cases.rds")), new_initial_status)
    final_status <- replace_method(old_rds(file.path(out, "complete_status_all_cases.rds")), new_final_status)
    check_unique(initial_status, run_keys, "initial feasibility runs")
    check_unique(final_status, run_keys, "final feasibility runs")
    old_initial <- old_csv(file.path(out, "feasibility_decisions_initial.csv"))
    old_final <- old_csv(file.path(out, "feasibility_decisions.csv"))
    initial <- replace_method(old_initial, select(initial_new, all_of(names(old_initial)))) |> arrange(case, subcase_id, method)
    final <- replace_method(old_final, select(final_new, all_of(names(old_final)))) |> arrange(case, subcase_id, method)
    check_unique(initial, keys, "initial feasibility decisions")
    check_unique(final, keys, "final feasibility decisions")
    stopifnot(nrow(initial) == nrow(old_initial), nrow(final) == nrow(old_final),
              sum(final$method == selected & final$decision == "include") == 70L)
    initial_summary <- summarise_feasibility_cells(initial_status) |> arrange(case, subcase_id, method)
    final_summary <- summarise_feasibility_cells(final_status) |> arrange(case, subcase_id, method)
    settings <- old_csv(file.path(out, "chosen_fit_cutoff.csv"))
    stopifnot(nrow(settings) == 1L, settings$fit_cutoff_minutes == 30, settings$n_full_seeds == 100)
    cost <- estimate_full_simulation_cost(final_summary, final, settings$n_full_seeds,
                                          scheduling_buffer = settings$scheduling_buffer)
    settings$n_cells <- nrow(initial)
    settings$n_include <- sum(initial$decision == "include")
    settings$n_borderline <- sum(initial$decision == "borderline")
    settings$n_excluded <- sum(grepl("^exclude_", initial$decision))
    ## Keep the original cutoff comparison as historical evidence for selecting
    ## 30 minutes, and output a revised comparison under a separate filename.
    exempt <- strsplit(settings$fit_time_exempt_methods, ";", fixed = TRUE)[[1]]
    cutoffs <- old_csv(file.path(out, "cutoff_cost_comparison.csv"))$fit_cutoff_minutes
    comparison <- compare_feasibility_cutoffs(initial_summary, cutoffs,
        n_full_seeds = settings$n_full_seeds, fit_time_exempt_methods = exempt,
        scheduling_buffer = settings$scheduling_buffer)
    borderline <- old_csv(file.path(out, "feasibility_decisions_borderline_final.csv")) |> filter(!method %in% c(old, selected))
    borderline_setup <- old_csv(file.path(out, "borderline_setup_all_cases.csv")) |> filter(!method %in% c(old, selected))
    outputs <- list("complete_status_initial_all_cases.rds" = initial_status,
                    "complete_status_all_cases.rds" = final_status,
                    "feasibility_cell_summary_initial.csv" = initial_summary,
                    "feasibility_cell_summary_final.csv" = final_summary,
                    "feasibility_decisions_initial.csv" = initial,
                    "feasibility_decisions.csv" = final,
                    "feasibility_decisions_borderline_final.csv" = borderline,
                    "borderline_setup_all_cases.csv" = borderline_setup,
                    "feasibility_decision_counts_initial.csv" = count(initial, case, decision, name = "n_cells"),
                    "feasibility_decision_counts_final.csv" = count(final, case, decision, name = "n_cells"),
                    "feasibility_manual_review.csv" = filter(final, decision == "manual_review"),
                    "chosen_fit_cutoff.csv" = settings,
                    "cutoff_cost_comparison_selected_hgam.csv" = comparison,
                    "projected_full_cost_by_cell.csv" = cost$by_cell,
                    "projected_full_cost_by_case.csv" = cost$by_case,
                    "projected_full_cost_overall.csv" = cost$overall)
    write_outputs(outputs, out)
    print(count(filter(final, method == selected), case, decision))
    message("Updated combined feasibility outputs; other decisions and original cutoff unchanged.")
}

if (args[1] == "feasibility") {
    incorporate_feasibility()
} else {
    chosen_cases <- if (length(args) == 1L || args[2] == "all") cases else args[2]
    plans <- lapply(chosen_cases, prepare_case)
    if (args[1] == "incorporate") invisible(lapply(plans, incorporate_case))
    else message("Local checkpoint/feasibility checks passed; no files changed.")
}
