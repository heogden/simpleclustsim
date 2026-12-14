## Run from the simpleclustsim repository root.
## Rscript scripts/run_selected_hgam.R <stage> <2re|3re|sitar>
args <- commandArgs(trailingOnly = TRUE)
valid_stages <- c("prepare", "update", "analyse", "prepare-borderline",
                  "update-borderline", "analyse-borderline", "prepare-full")
if (length(args) != 2L || !args[1] %in% valid_stages ||
    !args[2] %in% c("2re", "3re", "sitar")) {
    stop("Usage: Rscript scripts/run_selected_hgam.R <",
         paste(valid_stages, collapse = "|"), "> <2re|3re|sitar>")
}
stage <- args[1]
case_to_run <- args[2]
root <- normalizePath(getwd())
stopifnot(file.exists(file.path(root, "R", "methods_specs.R")))
devtools::load_all(root)
source(file.path(root, "instances", case_to_run, "design.R"))
stopifnot(identical(case_name, case_to_run), nrow(subcases) == 24L)
selected <- "HGAM-GS-FS-CR-K10"
spec <- get_method_spec(selected)
stopifnot(spec$family == "mgcv", spec$model == "fs", spec$group_k == 10,
          spec$group_bs == "cr", isTRUE(spec$global_smooth),
          spec$group_intercept == "none", isTRUE(spec$bam),
          isTRUE(spec$discrete))
base <- file.path(root, "instances", case_to_run, "feasibility", "selected_hgam")
output <- file.path(base, "output")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
settings <- readr::read_csv(file.path(root, "instances", "feasibility_analysis",
                                    "output", "chosen_fit_cutoff.csv"),
                            show_col_types = FALSE)
stopifnot(nrow(settings) == 1L, settings$fit_cutoff_minutes == 30,
          settings$n_full_seeds == 100, settings$scheduling_buffer > 0)
keys <- c("case", "subcase_id", "method")
initial_dir <- file.path(base, "iridis")
borderline_dir <- file.path(base, "iridis_borderline")
full_dir <- file.path(root, "instances", case_to_run, "full", "iridis_selected_hgam")
initial_decisions_file <- file.path(output, "decisions_initial.csv")
final_decisions_file <- file.path(output, "decisions_final.csv")
initial_status_file <- file.path(output, "complete_status_initial.rds")
final_status_file <- file.path(output, "complete_status_final.rds")
read_setup <- function(path) {
    e <- new.env(parent = emptyenv())
    load(file.path(path, "setup.Rda"), envir = e)
    e$setup
}
prepare_trial <- function(setup, path) {
    if (!nrow(setup)) stop("No runs to prepare.")
    write_simstudy_iridis(setup = setup, subcases = subcases,
                         simulation_fun = run_simstudy_each,
                         time_each = 30, mem = 8, iridis_dir = path)
    message("Prepared ", nrow(setup), " runs. Submit from ", path)
}
update_trial <- function(path) {
    missing <- find_missing_ids(path)
    if (!length(missing)) { message("All result files present; no update required."); return(invisible(NULL)) }
    oom <- find_oom_ids_iridis(path, min_mem_gb = 8,
                               mem_limit_if_missing_gb = 8)$process_id
    timeout <- find_timeout_ids_iridis(path, min_time_minutes = 30,
                                     time_limit_if_missing_minutes = 30)$process_id
    ids <- setdiff(unique(c(missing, timeout)), oom)
    if (!length(ids)) { message("No non-OOM runs require an update."); return(invisible(NULL)) }
    write_update_script_iridis(simulation_fun = run_simstudy_each,
                               time_each = 240, mem = 8, iridis_dir = path,
                               extra_ids = timeout, exclude_ids = oom)
    message("Submit from ", path, ": sbatch --time=04:00:00 simstudy_update.slurm")
}
read_status <- function(path) {
    setup <- read_setup(path)
    missing <- find_missing_ids(path)
    oom <- timeout <- integer()
    if (length(missing)) {
        oom <- find_oom_ids_iridis(path, min_mem_gb = 8,
                                   mem_limit_if_missing_gb = 8)$process_id
        timeout <- find_timeout_ids_iridis(path, min_time_minutes = 240,
                                          time_limit_if_missing_minutes = 240)$process_id
        unknown <- setdiff(missing, c(oom, timeout))
        if (length(unknown)) stop("Missing runs not classified as OOM or extended timeout: ",
                                  paste(unknown, collapse = ", "), ". Check logs/retry before analysis.")
    }
    results <- read_simstudy_iridis(path)
    if (!nrow(results)) stop("No readable trial results in ", path)
    status <- make_complete_run_status(setup, results, oom_ids = oom, timeout_ids = timeout)
    stopifnot(nrow(status) == nrow(setup), !anyDuplicated(status[c(keys, "seed")]))
    status
}
classify <- function(status, decision_stage) {
    classify_feasibility_cells(summarise_feasibility_cells(status),
                               fit_cutoff_minutes = settings$fit_cutoff_minutes,
                               stage = decision_stage) |>
        dplyr::left_join(subcases, by = "subcase_id")
}
write_final <- function(status, decisions) {
    saveRDS(status, final_status_file)
    readr::write_csv(decisions, final_decisions_file)
    print(table(decisions$decision))
    message("Final decisions: ", final_decisions_file)
}
if (stage == "prepare") {
    setup <- tidyr::crossing(case = case_to_run, subcase_id = subcases$subcase_id,
                            method = selected, seed = 10001:10005)
    prepare_trial(setup, initial_dir)
} else if (stage == "update") {
    update_trial(initial_dir)
} else if (stage == "analyse") {
    status <- read_status(initial_dir)
    decisions <- classify(status, "initial")
    saveRDS(status, initial_status_file)
    readr::write_csv(decisions, initial_decisions_file)
    print(table(decisions$decision))
    if (!any(decisions$decision == "borderline")) {
        write_final(status, decisions)
    } else {
        message("Borderline cells require five extra seeds. Run prepare-borderline.")
    }
} else if (stage == "prepare-borderline") {
    decisions <- readr::read_csv(initial_decisions_file, show_col_types = FALSE)
    prepare_trial(make_borderline_setup(decisions, extra_seeds = 10006:10010), borderline_dir)
} else if (stage == "update-borderline") {
    update_trial(borderline_dir)
} else if (stage == "analyse-borderline") {
    initial <- readRDS(initial_status_file)
    decisions <- readr::read_csv(initial_decisions_file, show_col_types = FALSE)
    extra <- read_status(borderline_dir)
    all_status <- dplyr::bind_rows(initial, extra)
    stopifnot(!anyDuplicated(all_status[c(keys, "seed")]))
    borderline <- dplyr::filter(decisions, decision == "borderline")
    status_borderline <- dplyr::semi_join(all_status, borderline, by = keys)
    final <- finalise_feasibility_decisions(decisions, classify(status_borderline, "final"))
    write_final(all_status, final)
} else if (stage == "prepare-full") {
    decisions <- readr::read_csv(final_decisions_file, show_col_types = FALSE)
    status <- readRDS(final_status_file)
    stopifnot(nrow(decisions) == 24L, all(decisions$method == selected),
              all(decisions$case == case_to_run), !anyDuplicated(decisions[keys]))
    if (any(decisions$decision %in% c("borderline", "manual_review"))) {
        stop("Unresolved feasibility decisions; review before preparing full runs.")
    }
    cells <- decisions |> dplyr::filter(decision == "include") |> dplyr::select(dplyr::all_of(keys))
    if (!nrow(cells)) stop("No included cells.")
    setup <- tidyr::crossing(cells, seed = seq_len(settings$n_full_seeds))
    ## Keep permanent run IDs distinct from the legacy HGAM-GS results.
    setup <- find_iridis_setup_from_feasibility_checkpointed(
        setup = setup, simstudy_feasibility = status, time_each = 240,
        buffer = settings$scheduling_buffer, back = 0, pack_by = "method")
    write_simstudy_iridis_checkpointed(setup = setup, subcases = subcases,
        simulation_fun = run_simstudy_each, simulation_fun_name = "run_simstudy_each",
        time_each = 240, mem = 8, iridis_dir = full_dir)
    readr::write_csv(read_setup(full_dir), file.path(output, "setup_full_selected_hgam.csv"))
    message("Prepared ", nrow(setup), " checkpointed runs in ", full_dir)
}
