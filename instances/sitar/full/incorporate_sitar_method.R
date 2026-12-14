## Incorporate the additional fitted-SITAR full simulation into the existing
## SITAR full-study outputs.
##
## Run this after instances/sitar/full/simstudy_sitar_method.R reports that
## all extra runs are either checkpointed or definitively classified.

project_root <- here::here()
devtools::load_all(project_root)

case_name <- "sitar"
mem_gb <- 8
extended_walltime_minutes <- 480

source(
    here::here(
        "instances",
        case_name,
        "design.R"
    )
)

output_dir <- here::here(
    "instances",
    case_name,
    "full",
    "output"
)

diagnostic_dir <- here::here(
    "instances",
    case_name,
    "full",
    "output",
    "sitar_method_extra"
)

dir.create(
    diagnostic_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

primary_iridis_dir <- here::here(
    "instances",
    case_name,
    "full",
    "iridis"
)

primary_recovery_dir <- here::here(
    "instances",
    case_name,
    "full",
    "iridis_recovery"
)

sitar_iridis_dir <- here::here(
    "instances",
    case_name,
    "full",
    "iridis_sitar_method"
)

sitar_recovery_dir <- here::here(
    "instances",
    case_name,
    "full",
    "iridis_sitar_method_recovery"
)


load_rda_object <- function(file, object_name) {
    env <- new.env(parent = emptyenv())
    loaded_names <- load(file, envir = env)

    if (!(object_name %in% loaded_names)) {
        stop(
            file,
            " does not contain an object called ",
            object_name,
            ".",
            call. = FALSE
        )
    }

    env[[object_name]]
}


read_setup <- function(dir) {
    load_rda_object(
        file.path(
            dir,
            "setup.Rda"
        ),
        "setup"
    )
}


backup_once <- function(path, suffix = ".before_sitar_method") {
    if (!file.exists(path)) {
        return(invisible(FALSE))
    }

    backup_path <- paste0(path, suffix)

    if (!file.exists(backup_path)) {
        file.copy(
            from = path,
            to = backup_path,
            overwrite = FALSE
        )
    }

    invisible(TRUE)
}


required_dirs <- c(
    primary_iridis_dir,
    sitar_iridis_dir
)

missing_required_dirs <- required_dirs[
    !dir.exists(required_dirs)
]

if (length(missing_required_dirs) > 0L) {
    stop(
        "Missing required checkpoint directories:\n",
        paste(missing_required_dirs, collapse = "\n"),
        call. = FALSE
    )
}

checkpoint_dirs <- c(
    primary_iridis_dir,
    primary_recovery_dir,
    sitar_iridis_dir,
    sitar_recovery_dir
)

checkpoint_dirs <- checkpoint_dirs[
    dir.exists(checkpoint_dirs)
]

setup_dirs <- c(
    primary_iridis_dir,
    sitar_iridis_dir
)

if (dir.exists(primary_recovery_dir)) {
    setup_dirs <- c(
        setup_dirs,
        primary_recovery_dir
    )
}

if (dir.exists(sitar_recovery_dir)) {
    setup_dirs <- c(
        setup_dirs,
        sitar_recovery_dir
    )
}

setup_all <- purrr::map_dfr(
    setup_dirs,
    read_setup
) |>
    dplyr::distinct(
        run_id,
        .keep_all = TRUE
    )

duplicated_run_ids <- setup_all |>
    dplyr::count(
        run_id,
        name = "n"
    ) |>
    dplyr::filter(
        n > 1L
    )

if (nrow(duplicated_run_ids) > 0L) {
    print(duplicated_run_ids)

    stop(
        "The combined setup contains duplicated run_id values.",
        call. = FALSE
    )
}

checkpoint_index <- checkpointed_result_file_index(
    checkpoint_dirs,
    prefer = "last"
)

run_status_results <- read_checkpointed_run_status(
    checkpoint_index = checkpoint_index,
    verbose = TRUE
)

oom_dirs <- c(
    primary_recovery_dir,
    sitar_recovery_dir
)

oom_dirs <- oom_dirs[
    dir.exists(oom_dirs)
]

oom_run_ids <- purrr::map(
    oom_dirs,
    find_oom_run_ids_iridis_checkpointed,
    min_mem_gb = mem_gb,
    mem_limit_if_missing_gb = mem_gb
) |>
    unlist(
        use.names = FALSE
    ) |>
    unique()

timeout_run_ids <- purrr::map(
    oom_dirs,
    find_timeout_run_ids_iridis_checkpointed,
    min_time_minutes = extended_walltime_minutes,
    time_limit_if_missing_minutes = extended_walltime_minutes
) |>
    unlist(
        use.names = FALSE
    ) |>
    unique()

## Give OOM precedence if a run is classified both ways.
timeout_run_ids <- setdiff(
    timeout_run_ids,
    oom_run_ids
)

completed_run_ids <- unique(
    as.character(run_status_results$run_id)
)

resolved_run_ids <- union(
    completed_run_ids,
    union(
        oom_run_ids,
        timeout_run_ids
    )
)

unresolved_runs <- setup_all |>
    dplyr::filter(
        !as.character(run_id) %in%
            resolved_run_ids
    ) |>
    dplyr::arrange(
        method,
        subcase_id,
        seed
    )

readr::write_csv(
    unresolved_runs,
    file.path(
        diagnostic_dir,
        "incorporate_unresolved_runs.csv"
    )
)

if (nrow(unresolved_runs) > 0L) {
    print(
        unresolved_runs |>
            dplyr::select(
                run_id,
                process_id,
                case,
                subcase_id,
                method,
                seed
            )
    )

    stop(
        nrow(unresolved_runs),
        " runs are not checkpointed or definitively classified. ",
        "Finish the fitted-SITAR recovery stage before incorporating.",
        call. = FALSE
    )
}

complete_status_full <- make_complete_run_status_checkpointed(
    setup = setup_all,
    simstudy = run_status_results,
    oom_run_ids = oom_run_ids,
    timeout_run_ids = timeout_run_ids
)

full_status_summary <- summarise_complete_run_status(
    complete_status_full
) |>
    dplyr::left_join(
        subcases,
        by = "subcase_id"
    ) |>
    dplyr::relocate(
        case,
        subcase_id,
        n_clusters,
        n_obs_per_cluster,
        method
    )

oom_runs <- setup_all |>
    dplyr::filter(
        as.character(run_id) %in%
            oom_run_ids
    ) |>
    dplyr::arrange(
        method,
        subcase_id,
        seed
    )

timeout_runs <- setup_all |>
    dplyr::filter(
        as.character(run_id) %in%
            timeout_run_ids
    ) |>
    dplyr::arrange(
        method,
        subcase_id,
        seed
    )

worker_error_runs <- run_status_results |>
    dplyr::filter(
        dplyr::coalesce(
            checkpoint_worker_status == "error",
            FALSE
        )
    ) |>
    dplyr::select(
        dplyr::any_of(
            c(
                "run_id",
                "process_id",
                "case",
                "subcase_id",
                "method",
                "seed",
                "checkpoint_worker_error"
            )
        )
    )

final_counts <- tibble::tibble(
    case = case_name,
    n_expected = nrow(setup_all),
    n_checkpointed = length(completed_run_ids),
    n_oom = length(oom_run_ids),
    n_timeout = length(timeout_run_ids),
    n_worker_error = nrow(worker_error_runs),
    n_unresolved = nrow(unresolved_runs)
)

files_to_backup <- file.path(
    output_dir,
    c(
        "checkpointed_result_index.rds",
        "checkpointed_result_index.csv",
        "run_status_from_checkpoints.rds",
        "complete_status_full.rds",
        "full_status_summary.csv",
        "oom_runs.csv",
        "timeout_runs.csv",
        "worker_error_runs.csv",
        "full_run_final_counts.csv"
    )
)

purrr::walk(
    files_to_backup,
    backup_once
)

saveRDS(
    checkpoint_index,
    file.path(
        output_dir,
        "checkpointed_result_index.rds"
    )
)

readr::write_csv(
    checkpoint_index,
    file.path(
        output_dir,
        "checkpointed_result_index.csv"
    )
)

saveRDS(
    run_status_results,
    file.path(
        output_dir,
        "run_status_from_checkpoints.rds"
    )
)

saveRDS(
    complete_status_full,
    file.path(
        output_dir,
        "complete_status_full.rds"
    )
)

readr::write_csv(
    full_status_summary,
    file.path(
        output_dir,
        "full_status_summary.csv"
    )
)

readr::write_csv(
    oom_runs,
    file.path(
        output_dir,
        "oom_runs.csv"
    )
)

readr::write_csv(
    timeout_runs,
    file.path(
        output_dir,
        "timeout_runs.csv"
    )
)

readr::write_csv(
    worker_error_runs,
    file.path(
        output_dir,
        "worker_error_runs.csv"
    )
)

readr::write_csv(
    final_counts,
    file.path(
        output_dir,
        "full_run_final_counts.csv"
    )
)

readr::write_csv(
    setup_all,
    file.path(
        diagnostic_dir,
        "combined_setup_with_sitar_method.csv"
    )
)

saveRDS(
    setup_all,
    file.path(
        diagnostic_dir,
        "combined_setup_with_sitar_method.rds"
    )
)

print(
    full_status_summary |>
        dplyr::filter(
            method == "SITAR"
        )
)

print(final_counts)

message(
    "\nUpdated SITAR full-study output files now include fitted SITAR.\n",
    "Next rerun the SITAR paper summary and plots."
)
