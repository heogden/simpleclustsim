project_root <- here::here()
devtools::load_all(project_root)

case_name <- "2re"   # change to "3re" or "sitar"

analysis_dir <- here::here(
    "instances",
    case_name,
    "analysis",
    "output"
)

analysis_results <- readRDS(
    file.path(
        analysis_dir,
        "analysis_results.rds"
    )
)


adastrumm_gp_compare <- analysis_results$run_metrics |>
    dplyr::filter(
        method == "AdaStruMM",
        GP_method %in% c(
            "FPC",
            "EmpiricalCorrected"
        ),
        is.finite(W2_bar)
    ) |>
    add_subcase_info(
        analysis_results$subcases
    ) |>
    dplyr::group_by(
        case,
        subcase_id,
        n_clusters,
        n_obs_per_cluster,
        GP_method
    ) |>
    dplyr::summarise(
        n_available = dplyr::n(),
        rmw2 = sqrt(
            mean(
                W2_bar,
                na.rm = TRUE
            )
        ),
        .groups = "drop"
    ) |>
    tidyr::pivot_wider(
        names_from = GP_method,
        values_from = c(
            n_available,
            rmw2
        )
    ) |>
    dplyr::mutate(
        empirical_corrected_over_fpc =
            rmw2_EmpiricalCorrected / rmw2_FPC,
        fpc_over_empirical_corrected =
            rmw2_FPC / rmw2_EmpiricalCorrected,
        better_GP_method = dplyr::case_when(
            empirical_corrected_over_fpc < 1 ~
                "EmpiricalCorrected",
            empirical_corrected_over_fpc > 1 ~
                "FPC",
            TRUE ~
                "Tie"
        )
    ) |>
    dplyr::arrange(
        n_obs_per_cluster,
        n_clusters
    )

adastrumm_gp_compare |>
    dplyr::summarise(
        n_cells = dplyr::n(),
        n_empirical_corrected_better =
            sum(
                better_GP_method == "EmpiricalCorrected",
                na.rm = TRUE
            ),
        n_fpc_better =
            sum(
                better_GP_method == "FPC",
                na.rm = TRUE
            ),
        min_empirical_corrected_over_fpc =
            min(
                empirical_corrected_over_fpc,
                na.rm = TRUE
            ),
        median_empirical_corrected_over_fpc =
            stats::median(
                empirical_corrected_over_fpc,
                na.rm = TRUE
            ),
        max_empirical_corrected_over_fpc =
            max(
                empirical_corrected_over_fpc,
                na.rm = TRUE
            )
    )

readr::write_csv(
    adastrumm_gp_compare,
    file.path(
        analysis_dir,
        "adastrumm_gp_method_comparison.csv"
    )
)
