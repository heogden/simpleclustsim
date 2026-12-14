project_root <- here::here()
devtools::load_all(project_root)

case_name <- "sitar"

source(
    here::here(
        "instances",
        case_name,
        "design.R"
    )
)

checkpoint_index <- readRDS(
    here::here(
        "instances",
        case_name,
        "full",
        "output",
        "checkpointed_result_index.rds"
    )
)

complete_status <- readRDS(
    here::here(
        "instances",
        case_name,
        "full",
        "output",
        "complete_status_full.rds"
    )
)

analysis_results <- summarise_case_checkpointed_simstudy(
    checkpoint_index = checkpoint_index,
    complete_status = complete_status,
    subcases = subcases,
    case_name = case_name,
    output_dir = here::here(
        "instances",
        case_name,
        "analysis",
        "output"
    )
)
