## Rerun one row of the revised full-study manifest locally, independently
## of the historical SLURM process assignments. No files are overwritten.
## Rscript scripts/run_manifest_row.R 2re 1 /path/to/new-result.rds
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !args[1] %in% c("2re", "3re", "sitar")) {
    stop("Usage: Rscript scripts/run_manifest_row.R <case> <row> <new-output.rds>")
}
case <- args[1]
i <- suppressWarnings(as.integer(args[2]))
stopifnot(!is.na(i), i >= 1L, !file.exists(args[3]), file.exists("DESCRIPTION"))
output <- args[3]
suppressPackageStartupMessages(library(tidyverse))
devtools::load_all(".", quiet = TRUE)
manifest <- readr::read_csv(file.path("instances", case, "full", "output",
                                     "selected_full_run_manifest.csv"), show_col_types = FALSE)
stopifnot(i <= nrow(manifest), all(manifest$case == case))
job <- manifest[i, ]
source(file.path("instances", case, "design.R"))
stopifnot(identical(case_name, case), job$method %in% final_methods(case),
          job$subcase_id %in% subcases$subcase_id)
result <- run_simstudy_each(job$case, job$subcase_id, job$method, job$seed, subcases)
result$run_id <- job$run_id
saveRDS(result, output)
print(result[c("run_id", "sim_status", "fit_status", "pred_status", "gp_status", "k_status")])
