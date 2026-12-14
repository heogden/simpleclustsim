## Run from the simpleclustsim repository root on Iridis.
## Same preliminary design as instances/<case>/pilot_methods/simstudy.R.
## The original AdaStruMM method uses k_tol = 0.0001 (FVE = 0.9999).

library(tidyverse)
devtools::load_all()

stopifnot(isTRUE(all.equal(formals(adastrumm::fit_adastrumm)$k_tol, 1e-4)),
          "..." %in% names(formals(simpleclust::fit_mod_adastrumm)))

subcases <- tribble(
    ~n_clusters, ~n_obs_per_cluster,
     50,          2,
     50,         10,
    200,          5,
    500,          2,
    500,         10
) %>% mutate(subcase_id = row_number())

methods <- c("AdaStruMM-FVE95", "AdaStruMM-FVE99",
             "AdaStruMM-FVE999", "AdaStruMM")
cases <- c("2re", "3re", "sitar")

stopifnot(all(vapply(methods, find_package, character(1)) == "adastrumm"),
          all(choose_gp_method(methods) == "EmpiricalCorrected"))

for (case in cases) {
    setup <- expand_grid(case = case,
                         subcase_id = subcases$subcase_id,
                         method = methods,
                         seed = 1:2)
    run_dir <- file.path("instances", case, "pilot_adastrumm_fve", "main_run")
    dir.create(dirname(run_dir), recursive = TRUE, showWarnings = FALSE)
    write_simstudy_iridis(setup, subcases, run_simstudy_each,
                         time_each = 20, mem = 8, iridis_dir = run_dir)
}
