## Small local smoke test of the revised interfaces (no HPC jobs or output files).
## Run from the repository root after installing the required package versions.
stopifnot(file.exists("DESCRIPTION"))
suppressPackageStartupMessages(library(tidyverse))
devtools::load_all(".", quiet = TRUE)
print(sapply(c("simpleclust", "adastrumm", "mgcv"),
             function(p) as.character(packageVersion(p))))
stopifnot(isTRUE(all.equal(formals(adastrumm::fit_adastrumm)$k_tol, 1e-4)),
          "..." %in% names(formals(simpleclust::fit_mod_adastrumm)),
          all(c("model", "group_k", "group_bs", "global_smooth", "group_intercept",
                "fs_id", "discrete") %in% names(formals(simpleclust::fit_mod_mgcv))))
subcases <- tibble(n_clusters = 50L, n_obs_per_cluster = 5L, subcase_id = 1L)
for (method in c("AdaStruMM", "AdaStruMM-FVE99", "HGAM-GS-FS-CR-K10")) {
    z <- run_simstudy_each("2re", 1L, method, 1L, subcases)
    print(z[c("method", "sim_status", "fit_status", "pred_status", "gp_status", "k_status")])
    if (!all(unlist(z[c("sim_status", "fit_status", "pred_status", "gp_status")]) == "ok")) {
        print(z[c("sim_error", "fit_error", "pred_error", "gp_error")])
        stop("Smoke test failed: ", method)
    }
}
message("Revised AdaStruMM and HGAM fits, predictions and population estimates completed.")
