## Reproduce the FVE sensitivity summary from saved scalar run metrics.
## Run from the repository root: Rscript scripts/summarise_adastrumm_fve.R
## No fitted model objects or additional packages are required.
output_dir <- file.path("instances", "pilot_adastrumm_fve", "output")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(0L, 2L))
input <- if (length(args)) args[1] else file.path(output_dir, "adastrumm_fve_run_metrics.csv")
output <- if (length(args)) args[2] else file.path(output_dir, "adastrumm_fve_summary.csv")
x <- read.csv(input, stringsAsFactors = FALSE)
methods <- c("AdaStruMM-FVE95", "AdaStruMM-FVE99", "AdaStruMM-FVE999", "AdaStruMM")
thresholds <- c(.95, .99, .999, .9999)
keys <- c("case", "subcase_id", "seed", "method")
expected <- expand.grid(case = c("2re", "3re", "sitar"), subcase_id = 1:5,
                        seed = 1:2, method = methods, stringsAsFactors = FALSE)
key <- function(z) do.call(paste, c(z[keys], sep = "|"))
stopifnot(nrow(x) == nrow(expected), !anyDuplicated(x[keys]),
          setequal(key(x), key(expected)), all(x$chosen),
          all(x$GP_method == "EmpiricalCorrected"),
          all(is.finite(as.matrix(x[c("RMISE", "W2_bar", "k_hat", "coverage", "time_fit")]))),
          all(x$RMISE > 0), all(x$W2_bar >= 0))
## Within a simulation cell, aggregate squared errors across the two seeds
## before taking square roots, as in the main simulation analysis.
x$MISE <- x$RMISE^2
cells <- aggregate(cbind(MISE, W2_bar) ~ case + subcase_id + method,
                   data = x, FUN = mean)
cells$RMISE <- sqrt(cells$MISE)
cells$rmw2 <- sqrt(cells$W2_bar)
reference <- cells[cells$method == "AdaStruMM", c("case", "subcase_id", "RMISE", "rmw2")]
names(reference)[3:4] <- c("reference_RMISE", "reference_rmw2")
cells <- merge(cells, reference, by = c("case", "subcase_id"))
stopifnot(nrow(cells) == 60L, all(cells$reference_RMISE > 0),
          all(cells$reference_rmw2 > 0), all(cells$rmw2 > 0))
cells$rel_RMISE <- cells$RMISE / cells$reference_RMISE
cells$rel_rmw2 <- cells$rmw2 / cells$reference_rmw2
summary <- do.call(rbind, lapply(seq_along(methods), function(i) {
    z <- x[x$method == methods[i], ]
    a <- cells[cells$method == methods[i], ]
    data.frame(threshold = thresholds[i], method = methods[i],
               n_datasets = nrow(z), n_cells = nrow(a),
               mean_K = mean(z$k_hat),
               geom_rel_RMISE = exp(mean(log(a$rel_RMISE))),
               geom_rel_rmw2 = exp(mean(log(a$rel_rmw2))),
               mean_coverage = mean(z$coverage),
               mean_fit_seconds = 60 * mean(z$time_fit))
}))
write.csv(summary, output, row.names = FALSE)
print(summary, row.names = FALSE)
