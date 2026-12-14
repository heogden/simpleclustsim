# Diagnose HGAM-GS versus HGAM-GS-DISC, 2re 500 x 10, seed 2.
# Run from the simpleclustsim repository root.
# By default, only compares *existing* saved predictions (fast).
# With --refit, also fits the current simpleclust wrapper with discrete = FALSE.
# No package loading or fitting is needed for the default mode.

args <- commandArgs(trailingOnly = TRUE)
refit <- "--refit" %in% args

old_file <- "instances/2re/pilot_methods/main_run/storage/222.Rout"
new_file <- "instances/2re/pilot_mgcv_review/main_run/storage/88.Rout"

read_result <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path)
  envir <- new.env(parent = globalenv())
  load(path, envir = envir)
  if (!exists("simstudy_local", envir = envir, inherits = FALSE))
    stop("No simstudy_local object in ", path)
  ans <- envir$simstudy_local
  if (!is.data.frame(ans) || nrow(ans) != 1L)
    stop("Expected a one-row data frame in ", path)
  ans
}

old <- read_result(old_file)
new <- read_result(new_file)
stopifnot(identical(as.integer(old$seed), 2L),
          identical(as.integer(new$seed), 2L))

od <- old$data[[1L]]
nd <- new$data[[1L]]
stopifnot(isTRUE(all.equal(od[, c("c", "x", "y")],
                           nd[, c("c", "x", "y")],
                           check.attributes = FALSE)))

op <- old$pred_data[[1L]]
np <- new$pred_data[[1L]]
stopifnot(is.data.frame(op), is.data.frame(np),
          all(c("c", "x", "mu_c", "mu_c_hat") %in% names(op)),
          all(c("c", "x", "mu_c", "mu_c_hat") %in% names(np)),
          nrow(op) == nrow(np),
          isTRUE(all.equal(op[, c("c", "x", "mu_c")],
                           np[, c("c", "x", "mu_c")],
                           check.attributes = FALSE)))

get_estimate <- function(pred) {
  est <- pred$mu_c_hat
  if (is.data.frame(est) || is.list(est)) est <- est$estimate
  if (is.null(est) || length(est) != nrow(pred))
    stop("Cannot extract estimates from pred_data$mu_c_hat")
  as.numeric(est)
}

a <- get_estimate(op)
b <- get_estimate(np)
stopifnot(all(is.finite(a)), all(is.finite(b)))

grid <- data.frame(c = as.character(op$c), x = as.numeric(op$x),
                   truth = as.numeric(op$mu_c), original = a, discrete = b)

rmise <- function(p) {
  dx <- diff(sort(unique(grid$x)))
  if (!length(dx) || !isTRUE(all.equal(dx, rep(dx[1], length(dx)))))
    stop("Prediction x grid is not equally spaced")
  err <- (p - grid$truth)^2
  ise <- tapply(err * dx[1], grid$c, sum)
  sqrt(mean(ise))
}

compare <- function(p, q) {
  delta <- as.numeric(p) - as.numeric(q)
  c(rms = sqrt(mean(delta^2)), max_abs = max(abs(delta)))
}

cat("\nSeed 2, 500 x 10; original and discrete saved fits\n")
print(c(original_RMISE = rmise(a), discrete_RMISE = rmise(b),
        compare(a, b)), digits = 7)

grid$abs_difference <- abs(a - b)
grid$diff2 <- (a - b)^2
grid$old2 <- (a - grid$truth)^2
grid$disc2 <- (b - grid$truth)^2
by_group <- aggregate(grid[, c("diff2", "old2", "disc2")],
                      by = list(group = grid$c), FUN = mean)
by_group$rms_pred_difference <- sqrt(by_group$diff2)
by_group$rmse_old <- sqrt(by_group$old2)
by_group$rmse_disc <- sqrt(by_group$disc2)
by_group$rmse_change <- by_group$rmse_disc - by_group$rmse_old

cat("\nDistribution of absolute differences over all prediction points:\n")
print(quantile(grid$abs_difference,
               c(0, .5, .9, .95, .99, .999, 1)), digits = 7)
cat("\nTen groups with largest RMS difference between predictions:\n")
worst <- head(by_group[order(-by_group$rms_pred_difference),
                       c("group", "rms_pred_difference", "rmse_old",
                         "rmse_disc", "rmse_change")], 10L)
print(worst, row.names = FALSE, digits = 6)
cat("\nTen groups with largest deterioration in RMSE under discrete fitting:\n")
print(head(by_group[order(-by_group$rmse_change),
                    c("group", "rms_pred_difference", "rmse_old",
                      "rmse_disc", "rmse_change")], 10L),
      row.names = FALSE, digits = 6)
cat("\nTen prediction locations with largest absolute differences:\n")
print(head(grid[order(-grid$abs_difference),
                c("c", "x", "truth", "original", "discrete",
                  "abs_difference")], 10L), row.names = FALSE, digits = 6)

if (refit) {
  cat("\nRefitting seed 2 with the current simpleclust wrapper, discrete=FALSE...\n")
  if (!requireNamespace("simpleclust", quietly = TRUE))
    stop("The simpleclust package is not installed in this R environment")
  if (!"discrete" %in% names(formals(simpleclust::fit_mod_mgcv)))
    stop("The updated simpleclust package is required")
  t <- system.time({
    mod <- simpleclust::fit_mod_mgcv(od, nbasis = 10,
                                    model = "fs", group_k = 10,
                                    group_bs = "tp", global_smooth = TRUE,
                                    group_intercept = "none",
                                    bam = TRUE, discrete = FALSE)
  })
  pp <- simpleclust::predict_eta_mgcv(mod, c = op$c, x = op$x,
                                       interval = FALSE)
  cat("\nThree-way comparison (refit vs existing predictions):\n")
  print(c(original_RMISE = rmise(a), discrete_RMISE = rmise(b),
          updated_nondiscrete_RMISE = rmise(pp),
          refit_vs_original_RMS = compare(pp, a)["rms"],
          refit_vs_discrete_RMS = compare(pp, b)["rms"],
          refit_vs_original_max = compare(pp, a)["max_abs"],
          refit_vs_discrete_max = compare(pp, b)["max_abs"],
          updated_nondiscrete_fit_minutes = unname(t["elapsed"])/60),
        digits = 7)
  cat("\nCurrent wrapper fit diagnostics:\n")
  cat("converged:", mod$converged, "\n")
  cat("smoothing parameters:\n")
  print(mod$sp)
  if (!is.null(mod$outer.info)) {
    cat("outer optimisation diagnostics:\n")
    print(mod$outer.info)
  }
}
