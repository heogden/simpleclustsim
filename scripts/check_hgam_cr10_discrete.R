# Compare saved cubic fs k=10 HGAM predictions, without fitting any models.
# From simpleclustsim root: Rscript scripts/check_hgam_cr10_discrete.R [--all]
# Default: six pairs at 500 x 10. --all: all 30 preliminary datasets.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% '--all'))
if (!file.exists('DESCRIPTION')) stop('Run from the simpleclustsim repository root.')
subcases <- if ('--all' %in% args) 1:5 else 5L
cases <- c('2re', '3re', 'sitar')

read_run <- function(case, subcase, seed, discrete) {
    pilot <- if (discrete) 'pilot_mgcv_k10' else 'pilot_mgcv_nondisc'
    method <- if (discrete) 'HGAM-GS-FS-CR-K10' else 'HGAM-GS-FS-CR-K10-NODISC'
    dir <- file.path('instances', case, pilot, 'main_run')
    e <- new.env()
    load(file.path(dir, 'setup.Rda'), envir = e)
    s <- e$setup
    if (!'process_id' %in% names(s)) s$process_id <- seq_len(nrow(s))
    i <- which(s$case == case & s$subcase_id == subcase &
               s$seed == seed & s$method == method)
    if (length(i) != 1L) stop('Expected exactly one setup row: ', dir, ' ', subcase, ' ', seed)
    path <- file.path(dir, 'storage', paste0(s$process_id[i], '.Rout'))
    r <- new.env()
    load(path, envir = r)
    z <- r$simstudy_local
    if (!is.data.frame(z) || nrow(z) != 1L ||
        !isTRUE(z$case == case) || !isTRUE(z$subcase_id == subcase) ||
        !isTRUE(z$seed == seed) || !isTRUE(z$method == method) ||
        !isTRUE(z$fit_status == 'ok') || !isTRUE(z$pred_status == 'ok'))
        stop('Unexpected or unsuccessful run: ', path)
    list(z = z, path = path)
}

# Standardise ordering and types before comparing the paired simulations.
obs <- function(z) {
    d <- z$data[[1L]]
    stopifnot(is.data.frame(d), all(c('c','x','y') %in% names(d)), nrow(d) > 0)
    d <- data.frame(c = as.character(d$c), x = as.numeric(d$x), y = as.numeric(d$y))
    stopifnot(all(is.finite(d$x)), all(is.finite(d$y)), !anyNA(d$c))
    d <- d[order(d$c, d$x, d$y), , drop = FALSE]
    rownames(d) <- NULL
    d
}
pred <- function(z) {
    p <- z$pred_data[[1L]]
    stopifnot(is.data.frame(p), all(c('c','x','mu_c','mu_c_hat') %in% names(p)), nrow(p) > 0)
    h <- p$mu_c_hat
    if (is.matrix(h)) h <- as.data.frame(h)
    stopifnot(all(c('estimate','lower','upper') %in% names(h)))
    for (v in c('estimate','lower','upper')) stopifnot(length(h[[v]]) == nrow(p))
    d <- data.frame(c = as.character(p$c), x = as.numeric(p$x), truth = as.numeric(p$mu_c),
                    estimate = as.numeric(h$estimate), lower = as.numeric(h$lower),
                    upper = as.numeric(h$upper))
    stopifnot(!anyNA(d$c), all(is.finite(as.matrix(d[-1L]))),
              !anyDuplicated(d[c('c','x')]), all(d$lower <= d$upper))
    d <- d[order(d$c, d$x), , drop = FALSE]
    rownames(d) <- NULL
    d
}
rms <- function(x) sqrt(mean(x^2))
q <- function(x, p) unname(quantile(x, p))
compare <- function(case, subcase, seed) {
    a <- read_run(case, subcase, seed, FALSE)
    b <- read_run(case, subcase, seed, TRUE)
    da <- obs(a$z); db <- obs(b$z)
    if (!identical(da, db)) stop('Observed data differ: ', a$path, ' vs ', b$path)
    pa <- pred(a$z); pb <- pred(b$z)
    if (!identical(pa[c('c','x','truth')], pb[c('c','x','truth')]))
        stop('Prediction grids or truth differ: ', a$path, ' vs ', b$path)
    delta <- pb$estimate - pa$estimate
    err0 <- pa$estimate - pa$truth
    err1 <- pb$estimate - pb$truth
    cov0 <- pa$lower <= pa$truth & pa$truth <= pa$upper
    cov1 <- pb$lower <= pb$truth & pb$truth <= pb$upper
    width0 <- pa$upper - pa$lower
    # Are differences concentrated outside each cluster's observed x range?
    xmin <- tapply(da$x, da$c, min); xmax <- tapply(da$x, da$c, max)
    stopifnot(all(pa$c %in% names(xmin)))
    outside <- pa$x < xmin[pa$c] | pa$x > xmax[pa$c]
    # Relative RMS uses pointwise error on the same grid, not integrated error.
    groups <- split(seq_len(nrow(pa)), pa$c)
    g <- do.call(rbind, lapply(names(groups), function(cl) {
        i <- groups[[cl]]
        data.frame(cluster = cl, rms_difference = rms(delta[i]),
                   max_difference = max(abs(delta[i])),
                   rmse_nondisc = rms(err0[i]), rmse_disc = rms(err1[i]))
    }))
    g$rmse_change <- g$rmse_disc - g$rmse_nondisc
    j <- which.max(abs(delta))
    summary <- data.frame(case = case, subcase_id = subcase, seed = seed,
        n_grid = nrow(pa), n_clusters = length(groups),
        rmse_nondisc = rms(err0), rmse_disc = rms(err1),
        rms_difference = rms(delta), rms_relative_to_nondisc_rmse = rms(delta)/rms(err0),
        p99_abs_difference = q(abs(delta), .99),
        p999_abs_difference = q(abs(delta), .999), max_abs_difference = max(abs(delta)),
        p95_cluster_rms_difference = q(g$rms_difference, .95),
        max_cluster_rms_difference = max(g$rms_difference),
        max_cluster_rmse_increase = max(g$rmse_change),
        rms_difference_inside = if (any(!outside)) rms(delta[!outside]) else NA_real_,
        rms_difference_outside = if (any(outside)) rms(delta[outside]) else NA_real_,
        rms_lower_difference = rms(pb$lower-pa$lower), max_lower_difference = max(abs(pb$lower-pa$lower)),
        rms_upper_difference = rms(pb$upper-pa$upper), max_upper_difference = max(abs(pb$upper-pa$upper)),
        mean_width_nondisc = mean(width0), mean_width_disc = mean(pb$upper-pb$lower),
        coverage_nondisc = mean(cov0), coverage_disc = mean(cov1),
        coverage_disagreement = mean(cov0 != cov1),
        fit_minutes_nondisc = a$z$time_fit, fit_minutes_disc = b$z$time_fit,
        worst_cluster = pa$c[j], worst_x = pa$x[j], worst_outside = outside[j],
        file_nondisc = a$path, file_disc = b$path)
    g <- cbind(case = case, subcase_id = subcase, seed = seed, g)
    i <- head(order(-abs(delta)), 10L)
    worst <- data.frame(case = case, subcase_id = subcase, seed = seed,
        cluster = pa$c[i], x = pa$x[i], truth = pa$truth[i],
        nondisc = pa$estimate[i], disc = pb$estimate[i], abs_difference = abs(delta[i]),
        lower_nondisc = pa$lower[i], lower_disc = pb$lower[i],
        upper_nondisc = pa$upper[i], upper_disc = pb$upper[i],
        obs_min_x = unname(xmin[pa$c[i]]), obs_max_x = unname(xmax[pa$c[i]]), outside = outside[i])
    cat(case, 'subcase', subcase, 'seed', seed, ': matched data and grid; RMS diff =',
        signif(summary$rms_difference, 5), '; max diff =', signif(summary$max_abs_difference, 5), '\n')
    list(summary = summary, groups = g, worst = worst)
}
results <- list()
for (case in cases) for (subcase in subcases) for (seed in 1:2) {
    results[[length(results)+1L]] <- compare(case, subcase, seed)
}
out <- file.path('instances', 'pilot_mgcv_preliminary', 'output', 'cr10_discrete_check',
                 if ('--all' %in% args) 'all' else '500x10')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (field in c('summary','groups','worst')) {
    write.csv(do.call(rbind, lapply(results, `[[`, field)), file.path(out, paste0(field, '.csv')), row.names = FALSE)
}
cat('\nSaved ', length(results), ' paired comparisons to ', out, '\n', sep = '')
