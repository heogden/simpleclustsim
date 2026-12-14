# Diagnose ordinary versus discrete HGAM-GS for the 2re 500 x 10 pilot.
# Run from the simpleclustsim repository root. Uses only base R.
# Supports legacy simulation .Rout files without newer status columns.

old_dir <- "instances/2re/pilot_methods/main_run"
new_dir <- "instances/2re/pilot_mgcv_review/main_run"
subcase_id <- 5L

read_runs <- function(dir, method) {
    setup_file <- file.path(dir, "setup.Rda")
    if (!file.exists(setup_file)) stop("Missing setup file: ", setup_file)
    e <- new.env(parent = globalenv())
    load(setup_file, envir = e)
    setup <- e$setup
    if (!"process_id" %in% names(setup)) {
        setup$process_id <- seq_len(nrow(setup))
    }
    rows <- setup[setup$subcase_id == subcase_id & setup$method == method,
                  , drop = FALSE]
    if (nrow(rows) != 2L) {
        stop("Expected two rows for ", method, " in ", setup_file,
             "; found ", nrow(rows))
    }
    out <- vector("list", nrow(rows))
    for (i in seq_len(nrow(rows))) {
        path <- file.path(dir, "storage", paste0(rows$process_id[i], ".Rout"))
        if (!file.exists(path)) stop("Missing saved run: ", path)
        r <- new.env(parent = globalenv())
        load(path, envir = r)
        if (!exists("simstudy_local", envir = r, inherits = FALSE)) {
            stop("No simstudy_local in ", path)
        }
        x <- r$simstudy_local
        if (!is.data.frame(x) || nrow(x) != 1L) {
            stop("Expected one result row in ", path)
        }
        if (!identical(as.character(x$seed), as.character(rows$seed[i]))) {
            stop("Seed mismatch in ", path)
        }
        out[[as.character(rows$seed[i])]] <- list(result = x, file = path)
    }
    out
}

# A historical result need not contain all the fields in current run_simstudy_each().
one_value <- function(result, field, mode = "numeric") {
    if (!field %in% names(result)) {
        return(if (mode == "numeric") NA_real_ else NA_character_)
    }
    v <- result[[field]]
    if (is.list(v)) {
        if (length(v) != 1L || length(v[[1L]]) != 1L) {
            return(if (mode == "numeric") NA_real_ else NA_character_)
        }
        v <- v[[1L]]
    }
    if (length(v) != 1L) {
        return(if (mode == "numeric") NA_real_ else NA_character_)
    }
    if (mode == "numeric") suppressWarnings(as.numeric(v)) else as.character(v)
}

list_column <- function(result, field) {
    if (!field %in% names(result) || length(result[[field]]) == 0L) return(NULL)
    result[[field]][[1L]]
}

estimate <- function(pred) {
    if (!is.data.frame(pred) || !"mu_c_hat" %in% names(pred)) return(NULL)
    v <- pred[["mu_c_hat"]]
    if (is.data.frame(v) && "estimate" %in% names(v)) {
        return(as.numeric(v[["estimate"]]))
    }
    if (is.matrix(v) && "estimate" %in% colnames(v)) {
        return(as.numeric(v[, "estimate"]))
    }
    if (is.list(v) && !is.null(v$estimate)) return(as.numeric(v$estimate))
    if (is.numeric(v) && length(v) == nrow(pred)) return(as.numeric(v))
    NULL
}

rmise <- function(pred) {
    est <- estimate(pred)
    if (is.null(est) || !is.data.frame(pred) ||
        !all(c("x", "c", "mu_c") %in% names(pred)) ||
        length(est) != nrow(pred) || !nrow(pred)) return(NA_real_)
    x_grid <- sort(unique(pred$x))
    if (length(x_grid) < 2L) return(NA_real_)
    se <- (est - pred$mu_c)^2
    if (!all(is.finite(se))) return(NA_real_)
    ise <- tapply((x_grid[2L] - x_grid[1L]) * se, pred$c, sum)
    sqrt(mean(ise))
}

same_data <- function(a, b) {
    cols <- c("c", "x", "y")
    if (!is.data.frame(a) || !is.data.frame(b) ||
        !all(cols %in% names(a)) || !all(cols %in% names(b))) return(NA)
    if (nrow(a) != nrow(b)) return(FALSE)
    oa <- order(as.character(a$c), a$x, a$y)
    ob <- order(as.character(b$c), b$x, b$y)
    isTRUE(all.equal(as.data.frame(a[oa, cols, drop = FALSE]),
                     as.data.frame(b[ob, cols, drop = FALSE]),
                     check.attributes = FALSE))
}

same_pred_grid <- function(a, b) {
    cols <- c("c", "x", "mu_c")
    if (!is.data.frame(a) || !is.data.frame(b) ||
        !all(cols %in% names(a)) || !all(cols %in% names(b))) return(FALSE)
    if (nrow(a) != nrow(b)) return(FALSE)
    oa <- order(as.character(a$c), a$x)
    ob <- order(as.character(b$c), b$x)
    isTRUE(all.equal(as.data.frame(a[oa, cols, drop = FALSE]),
                     as.data.frame(b[ob, cols, drop = FALSE]),
                     check.attributes = FALSE))
}

describe_pred <- function(pred) {
    if (is.null(pred)) return("NULL")
    if (!is.data.frame(pred)) return(paste("class:", paste(class(pred), collapse = "/")))
    v <- if ("mu_c_hat" %in% names(pred)) pred[["mu_c_hat"]] else NULL
    subcols <- if (is.data.frame(v) || is.matrix(v)) colnames(v) else names(v)
    paste0("rows=", nrow(pred), "; columns=", paste(names(pred), collapse = ","),
           "; mu_c_hat fields=", paste(subcols, collapse = ","),
           "; estimate length=", length(estimate(pred)))
}

old <- read_runs(old_dir, "HGAM-GS")
new <- read_runs(new_dir, "HGAM-GS-DISC")
if (!identical(sort(names(old)), sort(names(new)))) stop("Different seeds between runs")

answers <- lapply(sort(names(old)), function(seed) {
    a <- old[[seed]]$result
    b <- new[[seed]]$result
    da <- list_column(a, "data")
    db <- list_column(b, "data")
    pa <- list_column(a, "pred_data")
    pb <- list_column(b, "pred_data")

    cat("\nSeed ", seed, "\n", sep = "")
    cat("  Original: ", old[[seed]]$file, "\n", sep = "")
    cat("  Discrete: ", new[[seed]]$file, "\n", sep = "")
    cat("  Original prediction: ", describe_pred(pa), "\n", sep = "")
    cat("  Discrete prediction: ", describe_pred(pb), "\n", sep = "")
    cat("  Data match: ", same_data(da, db), "\n", sep = "")

    grid_match <- same_pred_grid(pa, pb)
    diff_rms <- NA_real_
    diff_max <- NA_real_
    ea <- estimate(pa)
    eb <- estimate(pb)
    if (grid_match && !is.null(ea) && !is.null(eb) &&
        length(ea) > 0L && length(ea) == length(eb)) {
        oa <- order(as.character(pa$c), pa$x)
        ob <- order(as.character(pb$c), pb$x)
        delta <- ea[oa] - eb[ob]
        diff_rms <- sqrt(mean(delta^2))
        diff_max <- max(abs(delta))
    } else {
        cat("  Prediction difference unavailable (missing estimates or mismatched grids).\n")
    }

    data.frame(
        seed = as.integer(seed),
        same_data = same_data(da, db),
        same_pred_grid = grid_match,
        ordinary_RMISE = rmise(pa),
        discrete_RMISE = rmise(pb),
        RMS_pred_difference = diff_rms,
        max_abs_pred_difference = diff_max,
        ordinary_fit_minutes = one_value(a, "time_fit"),
        discrete_fit_minutes = one_value(b, "time_fit"),
        ordinary_fit_status = one_value(a, "fit_status", "character"),
        discrete_fit_status = one_value(b, "fit_status", "character"),
        stringsAsFactors = FALSE
    )
})

results <- do.call(rbind, answers)
cat("\nPer-seed comparison:\n")
print(results, row.names = FALSE, digits = 6)
if (all(is.finite(results$ordinary_RMISE)) &&
    all(is.finite(results$discrete_RMISE))) {
    cat("\nAggregated RMISE (root mean square across seeds):\n")
    print(c(ordinary = sqrt(mean(results$ordinary_RMISE^2)),
            discrete = sqrt(mean(results$discrete_RMISE^2))))
} else {
    cat("\nSome per-seed RMISE values were unavailable; see the prediction structures above.\n")
}
if (!all(results$same_data %in% TRUE)) {
    cat("\nIMPORTANT: The simulations were not confirmed identical. ",
        "Do not attribute differences to discrete fitting yet.\n", sep = "")
}
