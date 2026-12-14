## Small end-to-end check of the new mgcv method specs.
## From the simpleclustsim repository root:
##     Rscript scripts/check_mgcv_review_specs.R
## Requires the modified simpleclust with fit_mod_mgcv(model = ...) installed.

if (!file.exists("DESCRIPTION")) {
    stop("Run from the simpleclustsim repository root")
}
devtools::load_all(".", quiet = TRUE)

expected <- list(
    "HGAM-S-BY-CR-K5" = list(model = "by_shared", global = FALSE,
                               intercept = "none", bs = "cr", k = 5),
    "HGAM-I-BY-CR-K5" = list(model = "by_separate", global = FALSE,
                               intercept = "none", bs = "cr", k = 5),
    "HGAM-S-FS-TP-K5" = list(model = "fs", global = FALSE,
                               intercept = "none", bs = "tp", k = 5),
    "HGAM-S-FS-TP-K5-ID" = list(model = "fs", global = FALSE,
                                  intercept = "none", bs = "tp", k = 5),
    "HGAM-GS-DISC" = list(model = "fs", global = TRUE,
                            intercept = "none", bs = "tp", k = 6),
    "HGAM-GS-FS-TP-K5" = list(model = "fs", global = TRUE,
                                intercept = "none", bs = "tp", k = 5),
    "HGAM-GS-FS-CR-K5" = list(model = "fs", global = TRUE,
                                intercept = "none", bs = "cr", k = 5),
    "HGAM-GS-BY-CR-K5-NOINT" = list(model = "by_shared", global = TRUE,
                                      intercept = "none", bs = "cr", k = 5),
    "HGAM-GI-BY-CR-K5-NOINT" = list(model = "by_separate", global = TRUE,
                                      intercept = "none", bs = "cr", k = 5),
    "HGAM-GS-BY-CR-K5" = list(model = "by_shared", global = TRUE,
                                intercept = "random", bs = "cr", k = 5),
    "HGAM-GI-BY-CR-K5" = list(model = "by_separate", global = TRUE,
                                intercept = "random", bs = "cr", k = 5)
)

stopifnot(
    identical(sort(mgcv_review_methods(include_fs_id = TRUE)),
              sort(names(expected))),
    is.null(get_method_spec("HGAM-GS")), # legacy fitting path stays in fit.R
    all(vapply(names(expected), function(x) find_package(x) == "mgcv",
               logical(1))),
    all(choose_gp_method(names(expected)) == "Empirical")
)

set.seed(20261113)
n_group <- 12L
c <- rep(seq_len(n_group), each = 8L)
x <- runif(length(c))
b0 <- rnorm(n_group, sd = .3)
y <- sin(2 * pi * x) + b0[c] + rnorm(length(c), sd = .15)
data <- data.frame(c = c, x = x, y = y)

for (method in names(expected)) {
    message("Testing: ", method)
    exp <- expected[[method]]
    fit <- fit_mod(data, method = method, nbasis = 6)
    actual <- fit$simpleclust_mgcv
    stopifnot(
        inherits(fit, "gam"),
        identical(actual$model, exp$model),
        identical(actual$group_bs, exp$bs),
        identical(actual$group_intercept, exp$intercept),
        identical(actual$global_smooth, exp$global),
        actual$group_k == exp$k,
        isTRUE(actual$discrete),
        isTRUE(actual$bam),
        identical(actual$fs_id, identical(method, "HGAM-S-FS-TP-K5-ID"))
    )
    pred <- predict_eta(fit, method, c = 1:3,
                        x = c(.2, .4, .6), interval = TRUE)
    stopifnot(
        is.data.frame(pred),
        all(c("estimate", "lower", "upper") %in% names(pred)),
        all(is.finite(unlist(pred)))
    )
    gp <- get_GP_hat(method, fit, x = seq(.1, .9, length.out = 5),
                     c_poss = seq_len(n_group))
    stopifnot(
        "Empirical" %in% names(gp),
        length(gp$Empirical$m) == 5L,
        identical(dim(gp$Empirical$C), c(5L, 5L))
    )
}
message("All eleven new method specifications fitted and predicted successfully.")
