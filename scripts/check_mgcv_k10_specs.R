## Test the new k = 10 HGAM specifications, including fitted predictions.
## Run from the simpleclustsim repository root.

if (!file.exists("DESCRIPTION")) {
    stop("Run from the simpleclustsim repository root")
}
devtools::load_all(".", quiet = TRUE)

expected <- list(
    "HGAM-GS-FS-CR-K10" = list(model = "fs", group_bs = "cr",
                                group_intercept = "none"),
    "HGAM-GS-BY-CR-K10" = list(model = "by_shared", group_bs = "cr",
                                group_intercept = "random"),
    "HGAM-GI-BY-CR-K10" = list(model = "by_separate", group_bs = "cr",
                                group_intercept = "random")
)
stopifnot(
    identical(mgcv_k10_methods(), names(expected)),
    all(vapply(names(expected), function(m) find_package(m) == "mgcv",
               logical(1))),
    all(choose_gp_method(names(expected)) == "Empirical")
)

set.seed(20261113)
n_group <- 12L
c <- rep(seq_len(n_group), each = 12L)
x <- stats::runif(length(c))
b0 <- stats::rnorm(n_group, sd = 0.3)
y <- sin(2 * pi * x) + b0[c] + stats::rnorm(length(c), sd = .15)
dat <- data.frame(c = c, x = x, y = y)

for (method in names(expected)) {
    message("Testing: ", method)
    mod <- fit_mod(dat, method, nbasis = 10)
    spec <- mod$simpleclust_mgcv
    exp <- expected[[method]]
    stopifnot(
        inherits(mod, "gam"),
        identical(spec$model, exp$model),
        identical(spec$group_bs, exp$group_bs),
        identical(spec$group_intercept, exp$group_intercept),
        identical(spec$global_smooth, TRUE),
        identical(spec$group_k, 10),
        isTRUE(spec$discrete),
        isTRUE(spec$bam)
    )
    pred <- predict_eta(mod, method, c = 1:3,
                        x = c(.2, .4, .6), interval = TRUE)
    stopifnot(is.data.frame(pred),
              all(c("estimate", "lower", "upper") %in% names(pred)),
              all(is.finite(unlist(pred))))
    gp <- get_GP_hat(method, mod,
                     x = seq(.1, .9, length.out = 5),
                     c_poss = seq_len(n_group))
    stopifnot("Empirical" %in% names(gp),
              length(gp$Empirical$m) == 5L,
              identical(dim(gp$Empirical$C), c(5L, 5L)))
}
message("All three k=10 HGAM specifications passed.")
