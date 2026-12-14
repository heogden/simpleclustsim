## Validate the seven new non-discrete method variants on a small dataset.
## Run from the repository root with the updated simpleclust installed.
if (!file.exists("DESCRIPTION")) stop("Run from simpleclustsim root")
devtools::load_all(".", quiet = TRUE)
set.seed(20261116)
n_group <- 12L
c <- rep(seq_len(n_group), each = 12L)
x <- stats::runif(length(c))
y <- sin(2 * pi * x) + stats::rnorm(n_group)[c] * 0.3 +
     stats::rnorm(length(c), sd = 0.15)
dat <- data.frame(c = c, x = x, y = y)

for (method in mgcv_nondiscrete_methods()) {
    message("Testing: ", method)
    spec <- get_method_spec(method)
    stopifnot(spec$family == "mgcv", identical(spec$discrete, FALSE),
              identical(spec$global_smooth, TRUE),
              identical(spec$bam, TRUE))
    mod <- fit_mod(dat, method, nbasis = 10)
    stopifnot(inherits(mod, "gam"),
              identical(mod$simpleclust_mgcv$discrete, FALSE))
    pred <- predict_eta(mod, method, c = 1:3, x = c(.2, .4, .6))
    stopifnot(is.data.frame(pred), all(is.finite(pred$estimate)))
    gp <- get_GP_hat(method, mod, x = seq(.1, .9, length.out = 5),
                     c_poss = seq_len(n_group))
    stopifnot("Empirical" %in% names(gp),
              identical(dim(gp$Empirical$C), c(5L, 5L)))
}
message("All seven non-discrete variants fitted and predicted successfully.")
