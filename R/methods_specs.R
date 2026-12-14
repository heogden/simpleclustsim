make_pace_optns <- function(method_select_k = c("BIC", "AIC", "FVE", "Oracle"),
                            fve_threshold = NULL,
                            bandwidth = c("GCV", "default")) {
    method_select_k <- match.arg(method_select_k)
    bandwidth <- match.arg(bandwidth)

    optns <- list(dataType = "Sparse")

    if (bandwidth == "GCV") {
        optns$methodBwMu <- "GCV"
        optns$methodBwCov <- "GCV"
    }

    if (method_select_k != "Oracle") {
        optns$methodSelectK <- method_select_k
    }

    if (method_select_k == "FVE") {
        if (is.null(fve_threshold)) {
            stop("fve_threshold must be supplied when method_select_k = 'FVE'")
        }
        optns$FVEthreshold <- fve_threshold
    }

    optns
}


make_pace_spec <- function(method_select_k,
                           fve_threshold = NULL,
                           bandwidth = c("GCV", "default")) {
    bandwidth <- match.arg(bandwidth)

    list(
        family = "fdapace",
        oracle_k = method_select_k == "Oracle",
        optns = make_pace_optns(
            method_select_k = method_select_k,
            fve_threshold = fve_threshold,
            bandwidth = bandwidth
        )
    )
}

make_bayesFPCA_spec <- function(method_choose_L,
                                PVEthreshold = NULL,
                                Lmax = NULL,
                                oracle_L = FALSE,
                                lambda_L = 2,
                                use_nbasis_as_K = TRUE) {
    optns <- list(
        methodChooseL = method_choose_L,
        seed = NULL,
        K = NULL
    )

    if (!is.null(PVEthreshold)) {
        optns$PVEthreshold <- PVEthreshold
    }

    if (!is.null(Lmax)) {
        optns$Lmax <- Lmax
    }

    if (!is.null(lambda_L)) {
        optns$lambda_L <- lambda_L
    }

    list(
        family = "bayesFPCA",
        optns = optns,
        oracle_L = oracle_L,
        use_nbasis_as_K = use_nbasis_as_K
    )
}

make_face_spec <- function(pve = 0.99) {
    list(
        family = "face",
        pve = pve
    )
}

make_refund_spec <- function(refund_method = c("fpca.sc", "ccb.fpc"),
                             pve = 0.99,
                             oracle_k = FALSE) {
    refund_method <- match.arg(refund_method)

    list(
        family = "refund",
        refund_method = refund_method,
        pve = pve,
        oracle_k = oracle_k
    )
}

make_local_gam_spec <- function(k = NULL, bs = "cr", method = "REML") {
    list(
        family = "local_gam",
        k = k,
        bs = bs,
        method = method
    )
}

#' Specification for the factor-smooth alternatives fitted by simpleclust.
#'
#' group_k = NULL means use nbasis, which is currently 10 in the pilot.
#' The legacy HGAM-GS method deliberately remains in fit.R, unchanged.
make_mgcv_spec <- function(model = c("fs", "by_shared", "by_separate"),
                           group_k = NULL, group_bs = NULL,
                           global_smooth = TRUE, group_intercept = NULL,
                           fs_id = FALSE, bam = TRUE, discrete = TRUE) {
    list(
        family = "mgcv",
        model = match.arg(model),
        group_k = group_k,
        group_bs = group_bs,
        global_smooth = global_smooth,
        group_intercept = group_intercept,
        fs_id = fs_id,
        bam = bam,
        discrete = discrete
    )
}


#' Alternative factor-specific smooth specifications.
#'
#' The ID variant is primarily an equivalence check; it is excluded by
#' default from the full pilot setup to avoid duplicating an fs fit.
mgcv_review_methods <- function(include_fs_id = FALSE) {
    methods <- c(
        "HGAM-S-BY-CR-K5",
        "HGAM-I-BY-CR-K5",
        "HGAM-S-FS-TP-K5",
        "HGAM-GS-DISC",
        "HGAM-GS-FS-TP-K5",
        "HGAM-GS-FS-CR-K5",
        "HGAM-GS-BY-CR-K5-NOINT",
        "HGAM-GI-BY-CR-K5-NOINT",
        "HGAM-GS-BY-CR-K5",
        "HGAM-GI-BY-CR-K5"
    )
    if (include_fs_id) {
        methods <- append(methods, "HGAM-S-FS-TP-K5-ID", after = 3L)
    }
    methods
}


#' Three k = 10 extensions of the global-smooth HGAM comparisons.
#'
#' Compare against HGAM-GS-DISC (TP fs, k = 10) and the k = 5 variants
#' using the same bam(discrete = TRUE) fitting option.
mgcv_k10_methods <- function() {
    c(
        "HGAM-GS-FS-CR-K10",
        "HGAM-GS-BY-CR-K10",
        "HGAM-GI-BY-CR-K10"
    )
}



#' Non-discrete counterparts needed to finish the controlled HGAM pilot.
#'
#' Existing results provide all eight discrete=TRUE cells, and HGAM-GS
#' supplies the non-discrete thin-plate fs fit with group k=10.  The seven
#' methods below supply exactly the other non-discrete combinations.
mgcv_nondiscrete_methods <- function() {
    c(
        "HGAM-GS-FS-TP-K5-NODISC",
        "HGAM-GS-FS-CR-K5-NODISC",
        "HGAM-GS-FS-CR-K10-NODISC",
        "HGAM-GS-BY-CR-K5-NODISC",
        "HGAM-GS-BY-CR-K10-NODISC",
        "HGAM-GI-BY-CR-K5-NODISC",
        "HGAM-GI-BY-CR-K10-NODISC"
    )
}


method_specs <- function() {
    list(
        ## Canonical methods used in the full simulations
        "PACE" = make_pace_spec(
            method_select_k = "FVE",
            fve_threshold = 0.99,
            bandwidth = "GCV"
        ),

        "FACE" = make_face_spec(
            pve = 0.99
        ),

        "bayesFPCA" = make_bayesFPCA_spec(
            method_choose_L = "fixed",
            oracle_L = TRUE
        ),

        "Local-GAM" = make_local_gam_spec(),

        ## Four smooth-only formulations (no global smooth or
        ## additional group intercept). TP is the default fs underlying basis.
        ## Group-specific k = 5, with global k from nbasis if included.
        "HGAM-S-BY-CR-K5" = make_mgcv_spec(
            model = "by_shared", group_k = 5, group_bs = "cr",
            global_smooth = FALSE, group_intercept = "none"
        ),
        "HGAM-I-BY-CR-K5" = make_mgcv_spec(
            model = "by_separate", group_k = 5, group_bs = "cr",
            global_smooth = FALSE, group_intercept = "none"
        ),
        "HGAM-S-FS-TP-K5" = make_mgcv_spec(
            model = "fs", group_k = 5, group_bs = "tp",
            global_smooth = FALSE, group_intercept = "none"
        ),
        "HGAM-S-FS-TP-K5-ID" = make_mgcv_spec(
            model = "fs", group_k = 5, group_bs = "tp",
            global_smooth = FALSE, group_intercept = "none", fs_id = TRUE
        ),

        ## Global-smooth alternatives, including shared or individual
        ## factor-by penalties. NOINT includes the factor-by term plus
        ## a global smooth, without an additional group intercept. The other
        ## BY variants add a random intercept for each group, since factor-by
        ## smooths are centred by mgcv.
        "HGAM-GS-DISC" = make_mgcv_spec(
            model = "fs", group_bs = "tp", group_k = NULL,
            global_smooth = TRUE, group_intercept = "none"
        ),
        "HGAM-GS-FS-TP-K5" = make_mgcv_spec(
            model = "fs", group_k = 5, group_bs = "tp",
            global_smooth = TRUE, group_intercept = "none"
        ),
        "HGAM-GS-FS-CR-K5" = make_mgcv_spec(
            model = "fs", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "none"
        ),
        "HGAM-GS-BY-CR-K5-NOINT" = make_mgcv_spec(
            model = "by_shared", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "none"
        ),
        "HGAM-GI-BY-CR-K5-NOINT" = make_mgcv_spec(
            model = "by_separate", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "none"
        ),
        "HGAM-GS-BY-CR-K5" = make_mgcv_spec(
            model = "by_shared", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random"
        ),
        "HGAM-GI-BY-CR-K5" = make_mgcv_spec(
            model = "by_separate", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random"
        ),

        ## Basis-dimension sensitivity comparison: same global smooth and
        ## penalties as the k = 5 variants, but k = 10 per group. All use
        ## bam(discrete = TRUE), so k is the only change from the matching
        ## k = 5 specifications.
        "HGAM-GS-FS-CR-K10" = make_mgcv_spec(
            model = "fs", group_k = 10, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "none"
        ),
        "HGAM-GS-BY-CR-K10" = make_mgcv_spec(
            model = "by_shared", group_k = 10, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random"
        ),
        "HGAM-GI-BY-CR-K10" = make_mgcv_spec(
            model = "by_separate", group_k = 10, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random"
        ),

        ## Controlled HGAM family comparison, discrete=FALSE.  The same
        ## formula choices already have discrete=TRUE results from the
        ## initial and k=10 pilots.  HGAM-GS is the corresponding TP k=10
        ## non-discrete fit and must NOT be duplicated here.
        "HGAM-GS-FS-TP-K5-NODISC" = make_mgcv_spec(
            model = "fs", group_k = 5, group_bs = "tp",
            global_smooth = TRUE, group_intercept = "none",
            discrete = FALSE
        ),
        "HGAM-GS-FS-CR-K5-NODISC" = make_mgcv_spec(
            model = "fs", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "none",
            discrete = FALSE
        ),
        "HGAM-GS-FS-CR-K10-NODISC" = make_mgcv_spec(
            model = "fs", group_k = 10, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "none",
            discrete = FALSE
        ),
        "HGAM-GS-BY-CR-K5-NODISC" = make_mgcv_spec(
            model = "by_shared", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random",
            discrete = FALSE
        ),
        "HGAM-GS-BY-CR-K10-NODISC" = make_mgcv_spec(
            model = "by_shared", group_k = 10, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random",
            discrete = FALSE
        ),
        "HGAM-GI-BY-CR-K5-NODISC" = make_mgcv_spec(
            model = "by_separate", group_k = 5, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random",
            discrete = FALSE
        ),
        "HGAM-GI-BY-CR-K10-NODISC" = make_mgcv_spec(
            model = "by_separate", group_k = 10, group_bs = "cr",
            global_smooth = TRUE, group_intercept = "random",
            discrete = FALSE
        ),

        ## Existing aliases, so old simulation scripts still work
        "PACE-BIC" = make_pace_spec("BIC", bandwidth = "GCV"),
        "PACE-AIC" = make_pace_spec("AIC", bandwidth = "GCV"),
        "PACE-95" = make_pace_spec("FVE", fve_threshold = 0.95, bandwidth = "GCV"),
        "PACE-99" = make_pace_spec("FVE", fve_threshold = 0.99, bandwidth = "GCV"),
        "PACE-Oracle" = make_pace_spec("Oracle", bandwidth = "GCV"),

        ## New pilot variants
        "PACE-BIC-GCV" = make_pace_spec("BIC", bandwidth = "GCV"),
        "PACE-AIC-GCV" = make_pace_spec("AIC", bandwidth = "GCV"),
        "PACE-FVE95-GCV" = make_pace_spec("FVE", fve_threshold = 0.95, bandwidth = "GCV"),
        "PACE-FVE99-GCV" = make_pace_spec("FVE", fve_threshold = 0.99, bandwidth = "GCV"),

        "PACE-BIC-default" = make_pace_spec("BIC", bandwidth = "default"),
        "PACE-AIC-default" = make_pace_spec("AIC", bandwidth = "default"),
        "PACE-FVE95-default" = make_pace_spec("FVE", fve_threshold = 0.95, bandwidth = "default"),
        "PACE-FVE99-default" = make_pace_spec("FVE", fve_threshold = 0.99, bandwidth = "default"),

        "PACE-Oracle-GCV" = make_pace_spec("Oracle", bandwidth = "GCV"),
        "PACE-Oracle-default" = make_pace_spec("Oracle", bandwidth = "default"),
        
        ## Existing aliases, but fixed
        "bayesFPCA-95" = make_bayesFPCA_spec(
            method_choose_L = "PVE",
            PVEthreshold = 95,
            Lmax = 15
        ),

        "bayesFPCA-99" = make_bayesFPCA_spec(
            method_choose_L = "PVE",
            PVEthreshold = 99,
            Lmax = 15
        ),

        "bayesFPCA-Oracle" = make_bayesFPCA_spec(
            method_choose_L = "fixed",
            oracle_L = TRUE
        ),

        ## Clearer pilot names
        "bayesFPCA-PVE95-L15" = make_bayesFPCA_spec(
            method_choose_L = "PVE",
            PVEthreshold = 95,
            Lmax = 15
        ),

        "bayesFPCA-PVE99-L15" = make_bayesFPCA_spec(
            method_choose_L = "PVE",
            PVEthreshold = 99,
            Lmax = 15
        ),

        "bayesFPCA-model-choice-L15" = make_bayesFPCA_spec(
            method_choose_L = "model_choice",
            Lmax = 15,
            lambda_L = 2
        ),
        
        "FACE-99" = make_face_spec(pve = 0.99),
        "FACE-95" = make_face_spec(pve = 0.95),

        "Di-Oracle" = make_refund_spec(
            refund_method = "fpca.sc",
            oracle_k = TRUE
        ),
        "Di-95" = make_refund_spec(
            refund_method = "fpca.sc",
            pve = 0.95
        ),
        "Di-99" = make_refund_spec(
            refund_method = "fpca.sc",
            pve = 0.99
        ),
        "Goldsmith-95" = make_refund_spec(
            refund_method = "ccb.fpc",
            pve = 0.95
        ),
        "Goldsmith-99" = make_refund_spec(
            refund_method = "ccb.fpc",
            pve = 0.99
        )
    )
}


get_method_spec <- function(method) {
    specs <- method_specs()

    if (method %in% names(specs)) {
        specs[[method]]
    } else {
        NULL
    }
}


final_methods <- function(case) {
    general_methods <- c(
        "AdaStruMM",
        "Local-GAM",
        "HGAM-GS-FS-CR-K10",
        "PACE",
        "FACE"
    )

    switch(
        case,

        "2re" = c(
            general_methods,
            "bayesFPCA",
            "Oracle-GP"
        ),

        "3re" = c(
            general_methods,
            "bayesFPCA",
            "Oracle-GP"
        ),

        "sitar" = c(
            general_methods,
            "SITAR",
            "Oracle-SITAR"
        ),

        stop("No final method list defined for case ", case)
    )
}

method_labels <- function() {
    c(
        "AdaStruMM" = "AdaStruMM",
        "Local-GAM" = "Local-GAM",
        "HGAM-GS" = "HGAM-GS",
        "HGAM-S-BY-CR-K5" = "HGAM-S-BY-CR-K5",
        "HGAM-I-BY-CR-K5" = "HGAM-I-BY-CR-K5",
        "HGAM-S-FS-TP-K5" = "HGAM-S-FS-TP-K5",
        "HGAM-S-FS-TP-K5-ID" = "HGAM-S-FS-TP-K5-ID",
        "HGAM-GS-DISC" = "HGAM-GS-DISC",
        "HGAM-GS-FS-TP-K5" = "HGAM-GS-FS-TP-K5",
        "HGAM-GS-FS-CR-K5" = "HGAM-GS-FS-CR-K5",
        "HGAM-GS-BY-CR-K5-NOINT" = "HGAM-GS-BY-CR-K5-NOINT",
        "HGAM-GI-BY-CR-K5-NOINT" = "HGAM-GI-BY-CR-K5-NOINT",
        "HGAM-GS-BY-CR-K5" = "HGAM-GS-BY-CR-K5",
        "HGAM-GI-BY-CR-K5" = "HGAM-GI-BY-CR-K5",
        "HGAM-GS-FS-CR-K10" = "HGAM",
        "HGAM-GS-FS-TP-K5-NODISC" = "HGAM-GS-FS-TP-K5-NODISC",
        "HGAM-GS-FS-CR-K5-NODISC" = "HGAM-GS-FS-CR-K5-NODISC",
        "HGAM-GS-FS-CR-K10-NODISC" = "HGAM-GS-FS-CR-K10-NODISC",
        "HGAM-GS-BY-CR-K5-NODISC" = "HGAM-GS-BY-CR-K5-NODISC",
        "HGAM-GS-BY-CR-K10-NODISC" = "HGAM-GS-BY-CR-K10-NODISC",
        "HGAM-GI-BY-CR-K5-NODISC" = "HGAM-GI-BY-CR-K5-NODISC",
        "HGAM-GI-BY-CR-K10-NODISC" = "HGAM-GI-BY-CR-K10-NODISC",
        "HGAM-GS-BY-CR-K10" = "HGAM-GS-BY-CR-K10",
        "HGAM-GI-BY-CR-K10" = "HGAM-GI-BY-CR-K10",
        "PACE" = "PACE",
        "FACE" = "FACE",
        "bayesFPCA" = "bayesFPCA (oracle K)",
        "SITAR" = "SITAR",
        "Oracle-GP" = "Individual oracle bound",
        "Oracle-SITAR" = "Individual oracle bound"
    )
}

method_label <- function(method) {
    labels <- method_labels()

    out <- unname(labels[method])
    out[is.na(out)] <- method[is.na(out)]

    out
}

fit_mod_from_spec <- function(data, spec, k = NA, nbasis = 10, seed = NULL,
                              z_fun = NULL, oracle_spec = NULL) {
    switch(
        spec$family,

        "fdapace" = {
            k_fdapace <- if (isTRUE(spec$oracle_k)) k else NA

            simpleclust::fit_mod_fdapace(
                data = data,
                k = k_fdapace,
                optns = spec$optns
            )
        },

        "bayesFPCA" = {
            optns <- spec$optns

            optns$seed <- seed

            if (isTRUE(spec$use_nbasis_as_K)) {
                optns$K <- nbasis
            }

            if (isTRUE(spec$oracle_L)) {
                optns$L <- k
            }

            simpleclust::fit_mod_bayesFPCA(
                data = data,
                optns = optns
            )
        },

        "face" = {
            simpleclust::fit_mod_face(
                             data = data,
                             knots = nbasis - 3,
                             pve = spec$pve
                         )
        },

        "refund" = {
            k_refund <- if (isTRUE(spec$oracle_k)) k else NA
            
            simpleclust::fit_mod_refund(
                             data = data,
                             method = spec$refund_method,
                             k = k_refund,
                             pve = spec$pve,
                             nbasis = nbasis
                         )
        },

        "local_gam" = {
            k_local <- if (is.null(spec$k)) nbasis else spec$k

            simpleclust::fit_mod_local_gam(
                             data = data,
                             k = k_local,
                             bs = spec$bs,
                             method = spec$method
                         )
        },

        "mgcv" = {
            k_group <- if (is.null(spec$group_k)) nbasis else spec$group_k

            simpleclust::fit_mod_mgcv(
                data = data,
                nbasis = nbasis,
                bam = spec$bam,
                discrete = spec$discrete,
                model = spec$model,
                group_k = k_group,
                group_bs = spec$group_bs,
                global_smooth = spec$global_smooth,
                group_intercept = spec$group_intercept,
                fs_id = spec$fs_id
            )
        },

        stop("No fitting method defined for family ", spec$family)
    )
}
