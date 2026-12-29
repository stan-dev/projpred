test_that("as.matrix.projection() works", {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst("prj", names(args_prj))) {
    # GAMM submodel fits: gamm4 fits or the fits on the fixed basis (see
    # divmin_gamm_fixed()):
    is_gamm4 <- inherits(get_prj(tstsetup)$outdmin[[1]], "gamm4") ||
      inherits(get_prj(tstsetup)$outdmin[[1]], "projpred_gamm_fixed")
    if (args_prj[[tstsetup]]$mod_nm == "gam" ||
        (args_prj[[tstsetup]]$mod_nm == "gamm" &&
         (is_gamm4 || inherits(get_prj(tstsetup)$outdmin[[1]], "gam")))) {
      # For GAMs and GAMMs, only the columns of the smooth terms (and of the
      # group-level terms) are checked here: they must be parameters of the
      # reference model fit, with one SD column per s() term.
      # `test_smooth_basis.R` checks their values.
      allow_nonconst <- ndr_ncl_dtls(args_prj[[tstsetup]])$clust_used_gt1
      expect_warning(
        m <- as.matrix(get_prj(tstsetup),
                       allow_nonconst_wdraws_prj = allow_nonconst),
        NA, info = tstsetup
      )
      fit_ref <- get_ref(args_prj[[tstsetup]]$tstsetup_ref)$fit
      if (args_prj[[tstsetup]]$pkg_nm == "brms") {
        par_nms <- brms::variables(fit_ref)
        sm_rgx <- "^(bs|sds|s)_"
        null_sd_nms <- character()
      } else {
        par_nms <- colnames(as.matrix(fit_ref))
        sm_rgx <- "^(s\\(|smooth_sd\\[)"
        # The SD of the null space (the last penalty of an s() term in
        # mgcv::jagam()) has no projected value for the fits of mgcv::gam()
        # (the fits on the fixed basis and the gamm4 fits at one relative
        # covariance factor give the SDs of all blocks):
        sp_nms <- names(fit_ref$jam$sp)
        sp_ends <- cumsum(vapply(fit_ref$jam$smooth, function(sm) {
          length(sm$rank)
        }, integer(1)))
        null_sd_nms <- paste0("smooth_sd[", sp_nms[sp_ends], "]")
        if (inherits(get_prj(tstsetup)$outdmin[[1]], "subfit_smooth") ||
            inherits(get_prj(tstsetup)$outdmin[[1]], "projpred_gamm_fixed") ||
            (is_gamm4 &&
             !is.null(get_prj(tstsetup)$outdmin[[1]]$projpred_vc))) {
          null_sd_nms <- character()
        }
      }
      sm_nms <- grep(sm_rgx, colnames(m), value = TRUE)
      # The reference models of the GAM setups have one smooth term:
      s_trms <- grep("^s\\(", args_prj[[tstsetup]]$predictor_terms,
                     value = TRUE)
      if (length(s_trms)) {
        expect_setequal(sm_nms,
                        setdiff(grep(sm_rgx, par_nms, value = TRUE),
                                null_sd_nms))
      } else {
        expect_length(sm_nms, 0)
      }
      if (is_gamm4) {
        grp_rgx <- if (args_prj[[tstsetup]]$pkg_nm == "brms") {
          "^(sd|cor|r)_"
        } else {
          "^(Sigma|b)\\["
        }
        grp_nms <- grep(grp_rgx, colnames(m), value = TRUE)
        expect_gt(length(grp_nms), 0, label = tstsetup)
        expect_true(all(grp_nms %in% par_nms), info = tstsetup)
        # (lme4 gives a `NaN` correlation if one of its SDs is 0.)
        expect_false(anyNA(m[, grep("^cor_", grp_nms, value = TRUE,
                                    invert = TRUE)]),
                     info = tstsetup)
      }
      next
    }
    if (args_prj[[tstsetup]]$mod_nm == "gamm") {
      # The GLM and GLMM submodels of GAMM reference models stay skipped.
      # TODO (GAMMs): Check these submodels too.
      next
    }
    tstsetup_ref <- args_prj[[tstsetup]]$tstsetup_ref
    mod_crr <- args_prj[[tstsetup]]$mod_nm
    fam_crr <- args_prj[[tstsetup]]$fam_nm
    pkg_crr <- args_prj[[tstsetup]]$pkg_nm
    prj_crr <- args_prj[[tstsetup]]$prj_nm
    prd_trms <- args_prj[[tstsetup]]$predictor_terms
    ndr_ncl <- ndr_ncl_dtls(args_prj[[tstsetup]])

    m <- as.matrix(get_prj(tstsetup),
                   allow_nonconst_wdraws_prj = ndr_ncl$clust_used_gt1)
    if (!has_const_wdr_prj(get_prj(tstsetup))) {
      wdr_crr <- get_prj(tstsetup)[["wdraws_prj"]]
    } else {
      wdr_crr <- NULL
    }
    expect_identical(attr(m, "wdraws_prj"), wdr_crr, info = tstsetup)

    if (fam_crr == "gauss" || prj_crr == "latent") {
      npars_fam <- "sigma"
    } else {
      npars_fam <- character()
    }

    if (fam_crr == "cumul" && prj_crr == "augdat") {
      # Note: Here, we could also derive `icpt_nm` from
      # `get_prj(tstsetup)$refmodel$family$cats`.
      if (pkg_crr == "rstanarm") {
        icpt_nm <- paste(head(levels(get_prj(tstsetup)$refmodel$y), -1),
                         tail(levels(get_prj(tstsetup)$refmodel$y), -1),
                         sep = "|")
      } else if (pkg_crr == "brms") {
        icpt_nm <- paste0("Intercept[",
                          seq_len(nlevels(get_prj(tstsetup)$refmodel$y) - 1L),
                          "]")
      }
    } else {
      icpt_nm <- "Intercept"
      if (pkg_crr == "rstanarm") {
        icpt_nm <- paste0("(", icpt_nm, ")")
      }
    }
    colnms_prjmat_expect <- c(
      icpt_nm,
      grep("\\|", grep("x(co|ca)\\.[[:digit:]]", prd_trms, value = TRUE),
           value = TRUE, invert = TRUE)
    )
    xca_idxs <- as.integer(
      sub("^xca\\.", "", grep("^xca\\.", colnms_prjmat_expect, value = TRUE))
    )
    for (xca_idx in xca_idxs) {
      colnms_prjmat_expect <- grep(paste0("^xca\\.", xca_idx, "$"),
                                   colnms_prjmat_expect,
                                   value = TRUE, invert = TRUE)
      colnms_prjmat_expect <- c(
        colnms_prjmat_expect,
        paste0("xca.", xca_idx, "lvl", seq_len(nlvl_fix[xca_idx])[-1])
      )
    }
    I_logic_trms <- grep("I\\(.*as\\.logical\\(.*\\)\\)", colnms_prjmat_expect,
                         value = TRUE)
    if (length(I_logic_trms)) {
      colnms_prjmat_expect <- c(
        setdiff(colnms_prjmat_expect, I_logic_trms),
        unlist(lapply(I_logic_trms, function(I_logic_trms_i) {
          paste0(I_logic_trms_i, "TRUE")
        }))
      )
    }
    colnms_prjmat_expect <- expand_poly(colnms_prjmat_expect,
                                        info_str = tstsetup)
    if (pkg_crr == "brms") {
      if (fam_crr == "categ") {
        # Note: Here, we could also derive `yunq_norefcat` from
        # `get_prj(tstsetup)$refmodel$family$cats`.
        yunq_norefcat <- tail(levels(get_prj(tstsetup)$refmodel$y), -1)
        colnms_prjmat_expect <- unlist(lapply(
          colnms_prjmat_expect,
          function(colnms_prjmat_expect_i) {
            paste0("mu", yunq_norefcat, "_",
                   colnms_prjmat_expect_i)
          }
        ))
      }
      colnms_prjmat_expect <- paste0("b_", colnms_prjmat_expect)
    }
    if (any(c("(1 | z.1)", "(xco.1 | z.1)") %in% prd_trms)) {
      if (pkg_crr == "brms") {
        mlvl_icpt_str <- "Intercept"
        if (fam_crr == "categ") {
          mlvl_icpt_str <- paste0("mu", yunq_norefcat, "_", mlvl_icpt_str)
        }
        colnms_prjmat_expect <- c(colnms_prjmat_expect,
                                  paste0("sd_z.1__", mlvl_icpt_str))
        if (!getOption("projpred.mlvl_pred_new", FALSE)) {
          if (fam_crr == "categ") {
            mlvl_r_str <- paste0("__mu", yunq_norefcat)
          } else {
            mlvl_r_str <- ""
          }
          colnms_prjmat_expect <- c(
            colnms_prjmat_expect,
            unlist(lapply(mlvl_r_str, function(mlvl_r_str_i) {
              paste0("r_z.1", mlvl_r_str_i,
                     "[lvl", seq_len(nlvl_ran[1]), ",Intercept]")
            }))
          )
        }
      } else if (pkg_crr == "rstanarm") {
        colnms_prjmat_expect <- c(colnms_prjmat_expect,
                                  "Sigma[z.1:(Intercept),(Intercept)]")
        if (!getOption("projpred.mlvl_pred_new", FALSE)) {
          colnms_prjmat_expect <- c(
            colnms_prjmat_expect,
            paste0("b[(Intercept) z.1:lvl", seq_len(nlvl_ran[1]), "]")
          )
        }
      }
    }
    if ("(xco.1 | z.1)" %in% prd_trms) {
      if (pkg_crr == "brms") {
        mlvl_xco_str <- "xco.1"
        if (fam_crr == "categ") {
          mlvl_xco_str <- paste0("mu", yunq_norefcat, "_", mlvl_xco_str)
        }
        colnms_prjmat_expect <- c(colnms_prjmat_expect,
                                  paste0("sd_z.1__", mlvl_xco_str))
        if (!getOption("projpred.mlvl_pred_new", FALSE)) {
          colnms_prjmat_expect <- c(
            colnms_prjmat_expect,
            unlist(lapply(mlvl_r_str, function(mlvl_r_str_i) {
              paste0("r_z.1", mlvl_r_str_i,
                     "[lvl", seq_len(nlvl_ran[1]), ",xco.1]")
            }))
          )
        }
      } else if (pkg_crr == "rstanarm") {
        colnms_prjmat_expect <- c(colnms_prjmat_expect,
                                  "Sigma[z.1:xco.1,xco.1]")
        if (!getOption("projpred.mlvl_pred_new", FALSE)) {
          colnms_prjmat_expect <- c(
            colnms_prjmat_expect,
            paste0("b[xco.1 z.1:lvl", seq_len(nlvl_ran[1]), "]")
          )
        }
      }
      # Correlation:
      if (pkg_crr == "brms") {
        mlvl_icpt_xco_str <- combn(c(mlvl_icpt_str, mlvl_xco_str), m = 2,
                                   FUN = paste, collapse = "__")
        colnms_prjmat_expect <- c(colnms_prjmat_expect,
                                  paste0("cor_z.1__", mlvl_icpt_xco_str))
      } else if (pkg_crr == "rstanarm") {
        colnms_prjmat_expect <- c(colnms_prjmat_expect,
                                  "Sigma[z.1:xco.1,(Intercept)]")
      }
    }
    s_nms <- sub("\\)$", "",
                 sub("^s\\(", "",
                     grep("^s\\(.*\\)$", prd_trms, value = TRUE)))
    if (length(s_nms)) {
      stopifnot(inherits(get_ref(tstsetup_ref)$fit, "stanreg"))
      # Get the number of basis coefficients:
      s_info <- get_ref(tstsetup_ref)$fit$jam$smooth
      s_terms <- sapply(s_info, "[[", "term")
      s_dfs <- setNames(sapply(s_info, "[[", "df"), s_terms)
      ### Alternative:
      # par_nms_orig <- colnames(
      #   as.matrix(get_ref(tstsetup_ref)$fit)
      # )
      # s_dfs <- sapply(s_nms, function(s_nm) {
      #   sum(grepl(paste0("^s\\(", s_nm, "\\)"), par_nms_orig))
      # })
      ###
      # Construct the expected column names for the basis coefficients:
      for (s_nm in s_nms) {
        colnms_prjmat_expect <- c(
          colnms_prjmat_expect,
          paste0("b_s(", s_nm, ").", seq_len(s_dfs[s_nm]))
        )
      }
      # Needed for the names of the `smooth_sd` parameters:
      s_nsds <- setNames(
        lapply(lapply(s_info, "[[", "sp"), names),
        s_terms
      )
      # Construct the expected column names for the SDs of the smoothing
      # terms:
      for (s_nm in s_nms) {
        colnms_prjmat_expect <- c(
          colnms_prjmat_expect,
          paste0("smooth_sd[", s_nsds[[s_nm]], "]")
        )
      }
    }
    colnms_prjmat_expect <- c(colnms_prjmat_expect, npars_fam)

    expect_identical(dim(m), c(ndr_ncl$nprjdraws, length(colnms_prjmat_expect)),
                     info = tstsetup)
    ### expect_setequal() does not have argument `info`:
    # expect_setequal(colnames(m), colnms_prjmat_expect)
    expect_true(setequal(colnames(m), colnms_prjmat_expect),
                info = tstsetup)
    ###
    if (pkg_crr == "rstanarm" &&
        any(c("(1 | z.1)", "(xco.1 | z.1)") %in% prd_trms)) {
      # The `Sigma[...]` columns hold the variances and covariances, in the
      # order of rstanarm (lower triangle of the covariance matrix in
      # column-major order):
      sigma_nms <- grep("^Sigma\\[z\\.1:", colnames(m), value = TRUE)
      if ("(xco.1 | z.1)" %in% prd_trms) {
        sigma_nms_expect <- c("Sigma[z.1:(Intercept),(Intercept)]",
                              "Sigma[z.1:xco.1,(Intercept)]",
                              "Sigma[z.1:xco.1,xco.1]")
      } else {
        sigma_nms_expect <- "Sigma[z.1:(Intercept),(Intercept)]"
      }
      expect_identical(sigma_nms, sigma_nms_expect, info = tstsetup)
      outdmin_crr <- get_prj(tstsetup)$outdmin
      sigma_expect <- do.call(rbind, lapply(outdmin_crr, function(fit_j) {
        if (inherits(fit_j, "clmm")) {
          vc_j <- ordinal::VarCorr(fit_j)$z.1
        } else {
          # (The covariance matrices of the fits at one theta for all draws,
          # see projpred_varcorr().)
          vc_j <- projpred_varcorr(fit_j)$z.1
        }
        sds_j <- attr(vc_j, "stddev")
        if (length(sds_j) == 1) {
          return(c("Sigma[z.1:(Intercept),(Intercept)]" = sds_j[[1]]^2))
        }
        # A zero SD gives a NaN correlation, but a zero covariance:
        cov_j <- if (all(sds_j > 0)) {
          attr(vc_j, "correlation")[2, 1] * sds_j[[1]] * sds_j[[2]]
        } else {
          0
        }
        c("Sigma[z.1:(Intercept),(Intercept)]" = sds_j[[1]]^2,
          "Sigma[z.1:xco.1,(Intercept)]" = cov_j,
          "Sigma[z.1:xco.1,xco.1]" = sds_j[[2]]^2)
      }))
      expect_equal(m[, colnames(sigma_expect), drop = FALSE], sigma_expect,
                   tolerance = 1e-10, info = tstsetup)
    }
    if (run_snaps) {
      withr::with_options(list(width = 145), {
        expect_snapshot({
          print(tstsetup)
          print(rlang::hash(m)) # message(m)
        })
      })
    }
  }
})

test_that("`allow_nonconst_wdraws_prj = FALSE` causes an error", {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst("prj",
                            grep("\\.clust", names(args_prj), value = TRUE))) {
    if (grepl("\\.clust1", tstsetup)) {
      err_expected <- NA
    } else {
      err_expected <- "different .* weights"
    }
    expect_error(as.matrix(get_prj(tstsetup)), err_expected, info = tstsetup)
  }
})

test_that(paste(
  "as_draws_matrix.projection() is a conversion of as.matrix.projection(),",
  "with different weights of the projected draws causing the application of",
  "posterior::weight_draws()"
), {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst("prj", names(args_prj))) {
    if (args_prj[[tstsetup]]$mod_nm == "gamm" &&
        !inherits(get_prj(tstsetup)$outdmin[[1]], c("gamm4", "gam"))) {
      # The GLM and GLMM submodels of GAMM reference models stay skipped.
      # TODO (GAMMs): Check these submodels too.
      next
    }
    m <- as.matrix(get_prj(tstsetup),
                   allow_nonconst_wdraws_prj = ndr_ncl_dtls(
                     args_prj[[tstsetup]]
                   )$clust_used_gt1)
    m_dr <- posterior::as_draws_matrix(get_prj(tstsetup))
    m_dr_repl <- posterior::as_draws_matrix(m)
    if (!has_const_wdr_prj(get_prj(tstsetup))) {
      m_dr_repl <- posterior::weight_draws(m_dr_repl,
                                           weights = attr(m, "wdraws_prj"))
    }
    expect_identical(m_dr, m_dr_repl, info = tstsetup)
  }
})

test_that(paste(
  "as_draws_matrix.projection() passes argument `nm_scheme` to",
  "as.matrix.projection()"
), {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst(
    "prj", grep("rstanarm\\.glm\\.", names(args_prj), value = TRUE)
  )) {
    m <- as.matrix(get_prj(tstsetup), nm_scheme = "brms",
                   allow_nonconst_wdraws_prj = ndr_ncl_dtls(
                     args_prj[[tstsetup]]
                   )$clust_used_gt1)
    m_dr <- posterior::as_draws_matrix(get_prj(tstsetup), nm_scheme = "brms")
    m_dr_repl <- posterior::as_draws_matrix(m)
    if (!has_const_wdr_prj(get_prj(tstsetup))) {
      m_dr_repl <- posterior::weight_draws(m_dr_repl,
                                           weights = attr(m, "wdraws_prj"))
    }
    expect_identical(m_dr, m_dr_repl, info = tstsetup)
  }
})

test_that(paste(
  "as_draws.projection() is a wrapper for as_draws_matrix.projection()"
), {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst(
    "prj", grep("rstanarm\\.glm\\.", names(args_prj), value = TRUE)
  )) {
    m_dr <- posterior::as_draws_matrix(get_prj(tstsetup), nm_scheme = "brms")
    m_dr_unspec <- posterior::as_draws(get_prj(tstsetup), nm_scheme = "brms")
    expect_identical(m_dr, m_dr_unspec, info = tstsetup)
  }
})

if (run_snaps) {
  test_that(paste(
    "as.matrix.projection() works for projections based on varsel() output"
  ), {
    withr::local_options(list(width = 145))
    skip_if_not(run_vs)
    # No snapshots for GAMs and GAMMs. The first test of this file and
    # `test_smooth_basis.R` check the columns of the smooth terms.
    tstsetups <- Filter(function(tstsetup) {
      !args_prj_vs[[tstsetup]]$mod_nm %in% c("gam", "gamm")
    }, names(args_prj_vs))
    for (tstsetup in kept_tst("prj_vs", tstsetups)) {
      nterms_crr <- args_prj_vs[[tstsetup]]$nterms

      prjs_vs_l <- get_prj_vs(tstsetup)
      if (length(nterms_crr) <= 1) {
        prjs_vs_l <- list(prjs_vs_l)
      }
      res_vs <- lapply(prjs_vs_l, function(prjs_vs_i) {
        m <- as.matrix(prjs_vs_i,
                       allow_nonconst_wdraws_prj = ndr_ncl_dtls(
                         args_prj_vs[[tstsetup]]
                       )$clust_used_gt1)
        expect_snapshot({
          print(tstsetup)
          print(prjs_vs_i$predictor_terms)
          print(rlang::hash(m)) # message(m)
        })
        return(invisible(TRUE))
      })
    }
  })

  test_that(paste(
    "as.matrix.projection() works for projections based on cv_varsel() output"
  ), {
    withr::local_options(list(width = 145))
    skip_if_not(run_cvvs)
    # No snapshots for GAMs and GAMMs. The first test of this file and
    # `test_smooth_basis.R` check the columns of the smooth terms.
    tstsetups <- Filter(function(tstsetup) {
      !args_prj_cvvs[[tstsetup]]$mod_nm %in% c("gam", "gamm")
    }, names(args_prj_cvvs))
    for (tstsetup in kept_tst("prj_cvvs", tstsetups)) {
      nterms_crr <- args_prj_cvvs[[tstsetup]]$nterms

      prjs_cvvs_l <- get_prj_cvvs(tstsetup)
      if (length(nterms_crr) <= 1) {
        prjs_cvvs_l <- list(prjs_cvvs_l)
      }
      res_cvvs <- lapply(prjs_cvvs_l, function(prjs_cvvs_i) {
        m <- as.matrix(prjs_cvvs_i,
                       allow_nonconst_wdraws_prj = ndr_ncl_dtls(
                         args_prj_cvvs[[tstsetup]]
                       )$clust_used_gt1)
        expect_snapshot({
          print(tstsetup)
          print(prjs_cvvs_i$predictor_terms)
          print(rlang::hash(m)) # message(m)
        })
        return(invisible(TRUE))
      })
    }
  })
}

test_that("replace_population_names() works for zero and more effects", {
  coefs <- c("(Intercept)" = 0.5, x1 = 1.2, "x2:x3" = -0.3)
  expect_identical(
    replace_population_names(coefs, nm_scheme = "brms"),
    c(b_Intercept = 0.5, b_x1 = 1.2, "b_x2:x3" = -0.3)
  )
  expect_identical(replace_population_names(coefs, nm_scheme = "rstanarm"),
                   coefs)
  # No population-level effects (for example, the `beta` of an ordinal
  # submodel without predictors):
  for (coefs_empty in list(numeric(0), setNames(numeric(0), character(0)))) {
    res <- replace_population_names(coefs_empty, nm_scheme = "brms")
    expect_length(res, 0)
    expect_identical(names(res), character(0))
  }
})
