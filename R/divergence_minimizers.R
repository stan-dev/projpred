# Divergence minimizers ---------------------------------------------------

## Traditional (and latent) projection ------------------------------------

divmin <- function(
    formula,
    projpred_var,
    projpred_ws_aug,
    verbose_divmin,
    throw_warn_sdivmin = getOption("projpred.warn_proj_drawwise", TRUE),
    do_check_conv = getOption("projpred.check_convergence", TRUE),
    projpred_mo_signs = NULL,
    projpred_mo_force = NULL,
    projpred_wdraws = NULL,
    ...
) {
  trms_all <- extract_terms_response(formula)
  has_grp <- length(trms_all$group_terms) > 0
  has_add <- length(trms_all$additive_terms) > 0
  # Negative binomial: the shape of each draw for the fit of the coefficients
  # (see proj_to_submodl()). Each draw gets the family with its shape fixed.
  nb_phi <- list(...)$projpred_nb_phi
  if (!is.null(nb_phi) && (has_grp || has_add)) {
    abort_no_call(paste0(
      "Currently, projpred supports the negative binomial family only for ",
      "submodels without group-level and without additive terms."
    ))
  }
  check_offs_fitter(list(...)[["offset"]], has_grp = has_grp,
                    has_add = has_add)
  projpred_formulas_no_random <- NA
  projpred_random <- NA
  # Define sdivmin(), the divergence minimizer for each draw s = 1, ..., S (and
  # perform other actions, if necessary):
  if (!has_grp && !has_add) {
    sdivmin <- get(getOption("projpred.glm_fitter", "fit_glm_ridge_callback"),
                   mode = "function")
  } else if (has_grp && !has_add) {
    sdivmin <- fit_glmer_callback
    if (getOption("projpred.PQL", FALSE)) {
      # Split up the formula into a fixed and a random part (note: we could also
      # use reformulas::nobars() and reformulas::findbars() here):
      formula_random <- split_formula_random_gamm4(formula)
      projpred_formulas_no_random <- validate_response_formula(
        formula_random$formula
      )
      projpred_random <- formula_random$random
    }
  } else if (!has_grp && has_add) {
    sdivmin <- fit_gam_callback
  } else if (has_grp && has_add) {
    sdivmin <- fit_gamm_callback
    formula_random <- split_formula_random_gamm4(formula)
    projpred_formulas_no_random <- validate_response_formula(
      formula_random$formula
    )
    projpred_random <- formula_random$random
  }
  # (Additive submodels get the monotonic projection on the fixed basis, see
  # below.)
  if (!is.null(projpred_mo_signs) && !has_add &&
      !identical(sdivmin, fit_glm_ridge_callback) &&
      !(identical(sdivmin, fit_glmer_callback) &&
        mo_lmm_supported(list(...)$family))) {
    stop_mo_unsupported(paste0(
      "other submodel fitters than the default one, and ",
      mo_lmm_unsupported_why()
    ), call = NULL)
  }
  formulas <- validate_response_formula(formula)
  if (!is.null(projpred_mo_signs) &&
      NROW(projpred_mo_signs) != length(formulas)) {
    stop("Internal error: the number of rows of `projpred_mo_signs` differs ",
         "from the number of projected draws. Please notify the package ",
         "maintainer.")
  }
  # Gaussian additive submodels without group-level terms: all draws on a
  # fixed basis (see divmin_smooth()), also for the monotonic projection of
  # mo() terms:
  if (has_add && !has_grp) {
    outdmin <- divmin_smooth(formulas, dot_args = list(...),
                             do_check_conv = do_check_conv,
                             wdraws = projpred_wdraws,
                             mo_signs = projpred_mo_signs)
    if (!is.null(outdmin)) {
      return(outdmin)
    }
    if (!is.null(projpred_mo_signs)) {
      # No constrained fit on the fixed basis: the unconstrained projection
      # (see mo_smooth_fallback()):
      projpred_mo_signs <- mo_smooth_fallback(formula)
      projpred_mo_force <- NULL
    }
  }
  # `projpred_mo_force` (logical, one element per draw): fit these draws with
  # the sign constraint also if their unconstrained fit is monotonic (see
  # nb_alternate()):
  mo_force <- rep(FALSE, length(formulas))
  if (!is.null(projpred_mo_force)) {
    if (is.null(projpred_mo_signs) ||
        length(projpred_mo_force) != length(formulas)) {
      stop("Internal error: `projpred_mo_force` needs `projpred_mo_signs` ",
           "and one element per projected draw. Please notify the package ",
           "maintainer.")
    }
    if (any(projpred_mo_force) &&
        !identical(sdivmin, fit_glm_ridge_callback)) {
      stop("Internal error: `projpred_mo_force` needs the default submodel ",
           "fitter and a submodel without group-level and additive terms. ",
           "Please notify the package maintainer.")
    }
    mo_force <- projpred_mo_force
  }
  # The arguments of the draw-wise fits for the monotonic projection of mo()
  # terms (only if needed, because custom fitters from global option
  # `projpred.glm_fitter` might not accept them): the signs of the sign groups
  # in the full model, and `projpred_mo_force`:
  mo_args <- lapply(seq_along(formulas), function(s) {
    if (is.null(projpred_mo_signs)) {
      return(NULL)
    }
    c(list(projpred_mo_signs = stats::setNames(projpred_mo_signs[s, ],
                                               colnames(projpred_mo_signs))),
      if (mo_force[s]) list(projpred_mo_force = TRUE))
  })
  # Gaussian multilevel submodels: one lFormula() for all draws (see
  # lmer_shared_callback()). The options and the lme4 check run here, because
  # the draw-wise calls may run in parallel workers. The setup does not apply
  # the sign constraints of mo() terms (see fit_glmer_callback()):
  if (identical(sdivmin, fit_glmer_callback) && length(formulas) > 1 &&
      is.null(projpred_mo_signs) &&
      !getOption("projpred.PQL", FALSE) &&
      getOption("projpred.gaussian_not_as_generalized", TRUE) &&
      identical(list(...)$family$family, "gaussian") &&
      identical(list(...)$family$link, "identity") &&
      getOption("projpred.lmer_shared", TRUE) && lmer_shared_ok()) {
    sdivmin <- shared_setup_callback(lmer_shared_callback, formulas, sdivmin)
  }
  # Additive submodels without group-level terms: one mgcv setup for all draws
  # (see gam_shared_callback()):
  if (identical(sdivmin, fit_gam_callback) && length(formulas) > 1 &&
      getOption("projpred.gam_shared", TRUE)) {
    sdivmin <- shared_setup_callback(gam_shared_callback, formulas, sdivmin)
  }
  if (is.list(projpred_formulas_no_random)) {
    stopifnot(length(projpred_formulas_no_random) == length(formulas))
  } else {
    projpred_formulas_no_random <- as.list(
      rep(projpred_formulas_no_random, length(formulas))
    )
  }
  # projpred's own GLM fitter throws only R conditions, so its messages and
  # warnings can be collected by condition handlers, which is faster than
  # diverting the message stream. Other fitters keep capt_mssgs_warns():
  if (identical(sdivmin, fit_glm_ridge_callback)) {
    capt_fun <- capt_conds
  } else {
    capt_fun <- capt_mssgs_warns
  }
  # The draw-wise formulas of a non-multilevel non-additive submodel differ only
  # in the response, so fit_glm_ridge_callback() can use one model matrix for
  # all draws (and divmin_multi() can fit them, also for a single draw). For
  # the monotonic projection of mo() terms, divmin_multi() gives the
  # unconstrained fits, and the draws whose fit is not monotonic are fitted
  # again below (for the Gaussian family with the identity link, solved
  # exactly by glm_ridge_gauss_mo()). The messages of each draw come from the
  # fit that is kept.
  # The draws to fit below (all, except after divmin_multi()):
  draws_todo <- seq_along(formulas)
  outdmin_pre <- NULL
  mssgs_warns_capts_pre <- NULL
  if (identical(sdivmin, fit_glm_ridge_callback) && length(formulas) >= 1) {
    shared_x <- shared_model_matrix(formulas, data = list(...)$data,
                                    mo_groups = !is.null(projpred_mo_signs))
    if (!is.null(shared_x)) {
      # The multi-draw fitters do not use the families of the draws, so the
      # negative binomial fits are draw-wise (also with mo() terms):
      outdmin <- NULL
      if (is.null(nb_phi)) {
        outdmin <- divmin_multi(formulas, shared_x = shared_x,
                                dot_args = list(...),
                                throw_warn_sdivmin = throw_warn_sdivmin,
                                do_check_conv = do_check_conv,
                                report = is.null(projpred_mo_signs))
      }
      if (!is.null(outdmin)) {
        if (is.null(projpred_mo_signs)) {
          return(outdmin)
        }
        mssgs_warns_capts_pre <- attr(outdmin, "mssgs_warns_capts") %||%
          rep(list(character()), length(outdmin))
        attr(outdmin, "mssgs_warns_capts") <- NULL
        # Monotonic projection of mo() terms: fit those draws again (below)
        # whose unconstrained solution is not monotonic (or that
        # `projpred_mo_force` names):
        scale_x <- mo_col_scale(shared_x$x, weights = list(...)$weights)
        draws_todo <- which(mo_force | vapply(outdmin, function(sub) {
          mo_binding(sub$beta, shared_x$x, shared_x$mo_groups,
                     scale = scale_x)
        }, logical(1)))
        # Gaussian submodels with the identity link: the binding draws exactly,
        # with one setup for all draws (see glm_ridge_gauss_mo(); these fits
        # have no messages). (`projpred_mo_force` comes only with `nb_phi`,
        # and then divmin_multi() does not run; the check is a safeguard.)
        outdmin_mo <- NULL
        if (length(draws_todo) > 0 && !any(mo_force)) {
          outdmin_mo <- glm_ridge_gauss_mo(
            outdmin, draws = draws_todo, formulas = formulas,
            shared_x = shared_x, dot_args = list(...),
            mo_signs = projpred_mo_signs
          )
        }
        if (!is.null(outdmin_mo)) {
          mssgs_warns_capts_pre[draws_todo] <-
            rep(list(character()), length(draws_todo))
          outdmin <- outdmin_mo
          draws_todo <- integer(0)
        }
        if (length(draws_todo) == 0) {
          # As in divmin_multi():
          warn_prj_drawwise(mssgs_warns_capts_pre,
                            throw_warn = throw_warn_sdivmin)
          if (any(lengths(mssgs_warns_capts_pre) > 0)) {
            check_conv(outdmin, lengths(mssgs_warns_capts_pre),
                       do_check = do_check_conv)
          }
          return(outdmin)
        }
        outdmin_pre <- outdmin
      }
      sdivmin <- glm_ridge_callback_shared(shared_x)
    }
  }

  dot_args <- list(...)
  dot_args$projpred_nb_phi <- NULL
  # The family of draw s (`NULL`: the family in `dot_args`):
  family_draw <- function(s) {
    if (is.null(nb_phi)) NULL else dot_args$family$fixed_dis_family(nb_phi[s])
  }
  # The option of the Laplace fit (see mlvl_laplace()) is read here, because the
  # draw-wise calls may run in parallel workers:
  if (identical(sdivmin, fit_glmer_callback)) {
    dot_args$mlvl_laplace <- getOption("projpred.mlvl_laplace", TRUE)
  }
  # Observations with weight 0 (in the LOO CV with validated search, the
  # left-out observation of a fold): remove them from the data for the
  # multilevel and additive submodel fitters. Some of these fitters (for example
  # lme4::lmer()) do not ignore the response of an observation with weight 0,
  # and others (mgcv::gam()) use its predictor values for the smooth bases. The
  # GLM fitters handle weight 0 exactly, except that the data-dependent bases
  # (for example, the knots of splines::ns()) still use its predictor values.
  # If `weights` and `data` differ in length (not in projpred's own calls),
  # nothing is removed.
  lost_lvls <- NULL
  rm_w0 <- NULL
  if (has_grp || has_add) {
    rm_w0 <- data_without_weight0(dot_args$data, dot_args$weights, formula)
  }
  if (!is.null(rm_w0)) {
    keep <- rm_w0$keep
    lost_lvls <- rm_w0$lost_lvls
    dot_args$data <- rm_w0$data
    dot_args$weights <- dot_args$weights[keep]
    if (!is.null(dot_args[["offset"]])) {
      stopifnot(length(dot_args[["offset"]]) == length(keep))
      dot_args[["offset"]] <- dot_args[["offset"]][keep]
    }
    projpred_var <- projpred_var[keep, , drop = FALSE]
  }
  prll_prj_trigger <- getOption("projpred.parallel_proj_trigger", Inf)
  # Gaussian submodels with random intercepts only: all draws on a fixed basis
  # (see divmin_mlvl_fixed(); also for the monotonic projection of mo()
  # terms):
  if (has_grp && !has_add) {
    outdmin <- divmin_mlvl_fixed(formulas, dot_args = dot_args,
                                 do_check_conv = do_check_conv,
                                 wdraws = projpred_wdraws,
                                 mo_signs = projpred_mo_signs)
    if (!is.null(outdmin)) {
      attr(outdmin, "projpred_lost_lvls") <- lost_lvls
      return(outdmin)
    }
  }
  # Gaussian additive submodels with random intercepts: all draws on a fixed
  # basis (see divmin_gamm_fixed(); also for the monotonic projection of mo()
  # terms):
  if (has_grp && has_add) {
    outdmin <- divmin_gamm_fixed(formulas, dot_args = dot_args,
                                 do_check_conv = do_check_conv,
                                 wdraws = projpred_wdraws,
                                 mo_signs = projpred_mo_signs)
    if (!is.null(outdmin)) {
      attr(outdmin, "projpred_lost_lvls") <- lost_lvls
      return(outdmin)
    }
    if (!is.null(projpred_mo_signs)) {
      # No constrained fit on the fixed basis: the unconstrained projection (see
      # mo_smooth_fallback()):
      projpred_mo_signs <- mo_smooth_fallback(formula)
      mo_args <- vector("list", length(formulas))
    }
  }
  # Other Gaussian multilevel submodels (for example with group-level slopes),
  # with or without smooth terms: one relative covariance factor for all draws,
  # and the fit of lme4::lmer() or gamm4::gamm4() at this factor for each draw
  # (see slopes_fixed_setup()):
  slopes_setup <- NULL
  if (has_grp && is.null(projpred_mo_signs)) {
    slopes_setup <- slopes_fixed_setup(
      formulas, projpred_formulas_no_random = projpred_formulas_no_random,
      projpred_random = projpred_random, dot_args = dot_args,
      has_add = has_add, wdraws = projpred_wdraws,
      do_check_conv = do_check_conv
    )
    if (!is.null(slopes_setup)) {
      sdivmin <- slopes_setup$sdivmin
    }
  }
  # The backend of the parallel case (`NULL` without parallel workers):
  backend <- if (length(draws_todo) >= prll_prj_trigger) {
    par_backend(warn_once = TRUE)
  }
  if (is.null(backend)) {
    # Sequential case.
    if (verbose_divmin) {
      pb <- utils::txtProgressBar(min = 0, max = length(draws_todo), style = 3,
                                  initial = 0, file = stderr())
      on.exit(close(pb))
    }
    outdmin <- lapply(seq_along(draws_todo), function(i) {
      s <- draws_todo[i]
      if (verbose_divmin) {
        on.exit(utils::setTxtProgressBar(pb, i))
      }
      mssgs_warns_capt <- capt_fun(
        soutdmin <- do.call(sdivmin, c(
          list(formula = formulas[[s]],
               projpred_var = projpred_var[, s, drop = FALSE],
               projpred_formula_no_random = projpred_formulas_no_random[[s]],
               projpred_random = projpred_random),
          mo_args[[s]],
          dot_args_family(dot_args, family_draw(s))
        ))
      )
      return(nlist(soutdmin = strip_call_data(soutdmin), mssgs_warns_capt))
    })
  } else {
    # Parallel case. The projection of one draw, in an environment with only
    # the objects that it uses (see fun_with_objs()) and the projpred
    # namespace as parent:
    one_draw <- fun_with_objs(function(formula_s, projpred_var_s,
                                       projpred_formula_no_random_s,
                                       mo_args_s, family_s = NULL) {
      mssgs_warns_capt <- capt_fun(
        soutdmin <- do.call(
          sdivmin,
          c(list(formula = formula_s,
                 projpred_var = projpred_var_s,
                 projpred_formula_no_random = projpred_formula_no_random_s,
                 projpred_random = projpred_random),
            mo_args_s,
            dot_args_family(dot_args, family_s))
        )
      )
      return(nlist(soutdmin = strip_call_data(soutdmin), mssgs_warns_capt))
    }, c("sdivmin", "projpred_random", "dot_args", "capt_fun"))
    args_draws <- lapply(draws_todo, function(s) {
      list(formula_s = formulas[[s]],
           projpred_var_s = projpred_var[, s, drop = FALSE],
           projpred_formula_no_random_s = projpred_formulas_no_random[[s]],
           mo_args_s = mo_args[[s]],
           family_s = family_draw(s))
    })
    outdmin <- par_lapply(args_draws, call_with_args, .fun = one_draw,
                          .backend = backend, .progress = verbose_divmin)
  }
  mssgs_warns_capts <- lapply(outdmin, "[[", "mssgs_warns_capt")
  outdmin <- lapply(outdmin, "[[", "soutdmin")
  mssgs_warns_capts <- lapply(mssgs_warns_capts, filter_mssgs_warns)
  if (!is.null(slopes_setup)) {
    outdmin <- slopes_fixed_attach(outdmin, slopes_setup)
  }
  if (!is.null(outdmin_pre)) {
    # Insert the constrained fits into the fits of divmin_multi():
    outdmin_pre[draws_todo] <- outdmin
    outdmin <- outdmin_pre
    mssgs_warns_capts_pre[draws_todo] <- mssgs_warns_capts
    mssgs_warns_capts <- mssgs_warns_capts_pre
  }
  warn_prj_drawwise(mssgs_warns_capts, throw_warn = throw_warn_sdivmin)
  check_conv(outdmin, lengths(mssgs_warns_capts), do_check = do_check_conv)
  attr(outdmin, "projpred_lost_lvls") <- lost_lvls
  return(outdmin)
}

# `dot_args` with element `family` replaced by `family` (if not `NULL`):
dot_args_family <- function(dot_args, family) {
  if (!is.null(family)) {
    dot_args$family <- family
  }
  dot_args
}

# Stop if the submodel fitter of divmin() or divmin_augdat() cannot take the
# offsets `offset` (see proj_to_submodl()) as an argument that its predictions
# for new data ignore. `has_grp` and `has_add`: whether the submodel has
# group-level and additive terms. stats::glm() adds its offsets again in its
# predictions, MASS::glmmPQL() does not use argument `offset`, and
# gamm4::gamm4() takes offsets only as a formula term. The errors have class
# "projpred_offs_error" (see mo_full_signs()).
check_offs_fitter <- function(offset, has_grp, has_add) {
  if (!isTRUE(any(offset != 0))) {
    return(invisible(NULL))
  }
  stop_offs <- function(...) {
    stop(errorCondition(paste0(...), class = "projpred_offs_error"))
  }
  if (!has_grp && !has_add &&
      !identical(getOption("projpred.glm_fitter", "fit_glm_ridge_callback"),
                 "fit_glm_ridge_callback")) {
    stop_offs("For a reference model with offsets, global option ",
              "`projpred.glm_fitter` must be \"fit_glm_ridge_callback\".")
  }
  if (has_grp && !has_add && getOption("projpred.PQL", FALSE)) {
    stop_offs("For a reference model with offsets, global option ",
              "`projpred.PQL` must be `FALSE`.")
  }
  if (has_grp && has_add) {
    stop_offs("Currently, projpred does not support offsets for submodels ",
              "with group-level and additive terms.")
  }
  return(invisible(NULL))
}

# The name of the data column with the offsets for the fitters that take
# offsets only as a formula term (MASS::polr() and ordinal::clmm(); see
# fit_cumul() and fit_cumul_mlvl()):
offs_aug_nm <- function() {
  return("projpred_internal_offs_aug")
}

# The data for the multilevel and additive submodel fitters of divmin(): `data`
# without the rows with weight 0, and without the levels that only these rows
# have. Returns `NULL` if no row is removed (also if `weights` and `data`
# differ in length), otherwise a list with the logical vector `keep`, the
# output `lost_lvls` of lost_levels() and the reduced `data`.
data_without_weight0 <- function(data, weights, formula) {
  if (!is.data.frame(data) || length(weights) == 0 || !any(weights == 0) ||
      length(weights) != nrow(data)) {
    return(NULL)
  }
  keep <- weights != 0
  lost_lvls <- lost_levels(data, keep = keep, formula = formula)
  return(list(keep = keep, lost_lvls = lost_lvls,
              data = drop_lost_levels(data[keep, , drop = FALSE], lost_lvls)))
}

# Draw-wise divergence minimizer for divmin() that builds the shared setup
# (`make_shared`: lmer_shared_callback() or gam_shared_callback())
# from the arguments of its first call. The setup then uses the data of the
# draw-wise fits, also if divmin() changes the data before these fits. A call
# with other data, or a setup that does not apply, uses `sdivmin_plain`. The
# setup is built once, or once per task in parallel runs.
shared_setup_callback <- function(make_shared, formulas, sdivmin_plain) {
  # Force the arguments: divmin() assigns the result to `sdivmin`, so a
  # promise for `sdivmin_plain` would return this function (infinite
  # recursion):
  force(sdivmin_plain)
  force(make_shared)
  force(formulas)
  sdivmin_shared <- NULL
  data_shared <- NULL
  done <- FALSE
  return(function(formula, ...) {
    if (!done) {
      done <<- TRUE
      dot_args <- list(...)
      sdivmin_shared <<- make_shared(formulas, dot_args = dot_args)
      data_shared <<- dot_args[["data"]]
    }
    # identical() returns fast if both are the same object (the usual case):
    if (is.null(sdivmin_shared) ||
        !identical(list(...)[["data"]], data_shared)) {
      return(sdivmin_plain(formula = formula, ...))
    }
    return(sdivmin_shared(formula = formula, ...))
  })
}

# Additive submodels (mgcv::gam()) of all draws of one projection
# ---------------------------------------------------------------
#
# The draw-wise formulas differ only in the response, so all draws can share the
# setup of mgcv::gam() (model frame, smooth bases and penalties;
# mgcv::gam(fit = FALSE)). gam_shared_callback() fits each draw with
# mgcv::gam(G = ), the public interface for a prepared setup, with the response
# of the draw and the estimation arguments of the call. It sets the elements of
# the fit that contain the response name (`formula`, `terms`, `pterms`, `model`,
# `pred.formula`) and `call` as in a fit by fit_gam_callback(), so the fits are
# equal (all.equal()) to those of fit_gam_callback().

# Draw-wise divergence minimizer for divmin() that uses one mgcv::gam() setup
# for all draws, or `NULL` if this does not apply.
gam_shared_callback <- function(formulas, dot_args) {
  if (!getOption("projpred.gam_shared", TRUE)) {
    return(NULL)
  }
  data <- dot_args$data
  resp_nms <- vapply(formulas, function(fml) {
    if (is.name(fml[[2]])) as.character(fml[[2]]) else NA_character_
  }, character(1))
  if (!is.data.frame(data) || anyNA(resp_nms) ||
      !all(resp_nms %in% names(data)) || anyNA(data[resp_nms])) {
    return(NULL)
  }
  # As in fit_gam_callback():
  gam_dot_args <- dot_args[intersect(names(dot_args),
                                     methods::formalArgs(mgcv::gam))]
  if (any(c("G", "fit") %in% names(gam_dot_args))) {
    return(NULL)
  }
  g_setup <- tryCatch(
    do.call(mgcv::gam, c(list(formula = formulas[[1]]), gam_dot_args,
                         list(fit = FALSE))),
    error = function(e) NULL
  )
  if (is.null(g_setup) || length(g_setup$y) != nrow(data)) {
    return(NULL)
  }
  # With `G`, mgcv::gam() takes the arguments of the estimation from its call,
  # not from `G` (`data` only for `control$keepData`). The setup already
  # contains `sp`; a second `sp` stops with an error.
  est_args <- gam_dot_args[intersect(
    names(gam_dot_args),
    c("method", "optimizer", "control", "scale", "gamma", "in.out", "nei",
      "data")
  )]
  resp_old <- resp_nms[1]
  return(function(formula, ...) {
    resp_new <- as.character(formula[[2]])
    tryCatch({
      g_s <- g_setup
      g_s$y <- data[[resp_new]]
      g_s$mf[[resp_old]] <- data[[resp_new]]
      fit <- do.call(mgcv::gam, c(list(G = g_s), est_args))
      if (resp_new != resp_old) {
        for (el in c("formula", "terms", "pterms", "model", "pred.formula")) {
          if (!is.null(fit[[el]])) {
            fit[[el]] <- rename_sym(fit[[el]], resp_old, resp_new)
          }
        }
      }
      fit$call <- match.call(mgcv::gam, as.call(c(
        list(mgcv::gam), list(formula = formula), gam_dot_args
      )))
      fit
    }, error = function(e) fit_gam_callback(formula = formula, ...))
  })
}

# For the factor smooths (`bs = "fs"`) of the `gam` fit `fit`: `newdata` with
# the levels of the factor that the fit does not know set to the first level of
# the fit (predict.gam() would give `NA`), and for each factor smooth with such
# levels the rows `rows` and the coefficient positions `cols`. In these rows,
# the factor smooth gets the contribution 0 (the prediction for an average
# level, as on the fixed basis of divmin_smooth()).
gam_fs_newdata <- function(fit, newdata) {
  out <- list(newdata = newdata, zero = list())
  if (is.null(newdata)) {
    return(out)
  }
  for (sm in fit$smooth) {
    if (!inherits(sm, "fs.interaction") || is.null(newdata[[sm$fterm]])) {
      next
    }
    lvls <- as.character(newdata[[sm$fterm]])
    rows <- which(!is.na(lvls) & !lvls %in% sm$flev)
    lvls[rows] <- sm$flev[1]
    # The levels of the fit (also without unknown rows: unused levels of
    # `newdata` would give a warning of predict.gam()):
    out$newdata[[sm$fterm]] <- factor(lvls, levels = sm$flev)
    if (length(rows)) {
      out$zero <- c(out$zero, list(list(rows = rows,
                                        cols = sm$first.para:sm$last.para)))
    }
  }
  return(out)
}

# predict.gam() with `type = "lpmatrix"`, with the contribution 0 of a factor
# smooth for a level that the fit does not know (see gam_fs_newdata()).
gam_lpmatrix <- function(fit, newdata) {
  fs_nd <- gam_fs_newdata(fit, newdata)
  x_lp <- stats::predict(fit, newdata = fs_nd$newdata, type = "lpmatrix")
  for (z in fs_nd$zero) {
    x_lp[z$rows, z$cols] <- 0
  }
  return(x_lp)
}

# predict.gam() (linear predictor), with the contribution 0 of a factor smooth
# for a level that the fit does not know (see gam_fs_newdata()).
gam_predict <- function(fit, newdata) {
  fs_nd <- gam_fs_newdata(fit, newdata)
  prd <- stats::predict(fit, newdata = fs_nd$newdata)
  if (length(fs_nd$zero)) {
    x_lp <- stats::predict(fit, newdata = fs_nd$newdata, type = "lpmatrix")
    coefs <- stats::coef(fit)
    for (z in fs_nd$zero) {
      prd[z$rows] <- prd[z$rows] -
        drop(x_lp[z$rows, z$cols, drop = FALSE] %*% coefs[z$cols])
    }
  }
  return(prd)
}

# Linear predictors of `gam` fits (without group-level terms) of the same
# submodel for `newdata`, from one linear-predictor matrix (predict.gam() with
# `type = "lpmatrix"`) for all draws, instead of one predict.gam() call per
# draw. Returns `NULL` for other cases.
subprd_gam_direct <- function(fits, newdata) {
  if (is.null(newdata) || length(fits) < 2 ||
      !all(vapply(fits, function(fit) {
        inherits(fit, "gam") && !inherits(fit, "gamm4")
      }, logical(1)))) {
    return(NULL)
  }
  if (!gam_same_submodel(fits)) {
    return(NULL)
  }
  x_lp <- gam_lpmatrix(fits[[1]], newdata)
  prd <- x_lp %*% do.call(cbind, lapply(fits, stats::coef))
  dimnames(prd) <- list(rownames(x_lp), NULL)
  return(prd)
}

# Whether the `gam` fits `fits` have the same parametric terms, smooths and
# coefficient names and no offset, so that one linear-predictor matrix
# (predict.gam() with `type = "lpmatrix"`) serves all of them.
gam_same_submodel <- function(fits) {
  fit_1 <- fits[[1]]
  terms_noenv <- function(trms) {
    trms <- delete.response(trms)
    attr(trms, ".Environment") <- NULL
    trms
  }
  trms_1 <- terms_noenv(fit_1$pterms)
  smooth_1 <- fit_1$smooth
  if (!all(vapply(fits, function(fit) {
    identical(terms_noenv(fit$pterms), trms_1) &&
      identical(fit$smooth, smooth_1) &&
      identical(names(stats::coef(fit)), names(stats::coef(fit_1)))
  }, logical(1)))) {
    return(FALSE)
  }
  return(!length(attr(fit_1$terms, "offset")) &&
           !length(attr(fit_1$pterms, "offset")))
}

# Linear predictors of `gamm4` fits of the same submodel for `newdata`, as from
# predict.gamm4() for each fit. The population-level part comes from one
# linear-predictor matrix of the `gam` components for all draws (as in
# subprd_gam_direct()). The group-level part comes from one random-effects
# design for all draws (see gamm4_re_prep()); the draws for new group levels
# come in the same order as from predict.gamm4(). Returns `NULL` if the fits
# differ in the population-level terms (see gam_same_submodel()), the factor
# levels of the `gam` components, the group-level formula or the group levels,
# if there is an offset, and for fits without group-level terms.
subprd_gamm4_direct <- function(fits, newdata) {
  if (is.null(newdata) || length(fits) == 0 ||
      !all(vapply(fits, function(fit) {
        inherits(fit, "gamm4") && !is.null(fit$random)
      }, logical(1)))) {
    return(NULL)
  }
  gams <- lapply(fits, "[[", "gam")
  if (!gam_same_submodel(gams)) {
    return(NULL)
  }
  fit_1 <- fits[[1]]
  fml_noenv <- function(fml) {
    attr(fml, ".Environment") <- NULL
    fml
  }
  random_1 <- fml_noenv(fit_1$random)
  xlevels_1 <- fit_1$gam$xlevels
  if (!all(vapply(fits, function(fit) {
    identical(fml_noenv(fit$random), random_1) &&
      identical(fit$gam$xlevels, xlevels_1)
  }, logical(1)))) {
    return(NULL)
  }
  vnms <- gamm4_re_vnms(fit_1)
  ranefs <- lapply(fits, function(fit) {
    lme4::ranef(fit$mer, condVar = FALSE)[vnms]
  })
  dimnames_1 <- lapply(ranefs[[1]], dimnames)
  if (!all(vapply(ranefs, function(ranef_s) {
    identical(lapply(ranef_s, dimnames), dimnames_1)
  }, logical(1)))) {
    return(NULL)
  }
  # The population-level part first, as in predict.gamm4():
  x_lp <- gam_lpmatrix(gams[[1]], newdata)
  prep <- gamm4_re_prep(fit_1, newdata = newdata, ranef_tmp = ranefs[[1]])
  bs <- do.call(cbind, Map(function(fit, ranef_s) {
    gamm4_re_b(fit, prep = prep, ranef_tmp = ranef_s)
  }, fits, ranefs))
  prd <- x_lp %*% do.call(cbind, lapply(gams, stats::coef)) +
    as(Matrix::crossprod(prep$Zt, bs), "matrix")
  # As cbind() of the outputs of predict.gamm4():
  dimnames(prd) <- NULL
  return(prd)
}

# Gaussian multilevel submodels (lme4::lmer()) of all draws of one projection
# --------------------------------------------------------------------------
#
# lme4::lmer() is lme4::lFormula() (model frame, fixed-effects model matrix,
# random-effects structure), followed by mkLmerDevfun(), optimizeLmer(),
# checkConv() and mkMerMod(). The draw-wise formulas of one submodel differ only
# in the response, so all draws can share one lFormula() result.
# lmer_shared_fit() repeats the other steps of lmer() for one draw: it
# transcribes these steps of lmer() in lme4 2.0-1 to 2.1-0 (R package lme4,
# GPL (>= 2); see the file LICENSE). lme4's C++ objects change some vectors of
# the lFormula() result in place, so each draw gets fresh copies of them. The
# fits are equal (all.equal()) to those of lmer(), and so are the attributes of
# their model frames without their environments (lmer_frame_attrs()); the
# shared fits keep the formula environment of the first draw. lmer_shared_ok()
# checks this once per R session on a small fixed problem, and the test suite
# checks it on CRAN. If the check fails (for example after a change in lme4),
# divmin() fits each draw with lmer().

# Replaces the name `old` by `new` in all language objects of `x`, including
# its attributes and names (used for the response of a shared model frame).
# In attributes, it also replaces character elements equal to `old` (for
# example, attribute "varnames.fixed" of the terms of an lme4 model frame,
# which model.frame(<merMod>, fixed.only = TRUE) uses for predictions). This
# requires that no other character attribute value (for example a term label or
# a class name in "dataClasses") equals `old`, which holds for the response
# names of the draws (".<response>.<draw>").
rename_sym <- function(x, old, new) {
  if (is.name(x)) {
    if (identical(x, as.name(old))) {
      return(as.name(new))
    }
    return(x)
  }
  if (is.call(x) || is.pairlist(x) || (is.list(x) && !is.data.frame(x))) {
    at <- attributes(x)
    for (i in seq_along(x)) {
      if (!is.null(x[[i]])) {
        x[[i]] <- rename_sym(x[[i]], old, new)
      }
    }
    attributes(x) <- at
  }
  at <- attributes(x)
  if (!is.null(at)) {
    for (nm in setdiff(names(at), c("names", "dim", "dimnames", "row.names",
                                    "class"))) {
      at_nm <- rename_sym(at[[nm]], old, new)
      if (is.character(at_nm)) {
        at_nm[at_nm %in% old] <- new
      }
      attr(x, nm) <- at_nm
    }
    if (!is.null(at$names)) {
      names(x)[names(x) %in% old] <- new
    }
    if (!is.null(at$dimnames)) {
      attr(x, "dimnames") <- lapply(at$dimnames, function(dnms) {
        if (!is.null(dnms)) {
          dnms[dnms %in% old] <- new
        }
        dnms
      })
    }
  }
  return(x)
}

# Fits the lmer() submodel `formula` (response: a column of `data`) from the
# shared lFormula() result `lmod0` (of the same submodel for another draw).
# `lmer_args` are the arguments of the lmer() call that this fit replaces, and
# `start` is the start value of theta (`NULL`: lme4's default).
lmer_shared_fit <- function(lmod0, formula, data, control, lmer_args,
                            start = NULL) {
  resp_old <- as.character(lmod0$formula[[2]])
  resp_new <- as.character(formula[[2]])
  lmod <- lmod0
  # Fresh copies of the vectors that lme4's C++ objects change in place:
  lmod$reTrms$Lambdat@x <- lmod0$reTrms$Lambdat@x + 0
  lmod$reTrms$theta <- lmod0$reTrms$theta + 0
  lmod$reTrms$Zt@x <- lmod0$reTrms$Zt@x + 0
  lmod$X <- lmod0$X + 0
  fr <- lmod$fr
  fr[[resp_old]] <- data[[resp_new]]
  if (resp_new != resp_old) {
    fr <- rename_sym(fr, resp_old, resp_new)
  }
  lmod$fr <- fr
  # The following steps are those of lme4::lmer():
  mcout <- match.call(lme4::lmer, as.call(c(list(lme4::lmer), lmer_args)))
  mcout$formula <- formula
  lmod$formula <- NULL
  devfun <- do.call(lme4::mkLmerDevfun,
                    c(lmod, list(start = start, verbose = 0L,
                                 control = control)))
  rho <- environment(devfun)
  nobs <- nrow(lmod$fr)
  npar <- length(rho$lower)
  calc.derivs <- control$calc.derivs %||%
    (nobs < control$checkConv$check.conv.nobsmax &&
       npar < control$checkConv$check.conv.nparmax)
  opt <- lme4::optimizeLmer(
    devfun, optimizer = control$optimizer,
    restart_edge = control$restart_edge, boundary.tol = control$boundary.tol,
    control = control$optCtrl, verbose = 0L, start = start,
    calc.derivs = calc.derivs,
    force.calc.derivs = control$calc.derivs %||% FALSE,
    use.last.params = control$use.last.params
  )
  # Same name as in lmer(), so that its warnings are the same:
  checkConv <- "lme4" %:::% "checkConv"
  cc <- checkConv(attr(opt, "derivs"), opt$par, ctrl = control$checkConv,
                  lbound = rho$lower, ubound = rho$upper, nobs = nobs,
                  ndim = npar)
  return(lme4::mkMerMod(rho, opt, lmod$reTrms, fr = lmod$fr, mc = mcout,
                        lme4conv = cc))
}

# Draw-wise divergence minimizer for divmin() that uses lmer_shared_fit() with
# the lFormula() result of the first draw, or `NULL` if this does not apply.
lmer_shared_callback <- function(formulas, dot_args) {
  if (!getOption("projpred.lmer_shared", TRUE) || !lmer_shared_ok()) {
    return(NULL)
  }
  data <- dot_args$data
  resp_nms <- vapply(formulas, function(fml) {
    if (is.name(fml[[2]])) as.character(fml[[2]]) else NA_character_
  }, character(1))
  if (!is.data.frame(data) || anyNA(resp_nms) ||
      !all(resp_nms %in% names(data)) || anyNA(data[resp_nms])) {
    return(NULL)
  }
  control <- dot_args$control %||% control_callback(dot_args$family)
  lmer_dot_args <- dot_args[intersect(names(dot_args),
                                      methods::formalArgs(lme4::lmer))]
  lmer_dot_args$control <- NULL
  lmod0 <- tryCatch(
    do.call(lme4::lFormula, c(list(formula = formulas[[1]], control = control),
                              lmer_dot_args)),
    error = function(e) NULL
  )
  if (is.null(lmod0) || nrow(lmod0$fr) != nrow(data)) {
    return(NULL)
  }
  force(lmod0)
  return(function(formula, ...) {
    lmer_args <- c(list(formula = formula, control = control), lmer_dot_args)
    tryCatch(
      lmer_shared_fit(lmod0, formula = formula, data = data, control = control,
                      lmer_args = lmer_args),
      error = function(e) fit_glmer_callback(formula = formula, ...)
    )
  })
}

# Whether lmer_shared_fit() gives the fits of lme4::lmer() with the installed
# lme4 (checked once per R session on a small fixed problem, without random
# numbers).
lmer_shared_state <- new.env(parent = emptyenv())
lmer_shared_ok <- function() {
  if (is.null(lmer_shared_state$ok)) {
    lmer_shared_state$ok <-
      isTRUE(tryCatch(lmer_shared_check(), error = function(e) FALSE))
  }
  return(lmer_shared_state$ok)
}
lmer_shared_check <- function() {
  n <- 60L
  idx <- seq_len(n)
  dat <- data.frame(x1 = sin(idx), x2 = cos(1.7 * idx),
                    g = factor(paste0("g", idx %% 6L)),
                    h = factor(paste0("h", idx %% 4L)))
  u <- c(0.8, -0.5, 0.3, -0.9, 0.6, -0.2)
  for (s in 1:3) {
    dat[[paste0(".y.", s)]] <- dat$x1 + 0.5 * dat$x2 +
      u[as.integer(dat$g)] * (1 + 0.3 * s) + 0.4 * sin(s * idx) +
      0.2 * dat$x1 * u[as.integer(dat$g)]
  }
  wts <- 1 + 0.5 * cos(idx)
  control <- lme4::lmerControl()
  fmls <- lapply(1:3, function(s) {
    as.formula(paste0(".y.", s, " ~ x1 + x2 + (1 + x1 | g) + (1 | h)"))
  })
  lmod0 <- lme4::lFormula(fmls[[1]], data = dat, weights = wts,
                          control = control)
  same <- logical(3)
  for (s in 1:3) {
    lmer_args <- list(formula = fmls[[s]], control = control, data = dat,
                      weights = wts)
    suppressMessages(suppressWarnings({
      fit_ref <- do.call(lme4::lmer, lmer_args)
      fit_shared <- lmer_shared_fit(lmod0, formula = fmls[[s]], data = dat,
                                    control = control, lmer_args = lmer_args)
    }))
    same[s] <- isTRUE(all.equal(fit_ref, fit_shared, tolerance = 0)) &&
      identical(lme4::getME(fit_ref, "theta"),
                lme4::getME(fit_shared, "theta")) &&
      identical(lmer_frame_attrs(fit_ref), lmer_frame_attrs(fit_shared))
  }
  return(all(same))
}

# The attributes "terms" and "formula" of the model frame of a merMod fit,
# without their environments. all.equal() does not compare the attributes of
# these terms (for example "varnames.fixed", which predictions for new data
# use).
lmer_frame_attrs <- function(fit) {
  out <- list(terms = attr(fit@frame, "terms"),
              formula = attr(fit@frame, "formula"))
  lapply(out, function(x) {
    attr(x, ".Environment") <- NULL
    x
  })
}

# `fit` (a submodel fit) without the data frame in element `data` of its call.
# The fitters get the data as a value (through do.call()), so the call of a fit
# holds a copy of the data frame, with the response columns of all draws. In
# memory, the fits share this copy, but each serialized fit (from a parallel
# worker, or in a saved projection) holds its own. Predictions for new data do
# not use the call. The new element is a symbol that does not exist, so code
# that evaluates the call (update(), lme4::getData()) stops instead of finding
# other data. Fits that keep the data in another element (stats::glm(),
# mclogit::mblogit()) keep it. For a MASS::glmmPQL() fit, the formula of
# `varStruct` gets the environment of the fixed-effects formula.
strip_call_data <- function(fit) {
  if (isS4(fit)) {
    if (methods::.hasSlot(fit, "call") && is.call(fit@call) &&
        is.data.frame(fit@call[["data"]])) {
      fit@call[["data"]] <- quote(.projpred_data_removed)
    }
    return(fit)
  }
  if (!is.list(fit) || is.data.frame(fit)) {
    return(fit)
  }
  cl <- fit[["call"]]
  if (is.call(cl) && is.data.frame(cl[["data"]])) {
    cl[["data"]] <- quote(.projpred_data_removed)
    fit[["call"]] <- cl
  }
  # MASS::glmmPQL() keeps its frame (`data`, `Call`, the start fit `fit0`,
  # `mf`) as the environment of the formula of `varStruct`.
  if (inherits(fit, "glmmPQL")) {
    fml <- attr(fit$modelStruct$varStruct, "formula")
    env <- if (inherits(fit$call$fixed, "formula")) {
      environment(fit$call$fixed)
    }
    if (inherits(fml, "formula") && is.environment(env)) {
      attr(fml, ".Environment") <- env
      attr(fit$modelStruct$varStruct, "formula") <- fml
    }
  }
  return(fit)
}

# Removes the lines of the captured messages and warnings of a submodel fit
# (see capt_mssgs_warns()) that do not indicate a problem of the projection.
filter_mssgs_warns <- function(mssgs_warns_capt) {
  mssgs_warns_capt <- rm_warn_headers(mssgs_warns_capt)
  # lme4 (>= 2.1-1) warns about non-integer Poisson responses, but the
  # projection always has such responses:
  mssgs_warns_capt <- grep("non-integer response values in a poisson model$",
                           mssgs_warns_capt, value = TRUE, invert = TRUE)
  # For the same reason, stats::dpois() warns about each non-integer Poisson
  # response (for example, in the stats::glm() start fit of MASS::glmmPQL()):
  mssgs_warns_capt <- grep("^Warning in dpois\\(.*\\) : non-integer x = ",
                           mssgs_warns_capt, value = TRUE, invert = TRUE)
  return(mssgs_warns_capt)
}

# Finds the levels of factor-like predictors that occur only in the removed rows
# (`!keep`). The predictors are those of the population-level part of `formula`
# and of the left-hand sides of its group-level terms. Factor-like means a
# factor, character or logical variable, or a numeric variable that `formula`
# uses only inside factor(), as.factor(), ordered() or as.ordered() (not, for
# example, also as a group-level slope). Grouping factors are left out, because
# repair_re() treats a lost group as a new group.
# For each variable, returns the lost levels and the reference level (the first
# level that remains). For a variable in mo() calls, lost_levels_mo() gives
# the lost levels, each with a neighboring level as its reference level. For a
# factor, this also applies where the factor occurs outside mo(). A numeric
# variable that also occurs outside mo() gets no lost levels. Returns `NULL`
# if no level is lost.
#
# recode_lost_levels() sets a lost level to the reference level before the
# prediction. The GLM fitter of divmin() keeps the rows with weight 0 and does
# not use these functions. With treatment contrasts, it predicts a lost level
# as follows:
# * A level other than the reference level: its dummy column is 0 in all rows
#   with positive weight, so glm_ridge() sets its coefficient to 0. The
#   prediction is the one for the reference level, as above.
# * The reference level: the prediction is the mean of the predictions for the
#   other levels, with weights p (1 - p), where p is the weighted share of a
#   level. For two other levels, this is their midpoint.
# With other contrasts (for example, sum contrasts), the prediction for a lost
# level comes from the ridge solution of glm_ridge().
# For a mo() term, the GLM fitter predicts a lost top or lowest level as its
# neighboring level, as recode_lost_levels() does. For a lost middle level,
# two indicator columns are equal, and the prediction is near the midpoint of
# the predictions for the two neighboring levels.
# The fits on the fixed basis of divmin_smooth() also keep the rows with
# weight 0, but recode their lost levels with these functions (see there).
lost_levels <- function(data, keep, formula) {
  fml_fixed <- reformulas::nobars(formula)
  bars <- reformulas::findbars(formula)
  grp_nms <- unlist(lapply(bars, function(bar) all.vars(bar[[3]])))
  # The factors of the factor smooths (`bs = "fs"`) are left out, too: a level
  # that the fit does not know gets the contribution 0 of the factor smooth
  # (see gam_fs_newdata()):
  add_trms <- extract_terms_response(formula)$additive_terms
  grp_nms <- c(grp_nms,
               unquote_names(unlist(lapply(add_trms, smooth_fs_factor))))
  # The population-level part and the left-hand sides of the group-level terms
  # (lme4::mkNewReTrms() stops for a level that the fit does not know):
  rhs_all <- as.call(c(
    list(as.name("+"), fml_fixed[[length(fml_fixed)]]),
    lapply(bars, function(bar) bar[[2]])
  ))
  # Variables inside factor() and similar calls, and variables elsewhere:
  fac_fns <- c("factor", "as.factor", "ordered", "as.ordered")
  find_vars <- function(e) {
    if (is.call(e)) {
      fn <- sub("^.*::", "", paste(deparse(e[[1]]), collapse = ""))
      if (fn %in% fac_fns) {
        return(list(inside = all.vars(e), outside = character()))
      }
      if (is_mo_call(e)) {
        # lost_levels_mo() handles the variables of mo() calls, so `vars_rhs`
        # holds only their occurrences outside mo():
        return(list(inside = character(), outside = character()))
      }
      res <- lapply(as.list(e)[-1], find_vars)
      return(list(inside = unlist(lapply(res, "[[", "inside")),
                  outside = unlist(lapply(res, "[[", "outside"))))
    }
    if (is.name(e)) {
      return(list(inside = character(), outside = as.character(e)))
    }
    return(list(inside = character(), outside = character()))
  }
  vars_rhs <- find_vars(rhs_all)
  fac_only <- setdiff(vars_rhs$inside, vars_rhs$outside)
  mo_vars <- unlist(lapply(mo_calls(rhs_all), function(mo_call) {
    all.vars(mo_call[[2L]])
  }))
  # Variables outside mo(), also in the group-level terms:
  vars_no_mo <- c(vars_rhs$inside, vars_rhs$outside)
  x_nms <- setdiff(intersect(all.vars(rhs_all), names(data)), grp_nms)
  out <- lapply(setNames(nm = x_nms), function(x_nm) {
    x <- data[[x_nm]]
    if (x_nm %in% mo_vars) {
      if (is.numeric(x) && x_nm %in% vars_no_mo) {
        # Do not recode, because a recoded value would change the terms
        # outside mo(). Then mo() throws an error at the prediction of the
        # fitters that remove the rows with weight 0. On the fixed basis of
        # divmin_smooth(), the column of the lost level gets the coefficient
        # 0:
        return(NULL)
      }
      return(lost_levels_mo(x, keep))
    }
    if (!(is.factor(x) || is.character(x) || is.logical(x) ||
          (is.numeric(x) && x_nm %in% fac_only))) {
      return(NULL)
    }
    x_keep <- x[keep]
    vals_keep <- unique(x_keep[!is.na(x_keep)])
    vals_rm <- unique(x[!keep & !is.na(x)])
    if (is.factor(x)) {
      vals_keep <- as.character(vals_keep)
      vals_rm <- as.character(vals_rm)
    }
    lost <- setdiff(vals_rm, vals_keep)
    if (!length(lost) || !length(vals_keep)) {
      return(NULL)
    }
    if (is.factor(x)) {
      ref <- levels(droplevels(x_keep))[1]
    } else {
      ref <- sort(vals_keep)[1]
    }
    list(lost = lost, ref = ref)
  })
  out <- out[!vapply(out, is.null, logical(1))]
  if (!length(out)) {
    return(NULL)
  }
  return(out)
}

# Sets the levels that lost_levels() recorded (attribute `projpred_lost_lvls` of
# the fits) to the reference level in `newdata`.
recode_lost_levels <- function(newdata, lost_lvls) {
  if (is.null(lost_lvls) || !is.data.frame(newdata)) {
    return(newdata)
  }
  for (x_nm in intersect(names(lost_lvls), names(newdata))) {
    x <- newdata[[x_nm]]
    lost <- lost_lvls[[x_nm]]$lost
    # (one reference level for all lost levels, or one for each)
    ref <- rep_len(lost_lvls[[x_nm]]$ref, length(lost))
    if (is.factor(x)) {
      # Drop the lost levels, because the predict() method of
      # mclogit::mblogit() uses all levels of `newdata`:
      lvls <- union(setdiff(levels(x), lost), ref)
      x_chr <- as.character(x)
      is_lost <- x_chr %in% lost
      x_chr[is_lost] <- ref[match(x_chr[is_lost], lost)]
      x <- factor(x_chr, levels = lvls, ordered = is.ordered(x))
    } else if (typeof(x) == typeof(ref) ||
               (is.numeric(x) && is.numeric(ref))) {
      is_lost <- x %in% lost
      x[is_lost] <- ref[match(x[is_lost], lost)]
    }
    newdata[[x_nm]] <- x
  }
  return(newdata)
}

# Drops the levels that lost_levels() recorded from the factors in `data` (the
# data without the removed rows), so that fitters which keep unused levels in
# the model matrix do not get a column of zeros. factor() removes the
# `contrasts` attribute, so the fit uses the default contrasts for such a
# factor. A contrast matrix cannot in general be reduced to fewer levels. The
# population-level predictions of these (multilevel, additive and
# augmented-data) fitters do not depend on the contrasts; the group-level
# predictions do not depend on them for an unstructured covariance matrix.
drop_lost_levels <- function(data, lost_lvls) {
  for (x_nm in intersect(names(lost_lvls), names(data))) {
    x <- data[[x_nm]]
    if (is.factor(x)) {
      data[[x_nm]] <- factor(x, levels = setdiff(levels(x),
                                                 lost_lvls[[x_nm]]$lost),
                             ordered = is.ordered(x))
    }
  }
  return(data)
}

# Use projpred's own implementation to fit non-multilevel non-additive
# submodels:
fit_glm_ridge_callback <- function(formula, data,
                                   projpred_var = matrix(nrow = nrow(data)),
                                   regul = 1e-4, thresh_conv = 1e-7,
                                   projpred_shared_x = NULL,
                                   projpred_mo_signs = NULL,
                                   projpred_mo_force = FALSE, ...) {
  # Preparations:
  if (!is.null(projpred_shared_x)) {
    # Model matrix built once by shared_model_matrix(); only the response
    # differs between the draws:
    x <- projpred_shared_x$x
    xlvls <- projpred_shared_x$xlvls
    ctrs <- projpred_shared_x$contrasts
    # These terms come from the first draw-wise formula. The predictions for
    # new data use only their predictor variables:
    terms_train <- projpred_shared_x$terms
    y <- data[[all.vars(formula[[2]])]]
    names(y) <- projpred_shared_x$y_names
    mo_groups <- projpred_shared_x$mo_groups
  } else {
    xy <- glm_model_matrix(formula, data = data,
                           mo_groups = !is.null(projpred_mo_signs))
    x <- xy$x
    xlvls <- xy$xlvls
    ctrs <- xy$contrasts
    terms_train <- xy$terms
    y <- xy$y
    mo_groups <- xy$mo_groups
  }
  if (!is.null(projpred_mo_signs) && is.null(mo_groups)) {
    stop("Internal error: the sign groups of the mo() terms are missing. ",
         "Please notify the package maintainer.")
  }
  # Exclude arguments from `...` which cannot be passed to glm_ridge():
  dot_args <- list(...)
  dot_args <- dot_args[setdiff(
    intersect(names(dot_args), methods::formalArgs(glm_ridge)),
    "print_msgs"
  )]
  # Call the submodel fitter (it returns its warning messages instead of
  # printing them):
  args_fit <- c(list(x = x, y = y, obsvar = projpred_var, lambda = regul,
                     thresh = thresh_conv, print_msgs = FALSE),
                dot_args)
  fit <- do.call(glm_ridge, args_fit)
  msgs <- fit$msgs
  # Monotonic projection of mo() terms: if a sign group of the unconstrained
  # solution has coefficients of both signs (or with `projpred_mo_force`), fit
  # again with the signs of the groups fixed (see mo_cons_signs()):
  mo_constrained <- !is.null(projpred_mo_signs) &&
    (isTRUE(projpred_mo_force) ||
       mo_binding(fit$beta, x, mo_groups, weights = dot_args$weights))
  if (mo_constrained) {
    fit <- do.call(glm_ridge, c(
      args_fit, mo_cons_args(fit, x, mo_groups, projpred_mo_signs, dot_args)
    ))
    msgs <- c(msgs, fit$msgs)
  }
  out_capt <- unique(grep("[Ww]arning|bug", msgs, value = TRUE))
  if (length(out_capt) > 0) {
    warning(paste(out_capt, collapse = "\n"))
  }
  # Post-processing:
  rownames(fit$beta) <- colnames(x)
  # `terms` keeps the data-dependent bases of the training data (attribute
  # "predvars"), for predictions for new data:
  sub <- nlist(alpha = fit$beta0, beta = fit$beta, w = fit$w, formula, x, y,
               xlvls, terms = terms_train, contrasts = ctrs)
  if (mo_constrained) {
    # The fit has the sign constraint of mo() terms (see nb_alternate()):
    sub$mo_constrained <- TRUE
  }
  class(sub) <- "subfit"
  return(sub)
}

# Model frame preparations for fit_glm_ridge_callback(): predictor model matrix
# (without intercept column), levels of character and factor predictors, and
# response. With `mo_groups = TRUE`, also the sign groups of mo() terms (see
# mo_groups_x()).
glm_model_matrix <- function(formula, data, mo_groups = FALSE) {
  fr <- model.frame(formula, data = data, drop.unused.levels = TRUE)
  da_classes <- attr(attr(fr, "terms"), "dataClasses")
  nms_chr_fac <- names(da_classes)[da_classes %in% c("character", "factor")]
  resp_nm <- all.vars(attr(fr, "terms"))[attr(attr(fr, "terms"), "response")]
  nms_chr_fac <- setdiff(nms_chr_fac, resp_nm)
  if (length(nms_chr_fac) > 0) {
    xlvls <- lapply(setNames(nm = nms_chr_fac), function(nm_chr_fac) {
      levels(as.factor(fr[[nm_chr_fac]]))
    })
  } else {
    xlvls <- NULL
  }
  # The model frame keeps the `contrasts` attributes of `data` (see
  # set_contrasts()), and model.matrix() uses them:
  x <- model.matrix(formula, data = fr)
  ctrs <- attr(x, "contrasts")
  groups <- if (mo_groups) mo_groups_x(fr, x) else NULL
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  return(list(x = x, xlvls = xlvls, y = model.response(fr), n_fr = nrow(fr),
              terms = attr(fr, "terms"), mo_groups = groups,
              contrasts = ctrs))
}

# Model matrix shared by the draw-wise formulas `formulas` (which have to differ
# only in the response). Returns `NULL` if sharing is not possible: different
# right-hand sides, a response that is not a plain column of `data`, or missing
# values (which would make the model frames differ between the draws). With
# `mo_groups = TRUE`, the output also has the sign groups of mo() terms
# (element `mo_groups`, see mo_groups_x()). Otherwise, it has the elements of
# the output of shared_x_from_design().
shared_model_matrix <- function(formulas, data, mo_groups = FALSE) {
  if (!is.data.frame(data)) {
    return(NULL)
  }
  rhs_1 <- formulas[[1]][[3]]
  if (!all(vapply(formulas, function(fml) {
    length(fml) == 3 && identical(fml[[3]], rhs_1)
  }, logical(1)))) {
    return(NULL)
  }
  resp_nms <- vapply(formulas, function(fml) {
    if (is.name(fml[[2]])) as.character(fml[[2]]) else NA_character_
  }, character(1))
  if (anyNA(resp_nms) || !all(resp_nms %in% names(data)) ||
      anyNA(data[resp_nms])) {
    return(NULL)
  }
  xy <- glm_model_matrix(formulas[[1]], data = data, mo_groups = mo_groups)
  if (xy$n_fr != nrow(data)) {
    return(NULL)
  }
  # The response names (as from model.response()) are also shared, so the
  # draw-wise responses do not each get their own copy:
  out <- list(x = xy$x, xlvls = xy$xlvls, y_names = names(xy$y),
              terms = xy$terms, contrasts = xy$contrasts)
  if (mo_groups) {
    out$mo_groups <- xy$mo_groups
  }
  return(out)
}

# The model matrix (without the intercept column) of `~ <labels>` for the data
# `data` (with the contrasts of the reference model set, see set_contrasts()),
# where `labels` are the term labels of different variables (see
# is_name_label()). It comes from the columns of `data`; model.matrix() codes
# only the variables that are not numeric. Returns `NULL` if `data` does not
# have a variable, for a variable of another type (for example a matrix or a
# date) and for missing values. Elements: the matrix `x`, the index `assign` of
# the term of each column, the class of each variable (as in attribute
# "dataClasses" of a model frame), the levels of the factors and character
# variables, and the contrasts.
main_effects_x <- function(labels, data) {
  nms <- unquote_names(labels)
  if (!is.data.frame(data) || nrow(data) == 0 || !all(nms %in% names(data))) {
    return(NULL)
  }
  vars <- unclass(data)[nms]
  is_num <- vapply(vars, function(v) {
    is.numeric(v) && !is.object(v) && is.null(dim(v))
  }, logical(1), USE.NAMES = FALSE)
  is_cat <- vapply(vars, function(v) {
    (is.factor(v) || is.character(v) || is.logical(v)) && is.null(dim(v))
  }, logical(1), USE.NAMES = FALSE)
  if (!all(is_num | is_cat) || anyNA(vars, recursive = TRUE)) {
    return(NULL)
  }
  classes <- setNames(rep("numeric", length(labels)), nms)
  x <- matrix(as.double(unlist(vars[is_num], use.names = FALSE)),
              nrow = nrow(data), ncol = sum(is_num),
              dimnames = list(as.character(attr(data, "row.names")),
                              labels[is_num]))
  assign <- which(is_num)
  lvls <- setNames(list(), character())
  contrasts <- NULL
  if (any(is_cat)) {
    fr <- model.frame(stats::reformulate(labels[is_cat]),
                      data = data[nms[is_cat]], drop.unused.levels = TRUE)
    # model.matrix() stops, for example, for a factor with one level:
    mm <- tryCatch(model.matrix(attr(fr, "terms"), data = fr),
                   error = function(e) NULL)
    if (is.null(mm)) {
      return(NULL)
    }
    classes[is_cat] <- attr(attr(fr, "terms"), "dataClasses")
    lvls <- lapply(unclass(fr)[classes[is_cat] %in% c("character", "factor")],
                   function(v) levels(as.factor(v)))
    contrasts <- attr(mm, "contrasts")
    x <- cbind(x, mm[, -1, drop = FALSE])
    assign <- c(assign, which(is_cat)[attr(mm, "assign")[-1]])
    x <- x[, order(assign), drop = FALSE]
    assign <- sort(assign)
  }
  return(nlist(x, assign, classes, lvls, contrasts))
}

# The model frame and the model matrix of all main-effect terms of `formula` for
# the data `data` (with the contrasts of the reference model set, see
# set_contrasts()), for shared_x_from_design(). Returns `NULL` if the column
# blocks would not give the model matrix of shared_model_matrix(): rows with
# missing values, column names that data.frame() changes (see
# subset_formula_and_data()), variables of the model frame other than the term
# labels (for example an offset), or an error of model.frame() or
# model.matrix().
design_main_effects <- function(formula, data) {
  if (!is.data.frame(data) || nrow(data) == 0 ||
      !identical(make.names(names(data), unique = TRUE), names(data)) ||
      any(startsWith(names(data), "."))) {
    return(NULL)
  }
  lbls <- extract_terms_response(formula)$individual_terms
  if (length(lbls) == 0) {
    return(NULL)
  }
  if (all(is_name_label(lbls))) {
    des <- main_effects_x(lbls, data)
    if (!is.null(des)) {
      return(list(
        labels = lbls,
        x = des$x,
        cols = unname(split(seq_along(des$assign),
                            factor(des$assign, levels = seq_along(lbls)))),
        predvars = lapply(lbls, as.name),
        classes = des$classes,
        lvls = des$lvls,
        contrasts = des$contrasts
      ))
    }
  }
  fml <- stats::reformulate(lbls, env = environment(formula))
  fr <- tryCatch(model.frame(fml, data = data, drop.unused.levels = TRUE),
                 error = function(e) NULL)
  if (is.null(fr) || nrow(fr) != nrow(data)) {
    return(NULL)
  }
  dcl <- attr(attr(fr, "terms"), "dataClasses")
  pv <- as.list(attr(attr(fr, "terms"), "predvars"))[-1]
  if (!identical(names(dcl), lbls) || length(pv) != length(lbls)) {
    return(NULL)
  }
  # model.matrix() can fail for a term that no submodel uses (for example a
  # factor with one level):
  mm <- tryCatch(model.matrix(fml, data = fr), error = function(e) NULL)
  if (is.null(mm)) {
    return(NULL)
  }
  keep <- colnames(mm) != "(Intercept)"
  asg <- attr(mm, "assign")[keep]
  nms_chr_fac <- lbls[dcl %in% c("character", "factor")]
  return(list(
    labels = lbls,
    x = mm[, keep, drop = FALSE],
    cols = lapply(seq_along(lbls), function(j) which(asg == j)),
    predvars = pv,
    classes = dcl,
    lvls = lapply(setNames(nm = nms_chr_fac), function(nm) {
      levels(as.factor(fr[[nm]]))
    }),
    contrasts = attr(mm, "contrasts")
  ))
}

# The output of shared_model_matrix() for the draw-wise formulas `formulas`
# (see validate_response_formula()), from the column blocks of `design` (see
# design_main_effects()), without a model frame and a model matrix for the
# submodel. Without interactions, the columns of a term do not depend on the
# other terms. `y_names` are the names of the response (as from
# model.response()). Returns `NULL` for an interaction, a model without
# intercept, an offset, or a term that `design` does not have.
shared_x_from_design <- function(formulas, design, y_names) {
  tt <- terms(formulas[[1]])
  lbls <- attr(tt, "term.labels")
  vars <- as.list(attr(tt, "variables"))[-1]
  if (attr(tt, "intercept") != 1 || attr(tt, "response") != 1 ||
      !is.null(attr(tt, "offset")) || any(attr(tt, "order") != 1) ||
      length(vars) != length(lbls) + 1L || !is.name(vars[[1]])) {
    return(NULL)
  }
  idx <- match(lbls, design$labels)
  if (anyNA(idx)) {
    return(NULL)
  }
  # The attributes that model.frame() adds to the terms (the response is a
  # numeric column of the data):
  attr(tt, "predvars") <- as.call(c(list(quote(list), vars[[1]]),
                                    design$predvars[idx]))
  dcl <- c(setNames("numeric", as.character(vars[[1]])), design$classes[idx])
  attr(tt, "dataClasses") <- dcl
  x <- design$x[, as.integer(unlist(design$cols[idx])), drop = FALSE]
  nms_chr_fac <- names(dcl)[dcl %in% c("character", "factor")]
  xlvls <- if (length(nms_chr_fac) > 0) design$lvls[nms_chr_fac]
  nms_ctr <- intersect(names(dcl), names(design$contrasts))
  ctrs <- if (length(nms_ctr) > 0) design$contrasts[nms_ctr]
  return(list(x = x, xlvls = xlvls, y_names = y_names, terms = tt,
              contrasts = ctrs))
}

# fit_glm_ridge_callback() with a fixed shared model matrix. The enclosing
# environment holds only `shared_x` (relevant for the parallel case in divmin(),
# where the function is exported).
glm_ridge_callback_shared <- function(shared_x) {
  force(shared_x)
  function(...) {
    fit_glm_ridge_callback(..., projpred_shared_x = shared_x)
  }
}

# The multi-draw fitters of divmin() for draw-wise formulas `formulas` with the
# shared model matrix `shared_x`: glm_ridge_gauss_multi() and
# glm_ridge_native_multi(). `y` (optional) is the matrix of the draw-wise
# responses (otherwise taken from `dot_args$data`). Returns `NULL` if neither
# fitter covers the case. With `report = FALSE`, the messages of the draws are
# not reported but kept in attribute `mssgs_warns_capts` (if any).
divmin_multi <- function(formulas, shared_x, dot_args, throw_warn_sdivmin,
                         do_check_conv, y = NULL, report = TRUE) {
  # Gaussian submodels with the identity link: one solve for all draws (this
  # fitter cannot throw messages or warnings in this case):
  outdmin <- glm_ridge_gauss_multi(formulas, shared_x = shared_x,
                                   dot_args = dot_args, y = y)
  if (!is.null(outdmin)) {
    return(outdmin)
  }
  # Families with native pseudo-observations: all draws in one C++ call:
  outdmin <- glm_ridge_native_multi(formulas, shared_x = shared_x,
                                    dot_args = dot_args, y = y)
  if (!is.null(outdmin)) {
    if (!report) {
      return(outdmin)
    }
    mssgs_warns_capts <- attr(outdmin, "mssgs_warns_capts")
    attr(outdmin, "mssgs_warns_capts") <- NULL
    warn_prj_drawwise(mssgs_warns_capts, throw_warn = throw_warn_sdivmin)
    # check_conv_s() is `TRUE` for `subfit` objects, so check_conv() has an
    # effect only if a draw has messages:
    if (any(lengths(mssgs_warns_capts) > 0)) {
      check_conv(outdmin, lengths(mssgs_warns_capts), do_check = do_check_conv)
    }
    return(outdmin)
  }
  return(NULL)
}

# The parts of divmin() that depend only on the submodel formula `formula` and
# on the predictor data (not on the values of the draw-wise responses in
# `data`): the draw-wise formulas and the shared model matrix. Returns `NULL`
# if divmin() would not use the multi-draw fitters (see divmin_multi()) for
# this formula.
divmin_prepare <- function(formula, data) {
  trms_all <- extract_terms_response(formula)
  if (length(trms_all$group_terms) > 0 ||
      length(trms_all$additive_terms) > 0) {
    return(NULL)
  }
  formulas <- validate_response_formula(formula)
  if (length(formulas) < 1) {
    return(NULL)
  }
  shared_x <- shared_model_matrix(formulas, data = data)
  if (is.null(shared_x)) {
    return(NULL)
  }
  return(nlist(formulas, shared_x))
}

# Fits all draw-wise submodels of fit_glm_ridge_callback() at once, for a
# Gaussian submodel with the identity link. For this family, glm_ridge() solves
# one weighted ridge least-squares problem in one exact step. The draws share
# the model matrix, the observation weights, the standardization and the
# penalty. Thus, one factorization with one right-hand side per draw gives the
# same solutions. Returns `NULL` if one of the checks below fails; then divmin()
# uses the draw-wise path.
glm_ridge_gauss_multi <- function(formulas, shared_x, dot_args, y = NULL) {
  family <- dot_args$family
  if (is.null(family) || family$family != "gaussian" ||
      family$link != "identity") {
    return(NULL)
  }
  # fit_glm_ridge_callback() passes only the formal arguments of glm_ridge() on
  # and ignores the others. Of these, this function uses only `family`,
  # `weights` and `thresh` (not used for this family):
  args_glm_ridge <- intersect(names(dot_args), methods::formalArgs(glm_ridge))
  if (!all(args_glm_ridge %in% c("family", "weights", "thresh"))) {
    return(NULL)
  }
  x <- shared_x$x
  if (ncol(x) == 0) {
    return(NULL)
  }
  data <- dot_args$data
  weights <- dot_args$weights %||% rep(1.0, nrow(x))
  regul <- dot_args$regul %||% 1e-4
  if (length(weights) != nrow(x) || anyNA(weights)) {
    return(NULL)
  }
  if (is.null(y)) {
    resp_nms <- vapply(formulas, function(fml) as.character(fml[[2]]),
                       character(1))
    y <- as.matrix(data[resp_nms])
  }
  # As in glm_ridge():
  transf <- standardization(x, center = TRUE, scale = TRUE, weights = weights)
  if (any(transf$scale == 0)) {
    return(NULL)
  }
  x_std <- cbind(1, t((t(x) - transf$shift) / transf$scale))
  sqrt_w <- sqrt(weights)
  x_w <- x_std * sqrt_w
  regmat <- diag(c(0, rep(regul, ncol(x))), nrow = ncol(x_std))
  # A singular system (for example, `regul = 0` with collinear columns) or
  # non-finite coefficients (for example, from infinite responses) go to the
  # draw-wise path:
  coefs <- tryCatch(
    solve(crossprod(x_w) + regmat, crossprod(x_w, y * sqrt_w)),
    error = function(e) NULL
  )
  if (is.null(coefs) || !all(is.finite(coefs))) {
    return(NULL)
  }
  beta <- coefs[-1, , drop = FALSE] / transf$scale
  beta0 <- coefs[1, ] - colSums(transf$shift * beta)
  # As from glm_ridge_c() (double, also for integer observation weights):
  w <- matrix(as.numeric(weights), ncol = 1)
  return(lapply(seq_along(formulas), function(s) {
    beta_s <- beta[, s, drop = FALSE]
    dimnames(beta_s) <- list(colnames(x), NULL)
    y_s <- y[, s]
    names(y_s) <- shared_x$y_names
    # `shared_x$terms` comes from the first formula. Its response differs from
    # draw s, but the predictions for new data use only its predictor
    # variables.
    structure(list(alpha = unname(beta0[s]), beta = beta_s, w = w,
                   formula = formulas[[s]], x = x, y = y_s,
                   xlvls = shared_x$xlvls, terms = shared_x$terms,
                   contrasts = shared_x$contrasts),
              class = "subfit")
  }))
}

# The monotonic projection of mo() terms for Gaussian submodels with the
# identity link (also in the latent projection), after the unconstrained fits
# `outdmin` of glm_ridge_gauss_multi(). The draws `draws` (indices of
# `outdmin`) are solved again with the signs of the sign groups fixed (see
# mo_cons_signs(); `mo_signs` is the S x G matrix of divmin()). This is the
# problem that fit_glm_ridge_callback() solves with glm_ridge() and the sign
# constraint, here solved exactly by mo_bls_draw() on the standardized weighted
# cross-products of glm_ridge_gauss_multi(), with one setup for all draws.
# Returns `NULL` (then divmin() uses fit_glm_ridge_callback()) for the cases
# that glm_ridge_gauss_multi() does not cover, or if bls_c() does not
# converge.
glm_ridge_gauss_mo <- function(outdmin, draws, formulas, shared_x, dot_args,
                               mo_signs) {
  family <- dot_args$family
  if (is.null(family) || family$family != "gaussian" ||
      family$link != "identity") {
    return(NULL)
  }
  # As in glm_ridge_gauss_multi():
  args_glm_ridge <- intersect(names(dot_args), methods::formalArgs(glm_ridge))
  if (!all(args_glm_ridge %in% c("family", "weights", "thresh"))) {
    return(NULL)
  }
  groups <- shared_x$mo_groups
  x <- shared_x$x
  if (length(groups) == 0 || ncol(x) == 0) {
    return(NULL)
  }
  weights <- dot_args$weights %||% rep(1.0, nrow(x))
  regul <- dot_args$regul %||% 1e-4
  if (length(weights) != nrow(x) || anyNA(weights)) {
    return(NULL)
  }
  resp_nms <- vapply(formulas[draws], function(fml) as.character(fml[[2]]),
                     character(1))
  y <- as.matrix(dot_args$data[resp_nms])
  transf <- standardization(x, center = TRUE, scale = TRUE, weights = weights)
  if (any(transf$scale == 0)) {
    return(NULL)
  }
  x_std <- cbind(1, t((t(x) - transf$shift) / transf$scale))
  sqrt_w <- sqrt(weights)
  x_w <- x_std * sqrt_w
  q_mat <- crossprod(x_w) + diag(c(0, rep(regul, ncol(x))),
                                 nrow = ncol(x_std))
  c_mat <- crossprod(x_w, y * sqrt_w)
  # (A singular system goes to fit_glm_ridge_callback(), as in
  # glm_ridge_gauss_multi(). If solve() failed there but chol() succeeds here,
  # the unconstrained fits come from glm_ridge_native_multi(); the problem
  # solved here is the same.)
  if (is.null(tryCatch(chol(q_mat), error = function(e) NULL)) ||
      !all(is.finite(c_mat))) {
    return(NULL)
  }
  for (i in seq_along(draws)) {
    s <- draws[i]
    sub <- outdmin[[s]]
    beta <- as.vector(sub$beta)
    # The start is the unconstrained solution on the standardized scale. The
    # constrained columns come after the intercept column (`offset = 1`):
    b <- mo_bls_draw(q_mat, c_mat[, i],
                     c(sub$alpha + sum(transf$shift * beta),
                       beta * transf$scale),
                     beta = beta, groups = groups,
                     signs_full = mo_signs_row(mo_signs, s), offset = 1L)
    if (is.null(b)) {
      return(NULL)
    }
    beta_s <- b[-1] / transf$scale
    sub$beta[] <- beta_s
    sub$alpha <- b[1] - sum(transf$shift * beta_s)
    # The fit has the sign constraint of mo() terms (as in
    # fit_glm_ridge_callback()):
    sub$mo_constrained <- TRUE
    outdmin[[s]] <- sub
  }
  return(outdmin)
}

# Fits all draw-wise submodels of fit_glm_ridge_callback() in one C++ call, for
# the families and links with native pseudo-observations (see
# native_pseudo_codes()). The draws share the model matrix, the observation
# weights, the standardization and the penalty, so this sets up glm_ridge()
# once. Each draw gets the IRLS iterations of glm_ridge() and the same result.
# Attribute `mssgs_warns_capts` holds the messages of each draw, as divmin()
# collects them from fit_glm_ridge_callback(). Returns `NULL` for other cases;
# divmin() then fits the draws one by one.
glm_ridge_native_multi <- function(formulas, shared_x, dot_args, y = NULL) {
  family <- dot_args$family
  if (is.null(family)) {
    return(NULL)
  }
  family <- extend_family(family)
  codes <- native_pseudo_codes(family)
  if (is.null(codes)) {
    return(NULL)
  }
  # fit_glm_ridge_callback() passes only the formal arguments of glm_ridge() on.
  # Of these, the following are reproduced here:
  args_glm_ridge <- intersect(names(dot_args), methods::formalArgs(glm_ridge))
  if (!all(args_glm_ridge %in% c("family", "weights", "offset",
                                 "qa_updates_max", "ls_iter_max"))) {
    return(NULL)
  }
  x <- shared_x$x
  if (ncol(x) == 0) {
    return(NULL)
  }
  data <- dot_args$data
  weights <- dot_args$weights %||% rep(1.0, nrow(x))
  if (length(weights) != nrow(x) || anyNA(weights)) {
    return(NULL)
  }
  offset <- dot_args[["offset"]] %||% rep(0.0, nrow(x))
  if (length(offset) != nrow(x) || anyNA(offset)) {
    return(NULL)
  }
  regul <- dot_args$regul %||% 1e-4
  thresh <- dot_args$thresh_conv %||% 1e-7
  # As in glm_ridge():
  if (family$family == "gaussian" && family$link == "identity") {
    qa_updates_max <- 1
    ls_iter_max <- 1
    thresh <- 0
  } else {
    qa_updates_max <- dot_args$qa_updates_max %||% 100
    ls_iter_max <- dot_args$ls_iter_max %||% 30
  }
  if (is.null(y)) {
    resp_nms <- vapply(formulas, function(fml) as.character(fml[[2]]),
                       character(1))
    y <- as.matrix(data[resp_nms])
  }
  transf <- standardization(x, center = TRUE, scale = TRUE, weights = weights)
  penalty <- rep(1.0, ncol(x))
  penalty[transf$scale == 0] <- Inf
  transf$scale[transf$scale == 0] <- 1
  x_std <- t((t(x) - transf$shift) / transf$scale)
  out <- glm_ridge_native_multi_c(
    x_std, y, as.numeric(weights), as.numeric(offset), codes[1], codes[2],
    regul, TRUE, penalty, rep(0, ncol(x) + 1), weights, thresh,
    qa_updates_max, ls_iter_max
  )
  beta <- out$beta / transf$scale
  beta0 <- as.vector(out$beta0) - colSums(transf$shift * beta)
  outdmin <- lapply(seq_along(formulas), function(s) {
    beta_s <- beta[, s, drop = FALSE]
    dimnames(beta_s) <- list(colnames(x), NULL)
    y_s <- y[, s]
    names(y_s) <- shared_x$y_names
    # As in glm_ridge_gauss_multi():
    structure(list(alpha = beta0[s], beta = beta_s,
                   w = out$w[, s, drop = FALSE], formula = formulas[[s]],
                   x = x, y = y_s, xlvls = shared_x$xlvls,
                   terms = shared_x$terms, contrasts = shared_x$contrasts),
              class = "subfit")
  })
  # As fit_glm_ridge_callback() turns the messages into one warning and
  # capt_conds() splits it into lines:
  if (all(lengths(out$msgs) == 0)) {
    mssgs_warns_capts <- rep(list(character()), length(formulas))
  } else {
    mssgs_warns_capts <- lapply(out$msgs, function(msgs_s) {
      msgs_s <- unique(grep("[Ww]arning|bug", msgs_s, value = TRUE))
      setdiff(as.character(unlist(strsplit(msgs_s, "\n", fixed = TRUE))), "")
    })
  }
  attr(outdmin, "mssgs_warns_capts") <- mssgs_warns_capts
  return(outdmin)
}

# Alternative to fit_glm_ridge_callback() (may be used via global option
# `projpred.glm_fitter`):
fit_glm_callback <- function(formula, family, ...) {
  if (family$family == "gaussian" && family$link == "identity" &&
      getOption("projpred.gaussian_not_as_generalized", TRUE)) {
    # Exclude arguments from `...` which cannot be passed to stats::lm():
    dot_args <- list(...)
    dot_args <- dot_args[intersect(
      names(dot_args),
      c(methods::formalArgs(stats::lm),
        methods::formalArgs(stats::lm.fit),
        methods::formalArgs(stats::lm.wfit))
    )]
    # Call the submodel fitter:
    return(do.call(stats::lm, c(list(formula = formula), dot_args)))
  } else {
    # Exclude arguments from `...` which cannot be passed to stats::glm():
    dot_args <- list(...)
    dot_args <- dot_args[intersect(
      names(dot_args),
      c(methods::formalArgs(stats::glm),
        methods::formalArgs(stats::glm.control))
    )]
    # Call the submodel fitter:
    return(do.call(stats::glm, c(list(formula = formula, family = family),
                                 dot_args)))
  }
}

# Use package "mgcv" to fit additive non-multilevel submodels:
fit_gam_callback <- function(formula, ...) {
  # Exclude arguments from `...` which cannot be passed to mgcv::gam():
  dot_args <- list(...)
  dot_args <- dot_args[intersect(names(dot_args),
                                 methods::formalArgs(mgcv::gam))]
  # Call the submodel fitter:
  return(do.call(mgcv::gam, c(list(formula = formula), dot_args)))
}

# Use package "gamm4" to fit additive multilevel submodels:
fit_gamm_callback <- function(formula, projpred_formula_no_random,
                              projpred_random, data, family,
                              control = control_callback(family), ...) {
  # Exclude arguments from `...` which cannot be passed to gamm4::gamm4():
  dot_args <- list(...)
  dot_args <- dot_args[intersect(
    names(dot_args),
    c(methods::formalArgs(gamm4::gamm4),
      methods::formalArgs(lme4::lFormula),
      methods::formalArgs(lme4::glFormula))
  )]
  # As in fit_glmer_callback(). The error handler below reads `family` and
  # `control`, so the changed family and control are copies. `data` is changed
  # in place; glmer_data() does not change it again in a refit:
  family_gamm <- glmer_family(family)
  control_gamm <- glmer_control(control, family = family_gamm)
  data <- glmer_data(data, formula = projpred_formula_no_random,
                     family = family_gamm)
  # Call the submodel fitter:
  fit <- tryCatch({
    gamm_check_conv(do.call(gamm4_fun(projpred_formula_no_random), c(
      list(formula = projpred_formula_no_random, random = projpred_random,
           data = data, family = family_gamm, control = control_gamm),
      dot_args
    )), control = control_gamm)
  }, error = function(e) {
    if (grepl("not positive definite", as.character(e))) {
      if ("optimx" %in% control$optimizer &&
          length(control$optCtrl$method) > 0 &&
          control$optCtrl$method == "nlminb") {
        stop("Encountering the `not positive definite` error while running ",
             "the lme4 fitting procedure, but cannot fix this automatically ",
             "anymore. You will probably have to tweak gamm4 tuning ",
             "parameters manually (via `...`).")
      }
      if (!requireNamespace("optimx", quietly = TRUE)) {
        stop("Trying to fix an lme4 error with the help of an optimx ",
             "optimizer, but cannot find the optimx package. Please install ",
             "it to be able to try this fix.")
      }
      return(refit_optimx(function() {
        fit_gamm_callback(
          formula = formula,
          projpred_formula_no_random = projpred_formula_no_random,
          projpred_random = projpred_random,
          data = data,
          family = family,
          control = control_callback(family,
                                     optimizer = "optimx",
                                     optCtrl = list(method = "nlminb")),
          ...
        )
      }, e_first = e, pkg = "gamm4"))
    } else if (grepl("pwrssUpdate", as.character(e))) {
      # lme4's PIRLS could not reduce the deviance any further, so relax the
      # convergence tolerance for the PIRLS step by a factor of 10 and retry
      # (analogous to the automatic fix in fit_glmer_callback()):
      tolPwrss_new <- 10 * (control$tolPwrss %||%
                            control_callback(family)$tolPwrss)
      if (tolPwrss_new > 1e-4) {
        stop("Encountering a pwrssUpdate error while running the gamm4 ",
             "fitting procedure, but cannot fix this automatically anymore. ",
             "You will probably have to tweak lme4 tuning parameters manually ",
             "(via `...`).")
      }
      return(fit_gamm_callback(
        formula = formula,
        projpred_formula_no_random = projpred_formula_no_random,
        projpred_random = projpred_random,
        data = data,
        family = family,
        control = control_callback(family, tolPwrss = tolPwrss_new),
        ...
      ))
    } else {
      stop(e)
    }
  })

  fit$random <- projpred_random
  fit$formula <- projpred_formula_no_random
  # Contrasts of the factors in the group-level terms, for repair_re.gamm4():
  fit$re_contrasts <- re_contrasts(data, projpred_random)
  fit <- gamm4_small_envs(fit)
  class(fit) <- c("gamm4")
  return(fit)
}

# gamm4::gamm4() for the population-level formula `formula`. gamm4() (0.3-0)
# builds the formula of its model frame (with the grouping variables) from
# text with as.formula() in its own frame, so this formula finds `mo` on the
# search path, where it can be brms::mo() (which returns a list). For a formula
# with mo() calls, the function is a copy of gamm4() whose enclosing
# environment binds projpred's mo().
gamm4_fun <- function(formula) {
  fun <- gamm4::gamm4
  if (!has_mo_call(formula[[length(formula)]])) {
    return(fun)
  }
  environment(fun) <- list2env(list(mo = mo), parent = environment(fun))
  return(fun)
}

# `fit` (a gamm4::gamm4() fit) with the environment of `fit$gam$formula` (the
# environment of the formula of the reference model) for its prediction
# formula and for the terms and formulas of its model frames. gamm4() gives
# these objects its own function frame, which holds the data, so each
# serialized fit holds a copy of the data. Predictions for new data use only
# the variables of the new data and functions that the new environment also
# finds.
gamm4_small_envs <- function(fit) {
  env <- environment(fit$gam$formula)
  if (!is.environment(env)) {
    return(fit)
  }
  set_env <- function(x) {
    if (!is.null(x)) {
      attr(x, ".Environment") <- env
    }
    return(x)
  }
  pf <- fit$gam$pred.formula
  if (inherits(pf, "formula")) {
    if (!is.null(attr(pf, "full"))) {
      attr(pf, "full") <- set_env(attr(pf, "full"))
    }
    fit$gam$pred.formula <- set_env(pf)
  }
  if (is.data.frame(fit$gam$model)) {
    attr(fit$gam$model, "terms") <- set_env(attr(fit$gam$model, "terms"))
  }
  if (isS4(fit$mer) && methods::.hasSlot(fit$mer, "frame")) {
    fr <- fit$mer@frame
    for (anm in c("terms", "formula")) {
      attr(fr, anm) <- set_env(attr(fr, anm))
    }
    fit$mer@frame <- fr
  }
  return(fit)
}

# Calls `refit()`, the refit with optimx and `nlminb` after the `not positive
# definite` error `e_first` of lme4. If this refit fails with an error that is
# not a "cannot fix this automatically" error, stop with a message that
# contains both error messages. (If `nlminb` fails, optimx returns `NA`
# parameters, and lme4 then stops with "missing value where TRUE/FALSE
# needed".) `pkg` is the package of the tuning parameters in the message.
refit_optimx <- function(refit, e_first, pkg) {
  tryCatch(refit(), error = function(e) {
    if (grepl("cannot fix this automatically", conditionMessage(e))) {
      stop(e)
    }
    msg_first <- trimws(conditionMessage(e_first))
    if (!grepl("\\.$", msg_first)) msg_first <- paste0(msg_first, ".")
    stop("Encountering the `not positive definite` error while running the ",
         "lme4 fitting procedure, but cannot fix this automatically: the ",
         "refit with optimx and `nlminb` failed, too. You will probably have ",
         "to tweak ", pkg, " tuning parameters manually (via `...`). The lme4 ",
         "error was: ", msg_first, " The error of the refit was: ",
         conditionMessage(e))
  })
}

# Use package "lme4" to fit multilevel submodels:
fit_glmer_callback <- function(formula, projpred_formula_no_random,
                               projpred_random, family,
                               control = control_callback(family),
                               mlvl_laplace = getOption("projpred.mlvl_laplace",
                                                        TRUE),
                               ...) {
  # Binomial (logit) and Poisson (log) submodels with random intercepts only:
  # projpred's own Laplace fit, with lme4::glmer() as the fallback if it does
  # not converge (the fallback fit is converted to the same class):
  if (missing(control) &&
      mlvl_laplace_use(formula, family, list(...), use = mlvl_laplace)) {
    ml_args <- list(...)
    fit <- mlvl_laplace(formula, data = ml_args$data, family = family,
                        weights = ml_args$weights,
                        offset = ml_args[["offset"]])
    if (!is.null(fit)) {
      if (fit$convergence == 0) return(fit)
      fit_glmer <- fit_glmer_callback(
        formula = formula,
        projpred_formula_no_random = projpred_formula_no_random,
        projpred_random = projpred_random, family = family, control = control,
        ...
      )
      return(mlvl_from_merMod(fit_glmer, formula, failed = fit))
    }
  }
  tryCatch({
    if (getOption("projpred.PQL", FALSE)) {
      # Exclude arguments from `...` which cannot be passed to MASS::glmmPQL():
      dot_args <- list(...)
      dot_args <- dot_args[intersect(
        names(dot_args),
        methods::formalArgs(MASS::glmmPQL)
      )]
      # Without this, the "iteration" messages of MASS::glmmPQL() would be
      # captured as messages of the submodel fitter:
      if (is.null(dot_args[["verbose"]])) {
        dot_args$verbose <- FALSE
      }
      # Strip parentheses from group-level terms:
      random_trms <- labels(terms(projpred_random))
      # The formulas below get the environment of the fixed-effects formula.
      # MASS::glmmPQL() keeps them in its call. A formula made here without
      # `env` keeps the frame of this function, which holds the data:
      fml_env <- environment(projpred_formula_no_random)
      random_fmls <- lapply(random_trms, function(random_trm) {
        as.formula(paste("~", random_trm), env = fml_env)
      })
      if (length(random_fmls) == 1) {
        random_fmls <- random_fmls[[1]]
      } else if (length(random_fmls) > 1) {
        # Use the workaround(s) from <https://stackoverflow.com/questions/
        # 36643713/how-to-specify-different-random-effects-in-nlme-vs-lme4/
        # 38805602#38805602>:
        # The workaround gives each term a group-level intercept of its
        # grouping factor, so it needs one term per grouping factor, with a
        # group-level intercept:
        random_grps <- sub("^.*\\|[[:blank:]]*", "", random_trms)
        random_ints <- vapply(
          sub("[[:blank:]]*\\|.*$", "", random_trms),
          function(lhs) grp_lhs_info(lhs)$intercept, logical(1)
        )
        if (anyDuplicated(random_grps) > 0 || !all(random_ints)) {
          stop("With the option `projpred.PQL`, projpred does not support ",
               "several group terms of one grouping factor (for example from ",
               "a `||` group term) or, next to another group term, a group ",
               "term without a group-level intercept.")
        }
        random_trms_nogrp <- lapply(random_trms, function(random_trm) {
          random_fml_nogrp <- as.formula(
            paste("~", sub("[[:blank:]]*\\|.*$", "", random_trm))
          )
          return(labels(terms(random_fml_nogrp)))
        })
        ### TODO (glmmPQL): Do this via adding argument `data` explicitly:
        stopifnot(!is.null(dot_args$data))
        if ("projpred_internal_dummy1s_PQL" %in% names(dot_args$data)) {
          stop("Need to write to column `projpred_internal_dummy1s_PQL` of ",
               "`data`, but that column already exists. Please rename this ",
               "column in `data` and try again.")
        }
        dot_args$data$projpred_internal_dummy1s_PQL <- factor(1)
        ###
        list_pdIdent <- lapply(random_trms, function(random_trm) {
          return(nlme::pdIdent(as.formula(
            paste("~", sub("^.*\\|[[:blank:]]*", "", random_trm), "- 1"),
            env = fml_env
          )))
        })
        idxs_multi_trms <- which(lengths(random_trms_nogrp) > 0)
        if (length(idxs_multi_trms) > 0) {
          warning("In order to be able to use MASS::glmmPQL(), we have to use ",
                  "a workaround by which the random intercepts and random ",
                  "slopes will be assumed to have a correlation of zero.")
          list_pdIdent_add <- lapply(idxs_multi_trms, function(idx_multi_trms) {
            random_grp <- sub("^.*\\|[[:blank:]]*", "",
                              random_trms[[idx_multi_trms]])
            random_IAs <- paste0(random_trms_nogrp[[idx_multi_trms]], ":",
                                 random_grp)
            return(lapply(random_IAs, function(random_IA) {
              nlme::pdIdent(as.formula(paste("~", random_IA), env = fml_env))
            }))
          })
          list_pdIdent_add <- unlist(list_pdIdent_add, recursive = FALSE)
          list_pdIdent <- c(list_pdIdent, list_pdIdent_add)
        }
        random_fmls <- list(
          projpred_internal_dummy1s_PQL = nlme::pdBlocked(list_pdIdent)
        )
      } else if (length(random_fmls) == 0) {
        stop("Unexpected length of `random_fmls`.")
      }
      # Call the submodel fitter:
      return(do.call(MASS::glmmPQL, c(
        list(fixed = projpred_formula_no_random, random = random_fmls,
             family = family, control = control),
        dot_args
      )))
    } else if (family$family == "gaussian" && family$link == "identity" &&
               getOption("projpred.gaussian_not_as_generalized", TRUE)) {
      # Exclude arguments from `...` which cannot be passed to lme4::lmer():
      dot_args <- list(...)
      mo_signs <- dot_args$projpred_mo_signs
      dot_args <- dot_args[intersect(
        names(dot_args),
        methods::formalArgs(lme4::lmer)
      )]
      # Call the submodel fitter:
      fit <- do.call(lme4::lmer, c(list(formula = formula, control = control),
                                   dot_args))
      if (!is.null(mo_signs)) {
        # Monotonic projection of mo() terms:
        fit <- mo_lmer_cons(fit, formula = formula,
                            lmer_args = c(list(control = control), dot_args),
                            signs_full = mo_signs)
      }
      return(fit)
    } else {
      # Exclude arguments from `...` which cannot be passed to lme4::glmer():
      dot_args <- list(...)
      dot_args <- dot_args[intersect(
        names(dot_args),
        methods::formalArgs(lme4::glmer)
      )]
      # For the binomial and the Poisson family, glmer_family() gives a family
      # that lme4 evaluates without rounding:
      family_glmer <- glmer_family(family)
      control_glmer <- glmer_control(control, family = family_glmer)
      dot_args$data <- glmer_data(dot_args$data, formula = formula,
                                  family = family_glmer)
      # Call the submodel fitter:
      return(do.call(lme4::glmer, c(list(formula = formula,
                                         family = family_glmer,
                                         control = control_glmer),
                                    dot_args)))
    }
  }, error = function(e) {
    if (grepl("No random effects", as.character(e))) {
      # This case should not occur anymore (because divmin() should pick the
      # correct submodel fitter based on the submodel's formula), but leave it
      # here in case user-specified divergence minimizers make use of it.
      glm_fitter <- get(getOption("projpred.glm_fitter",
                                  "fit_glm_ridge_callback"),
                        mode = "function")
      return(glm_fitter(
        formula = formula, family = family, ...
      ))
    } else if (grepl("not positive definite", as.character(e))) {
      if ("optimx" %in% control$optimizer &&
          length(control$optCtrl$method) > 0 &&
          control$optCtrl$method == "nlminb") {
        stop("Encountering the `not positive definite` error while running ",
             "the lme4 fitting procedure, but cannot fix this automatically ",
             "anymore. You will probably have to tweak lme4 tuning parameters ",
             "manually (via `...`).")
      }
      if (!requireNamespace("optimx", quietly = TRUE)) {
        stop("Trying to fix an lme4 error with the help of an optimx ",
             "optimizer, but cannot find the optimx package. Please install ",
             "it to be able to try this fix.")
      }
      return(refit_optimx(function() {
        fit_glmer_callback(
          formula = formula,
          projpred_formula_no_random = projpred_formula_no_random,
          projpred_random = projpred_random,
          family = family,
          control = control_callback(family,
                                     optimizer = "optimx",
                                     optCtrl = list(method = "nlminb")),
          ...
        )
      }, e_first = e, pkg = "lme4"))
    } else if (grepl("PIRLS", as.character(e))) {
      dot_args_retry <- list(...)
      # lme4 accepts `nAGQ > 1` only for a single scalar group-level term:
      if (!glmer_scalar_re(formula, data = dot_args_retry$data)) {
        stop("Encountering a PIRLS error while running the lme4 fitting ",
             "procedure, but cannot fix this automatically: a larger `nAGQ` ",
             "requires a single scalar group-level term. You will probably ",
             "have to tweak lme4 tuning parameters manually (via `...`). ",
             "The lme4 error was: ", conditionMessage(e))
      }
      if (length(dot_args_retry$nAGQ) > 0) {
        nAGQ_new <- dot_args_retry$nAGQ + 1L
      } else {
        nAGQ_new <- 20L
      }
      dot_args_retry$nAGQ <- nAGQ_new
      if (nAGQ_new > 30L) {
        stop("Encountering a PIRLS error while running the lme4 fitting ",
             "procedure, but cannot fix this automatically anymore. You will ",
             "probably have to tweak lme4 tuning parameters manually (via ",
             "`...`).")
      }
      return(do.call(fit_glmer_callback, c(
        list(formula = formula,
             projpred_formula_no_random = projpred_formula_no_random,
             projpred_random = projpred_random,
             family = family,
             control = control),
        dot_args_retry
      )))
    } else if (grepl("pwrssUpdate did not converge in \\(maxit\\) iterations",
                     as.character(e))) {
      tolPwrss_new <- 10 * control$tolPwrss
      optCtrl_new <- list()
      if (length(control$optimizer) == 0) {
        stop("Unexpected length of `control$optimizer`. Please notify the ",
             "package maintainer.")
      }
      if (any(control$optimizer %in% c("Nelder_Mead", "bobyqa"))) {
        if (length(control$optCtrl$maxfun) > 0) {
          maxfun_new <- 10 * control$optCtrl$maxfun
        } else {
          maxfun_new <- 1e4
        }
        optCtrl_new <- c(optCtrl_new, list(maxfun = maxfun_new))
      }
      if (any(!control$optimizer %in% c("Nelder_Mead", "bobyqa"))) {
        if (length(control$optCtrl$maxit) > 0) {
          maxit_new <- 10 * control$optCtrl$maxit
        } else {
          maxit_new <- 1e4
        }
        optCtrl_new <- c(optCtrl_new, list(maxit = maxit_new))
      }
      if (tolPwrss_new > 1e-4 &&
          (optCtrl_new$maxfun %||% -Inf > 1e7 ||
           optCtrl_new$maxit %||% -Inf > 1e7)) {
        stop("Encountering the ",
             "`pwrssUpdate did not converge in (maxit) iterations` error ",
             "while running the lme4 fitting procedure, but cannot fix this ",
             "automatically anymore. You will probably have to tweak lme4 ",
             "tuning parameters manually (via `...`).")
      }
      return(fit_glmer_callback(
        formula = formula,
        projpred_formula_no_random = projpred_formula_no_random,
        projpred_random = projpred_random,
        family = family,
        control = control_callback(family, tolPwrss = tolPwrss_new,
                                   optCtrl = optCtrl_new),
        ...
      ))
    } else if (getOption("projpred.PQL", FALSE) &&
               grepl("iteration limit reached without convergence",
                     as.character(e))) {
      if (length(control$msMaxIter) > 0 && control$msMaxIter >= 100) {
        stop("Encountering the `iteration limit reached without convergence` ",
             "error while running the MASS::glmmPQL() fitting procedure, but ",
             "cannot fix this automatically anymore. You will probably have ",
             "to tweak MASS::glmmPQL() tuning parameters manually (via `...`).")
      }
      return(fit_glmer_callback(
        formula = formula,
        projpred_formula_no_random = projpred_formula_no_random,
        projpred_random = projpred_random,
        family = family,
        control = control_callback(msMaxIter = 100),
        ...
      ))
    } else if (getOption("projpred.PQL", FALSE) &&
               grepl("false convergence", as.character(e))) {
      if (length(control$niterEM) > 0 && control$niterEM >= 50) {
        stop("Encountering the `false convergence` ",
             "error while running the MASS::glmmPQL() fitting procedure, but ",
             "cannot fix this automatically anymore. You will probably have ",
             "to tweak MASS::glmmPQL() tuning parameters manually (via `...`).")
      }
      return(fit_glmer_callback(
        formula = formula,
        projpred_formula_no_random = projpred_formula_no_random,
        projpred_random = projpred_random,
        family = family,
        control = control_callback(niterEM = 50),
        ...
      ))
    } else if (getOption("projpred.PQL", FALSE) &&
               grepl("fewer observations than random effects",
                     as.character(e))) {
      if (length(control$allow.n.lt.q) > 0 && isTRUE(control$allow.n.lt.q)) {
        stop("Encountering the `fewer observations than random effects` ",
             "error while running the MASS::glmmPQL() fitting procedure, but ",
             "cannot fix this automatically anymore. You will probably have ",
             "to tweak MASS::glmmPQL() tuning parameters manually (via `...`).")
      }
      return(fit_glmer_callback(
        formula = formula,
        projpred_formula_no_random = projpred_formula_no_random,
        projpred_random = projpred_random,
        family = family,
        control = control_callback(allow.n.lt.q = TRUE),
        ...
      ))
    } else {
      stop(e)
    }
  })
}

# Whether glmer_family() renames the binomial and the Poisson family. lme4 <
# 2.1-1 evaluates the log density of these two family names in C++: it rounds
# non-integer binomial responses and weights, and its Poisson objective is
# infinite for non-integer responses (then the group-level parameters stay at
# their start values). lme4 2.0-x estimates a dispersion parameter (sigma())
# for a family with another name. The fit does not use it, and VarCorr() of a
# GLMM does not use it either. gamm4::gamm4() uses it as the scale of `sp`,
# `sig2` and `Vp` of the `gam` part (not of the coefficients); projpred does
# not use these. (lme4 < 2.0-1 scales VarCorr() by sigma(); projpred requires
# lme4 >= 2.0-1.)
lme4_needs_glmer_family <- function() {
  return(utils::packageVersion("lme4") < "2.1.1")
}

# The family that fit_glmer_callback() and fit_gamm_callback() pass to lme4. For
# another family name, lme4 calls the R function `aic` of the family. So for
# the lme4 versions of lme4_needs_glmer_family(), this function renames the
# binomial and the Poisson family and gives them an `aic` with the continuous
# extension of the log density (lgamma() instead of the factorial), as lme4 >=
# 2.1-1 uses. For integer data, `aic` does not change. For lme4 >= 2.1-0,
# `dispersion = 1` marks the dispersion as fixed.
glmer_family <- function(family) {
  if (!isTRUE(family$family %in% c("binomial", "poisson")) ||
      !lme4_needs_glmer_family()) {
    return(family)
  }
  # The terms with a zero count are 0, also for `mu` at the bounds:
  if (family$family == "binomial") {
    family$aic <- function(y, n, mu, wt, dev) {
      m <- if (any(n > 1)) n else wt
      k <- m * y
      ll <- lgamma(m + 1) - lgamma(k + 1) - lgamma(m - k + 1) +
        ifelse(k == 0, 0, k * log(mu)) +
        ifelse(m - k == 0, 0, (m - k) * log1p(-mu))
      -2 * sum(ifelse(m > 0, wt / m, 0) * ll)
    }
  } else {
    family$aic <- function(y, n, mu, wt, dev) {
      -2 * sum(wt * (ifelse(y == 0, 0, y * log(mu)) - mu - lgamma(y + 1)))
    }
  }
  environment(family$aic) <- baseenv()
  family$family <- paste0(family$family, "_projpred")
  family$dispersion <- 1
  return(family)
}

# The control of lme4::glmer() and gamm4::gamm4() for the family from
# glmer_family(). lme4 >= 2.1-0 computes a correction for the estimation of the
# dispersion of a family with another name than "binomial" and "poisson". It is
# not used for a fixed dispersion, but its computation (a QR decomposition) can
# take long or fail. lme4::glmer() passes a plain list to lme4::glmerControl(),
# so the element is added only if glmerControl() has this argument.
glmer_control <- function(control, family) {
  if (family$family %in% c("binomial_projpred", "poisson_projpred") &&
      is.list(control) &&
      "disp_dof_correction" %in% names(formals(lme4::glmerControl))) {
    control$disp_dof_correction <- FALSE
  }
  return(control)
}

# The data for the family from glmer_family(). lme4 accepts a factor response
# (augmented-data projection) only for the family name "binomial". As in
# binomial()$initialize, the first factor level is a failure and all other
# levels are successes. Only a response that is a variable name is converted
# (the response of projpred's submodel formulas is always a name).
glmer_data <- function(data, formula, family) {
  if (!identical(family$family, "binomial_projpred") || is.null(data) ||
      length(formula) != 3 || !is.name(formula[[2]])) {
    return(data)
  }
  y_nm <- as.character(formula[[2]])
  if (is.factor(data[[y_nm]])) {
    y <- data[[y_nm]]
    data[[y_nm]] <- as.numeric(y != levels(y)[1])
  }
  return(data)
}

# Whether the multilevel `formula` has a single scalar group-level term (one
# term after reformulas::findbars(), with one model-matrix column), the case in
# which lme4::glmer() accepts `nAGQ > 1`. `TRUE` also if the number of columns
# cannot be computed (then the refit with a larger `nAGQ` runs).
glmer_scalar_re <- function(formula, data = NULL) {
  bars <- reformulas::findbars(formula)
  if (length(bars) != 1) {
    return(FALSE)
  }
  fml_lhs <- stats::as.formula(call("~", bars[[1]][[2]]))
  environment(fml_lhs) <- environment(formula)
  n_col <- tryCatch(
    ncol(stats::model.matrix(fml_lhs, data = data)),
    error = function(e) NA_integer_
  )
  return(is.na(n_col) || n_col == 1L)
}

# lme4::checkConv() for the lme4 part `fit$mer` of a gamm4::gamm4() fit
# (gamm4::gamm4() does not call it). If the check finds a problem, the result
# goes to `fit$mer@optinfo$conv$lme4` for check_conv_s(). The lower bounds of
# the fixed effects are `-Inf`, and the upper bounds of all parameters are
# `Inf`. As in lme4::lmer() and lme4::glmer() with the default `calc.derivs`,
# there is no check if the number of observations is at least
# `check.conv.nobsmax` or the number of parameters is at least
# `check.conv.nparmax`. The differences from lme4::checkConv() are:
# * The Hessian is not checked. The smoothing parameters are variance
#   parameters of `fit$mer`, and the finite-difference Hessian of large
#   variance parameters is too inexact.
# * If the scaled gradient cannot be evaluated (Hessian not positive definite,
#   or `NA`), the unscaled gradient is used (lme4::checkConv() gives "unable to
#   evaluate scaled gradient").
# * A fit at a boundary (singular fit) gets no message and no result.
# * `check.conv.grad$relTol` is not used.
# * The action "message" of `check.conv.grad` gives a warning
#   (lme4::checkConv() gives an error).
# * The message gives the index of the largest gradient component
#   (lme4::checkConv() always gives component 1) and no help text.
gamm_check_conv <- function(fit, control) {
  mer <- fit$mer
  ctrl <- control$checkConv
  derivs <- if (inherits(mer, "merMod")) mer@optinfo$derivs
  if (is.null(derivs) || is.null(ctrl) || !is.null(mer@optinfo$conv$lme4)) {
    return(fit)
  }
  coefs <- mer@optinfo$val
  lbound <- c(mer@lower, rep(-Inf, length(coefs) - length(mer@lower)))
  if (min(coefs - lbound) < (ctrl$check.conv.singular$tol %||% 1e-4) ||
      nrow(mer@frame) >= (ctrl$check.conv.nobsmax %||% Inf) ||
      length(coefs) >= (ctrl$check.conv.nparmax %||% Inf)) {
    return(fit)
  }
  grad <- derivs$gradient
  ctrl_grad <- ctrl$check.conv.grad
  if (anyNA(grad)) {
    # As in lme4::checkConv(), without a warning:
    cc <- list(code = -5L, messages = "Gradient contains NAs")
  } else {
    if (is.null(ctrl_grad$tol) || identical(ctrl_grad$action, "ignore")) {
      return(fit)
    }
    scgrad <- tryCatch(solve(chol(derivs$Hessian), grad),
                       error = function(e) NULL)
    mingrad <- abs(grad)
    if (!is.null(scgrad) && !anyNA(scgrad)) {
      mingrad <- pmin(abs(scgrad), mingrad)
    }
    if (max(mingrad) <= ctrl_grad$tol) {
      return(fit)
    }
    cc <- list(code = -1L, messages = sprintf(
      "Model failed to converge with max|grad| = %g (tol = %g, component %d)",
      max(mingrad), ctrl_grad$tol, which.max(mingrad)
    ))
    if (identical(ctrl_grad$action, "stop")) {
      stop(cc$messages, call. = FALSE)
    }
    warning(cc$messages, call. = FALSE)
  }
  mer@optinfo$conv$lme4 <- cc
  fit$mer <- mer
  return(fit)
}

# Helper function for fit_glmer_callback() and fit_gamm_callback() to get the
# appropriate control options depending on the family:
control_callback <- function(family, ...) {
  if (getOption("projpred.PQL", FALSE)) {
    return(nlme::lmeControl(...))
  } else if (family$family == "gaussian" && family$link == "identity" &&
             getOption("projpred.gaussian_not_as_generalized", TRUE)) {
    return(lme4::lmerControl(...))
  } else {
    # Use BOBYQA in both stages of lme4::glmer() unless the caller sets an
    # optimizer. lme4's default for stage 2, Nelder-Mead, needs more deviance
    # evaluations.
    ctrl_args <- list(...)
    if (is.null(ctrl_args[["optimizer"]])) ctrl_args[["optimizer"]] <- "bobyqa"
    return(do.call(lme4::glmerControl, ctrl_args))
  }
}

## Augmented-data projection ----------------------------------------------

divmin_augdat <- function(
    formula,
    data,
    family,
    weights,
    projpred_var,
    projpred_ws_aug,
    verbose_divmin,
    throw_warn_sdivmin = getOption("projpred.warn_proj_drawwise", TRUE),
    do_check_conv = getOption("projpred.check_convergence", TRUE),
    ...
) {
  trms_all <- extract_terms_response(formula)
  has_grp <- length(trms_all$group_terms) > 0
  projpred_formula_no_random <- NA
  projpred_random <- NA
  if (family$family == "binomial") {
    # Switch back to the traditionally extended binomial family (so that the
    # original link and inverse-link functions are used, for example):
    family <- extend_family(
      get(family$family, mode = "function")(link = family$link)
    )
    if (!has_grp) {
      sdivmin <- get(getOption("projpred.glm_fitter", "fit_glm_ridge_callback"),
                     mode = "function")
      if (getOption("projpred.glm_fitter", "fit_glm_ridge_callback") ==
          "fit_glm_ridge_callback") {
        # glm_ridge() cannot handle `factor` responses:
        response_name <- extract_terms_response(formula)$response
        stopifnot(is.factor(data[[response_name]]))
        data[[response_name]] <- as.integer(data[[response_name]]) - 1L
      }
    } else {
      sdivmin <- fit_glmer_callback
      if (getOption("projpred.PQL", FALSE)) {
        formula_random <- split_formula_random_gamm4(formula)
        projpred_formula_no_random <- formula_random$formula
        projpred_random <- formula_random$random
      }
    }
  } else if (family$family %in% c("cumulative", "cumulative_rstanarm")) {
    if (!has_grp) {
      sdivmin <- fit_cumul
    } else {
      sdivmin <- fit_cumul_mlvl
    }
  } else if (family$family == "categorical") {
    if (!has_grp) {
      sdivmin <- fit_categ
    } else {
      sdivmin <- fit_categ_mlvl
      formula_random <- split_formula_random_gamm4(formula)
      projpred_formula_no_random <- formula_random$formula
      projpred_random <- formula_random$random
    }
  } else {
    stop("Family `", family$family, "` is not supported by divmin_augdat().")
  }

  # Offsets (see proj_to_submodl()): one per observation, so they are repeated
  # for the augmented rows. The fitters get them as argument `offset`:
  dot_args <- list(...)
  offset <- dot_args[["offset"]]
  dot_args[["offset"]] <- NULL
  if (isTRUE(any(offset != 0))) {
    if (family$family == "categorical") {
      stop("Currently, offsets are not supported in case of the ",
           "brms::categorical() family.", call. = FALSE)
    }
    if (family$family == "binomial") {
      check_offs_fitter(offset, has_grp = has_grp, has_add = FALSE)
    }
    if (!is.data.frame(data) || nrow(data) %% length(offset) != 0) {
      stop("The number of augmented rows is not a multiple of the number of ",
           "offsets.")
    }
    offset <- rep(offset, times = nrow(data) / length(offset))
  } else {
    offset <- NULL
  }

  # Coerce augmented-data matrices to ordinary matrices and augmented-length
  # vectors to ordinary vectors so that external packages may subset as usual:
  projpred_ws_aug <- unclass(projpred_ws_aug)
  attr(projpred_ws_aug, "ndiscrete") <- NULL

  # Remove the rows of the observations with weight 0 (in validated LOO CV, the
  # left-out observation) in all response categories before the submodel
  # fitters. mclogit::mblogit() uses the predictor values of rows with weight
  # 0, and MASS::polr() gives no coefficient for a factor level that only these
  # rows have. The augmented data hold all observations for the first category,
  # then all for the second, and so on. If the sizes do not match (not in
  # projpred's own calls), nothing is removed.
  lost_lvls <- NULL
  if (is.data.frame(data) && length(weights) > 0 &&
      any(weights == 0) && nrow(data) %% length(weights) == 0 &&
      nrow(data) == nrow(projpred_ws_aug)) {
    keep <- rep(weights != 0, times = nrow(data) / length(weights))
    lost_lvls <- lost_levels(data, keep = keep, formula = formula)
    data <- drop_lost_levels(data[keep, , drop = FALSE], lost_lvls)
    projpred_ws_aug <- projpred_ws_aug[keep, , drop = FALSE]
    if (!is.null(offset)) {
      offset <- offset[keep]
    }
  }
  dot_args[["offset"]] <- offset

  # Cumulative-link submodels without group-level terms: all draws in one C++
  # call (see cumul_native_multi()):
  if (identical(sdivmin, fit_cumul)) {
    outdmin <- cumul_native_multi(formula, data = data, family = family,
                                  ws_aug = projpred_ws_aug,
                                  dot_args = dot_args)
    if (!is.null(outdmin)) {
      check_conv(outdmin, rep(0L, length(outdmin)), do_check = do_check_conv)
      attr(outdmin, "projpred_lost_lvls") <- lost_lvls
      return(outdmin)
    }
  }

  # Multinomial-logit submodels without group-level terms: all draws in one C++
  # call (see categ_native_multi()):
  if (identical(sdivmin, fit_categ)) {
    outdmin <- categ_native_multi(formula, data = data, family = family,
                                  ws_aug = projpred_ws_aug,
                                  dot_args = dot_args)
    if (!is.null(outdmin)) {
      check_conv(outdmin, rep(0L, length(outdmin)), do_check = do_check_conv)
      attr(outdmin, "projpred_lost_lvls") <- lost_lvls
      return(outdmin)
    }
  }

  prll_prj_trigger <- getOption("projpred.parallel_proj_trigger", Inf)
  # The backend of the parallel case (`NULL` without parallel workers):
  backend <- if (ncol(projpred_ws_aug) >= prll_prj_trigger) {
    par_backend(warn_once = TRUE)
  }
  if (is.null(backend)) {
    # Sequential case. sdivmin() with the offsets of the augmented rows instead
    # of the offsets in `...` (a call with the arguments evaluated, as from
    # do.call(), would give long calls in the captured warnings):
    sdivmin_offs <- function(..., offset) {
      if (is.null(dot_args[["offset"]])) {
        return(sdivmin(...))
      }
      return(sdivmin(..., offset = dot_args[["offset"]]))
    }
    if (verbose_divmin) {
      pb <- utils::txtProgressBar(min = 0, max = ncol(projpred_ws_aug),
                                  style = 3, initial = 0, file = stderr())
      on.exit(close(pb))
    }
    outdmin <- lapply(seq_len(ncol(projpred_ws_aug)), function(s) {
      if (verbose_divmin) {
        on.exit(utils::setTxtProgressBar(pb, s))
      }
      mssgs_warns_capt <- capt_mssgs_warns(
        soutdmin <- sdivmin_offs(
          formula = formula,
          data = data,
          family = family,
          weights = projpred_ws_aug[, s],
          projpred_formula_no_random = projpred_formula_no_random,
          projpred_random = projpred_random,
          ...
        )
      )
      return(nlist(soutdmin = strip_call_data(soutdmin), mssgs_warns_capt))
    })
  } else {
    # Parallel case. The projection of one draw, in an environment with only
    # the objects that it uses (see fun_with_objs()) and the projpred
    # namespace as parent.
    # The option of the Laplace fit (see mlvl_laplace() and
    # mlvl_laplace_cumul()), read in this R process:
    if (identical(sdivmin, fit_glmer_callback) ||
        identical(sdivmin, fit_cumul_mlvl)) {
      dot_args$mlvl_laplace <- getOption("projpred.mlvl_laplace", TRUE)
    }
    one_draw <- fun_with_objs(function(projpred_w_aug_s) {
      mssgs_warns_capt <- capt_mssgs_warns(
        soutdmin <- do.call(
          sdivmin,
          c(list(formula = formula,
                 data = data,
                 family = family,
                 weights = as.vector(projpred_w_aug_s),
                 projpred_formula_no_random = projpred_formula_no_random,
                 projpred_random = projpred_random),
            dot_args)
        )
      )
      return(nlist(soutdmin = strip_call_data(soutdmin), mssgs_warns_capt))
    }, c("sdivmin", "formula", "data", "family", "projpred_formula_no_random",
         "projpred_random", "dot_args"))
    ws_draws <- lapply(seq_len(ncol(projpred_ws_aug)), function(s) {
      projpred_ws_aug[, s]
    })
    outdmin <- par_lapply(ws_draws, one_draw, .backend = backend,
                          .progress = verbose_divmin)
  }
  mssgs_warns_capts <- lapply(outdmin, "[[", "mssgs_warns_capt")
  outdmin <- lapply(outdmin, "[[", "soutdmin")
  mssgs_warns_capts <- lapply(mssgs_warns_capts, function(mssgs_warns_capt) {
    mssgs_warns_capt <- rm_warn_headers(mssgs_warns_capt)
    # For MASS::polr():
    mssgs_warns_capt <- grep("non-integer #successes in a binomial glm!$",
                             mssgs_warns_capt, value = TRUE, invert = TRUE)
    # For ordinal::clmm():
    mssgs_warns_capt <- grep(paste("Using formula\\(x\\) is deprecated when x",
                                   "is a character vector of length > 1\\.$"),
                             mssgs_warns_capt, value = TRUE, invert = TRUE)
    # For ordinal::clmm():
    mssgs_warns_capt <- grep(
      "Consider formula\\(paste\\(x, collapse = .*\\)\\) instead\\.$",
      mssgs_warns_capt, value = TRUE, invert = TRUE
    )
    return(mssgs_warns_capt)
  })
  warn_prj_drawwise(mssgs_warns_capts, throw_warn = throw_warn_sdivmin)
  check_conv(outdmin, lengths(mssgs_warns_capts), do_check = do_check_conv)
  attr(outdmin, "projpred_lost_lvls") <- lost_lvls
  return(outdmin)
}

# Use MASS::polr() to fit submodels for the brms::cumulative() family. The
# offsets `offset` (`NULL` for none) enter the fit as an offset term of the
# formula; the predictions of the fit do not use them (see below).
fit_cumul <- function(formula, data, family, weights, offset = NULL, ...) {
  # Argument `weights` of MASS::polr() expects a column name (as a symbol):
  if ("projpred_internal_w_aug" %in% names(data)) {
    stop("Need to write to column `projpred_internal_w_aug` of `data`, but ",
         "that column already exists. Please rename this column in `data` and ",
         "try again.")
  }
  stopifnot(length(weights) == nrow(data))
  data$projpred_internal_w_aug <- weights
  formula_fit <- formula
  if (!is.null(offset)) {
    if (offs_aug_nm() %in% names(data)) {
      stop("Need to write to column `", offs_aug_nm(), "` of `data`, but ",
           "that column already exists. Please rename this column in `data` ",
           "and try again.")
    }
    stopifnot(length(offset) == nrow(data))
    data[[offs_aug_nm()]] <- offset
    formula_fit[[3]] <- call("+", formula[[3]],
                             call("offset", as.name(offs_aug_nm())))
  }
  # Exclude arguments from `...` which cannot be passed to MASS::polr():
  dot_args <- list(...)
  dot_args <- dot_args[intersect(
    names(dot_args),
    c(methods::formalArgs(MASS::polr),
      methods::formalArgs(stats::optim))
  )]
  # Adapt `link`:
  link_nm <- family$link
  if (link_nm == "logit") {
    link_nm <- "logistic"
  } else if (link_nm == "probit_approx") {
    link_nm <- "probit"
  }
  # Call the submodel fitter:
  fitobj <- try(do.call(MASS::polr, c(
    list(formula = formula_fit,
         data = data,
         weights = quote(projpred_internal_w_aug),
         model = FALSE,
         method = link_nm),
    dot_args
  )), silent = TRUE)
  if (inherits(fitobj, "try-error") &&
      grepl(paste("initial value in 'vmmin' is not finite",
                  "attempt to find suitable starting values failed",
                  sep = "|"),
            attr(fitobj, "condition")$message)) {
    # Try to fix this automatically by specifying `start` values (the check for
    # the intercept being present is just performed to show that *by
    # construction*, we expect an intercept here; later code might be general
    # enough to deal with a missing intercept, but that's not the point).
    stopifnot(attr(terms(formula), "intercept") == 1)
    ncoefs <- ncol(model.matrix(formula, data = data)) -
      attr(terms(formula), "intercept")
    start_coefs <- rep(0, ncoefs)
    ncats <- length(unique(eval_lhs(formula = formula, data = data)))
    nthres <- ncats - 1L
    # Start with thresholds which imply equal probabilities for the response
    # categories (shifted by the weighted mean offset):
    start_thres <- linkfun_raw(seq_len(nthres) / ncats, link_nm = link_nm)
    if (!is.null(offset)) {
      start_thres <- start_thres + sum(weights * offset) / sum(weights)
    }
    fitobj <- do.call(MASS::polr, c(
      list(formula = formula_fit,
           data = data,
           weights = quote(projpred_internal_w_aug),
           model = FALSE,
           method = link_nm,
           start = c(start_coefs, start_thres)),
      dot_args
    ))
  } else if (inherits(fitobj, "try-error")) {
    stop(attr(fitobj, "condition")$message)
  }
  if (!is.null(offset)) {
    # predict.polr() does not add the offsets, but it needs their column in new
    # data. The terms without the offset term do not:
    fitobj$terms <- attr(model.frame(formula, data = data), "terms")
  }
  return(fitobj)
}

# Fits the cumulative-link submodels of all draws in one C++ call
# (cumul_fit_multi_c()) with the objective of MASS::polr(), instead of one
# fit_cumul() call per draw. The augmented data hold C copies of the n
# observations (one per response category), so this builds the model matrix
# once, and the augmented weights of each draw form an n x C matrix. Newton
# iterations replace the BFGS iterations of polr(), so the estimates agree with
# those of polr() up to its convergence tolerance. The returned `polr` objects
# hold the elements that predict.polr() (with `newdata`), coef() and
# check_conv_s() use, without `fitted.values` and `lp`. Returns `NULL` for other
# cases; divmin_augdat() then calls fit_cumul() per draw. Global option
# `projpred.augdat_native = FALSE` switches this off.
cumul_native_multi <- function(formula, data, family, ws_aug, dot_args) {
  if (!getOption("projpred.augdat_native", TRUE)) {
    return(NULL)
  }
  # fit_cumul() passes these arguments on to MASS::polr(); they are not
  # reproduced here:
  if (length(intersect(names(dot_args),
                       c(methods::formalArgs(MASS::polr),
                         methods::formalArgs(stats::optim))))) {
    return(NULL)
  }
  method <- family$link
  if (method == "logit") {
    method <- "logistic"
  } else if (method == "probit_approx") {
    method <- "probit"
  }
  link_code <- match(method, c("logistic", "probit", "loglog", "cloglog",
                               "cauchit"))
  if (is.na(link_code)) {
    return(NULL)
  }
  # As in MASS::polr():
  mfr <- model.frame(formula, data = data)
  if (nrow(mfr) != nrow(data) || !is.null(model.offset(mfr))) {
    return(NULL)
  }
  trms <- attr(mfr, "terms")
  x <- model.matrix(trms, mfr)
  cons <- attr(x, "contrasts")
  xint <- match("(Intercept)", colnames(x), nomatch = 0L)
  if (xint == 0L) {
    return(NULL)
  }
  x <- x[, -xint, drop = FALSE]
  y <- model.response(mfr)
  if (!is.factor(y)) {
    return(NULL)
  }
  lev <- levels(y)
  ncat <- length(lev)
  n <- nrow(x) %/% ncat
  ws_aug <- as.matrix(ws_aug)
  # The augmented data have to be C copies of the n observations, in the order
  # of the response categories:
  if (ncat < 3L || n * ncat != nrow(x) || nrow(ws_aug) != nrow(x) ||
      !identical(as.integer(y), rep(seq_len(ncat), each = n)) ||
      !all(is.finite(ws_aug)) || any(ws_aug < 0)) {
    return(NULL)
  }
  x1 <- x[seq_len(n), , drop = FALSE]
  # Non-finite predictor values go to polr() (the C++ fitter returns a
  # non-converged fit for them):
  if (!all(is.finite(x1)) ||
      (ncol(x1) > 0 &&
       !isTRUE(all(x == x1[rep(seq_len(n), ncat), , drop = FALSE])))) {
    return(NULL)
  }
  # The offsets (see divmin_augdat()) have to be the same in all response
  # categories. The predictions of the fits do not use them:
  offset_aug <- dot_args[["offset"]]
  if (is.null(offset_aug)) {
    offset_1 <- rep(0, n)
  } else {
    offset_1 <- offset_aug[seq_len(n)]
    if (length(offset_aug) != nrow(x) || !all(is.finite(offset_aug)) ||
        !isTRUE(all(offset_aug == rep(offset_1, ncat)))) {
      return(NULL)
    }
  }
  nprj <- ncol(ws_aug)
  out <- cumul_fit_multi_c(
    unname(x1), matrix(ws_aug, nrow = n), ncat, as.numeric(offset_1),
    link_code, thresh = 1e-12, maxit = 100L
  )
  xlvls <- .getXlevels(trms, mfr)
  zeta_nms <- paste(lev[-ncat], lev[-1L], sep = "|")
  pc <- ncol(x1)
  # As in polr(), also for a submodel without predictors:
  beta_nms <- colnames(x1) %||% character()
  return(lapply(seq_len(nprj), function(s) {
    beta <- setNames(out$beta[, s], beta_nms)
    zeta <- setNames(out$zeta[, s], zeta_nms)
    wsum <- sum(ws_aug[, s])
    structure(
      list(coefficients = beta, zeta = zeta, deviance = 2 * out$loss[s],
           lev = lev, terms = trms, df.residual = wsum - pc - (ncat - 1L),
           edf = pc + ncat - 1L, n = wsum, nobs = wsum,
           call = quote(projpred_cumul_fit()), method = method,
           convergence = out$convergence[s],
           niter = c(f.evals = out$niter[s], g.evals = out$niter[s]),
           contrasts = cons, xlevels = xlvls),
      class = "polr"
    )
  }))
}

# Fit multilevel submodels for the brms::cumulative() family: projpred's own
# Laplace fit for a single group-level intercept term, else ordinal::clmm().
# The fits use the offsets `offset` (`NULL` for none); their predictions do not
# (see subprd_augdat()).
fit_cumul_mlvl <- function(formula, data, family, weights, offset = NULL,
                           mlvl_laplace = getOption("projpred.mlvl_laplace",
                                                    TRUE),
                           ...) {
  # Argument `weights` of ordinal::clmm() expects a column name (as a symbol):
  if ("projpred_internal_w_aug" %in% names(data)) {
    stop("Need to write to column `projpred_internal_w_aug` of `data`, but ",
         "that column already exists. Please rename this column in `data` and ",
         "try again.")
  }
  stopifnot(length(weights) == nrow(data))
  # Exclude arguments from `...` which cannot be passed to ordinal::clmm():
  dot_args <- list(...)
  dot_args <- dot_args[intersect(
    names(dot_args),
    c(methods::formalArgs(ordinal::clmm),
      methods::formalArgs(ordinal::clm.control),
      if (requireNamespace("ucminf", quietly = TRUE)) {
        methods::formalArgs(ucminf::ucminf)
      } else {
        character()
      },
      methods::formalArgs(stats::nlminb),
      methods::formalArgs(stats::optim))
  )]
  # A single `(1 | <group>)` term and no arguments for ordinal::clmm() or its
  # optimizers: projpred's own Laplace fit (see mlvl_laplace_cumul()), with
  # ordinal::clmm() as the fallback if it does not converge (the fallback fit
  # is converted to the same class):
  if (isTRUE(mlvl_laplace) && !length(dot_args)) {
    fit <- mlvl_laplace_cumul(formula, data = data, family = family,
                              weights = weights, offset = offset)
    if (!is.null(fit)) {
      if (fit$convergence == 0) return(fit)
      fit_clmm <- fit_cumul_mlvl(formula, data = data, family = family,
                                 weights = weights, offset = offset,
                                 mlvl_laplace = FALSE, ...)
      return(mlvl_cumul_from_clmm(fit_clmm, formula, failed = fit))
    }
  }
  data$projpred_internal_w_aug <- weights
  # clmm() has no analytic gradient, so its default optimizer nlminb() spends
  # most objective evaluations on finite-difference gradients.  ucminf() with
  # forward differences needs fewer evaluations and gives the same fits within
  # the optimizer tolerance.  clmm() can use ucminf() only for a single
  # `(1 | <group>)` term.  Use it then, unless the caller chose an optimizer:
  bars <- reformulas::findbars(formula)
  use_ucminf <- is.null(dot_args[["method"]]) &&
    is.null(dot_args[["control"]]) && length(bars) == 1 &&
    identical(bars[[1]][[2]], 1)
  # Since ordinal::clmm() sometimes seems to have issues with formulas lacking
  # an intercept, add it here (note that this is a quite "hacky" solution;
  # perhaps reformulate() could be used instead):
  stopifnot(attr(terms(formula), "intercept") == 1)
  # The offsets: an offset term of the formula (ordinal::clmm() has no argument
  # for them). clmm() gives the model frame of the full formula the terms of
  # the fixed-effects formula, so the offset term must come before the
  # group-level terms (ordinal 2026.7.26); it comes first.
  # ordinal:::predict.clm() adds the offsets of new data, so subprd_augdat()
  # sets this column to 0 there:
  offs_term <- ""
  if (!is.null(offset)) {
    if (offs_aug_nm() %in% names(data)) {
      stop("Need to write to column `", offs_aug_nm(), "` of `data`, but ",
           "that column already exists. Please rename this column in `data` ",
           "and try again.")
    }
    stopifnot(length(offset) == nrow(data))
    data[[offs_aug_nm()]] <- offset
    offs_term <- paste0("offset(", offs_aug_nm(), ") + ")
  }
  formula[[3]] <- str2lang(paste0(offs_term, "1 + ",
                                  as.character(formula)[[3]]))
  # Adapt `link`:
  link_nm <- family$link
  if (link_nm == "probit_approx") {
    link_nm <- "probit"
  }
  # clmm() with a single `(1 | <group>)` term uses C code that swaps the links
  # "cloglog" and "loglog" (ordinal 2025.12.29, 2026.7-26).  Use its R code
  # (`useMatrix = TRUE` overrides `control`); this excludes ucminf().
  if (link_nm %in% c("cloglog", "loglog")) {
    dot_args$useMatrix <- TRUE
    use_ucminf <- FALSE
  }
  # Call the submodel fitter:
  fit_clmm <- function(dot_args) {
    fitobj <- do.call(ordinal::clmm, c(
      list(formula = formula,
           data = data,
           weights = quote(projpred_internal_w_aug),
           contrasts = NULL,
           Hess = FALSE,
           model = FALSE,
           link = link_nm),
      dot_args
    ))
    # Needed for the ordinal:::predict.clm() workaround (the value `"negative"`
    # is the default, see `?ordinal::clm.control`):
    fitobj$control$sign.location <- "negative"
    return(fitobj)
  }
  if (use_ucminf) {
    # If ucminf() fails or does not converge, refit with the nlminb() default:
    return(fit_with_fallback(
      function() fit_clmm(c(dot_args, list(method = "ucminf",
                                           grad = "forward"))),
      function() fit_clmm(dot_args),
      accept = check_conv_s
    ))
  }
  return(fit_clmm(dot_args))
}

# Return `fit_first()` if it gives no error and `accept()` returns `TRUE` for
# its result; then signal its warnings and messages again.  Otherwise return
# `fit_second()`, without the warnings and messages of `fit_first()`.
fit_with_fallback <- function(fit_first, fit_second, accept) {
  conds <- list()
  keep_cond <- function(cnd, restart) {
    conds[[length(conds) + 1L]] <<- cnd
    invokeRestart(restart)
  }
  res <- try(withCallingHandlers(
    fit_first(),
    warning = function(w) keep_cond(w, "muffleWarning"),
    message = function(m) keep_cond(m, "muffleMessage")
  ), silent = TRUE)
  if (!inherits(res, "try-error") && isTRUE(accept(res))) {
    for (cnd in conds) {
      if (inherits(cnd, "warning")) warning(cnd) else message(cnd)
    }
    return(res)
  }
  return(fit_second())
}

# Use nnet::multinom() to fit submodels for the brms::categorical() family:
fit_categ <- function(formula, data, family, weights, ...) {
  # Exclude arguments from `...` which cannot be passed to nnet::multinom():
  dot_args <- list(...)
  dot_args <- dot_args[intersect(
    names(dot_args),
    c(methods::formalArgs(nnet::multinom),
      methods::formalArgs(nnet::nnet))
  )]
  # Adapt `link`:
  link_nm <- family$link
  if (link_nm != "logit") {
    abort_no_call(paste0(
      "For the brms::categorical() family, projpred only supports the ",
      "logit link."
    ))
  }
  # Handle offsets (but note that currently, offsets in the submodel fitter are
  # unexpected; this case could only occur in `test_div_minimizer.R`):
  trms <- terms(formula, data = data)
  offs_attr <- attr(trms, "offset")
  if (length(offs_attr)) {
    mfr <- model.frame(formula = formula, data = data)
    offs_obj <- model.offset(mfr)
    if (is.null(dim(offs_obj))) {
      # Recycle the vector of offsets to a matrix with number of columns equal
      # to the number of response categories:
      resp_vec <- model.response(mfr)
      ncats <- length(unique(resp_vec))
      offs_mat <- matrix(offs_obj, nrow = nrow(data), ncol = ncats)
      offs_nm <- as.character(attr(trms, "variables")[[offs_attr + 1L]][[2]])
      data[[offs_nm]] <- offs_mat
    }
  }
  # Call the submodel fitter:
  out_capt <- utils::capture.output(
    fitobj <- do.call(nnet::multinom, c(
      list(formula = formula,
           data = data,
           weights = weights),
      dot_args
    ))
  )
  if (utils::tail(out_capt, 1) != "converged") {
    warning(
      "Could not find the string \"converged\" at the end of the `stdout` ",
      "output from the nnet::multinom() submodel fit, so perhaps this fitting ",
      "procedure did not converge."
    )
  }
  return(fitobj)
}

# Fits the multinomial-logit submodels of all draws in one C++ call
# (categ_fit_multi_c()) with the objective of nnet::multinom(), instead of one
# fit_categ() call per draw. Like cumul_native_multi(), it builds the model
# matrix once and uses the augmented weights as an n x C matrix. Newton
# iterations replace the BFGS iterations of nnet::multinom() (by default at
# most 100), so the estimates agree with those of nnet::multinom() up to its
# convergence tolerance. The returned objects are copies of one `multinom`
# object (from nnet::multinom() with `maxit = 0`) with the weights, the
# objective and the fitted values of each draw. Returns `NULL` for other cases;
# divmin_augdat() then calls fit_categ() per draw. Global option
# `projpred.augdat_native = FALSE` switches this off.
categ_native_multi <- function(formula, data, family, ws_aug, dot_args) {
  if (!getOption("projpred.augdat_native", TRUE) || family$link != "logit") {
    return(NULL)
  }
  # fit_categ() passes these arguments on to nnet::multinom(); they are not
  # reproduced here:
  if (length(intersect(names(dot_args),
                       c(methods::formalArgs(nnet::multinom),
                         methods::formalArgs(nnet::nnet))))) {
    return(NULL)
  }
  mfr <- model.frame(formula, data = data)
  if (nrow(mfr) != nrow(data) || !is.null(model.offset(mfr))) {
    return(NULL)
  }
  trms <- attr(mfr, "terms")
  x <- model.matrix(trms, mfr)
  y <- model.response(mfr)
  if (!is.factor(y)) {
    return(NULL)
  }
  lev <- levels(y)
  ncat <- length(lev)
  n <- nrow(x) %/% ncat
  ws_aug <- as.matrix(ws_aug)
  # The augmented data have to be C copies of the n observations, in the order
  # of the response categories:
  if (ncat < 3L || n * ncat != nrow(x) || nrow(ws_aug) != nrow(x) ||
      !identical(as.integer(y), rep(seq_len(ncat), each = n)) ||
      !all(is.finite(ws_aug)) || any(ws_aug < 0)) {
    return(NULL)
  }
  x1 <- x[seq_len(n), , drop = FALSE]
  # Non-finite predictor values go to nnet::multinom():
  if (!all(is.finite(x1)) ||
      !isTRUE(all(x == x1[rep(seq_len(n), ncat), , drop = FALSE]))) {
    return(NULL)
  }
  # The template object (no iterations, so its weights are the zero start
  # values):
  tmpl <- do.call(nnet::multinom, list(formula = formula, data = data,
                                       weights = ws_aug[, 1], maxit = 0,
                                       trace = FALSE))
  if (!identical(tmpl$vcoefnames, colnames(x1)) || tmpl$n[3L] != ncat ||
      length(tmpl$wts) != ncat * (ncol(x1) + 1L)) {
    return(NULL)
  }
  icpt <- match("(Intercept)", colnames(x1), nomatch = 0L) - 1L
  nprj <- ncol(ws_aug)
  out <- categ_fit_multi_c(unname(x1), matrix(ws_aug, nrow = n), ncat, icpt,
                           thresh = 1e-12, maxit = 100L)
  y_ind <- diag(ncat)[as.integer(y), , drop = FALSE]
  dimnames(y_ind) <- dimnames(tmpl$fitted.values)
  idx_aug <- rep(seq_len(n), ncat)
  idx_rows <- seq_len(n)
  # A loop instead of lapply() with an anonymous function, which the byte
  # compiler would compile again for each projection:
  outdmin <- vector("list", nprj)
  for (s in seq_len(nprj)) {
    coef_s <- out$coef[, , s]
    dim(coef_s) <- dim(out$coef)[1:2]
    # Weights as nnet::multinom() stores them (see nnet:::coef.multinom()):
    # one row per category, the first column and the first row (reference
    # category) zero:
    wts_mat <- matrix(0, ncat, ncol(x1) + 1L)
    wts_mat[-1L, -1L] <- t(coef_s)
    eta <- cbind(0, x1 %*% coef_s)
    eta_max <- eta[cbind(idx_rows, max.col(eta, ties.method = "first"))]
    prbs <- exp(eta - eta_max)
    prbs <- prbs / rowSums(prbs)
    fitted_s <- prbs[idx_aug, , drop = FALSE]
    dimnames(fitted_s) <- dimnames(tmpl$fitted.values)
    fit_s <- tmpl
    fit_s$wts <- as.vector(t(wts_mat))
    fit_s$value <- out$loss[s]
    fit_s$deviance <- 2 * out$loss[s]
    fit_s$AIC <- fit_s$deviance + 2 * fit_s$edf
    fit_s$convergence <- out$convergence[s]
    fit_s$weights <- ws_aug[, s]
    fit_s$fitted.values <- fitted_s
    fit_s$residuals <- y_ind - fitted_s
    fit_s$call <- quote(projpred_categ_fit())
    outdmin[[s]] <- fit_s
  }
  return(outdmin)
}

# Use mclogit::mblogit() to fit multilevel submodels for the brms::categorical()
# family:
fit_categ_mlvl <- function(formula, projpred_formula_no_random,
                           projpred_random, data, family, weights, ...) {
  # Exclude arguments from `...` which cannot be passed to mclogit::mblogit():
  dot_args <- list(...)
  dot_args <- dot_args[intersect(
    names(dot_args),
    c(methods::formalArgs(mclogit::mblogit),
      methods::formalArgs(mclogit::mmclogit.control))
  )]
  # Adapt `link`:
  link_nm <- family$link
  if (link_nm != "logit") {
    abort_no_call(paste0(
      "For the brms::categorical() family, projpred only supports the ",
      "logit link."
    ))
  }
  # repair_re() and get_subparams() for `mmblogit` objects need one covariance
  # matrix per group-level term over all latent categories:
  if (!is.null(dot_args$catCov)) {
    cat_cov <- match.arg(dot_args$catCov, c("free", "diagonal", "single"))
    if (cat_cov != "free") {
      abort_no_call(paste0(
        "For multilevel submodels of the brms::categorical() family, ",
        "projpred only supports `catCov = \"free\"`."
      ))
    }
    # categ_pql_fit() fits this model:
    dot_args$catCov <- NULL
  }
  # Handle offsets (but note that currently, offsets in the submodel fitter are
  # unexpected; this case could only occur in `test_div_minimizer.R`):
  trms <- terms(projpred_formula_no_random, data = data)
  offs_attr <- attr(trms, "offset")
  if (length(offs_attr)) {
    # It is not clear whether mclogit::mblogit() supports offsets correctly (but
    # currently, offsets are unexpected here anyway):
    warning("Offsets for a multilevel submodel of a brms::categorical() ",
            "reference model are currently experimental.")
    mfr <- model.frame(formula = projpred_formula_no_random, data = data)
    offs_obj <- model.offset(mfr)
    if (is.null(dim(offs_obj))) {
      # Recycle the vector of offsets to a matrix with number of columns equal
      # to the number of response categories:
      resp_vec <- model.response(mfr)
      ncats <- length(unique(resp_vec))
      offs_mat <- matrix(offs_obj, nrow = nrow(data), ncol = ncats)
      offs_nm <- as.character(attr(trms, "variables")[[offs_attr + 1L]][[2]])
      data[[offs_nm]] <- offs_mat
    }
  }
  # Strip parentheses from group-level terms:
  random_trms <- labels(terms(projpred_random))
  if (utils::packageVersion("mclogit") < "0.9" && length(random_trms) > 1) {
    stop("'mclogit' versions < 0.9 can only handle a single group-level term.")
  }
  random_fmls <- lapply(random_trms, function(random_trm) {
    as.formula(paste("~", random_trm))
  })
  # Contrasts of the factors in the group-level terms, for repair_re.mmblogit():
  re_ctrs <- re_contrasts(data, projpred_random)
  # Use categ_pql_fit() unless there are offsets, global option
  # `projpred.categ_mlvl_mblogit` is `TRUE`, or `...` has mblogit() settings
  # that categ_pql_fit() does not support.  In mclogit's PQL algorithm,
  # `avoid.increase` and `break.on.infinite` have no effect, and `trace` and
  # `trace.inner` only print the iterations:
  pql_args <- c("epsilon", "maxit", "maxit.inner")
  no_effect_args <- c("trace", "trace.inner", "avoid.increase",
                      "break.on.infinite")
  break_args <- c("break.on.increase", "break.on.negative")
  if (!getOption("projpred.categ_mlvl_mblogit", FALSE) && !length(offs_attr) &&
      all(names(dot_args) %in% c(pql_args, no_effect_args, break_args)) &&
      !any(vapply(dot_args[intersect(names(dot_args), break_args)],
                  isTRUE, logical(1)))) {
    mat_resp <- categ_mat_resp(projpred_formula_no_random, data, weights)
    if (!is.null(mat_resp)) {
      fitobj <- do.call(categ_pql_fit, c(
        list(formula = mat_resp$formula, random = random_fmls,
             data = mat_resp$data),
        dot_args[intersect(names(dot_args), pql_args)]
      ))
      if (!is.null(fitobj)) {
        fitobj$re_contrasts <- re_ctrs
        return(fitobj)
      }
    }
  }
  if (length(random_fmls) == 1) {
    random_fmls <- random_fmls[[1]]
  }
  # Call the submodel fitter:
  out_capt <- utils::capture.output(
    fitobj <- do.call(mclogit::mblogit, c(
      list(formula = projpred_formula_no_random,
           data = data,
           random = random_fmls,
           weights = weights,
           model = FALSE,
           x = FALSE,
           y = FALSE,
           method = "PQL"),
      dot_args
    ))
  )
  if (utils::tail(out_capt, 1) != "converged") {
    warning(
      "Could not find the string \"converged\" at the end of the `stdout` ",
      "output from the mclogit::mblogit() submodel fit, so perhaps this ",
      "fitting procedure did not converge."
    )
  }
  fitobj$re_contrasts <- re_ctrs
  return(fitobj)
}

# Convergence issues ------------------------------------------------------

# Throw unique messages and warnings from a list of messages and warnings
# retrieved during draw-wise projections:
warn_prj_drawwise <- function(mssgs_warns_capts, throw_warn = TRUE) {
  if (!throw_warn) return()
  mssgs_warns_capts_unq <- unique(unlist(mssgs_warns_capts))
  if (length(mssgs_warns_capts_unq) > 0) {
    warning(paste(
      c(paste0("The following messages and/or warnings have been thrown by ",
               "the current submodel fitter (i.e., the current draw-wise ",
               "divergence minimizer):"),
        "---", mssgs_warns_capts_unq, "---"),
      collapse = "\n"
    ))
  }
  return()
}

# Check the convergence of the submodel fits from a whole `outdmin` object, also
# taking into account whether messages and warnings were thrown (indicated by
# argument `lengths_mssgs_warns` which must be of the same length as `outdmin`):
check_conv <- function(outdmin, lengths_mssgs_warns, do_check = TRUE) {
  if (!do_check) return()
  is_conv <- tryCatch(
    unlist(lapply(outdmin, check_conv_s)),
    error = function(e) {
      warning("The draw-wise convergence checker errored with message \n```\n",
              e, "```\nso the convergence of the current submodel fits cannot ",
              "be checked. Please notify the package maintainer. Current ",
              "submodel formula (right-hand side): ",
              update(formula(outdmin[[1]]), NULL ~ .))
      return(rep(TRUE, length(outdmin)))
    }
  )
  is_conv <- is_conv & (lengths_mssgs_warns == 0)
  not_conv <- sum(!is_conv)
  if (not_conv > 0) {
    if (getOption("projpred.additional_checks", FALSE)) {
      cls <- unique(lapply(outdmin, class))
      stopifnot(length(cls) == 1)
      cls <- cls[[1]]
    } else {
      cls <- class(outdmin[[1]])
    }
    cls <- paste0("c(", paste(paste0("\"", cls, "\""), collapse = ", "), ")")
    if (inherits(outdmin[[1]], "subfit_smooth")) {
      # Other arguments in `...` give the fits of mgcv::gam() (see
      # smooth_fit_ok()):
      warning(
        "The smoothing parameters of the additive submodel fits on the fixed ",
        "basis (shared by the ", length(is_conv), " projected draws) might ",
        "not be at the minimum of the GCV score. Option ",
        "`projpred.smooth_fixed_basis = FALSE` gives fits of mgcv::gam() ",
        "instead. Current submodel formula (right-hand side): ",
        update(formula(outdmin[[1]]), NULL ~ .)
      )
      return()
    }
    if (inherits(outdmin[[1]], "projpred_gamm_fixed")) {
      # Other arguments in `...` give the fits of gamm4::gamm4() (see
      # gamm_fixed_ok()):
      warning(
        "The penalties of the smooth and the group-level terms in the ",
        "additive multilevel submodel fits on the fixed basis (shared by the ",
        length(is_conv), " projected draws) might not be at the minimum of ",
        "the REML criterion. Global option `projpred.mlvl_fixed_basis = ",
        "FALSE` gives fits of gamm4::gamm4() instead. Current submodel ",
        "formula (right-hand side): ",
        update(formula(outdmin[[1]]), NULL ~ .)
      )
      return()
    }
    if (inherits(outdmin[[1]], "projpred_mlvl") &&
        identical(outdmin[[1]]$family, "gaussian")) {
      # The fits of divmin_mlvl_fixed() (other arguments in `...` give the
      # fits of lme4::lmer(); see mlvl_fixed_ok()):
      warning(
        "The penalties of the group-level effects in the multilevel submodel ",
        "fits on the fixed basis (shared by the ", length(is_conv),
        " projected draws) might not be at the minimum of the REML ",
        "criterion. Global option `projpred.mlvl_fixed_basis = FALSE` gives ",
        "fits of lme4::lmer() instead. Current submodel formula (right-hand ",
        "side): ",
        update(formula(outdmin[[1]]), NULL ~ .)
      )
      return()
    }
    warning(
      not_conv, " out of ", length(is_conv), " submodel fits (there is one ",
      "submodel fit per projected draw) might not have converged ",
      "(appropriately). It is recommended to inspect this in detail and (if ",
      "necessary) to adjust tuning parameters via `...` (the ellipsis of the ",
      "employed top-level function such as project(), varsel(), or ",
      "cv_varsel()) or via a custom `div_minimizer` function (an argument of ",
      "init_refmodel()). In the present case, the submodel fits are of ",
      "class(es) `", cls, "`. Documentation for corresponding tuning ",
      "parameters is linked in section \"Draw-wise divergence minimizers\" of ",
      "`` ?`projpred-package` ``. Current submodel formula (right-hand side): ",
      update(formula(outdmin[[1]]), NULL ~ .)
    )
  }
  return()
}

# Helper function for checking the convergence of a single submodel fit (not of
# a whole `outdmin` object):
check_conv_s <- function(fit_s) {
  if (inherits(fit_s, "subfit_smooth")) {
    # The optimization of the smoothing parameters (see smooth_pls()):
    return(isTRUE(fit_s$converged))
  } else if (inherits(fit_s, "projpred_mlvl") ||
             inherits(fit_s, "projpred_gamm_fixed")) {
    return(isTRUE(fit_s$convergence == 0))
  } else if (inherits(fit_s, "mmblogit")) {
    return(fit_s$converged)
  } else if (inherits(fit_s, "multinom")) {
    return(fit_s$convergence == 0)
  } else if (inherits(fit_s, "clmm")) {
    if (is.null(fit_s$optRes$objective)) {
      # No `objective` (which nlminb() returns), so ucminf() ran.  Its codes:
      # 1 (small gradient), 2 (small step) and 4 (zero step in the line
      # search, which forward differences can cause near the optimum).
      # `gradient` is the central-difference gradient after the fit; the
      # limit is absolute, as `grtol` of ucminf():
      return(fit_s$optRes$convergence %in% c(1, 2, 4) &&
               all(is.finite(fit_s$gradient)) &&
               max(abs(fit_s$gradient)) < 1e-3)
    }
    return(fit_s$optRes$convergence == 0)
  } else if (inherits(fit_s, "polr")) {
    return(fit_s$convergence == 0)
  } else if (inherits(fit_s, "gam")) {
    # `converged`: P-IRLS iterations. `mgcv.conv`: smoothing parameter
    # optimization with "magic". `outer.info`: smoothing parameter optimization
    # with the other optimizers (see gam_outer_conv()).
    return(isTRUE(fit_s$converged %||% TRUE) &&
             isTRUE(fit_s$mgcv.conv$fully.converged %||% TRUE) &&
             gam_outer_conv(fit_s$outer.info))
  } else if (inherits(fit_s, "gamm4")) {
    # Element `fit_s$gam` has no convergence information. The smoothing
    # parameters are variance parameters of `fit_s$mer`, which also has the
    # result of gamm_check_conv():
    return(check_conv_s(fit_s$mer))
  } else if (inherits(fit_s, "glmmPQL")) {
    # MASS::glmmPQL() stores no convergence information: nlme::lme() throws an
    # error if it does not converge (with the default `returnObject = FALSE`),
    # but the end of the PQL iterations at `niter` is not recorded. So we need
    # to return `TRUE` here:
    return(TRUE)
  } else if (inherits(fit_s, c("lmerMod", "glmerMod"))) {
    # The following was inferred from the source code of lme4::checkConv() and
    # lme4::.prt.warn() (see also `?lme4::mkMerMod`).
    return(fit_s@optinfo$conv$opt == 0 && (
      # Since lme4::.prt.warn() does not refer to `optinfo$conv$lme4$code`,
      # that element might not always exist:
      (!is.null(fit_s@optinfo$conv$lme4$code) &&
         all(fit_s@optinfo$conv$lme4$code == 0)) ||
        is.null(fit_s@optinfo$conv$lme4$code)
    ) && length(unlist(fit_s@optinfo$conv$lme4$messages)) == 0 &&
      length(fit_s@optinfo$warnings) == 0)
  } else if (inherits(fit_s, "glm")) {
    return(fit_s$converged)
  } else if (inherits(fit_s, "lm")) {
    # There doesn't seem to be a better way to check for convergence other than
    # checking `NA` coefficients:
    return(all(!is.na(coef(fit_s))))
  } else if (inherits(fit_s, "subfit")) {
    # For a submodel of class `subfit`, non-convergence is only indicated by
    # output written to the console (which is converted to a warning in
    # fit_glm_ridge_callback() and then checked in check_conv()), so we need to
    # return `TRUE` here:
    return(TRUE)
  } else {
    warning("Unrecognized submodel fit. Please notify the package maintainer.")
    return(TRUE)
  }
}

# Convergence of the smoothing parameter optimization of a mgcv::gam() fit.
# Argument `outer_info` is element `outer.info` of the fit. Its form depends on
# the optimizer:
# * "newton", "bfgs" and "efs": a list with string `conv` ("full convergence",
#   "step failed" or "iteration limit reached").
# * c("outer", "nlm"): the nlm() result, with `code`.
# * c("outer", "optim"): the optim() result, with `convergence`.
# * "magic" and fits without smoothing parameters: `NULL`.
# For nlm() and optim(), only the iteration limit (nlm() code 4, optim() code 1)
# is non-convergence. Other codes can occur at the optimum, for example nlm()
# code 5 if a smoothing parameter goes to infinity (as for a smooth term of a
# linear function). `[[` avoids the partial match of `$conv` to `convergence`.
gam_outer_conv <- function(outer_info) {
  if (!is.list(outer_info)) {
    return(TRUE)
  }
  if (!is.null(outer_info[["conv"]])) {
    return(identical(outer_info[["conv"]], "full convergence"))
  }
  if (!is.null(outer_info[["code"]])) {
    return(!isTRUE(any(outer_info[["code"]] == 4)))
  }
  if (!is.null(outer_info[["convergence"]])) {
    return(!isTRUE(any(outer_info[["convergence"]] == 1)))
  }
  return(TRUE)
}

# Prediction functions for submodels --------------------------------------

# Predictions of `subfit` objects for the data they were fitted to, computed
# from the stored model matrices `x` (so no new model matrix is built). `nobs`
# is the number of observations in the training data. Returns `NULL` if a fit
# is not of class `subfit` or its `x` does not have `nobs` rows (for example,
# after model.frame() removed rows with missing values).
subprd_fitted <- function(fits, nobs) {
  if (!all(vapply(fits, function(fit) {
    inherits(fit, "subfit") && NROW(fit$x) == nobs
  }, logical(1)))) {
    return(NULL)
  }
  prd_list <- lapply(fits, function(fit) {
    # As in predict.subfit():
    if (is.null(fit$beta)) {
      return(as.matrix(rep(fit$alpha, nobs)))
    }
    return(cbind(1, fit$x) %*% rbind(fit$alpha, fit$beta))
  })
  return(do.call(cbind, prd_list))
}

subprd <- function(fits, newdata) {
  # Fits of class `projpred_gamm_fixed` (see divmin_gamm_fixed()): all draws
  # at once:
  if (length(fits) &&
      all(vapply(fits, inherits, logical(1), "projpred_gamm_fixed"))) {
    return(subprd_gamm_fixed(fits, newdata))
  }
  # Fits of class `projpred_mlvl` (see mlvl_laplace() and
  # divmin_mlvl_fixed()): all draws at once:
  if (length(fits) &&
      all(vapply(fits, inherits, logical(1), "projpred_mlvl"))) {
    return(subprd_mlvl(fits, newdata))
  }
  # lme4 fits of one submodel and `newdata` without new group levels: all draws
  # at once (see subprd_mer_direct()):
  prd_direct <- subprd_mer_direct(fits, newdata)
  if (!is.null(prd_direct)) {
    return(prd_direct)
  }
  # Fits on a fixed basis (see divmin_smooth()): all draws at once:
  if (!is.null(newdata) && length(fits) > 0 &&
      all(vapply(fits, inherits, logical(1), "subfit_smooth"))) {
    prd <- subprd_smooth(fits, newdata)
    if (!is.null(prd)) {
      return(prd)
    }
  }
  # mgcv fits of one submodel: all draws at once (see subprd_gam_direct()):
  if (!is.null(newdata) && length(fits) > 1 && inherits(fits[[1]], "gam")) {
    prd_direct <- subprd_gam_direct(
      fits, cbind(`(Intercept)` = rep(1, NROW(newdata)), newdata)
    )
    if (!is.null(prd_direct)) {
      return(prd_direct)
    }
  }
  # gamm4 fits of one submodel: all draws at once (see subprd_gamm4_direct()):
  if (!is.null(newdata) && length(fits) > 0 && inherits(fits[[1]], "gamm4")) {
    prd_direct <- subprd_gamm4_direct(
      fits, cbind(`(Intercept)` = rep(1, NROW(newdata)), newdata)
    )
    if (!is.null(prd_direct)) {
      return(prd_direct)
    }
  }
  if (!is.null(newdata) && length(fits) > 1 && inherits(fits[[1]], "subfit")) {
    prd <- subprd_subfit_shared(fits, newdata)
    if (!is.null(prd)) {
      return(prd)
    }
  }
  prd_list <- lapply(fits, function(fit) {
    if (inherits(fit, "projpred_mlvl")) {
      return(subprd_mlvl(list(fit), newdata)[, 1])
    }
    is_glmmPQL <- inherits(fit, "glmmPQL")
    is_glmm <- inherits(fit, c("lmerMod", "glmerMod"))
    is_gam_gamm <- inherits(fit, c("gam", "gamm4"))
    if (is_gam_gamm && !is.null(newdata)) {
      newdata <- cbind(`(Intercept)` = rep(1, NROW(newdata)), newdata)
    }
    if (is_glmmPQL) {
      ### TODO (glmmPQL): Remove this as soon as a repair_re.glmmPQL() method
      ### has been added:
      if (!is.null(newdata)) {
        has_new_grps <- sapply(names(fit$groups), function(grp_nm) {
          any(!unique(newdata[[grp_nm]]) %in% unique(fit$groups[[grp_nm]]))
        })
        if (any(has_new_grps)) {
          stop("Under construction (a repair_re.glmmPQL() method needs to be ",
               "added to projpred.")
        }
      }
      ###
      if ("projpred_internal_dummy1s_PQL" %in% names(fit$data) &&
          !is.null(newdata)) {
        if ("projpred_internal_dummy1s_PQL" %in% names(newdata)) {
          stop("Need to write to column `projpred_internal_dummy1s_PQL` of ",
               "`newdata`, but that column already exists. Please rename this ",
               "column in `newdata` and try again.")
        }
        newdata$projpred_internal_dummy1s_PQL <- factor(1)
      }
      return(
        predict(fit, newdata = newdata)
        ### TODO (glmmPQL): Add a repair_re.glmmPQL() method for this:
        # predict(fit, newdata = newdata, level = 0) +
        #   repair_re(fit, newdata = newdata)
        ###
      )
    } else if (is_glmm) {
      if (getOption("projpred.mlvl_pred_new", FALSE)) {
        re_fml_predict <- ~0
      } else {
        re_fml_predict <- NULL
      }
      return(
        predict(fit, newdata = newdata, re.form = re_fml_predict,
                allow.new.levels = TRUE) +
          repair_re(fit, newdata = newdata)
      )
    } else if (inherits(fit, "gam") && !inherits(fit, "gamm4")) {
      return(gam_predict(fit, newdata = newdata))
    } else {
      return(predict(fit, newdata = newdata))
    }
  })
  return(do.call(cbind, prd_list))
}

# Linear predictors of lme4 fits (`lmerMod` or `glmerMod`) of the same submodel
# for `newdata` whose group levels all occur in the fits. In this case,
# repair_re() adds zero and draws no random numbers, and predict.merMod() with
# `re.form = NULL` computes X beta_s + Z b_s. This function builds the
# fixed-effects model matrix X and the random-effects design Z for `newdata`
# once; it follows the steps of predict.merMod() (R package lme4, GPL (>= 2);
# see the file LICENSE). It maps the conditional modes b_s of each draw (in the
# row order of the fitted Zt) onto the rows of Z by the grouping variable, the
# name of the group level and the occurrence of this pair (grouping variables
# can share level names; see re_row_groups()). The order of the terms of one
# grouping variable can differ between the fit and `newdata` (see
# re_term_ord()); the function then returns `NULL`. The results differ from
# those of subprd() only by rounding. Returns `NULL` for other cases.
subprd_mer_direct <- function(fits, newdata) {
  if (is.null(newdata) || length(fits) == 0 ||
      getOption("projpred.mlvl_pred_new", FALSE) ||
      !all(vapply(fits, inherits, logical(1), c("lmerMod", "glmerMod")))) {
    return(NULL)
  }
  fit_1 <- fits[[1]]
  flist_1 <- lapply(fit_1@flist, levels)
  cnms_1 <- lme4::getME(fit_1, "cnms")
  trms_fix <- delete.response(terms(fit_1, fixed.only = TRUE))
  # The terms are compared without their environment:
  terms_noenv <- function(trms) {
    attr(trms, ".Environment") <- NULL
    trms
  }
  trms_fix_noenv <- terms_noenv(trms_fix)
  same_structure <- vapply(fits, function(fit) {
    trms_s <- delete.response(terms(fit, fixed.only = TRUE))
    identical(lapply(fit@flist, levels), flist_1) &&
      identical(lme4::getME(fit, "cnms"), cnms_1) &&
      identical(terms_noenv(trms_s), trms_fix_noenv) &&
      identical(names(lme4::fixef(fit)), names(lme4::fixef(fit_1)))
  }, logical(1))
  if (!all(same_structure) || !is.null(attr(trms_fix, "offset"))) {
    return(NULL)
  }
  # Group levels: all have to occur in the fits (otherwise repair_re.merMod()
  # handles the case):
  vnms <- names(flist_1)
  if (!all(vnms %in% names(newdata))) {
    return(NULL)
  }
  for (vnm in vnms) {
    if (!all(as.character(unique(newdata[[vnm]])) %in% flist_1[[vnm]])) {
      return(NULL)
    }
  }
  # Fixed effects, as in predict.merMod():
  x_contr <- attr(lme4::getME(fit_1, "X"), "contrasts")
  mfr <- model.frame(trms_fix, newdata, na.action = na.pass,
                     xlev = .getXlevels(trms_fix, fit_1@frame))
  x_new <- model.matrix(trms_fix, mfr, contrasts.arg = x_contr)
  fix_nms <- names(lme4::fixef(fit_1))
  if (!all(fix_nms %in% colnames(x_new)) || anyNA(x_new) ||
      nrow(x_new) != nrow(newdata)) {
    return(NULL)
  }
  x_new <- x_new[, fix_nms, drop = FALSE]
  # Random effects:
  re_new <- lme4::mkNewReTrms(fit_1, newdata = newdata,
                              re.form = ("lme4" %:::% "reOnly")(formula(fit_1)),
                              allow.new.levels = TRUE)
  # The mapping below needs the order of the terms of the fit:
  if (!identical(re_newdata_term_k(fit_1, flist_new = re_new$flist),
                 seq_along(cnms_1))) {
    return(NULL)
  }
  zt_new <- re_new$Zt
  zt_fit <- lme4::getME(fit_1, "Zt")
  # The key of a row: its grouping variable, its level and the number of the
  # occurrence of this pair (one occurrence per coefficient):
  occ_key <- function(grps, nms) {
    nms <- paste(grps, nms, sep = "\r")
    paste(nms, stats::ave(seq_along(nms), nms, FUN = seq_along), sep = "\r")
  }
  grps_fit <- re_row_groups(rownames(zt_fit), grps = names(cnms_1),
                            lvls = flist_1, ncs = as.list(lengths(cnms_1)))
  grps_new <- re_row_groups_mer(re_new, fit_1, term_k = seq_along(cnms_1))
  idx_b <- match(occ_key(grps_new, rownames(zt_new)),
                 occ_key(grps_fit, rownames(zt_fit)))
  if (anyNA(idx_b)) {
    return(NULL)
  }
  b_1 <- as.vector(lme4::getME(fit_1, "b"))
  if (!isTRUE(all.equal(unname(b_1[idx_b]), unname(as.vector(re_new$b)),
                        tolerance = 1e-12))) {
    return(NULL)
  }
  betas <- do.call(cbind, lapply(fits, lme4::fixef))
  bs <- do.call(cbind, lapply(fits, function(fit) {
    as.vector(lme4::getME(fit, "b"))[idx_b]
  }))
  prd <- x_new %*% betas + t(as(t(bs) %*% zt_new, "matrix"))
  # As cbind() of the named vectors from predict.merMod():
  dimnames(prd) <- list(rownames(newdata), NULL)
  return(prd)
}

subprd_augdat <- function(fits, newdata) {
  # `polr` and `multinom` fits of the same submodel: linear predictors from the
  # coefficients, for all draws at once (see subprd_augdat_direct()):
  prd_direct <- subprd_augdat_direct(fits, newdata)
  if (!is.null(prd_direct)) {
    return(prd_direct)
  }
  # Fits of projpred's Laplace fitter (see mlvl_laplace_cumul()): all draws at
  # once:
  if (length(fits) > 0 &&
      all(vapply(fits, inherits, logical(1), "projpred_mlvl_cumul"))) {
    return(subprd_mlvl_cumul(fits, newdata))
  }
  is_clmm <- vapply(fits, inherits, logical(1), "clmm")
  if (any(is_clmm)) {
    y_nm <- extract_terms_response(formula(fits[[which(is_clmm)[1]]]))$response
  }
  prd_list <- lapply(fits, function(fit) {
    if (inherits(fit, "projpred_mlvl_cumul")) {
      return(subprd_mlvl_cumul(list(fit), newdata, as_array = FALSE)[[1]])
    }
    # Basic predictions (if possible, these should be already on link scale; if
    # this is not possible, the transformation to link scale has to follow):
    if (inherits(fit, "polr")) {
      prbs <- predict(fit, newdata = newdata, type = "probs")
      if (nrow(newdata) == 1) {
        prbs <- t(prbs)
      }
      link_nm <- fit$method
    } else if (inherits(fit, "clmm")) {
      # A predict() method for objects of class `clmm` does not seem to exist,
      # so use a workaround based on ordinal:::predict.clm().
      # Note: There is also `type = "linear.predictor"`, but that returns the
      # predictions for each j and j - 1 (with j = 1, ..., C_cat indexing the
      # response categories), so performs redundant calculations.
      # Remove the response so ordinal:::predict.clm() returns predictions for
      # *all* response categories. The offsets of the fit (see
      # fit_cumul_mlvl()) do not enter the predictions:
      newdata_clm <- within(newdata, assign(y_nm, NULL))
      newdata_clm[[offs_aug_nm()]] <- rep(0, nrow(newdata_clm))
      prbs <- predict(structure(fit, class = c(oldClass(fit), "clm")),
                      newdata = newdata_clm, type = "prob")$fit
      link_nm <- fit$link
    } else if (inherits(fit, "multinom")) {
      prbs <- predict(fit, newdata = newdata, type = "probs")
      if (nrow(newdata) == 1) {
        prbs <- t(prbs)
      }
    } else if (inherits(fit, "mmblogit")) {
      # Note: `conditional = FALSE` is used here because
      # mclogit:::predict.mmblogit() doesn't work for new group levels. Instead,
      # repair_re() handles both, existing and new group levels.
      lpreds <- predict(fit, newdata = newdata, conditional = FALSE) +
        repair_re(fit, newdata = newdata)
    } else {
      stop("Unknown `fit`.")
    }
    # Where necessary, transform probabilities to link scale (i.e., to linear
    # predictors):
    if (inherits(fit, c("polr", "clmm"))) {
      prbs <- do.call(rbind, apply(prbs, 1, cumsum, simplify = FALSE))
      prbs <- prbs[, -ncol(prbs), drop = FALSE]
      lpreds <- linkfun_raw(prbs, link_nm = link_nm)
      if (inherits(fit, "clmm")) {
        lpreds <- lpreds + repair_re(fit, newdata = newdata)
      }
    } else if (inherits(fit, "multinom")) {
      lpreds <- log(sweep(prbs[, -1, drop = FALSE], 1, prbs[, 1], "/"))
    }
    return(lpreds)
  })
  return(do.call(abind::abind, list(prd_list, rev.along = 0)))
}

# Linear predictors (on the link scale used by subprd_augdat()) of `polr` or
# `multinom` fits that share the terms, the factor levels and the contrasts (as
# the draw-wise fits of one submodel do). The model matrix for `newdata` is
# built once, as in predict.polr() and predict.multinom(). For `polr`, the
# linear predictors of the cumulative probabilities are zeta_j - eta, which
# subprd_augdat() computes from the predicted category probabilities; for
# `multinom`, they are the log odds against the first category. This function
# computes both directly, so they differ from those of subprd_augdat() only by
# rounding. Returns `NULL` for other cases.
subprd_augdat_direct <- function(fits, newdata) {
  fit_1 <- fits[[1]]
  if (inherits(fit_1, "polr")) {
    is_polr <- TRUE
  } else if (inherits(fit_1, "multinom") && is.matrix(coef(fit_1))) {
    is_polr <- FALSE
  } else {
    return(NULL)
  }
  same_cls <- function(fit) {
    if (is_polr) {
      inherits(fit, "polr") && !inherits(fit, "clmm")
    } else {
      inherits(fit, "multinom") && is.matrix(coef(fit))
    }
  }
  # The terms are compared without the environment of their formula:
  terms_noenv <- function(trms) {
    attr(trms, ".Environment") <- NULL
    trms
  }
  trms_1 <- terms_noenv(fit_1$terms)
  if (!all(vapply(fits, function(fit) {
    same_cls(fit) && identical(terms_noenv(fit$terms), trms_1) &&
      identical(fit$xlevels, fit_1$xlevels) &&
      identical(fit$contrasts, fit_1$contrasts)
  }, logical(1)))) {
    return(NULL)
  }
  trms <- delete.response(fit_1$terms)
  mfr <- model.frame(trms, newdata, na.action = function(x) x,
                     xlev = fit_1$xlevels)
  if (!is.null(model.offset(mfr))) {
    return(NULL)
  }
  x <- model.matrix(trms, mfr, contrasts.arg = fit_1$contrasts)
  n <- nrow(x)
  nprj <- length(fits)
  if (is_polr) {
    xint <- match("(Intercept)", colnames(x), nomatch = 0L)
    if (xint > 0L) {
      x <- x[, -xint, drop = FALSE]
    }
    if (!identical(colnames(x) %||% character(),
                   names(coef(fit_1)) %||% character())) {
      return(NULL)
    }
    zetas <- do.call(cbind, lapply(fits, "[[", "zeta"))
    if (ncol(x) > 0) {
      etas <- x %*% do.call(cbind, lapply(fits, coef))
    } else {
      etas <- matrix(0, n, nprj)
    }
    ncat_m1 <- nrow(zetas)
    out <- array(NA_real_, dim = c(n, ncat_m1, nprj))
    for (s in seq_len(nprj)) {
      out[, , s] <- outer(-etas[, s], zetas[, s], "+")
    }
    cat_nms <- utils::head(fit_1$lev, -1)
  } else {
    coef_1 <- coef(fit_1)
    if (!identical(colnames(x), colnames(coef_1))) {
      return(NULL)
    }
    out <- array(NA_real_, dim = c(n, nrow(coef_1), nprj))
    for (s in seq_len(nprj)) {
      out[, , s] <- x %*% t(coef(fits[[s]]))
    }
    cat_nms <- rownames(coef_1)
  }
  dimnames(out) <- list(rownames(newdata), cat_nms, NULL)
  return(out)
}

subprd_augdat_binom <- function(fits, newdata) {
  augprd <- subprd(fits, newdata = newdata)
  return(array(augprd, dim = c(nrow(augprd), 1L, ncol(augprd))))
}

# The terms of `object$formula` (without the response) for new data, with the
# data-dependent bases of the training data (attribute "predvars" of
# `object$terms`, for example the coefficients of poly()). Without them,
# model.matrix() would compute such bases again from the new data. Returns the
# plain terms if `object$terms` is missing or does not contain all variables.
subfit_terms_newdata <- function(object) {
  tt <- delete.response(terms(object$formula))
  tt_train <- object$terms
  if (is.null(tt_train) || is.null(attr(tt_train, "predvars"))) {
    return(tt)
  }
  vars <- as.list(attr(tt, "variables"))[-1]
  vars_train <- as.list(attr(tt_train, "variables"))[-1]
  predvars_train <- as.list(attr(tt_train, "predvars"))[-1]
  idx <- match(vapply(vars, deparse_combine, character(1)),
               vapply(vars_train, deparse_combine, character(1)))
  if (anyNA(idx)) {
    return(tt)
  }
  attr(tt, "predvars") <- as.call(c(quote(list), predvars_train[idx]))
  return(tt)
}

## FIXME: find a way that allows us to remove this
#' @noRd
#' @export
predict.subfit <- function(object, newdata = NULL, ...) {
  beta <- object$beta
  alpha <- object$alpha
  if (is.null(newdata)) {
    if (is.null(beta)) {
      return(as.matrix(rep(alpha, nrow(object$x))))
    } else {
      return(cbind(1, object$x) %*% rbind(alpha, beta))
    }
  } else {
    if (is.null(beta)) {
      return(as.matrix(rep(alpha, nrow(newdata))))
    } else {
      return(subfit_newdata_x(object, newdata) %*% rbind(alpha, beta))
    }
  }
}

# Model matrix (with intercept column) of a `subfit` object for new data, with
# the columns in the order of the coefficients.
subfit_newdata_x <- function(object, newdata) {
  tt <- subfit_terms_newdata(object)
  # The contrasts of the fit, not the `contrasts` attributes of `newdata` (with
  # them, model.matrix() would warn "contrasts dropped from factor"). Also,
  # model.matrix() warns about contrasts of variables that the terms do not
  # have:
  newdata <- strip_contrasts(newdata)
  ctrs <- object$contrasts
  if (length(ctrs) > 0) {
    vars <- vapply(as.list(attr(tt, "variables"))[-1], deparse_combine,
                   character(1))
    ctrs <- ctrs[intersect(names(ctrs), vars)]
    if (length(ctrs) == 0) {
      ctrs <- NULL
    }
  }
  x <- model.matrix(tt, data = newdata, xlev = object$xlvls,
                    contrasts.arg = ctrs)
  # Need to ensure that the columns of `x` match the coefficients (note that
  # `rownames(beta)` is the same as `colnames(object$x)`, see the tests):
  nms_to_use <- c("(Intercept)", colnames(object$x))
  nms_to_use <- reorder_ias(nms_to_use, colnames(x))
  if (all(!is.na(nms_to_use)) && all(nms_to_use %in% colnames(x))) {
    x <- x[, nms_to_use, drop = FALSE]
  } else {
    stop("The column names of the new model matrix don't match the ",
         "column names of the original model matrix. Please notify the ",
         "package maintainer.")
  }
  return(x)
}

# The "predvars" attribute of `trms` without the response (the draw-wise fits
# differ in the response). `NULL` if `trms` has no "predvars".
predvars_predictors <- function(trms) {
  pv <- attr(trms, "predvars")
  resp <- attr(trms, "response")
  if (is.null(pv) || is.null(resp) || resp == 0) {
    return(pv)
  }
  # The first element of the call is `list`:
  return(pv[-(resp + 1)])
}

# Predictions of several `subfit` objects with the same predictor terms (the
# draw-wise fits of one submodel) for new data: one model matrix, one matrix
# product. Returns `NULL` if the fits do not share their predictor terms and
# the data-dependent bases of their training data.
subprd_subfit_shared <- function(fits, newdata) {
  fit_1 <- fits[[1]]
  rhs_1 <- fit_1$formula[[3]]
  nms_1 <- rownames(fit_1$beta)
  pv_1 <- predvars_predictors(fit_1$terms)
  is_shared <- all(vapply(fits, function(fit) {
    inherits(fit, "subfit") && identical(fit$formula[[3]], rhs_1) &&
      identical(rownames(fit$beta), nms_1) &&
      identical(fit$xlvls, fit_1$xlvls) &&
      identical(fit$contrasts, fit_1$contrasts) &&
      identical(predvars_predictors(fit$terms), pv_1)
  }, logical(1)))
  if (!is_shared) {
    return(NULL)
  }
  alphas <- vapply(fits, function(fit) as.numeric(fit$alpha), numeric(1))
  if (is.null(fit_1$beta) || NROW(fit_1$beta) == 0) {
    if (is.null(fit_1$beta)) {
      # As predict.subfit() for `beta = NULL`:
      return(matrix(alphas, nrow = nrow(newdata), ncol = length(fits),
                    byrow = TRUE))
    }
    return(NULL)
  }
  betas <- vapply(fits, function(fit) as.numeric(fit$beta),
                  numeric(length(nms_1)))
  if (!is.matrix(betas)) {
    betas <- matrix(betas, nrow = 1)
  }
  return(subfit_newdata_x(fit_1, newdata) %*% rbind(alphas, betas))
}

# Linear predictors of a gamm4::gamm4() fit. The population-level part
# (parametric terms, smooths and offsets) comes from the `gam` component, so the
# smooth bases are those of the training data. The group-level part comes from
# repair_re.gamm4(). Without `newdata`, the training data are used.
#' @noRd
#' @export
predict.gamm4 <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    newdata <- object$gam$model
  }
  gamm_pred <- as.vector(gam_predict(object$gam, newdata = newdata))
  if (!is.null(object$random)) {
    gamm_pred <- gamm_pred + repair_re(object, newdata = newdata)
  }
  return(as.matrix(unname(gamm_pred)))
}

## Random-effects adjustments ---------------------------------------------

# The grouping variable of each row of a random-effects design `Zt` (from a fit,
# lme4::mkNewReTrms() or mkNewReTrms_man()). Grouping variables can share level
# names, so the row names alone do not give it. The rows come in one block per
# group-level term, in the term order of `Zt`; a block has one row per level and
# coefficient, with the coefficients varying fastest. Argument `rnms` holds the
# row names of `Zt`, `grps` the grouping variable of each term, `lvls` the
# levels of each grouping variable (a named list) and `ncs` (a list) the
# possible numbers of coefficients of each term. With one number per term (the
# fits and mkNewReTrms_man(), and lme4::mkNewReTrms() with the output of
# re_newdata_term_k()), the function only checks `rnms`. Else it tries all
# combinations of these numbers. It stops if no combination agrees with `rnms`
# or if the combinations that agree give different grouping variables.
re_row_groups <- function(rnms, grps, lvls, ncs) {
  stopifnot(length(grps) == length(ncs))
  rnms <- as.character(rnms)
  lvls <- lapply(lvls, as.character)
  # The block lengths of the terms `i`, `i + 1`, ... that agree with `rnms`
  # from row `pos + 1` to the end (one vector per combination):
  blocks_from <- function(i, pos) {
    if (i > length(grps)) {
      return(if (pos == length(rnms)) list(integer()) else list())
    }
    lv <- lvls[[grps[i]]]
    out <- list()
    for (nc in ncs[[i]]) {
      len <- length(lv) * nc
      if (pos + len <= length(rnms) &&
          identical(rnms[pos + seq_len(len)], rep(lv, each = nc))) {
        out <- c(out, lapply(blocks_from(i + 1L, pos + len), function(lens) {
          c(len, lens)
        }))
      }
    }
    out
  }
  row_grps <- unique(lapply(blocks_from(1L, 0L), function(lens) {
    rep(grps, lens)
  }))
  if (length(row_grps) == 0) {
    stop("Unexpected rows of the group-level design matrix. Please notify ",
         "the package maintainer.")
  }
  if (length(row_grps) > 1) {
    stop("projpred cannot find the grouping variable of each row of the ",
         "group-level design matrix for `newdata`: grouping variables share ",
         "level names, and the terms of a grouping variable have different ",
         "numbers of coefficients. Please give the grouping variables ",
         "disjoint level names, and report this at ",
         "<https://github.com/stan-dev/projpred/issues/>.")
  }
  return(row_grps[[1]])
}

# re_row_groups() for the output `prep` of mkNewReTrms_man().
re_row_groups_man <- function(prep) {
  re_row_groups(rownames(prep$Zt), grps = names(prep$cnms),
                lvls = prep$new_levels, ncs = as.list(lengths(prep$cnms)))
}

# re_row_groups() for the output `prep` of lme4::mkNewReTrms() for the fit
# `object`. This output has no `cnms`. The number of coefficients of a term is
# that of its term in the fit (`term_k`, see re_newdata_term_k()). Without
# `term_k`, the possible numbers of coefficients of a term come from the terms
# of the fit with the same grouping variable.
re_row_groups_mer <- function(prep, object,
                              term_k = re_newdata_term_k(object, prep$flist)) {
  flist <- prep$flist
  stopifnot(!is.null(flist), !is.null(attr(flist, "assign")))
  grps <- names(flist)[attr(flist, "assign")]
  cnms_fit <- lme4::getME(object, "cnms")
  if (!is.null(term_k)) {
    ncs <- as.list(lengths(cnms_fit)[term_k])
  } else {
    ncs <- lapply(grps, function(grp) {
      unique(lengths(cnms_fit[names(cnms_fit) == grp]))
    })
  }
  lvls <- lapply(flist, function(x) levels(factor(x)))
  re_row_groups(rownames(prep$Zt), grps = grps, lvls = lvls, ncs = ncs)
}

# License/copyright notice: mkNewReTrms_man() is strongly based on (i.e., it was
# only slightly modified from) lme4::mkNewReTrms() from lme4 version 1.1-28 (see
# <https://CRAN.R-project.org/package=lme4>).
#
# The copyright statement for lme4 version 1.1-28 is:
# Copyright (C) 2003-2022 The LME4 Authors (see
# <https://CRAN.R-project.org/package=lme4>).
#
# The license of lme4 version 1.1-28 is:
# "GPL (>=2)" (see <https://CRAN.R-project.org/package=lme4>).
mkNewReTrms_man <- function(re.form, newdata, xlevels, re, D = NULL,
                            contrasts = NULL) {
  stopifnot(!is.null(newdata))
  tt <- terms(reformulas::subbars(re.form))
  rfd <- suppressWarnings(
    model.frame(tt, newdata, na.action = na.pass, xlev = xlevels)
  )
  # The contrasts of the factors in the group-level terms of the fit (from
  # re_contrasts()), as in lme4::mkNewReTrms():
  for (nm in intersect(names(contrasts), names(rfd))) {
    x <- factor(rfd[[nm]], levels = rownames(contrasts[[nm]]),
                ordered = is.ordered(rfd[[nm]]))
    is_new <- is.na(x) & !is.na(rfd[[nm]])
    if (any(is_new)) {
      stop("Factor `", nm, "` has new levels: ",
           paste(unique(as.character(rfd[[nm]][is_new])), collapse = ", "),
           ".")
    }
    contrasts(x) <- contrasts[[nm]]
    rfd[[nm]] <- x
  }
  ReTrms <- reformulas::mkReTrms(reformulas::findbars(re.form[[2]]), rfd)
  ns.re <- names(re)
  nRnms <- names(Rcnms <- ReTrms$cnms)
  if (!all(nRnms %in% ns.re)) {
    stop("grouping factors specified in re.form that were not present in ",
         "original model")
  }
  if (!is.null(D)) {
    # categorical() case (a grouping variable in more than one term is not
    # supported: `cnms` is changed only for its first term)
    Zt_old_rnms <- rownames(ReTrms$Zt)
    ReTrms$Zt <- as(as.matrix(ReTrms$Zt %x% t(D[-1, , drop = FALSE])),
                    class(ReTrms$Zt))
    rownames(ReTrms$Zt) <- rep(Zt_old_rnms, each = ncol(D))
    for (vnm in nRnms) {
      ReTrms$cnms[[vnm]] <- names(re[[vnm]])
    }
    Rcnms <- ReTrms$cnms
  }
  new_levels <- lapply(ReTrms$flist, function(x) levels(factor(x)))
  re_new <- mkNewRe_b(re, new_levels = new_levels, cnms = Rcnms)
  Zt <- ReTrms$Zt
  attr(Zt, "na.action") <- NULL
  list(Zt = Zt, b = re_new, new_levels = new_levels, cnms = Rcnms)
}

# The group-level effects `re` (as from ranef()) in the order of the rows of the
# `Zt` from mkNewReTrms_man(), with zeros for new group levels. Arguments
# `new_levels` and `cnms` are the elements of the output of mkNewReTrms_man().
mkNewRe_b <- function(re, new_levels, cnms) {
  re_x <- Map(
    function(r, n) {
      ("lme4" %:::% "levelfun")(r, n, allow.new.levels = TRUE)
    },
    re[names(new_levels)],
    new_levels
  )
  get_re <- function(rname, cnms) {
    nms <- names(re[[rname]])
    miss_names <- setdiff(cnms, nms)
    if (length(miss_names) > 0) {
      stop("random effects specified in re.form that were not present in ",
           "original model ", paste(miss_names, collapse = ", "))
    }
    t(re_x[[rname]][, cnms])
  }
  re_new <- unlist(Map(get_re, names(cnms), cnms))
  attr(re_new, "na.action") <- NULL
  return(re_new)
}

repair_re <- function(object, newdata) {
  UseMethod("repair_re")
}

# For objects of class `merMod`, the following repair_re() method will draw the
# random effects for new group levels from a (multivariate) Gaussian
# distribution, but option `projpred.mlvl_pred_new` determines whether existing
# group levels are also considered as new group levels.
#
# License/copyright notice: repair_re.merMod() is inspired by and uses code
# snippets from lme4:::predict.merMod() from lme4 version 1.1-28 (see
# <https://CRAN.R-project.org/package=lme4>). See the `LICENSE` file in
# projpred's root directory for details.
#
# The copyright statement for lme4 version 1.1-28 is:
# Copyright (C) 2003-2022 The LME4 Authors (see
# <https://CRAN.R-project.org/package=lme4>).
#
# The license of lme4 version 1.1-28 is:
# "GPL (>=2)" (see <https://CRAN.R-project.org/package=lme4>).
#' @noRd
#' @export
repair_re.merMod <- function(object, newdata) {
  stopifnot(!is.null(newdata))
  ranef_tmp <- lme4::ranef(object, condVar = FALSE)
  vnms <- names(ranef_tmp)
  lvls_list <- lapply(setNames(nm = vnms), function(vnm) {
    from_fit <- rownames(ranef_tmp[[vnm]])
    if (!vnm %in% names(newdata)) {
      for (special_char in c("/", ":")) {
        if (any(grepl(paste0("\\|.+", special_char),
                      labels(terms(formula(object)))))) {
          if (special_char == "/") {
            add_hint <- paste0(
              " implied by the `", special_char, "` syntax (see lme4 vignette ",
              "\"Fitting Linear Mixed-Effects Models Using lme4\", Table 2)"
            )
          } else {
            add_hint <- ""
          }
          stop("The `", special_char, "` syntax for grouping variables is ",
               "currently not supported. Please write out (i.e., create ",
               "corresponding columns in the dataset manually and then adapt ",
               "the model formula) interaction terms", add_hint, ".")
        }
      }
      stop("Could not find column `", vnm, "` in `newdata`.")
    }
    from_new <- unique(newdata[, vnm])
    if (is.factor(from_new)) {
      # Strictly speaking, this is not necessary (currently), but include it for
      # safety reasons, in case downstream code is changed in the future (or in
      # case the behavior of `factor`s in R is changed in general):
      from_new <- as.character(from_new)
    }
    list(comb = union(from_fit, from_new),
         exist = intersect(from_new, from_fit),
         new = from_new)
  })
  re_fml <- ("lme4" %:::% "reOnly")(formula(object))
  ranefs_prep <- lme4::mkNewReTrms(object,
                                   newdata = newdata,
                                   re.form = re_fml,
                                   allow.new.levels = TRUE)
  names(ranefs_prep$b) <- rownames(ranefs_prep$Zt)
  flist_new <- ranefs_prep$flist
  asgn_new <- attr(flist_new, "assign")
  term_k <- re_newdata_term_k(object, flist_new = flist_new)
  # Grouping variables can share level names, so the rows are selected by the
  # grouping variable and the level:
  row_grps <- re_row_groups_mer(ranefs_prep, object, term_k = term_k)

  # (The covariance matrices of the fits at one theta, see projpred_varcorr().)
  VarCorr_tmp <- projpred_varcorr(object)
  term_rows <- re_term_rows(
    term_vnms = names(flist_new)[asgn_new],
    term_lvls = lapply(asgn_new, function(a) levels(factor(flist_new[[a]]))),
    fit_cnms = object@cnms, n_rows = length(ranefs_prep$b), term_k = term_k
  )
  for (vnm in vnms) {
    lvls_new <- lvls_list[[vnm]]$new
    is_vnm <- row_grps == vnm
    if (!getOption("projpred.mlvl_pred_new", FALSE)) {
      lvls_exist <- lvls_list[[vnm]]$exist
      lvls_new <- setdiff(lvls_new, lvls_exist)
      ranefs_prep$b[is_vnm & names(ranefs_prep$b) %in% lvls_exist] <- 0
    }
    if (length(lvls_new) > 0) {
      re_check_draw_terms(object@cnms, vnm = vnm, term_rows = term_rows,
                          term_k = term_k)
      ranefs_prep$b <- re_draw_new(ranefs_prep$b, vnm = vnm,
                                   lvls_new = lvls_new, vc = VarCorr_tmp,
                                   term_rows = term_rows,
                                   rows_vnm = is_vnm)
    }
  }
  return(drop(as(ranefs_prep$b %*% ranefs_prep$Zt, "matrix")))
}

# For objects of class `clmm`, the following repair_re() method will re-use the
# estimated random effects for existing group levels and will draw the random
# effects for new group levels from a (multivariate) Gaussian distribution, but
# option `projpred.mlvl_pred_new` determines whether existing group levels are
# also considered as new group levels.
#
# License/copyright notice: repair_re.clmm() is inspired by and uses code
# snippets from lme4:::predict.merMod() from lme4 version 1.1-28 (see
# <https://CRAN.R-project.org/package=lme4>). See the `LICENSE` file in
# projpred's root directory for details.
#
# The copyright statement for lme4 version 1.1-28 is:
# Copyright (C) 2003-2022 The LME4 Authors (see
# <https://CRAN.R-project.org/package=lme4>).
#
# The license of lme4 version 1.1-28 is:
# "GPL (>=2)" (see <https://CRAN.R-project.org/package=lme4>).
#' @noRd
#' @export
repair_re.clmm <- function(object, newdata) {
  stopifnot(!is.null(newdata))
  ranef_tmp <- ordinal::ranef(object)
  vnms <- names(ranef_tmp)
  lvls_list <- lapply(setNames(nm = vnms), function(vnm) {
    from_fit <- rownames(ranef_tmp[[vnm]])
    if (!vnm %in% names(newdata)) {
      for (special_char in c("/", ":")) {
        if (any(grepl(paste0("\\|.+", special_char),
                      labels(terms(formula(object)))))) {
          if (special_char == "/") {
            add_hint <- paste0(
              " implied by the `", special_char, "` syntax (see lme4 vignette ",
              "\"Fitting Linear Mixed-Effects Models Using lme4\", Table 2)"
            )
          } else {
            add_hint <- ""
          }
          stop("The `", special_char, "` syntax for grouping variables is ",
               "currently not supported. Please write out (i.e., create ",
               "corresponding columns in the dataset manually and then adapt ",
               "the model formula) interaction terms", add_hint, ".")
        }
      }
      stop("Could not find column `", vnm, "` in `newdata`.")
    }
    from_new <- unique(newdata[, vnm])
    if (is.factor(from_new)) {
      # Strictly speaking, this is not necessary (currently), but include it for
      # safety reasons, in case downstream code is changed in the future (or in
      # case the behavior of `factor`s in R is changed in general):
      from_new <- as.character(from_new)
    }
    list(comb = union(from_fit, from_new),
         exist = intersect(from_new, from_fit),
         new = from_new)
  })
  re_fml <- ("lme4" %:::% "reOnly")(formula(object))
  ranefs_prep <- mkNewReTrms_man(re.form = re_fml,
                                 newdata = newdata,
                                 xlevels = c(lapply(lvls_list, "[[", "comb"),
                                             object$xlevels),
                                 re = ranef_tmp)
  names(ranefs_prep$b) <- rownames(ranefs_prep$Zt)
  # Grouping variables can share level names, so the rows are selected by the
  # grouping variable and the level:
  row_grps <- re_row_groups_man(ranefs_prep)

  # One covariance matrix per group-level term of the fit. A grouping variable
  # can have several terms, so the terms of `newdata` are matched with those of
  # the fit by the grouping variable and the coefficient names:
  VarCorr_tmp <- ordinal::VarCorr(object)
  fit_cnms <- lapply(VarCorr_tmp, rownames)
  term_rows <- re_term_rows(
    term_vnms = names(ranefs_prep$cnms),
    term_lvls = unname(ranefs_prep$new_levels[names(ranefs_prep$cnms)]),
    fit_cnms = fit_cnms, n_rows = length(ranefs_prep$b),
    term_cnms = ranefs_prep$cnms
  )
  for (vnm in vnms) {
    lvls_new <- lvls_list[[vnm]]$new
    if (!getOption("projpred.mlvl_pred_new", FALSE)) {
      lvls_exist <- lvls_list[[vnm]]$exist
      lvls_new <- setdiff(lvls_new, lvls_exist)
    }
    if (length(lvls_new) > 0) {
      re_check_draw_cnms(fit_cnms, vnm = vnm, term_rows = term_rows)
      ranefs_prep$b <- re_draw_new(ranefs_prep$b, vnm = vnm,
                                   lvls_new = lvls_new, vc = VarCorr_tmp,
                                   term_rows = term_rows,
                                   rows_vnm = row_grps == vnm)
    }
  }
  return(-drop(as(ranefs_prep$b %*% ranefs_prep$Zt, "matrix")))
}

# For objects of class `gamm4`, the following repair_re() method works as
# repair_re.clmm(): it re-uses the estimated group-level effects for existing
# group levels and draws those for new group levels from a (multivariate)
# Gaussian distribution, and option `projpred.mlvl_pred_new` determines whether
# existing group levels are also considered as new group levels. It uses only
# the grouping variables of `object$random`, because the lme4 fit `object$mer`
# also has one grouping variable for each penalized smooth term.
#
# License/copyright notice: repair_re.gamm4() is inspired by and uses code
# snippets from lme4:::predict.merMod() from lme4 version 1.1-28 (see
# <https://CRAN.R-project.org/package=lme4>). See the `LICENSE` file in
# projpred's root directory for details.
#
# The copyright statement for lme4 version 1.1-28 is:
# Copyright (C) 2003-2022 The LME4 Authors (see
# <https://CRAN.R-project.org/package=lme4>).
#
# The license of lme4 version 1.1-28 is:
# "GPL (>=2)" (see <https://CRAN.R-project.org/package=lme4>).
#' @noRd
#' @export
repair_re.gamm4 <- function(object, newdata) {
  stopifnot(!is.null(newdata))
  vnms <- gamm4_re_vnms(object)
  ranef_tmp <- lme4::ranef(object$mer, condVar = FALSE)[vnms]
  prep <- gamm4_re_prep(object, newdata = newdata, ranef_tmp = ranef_tmp)
  b <- gamm4_re_b(object, prep = prep, ranef_tmp = ranef_tmp)
  return(drop(as(b %*% prep$Zt, "matrix")))
}

# The grouping variables of the group-level terms of a `gamm4` fit.
gamm4_re_vnms <- function(object) {
  vnms <- unique(vapply(reformulas::findbars(object$random), function(bar) {
    deparse_combine(bar[[3]])
  }, character(1)))
  if (any(grepl("[/:]", vnms))) {
    stop("The `/` and `:` syntax for grouping variables is currently not ",
         "supported. Please write out (i.e., create corresponding columns in ",
         "the dataset manually and then adapt the model formula) interaction ",
         "terms.")
  }
  return(vnms)
}

# The parts of repair_re.gamm4() that depend only on `newdata`, the group-level
# formula and the group levels of the fit: the existing and new group levels
# and the random-effects design `Zt` for `newdata`. `ranef_tmp` holds the
# group-level effects of `object` for the grouping variables from
# gamm4_re_vnms(). Fits with the same group-level formula, group levels and
# factor levels of the `gam` component (`object$gam$xlevels`) give the same
# output.
gamm4_re_prep <- function(object, newdata, ranef_tmp) {
  re_fml <- object$random
  vnms <- names(ranef_tmp)
  vnms_miss <- setdiff(vnms, names(newdata))
  if (length(vnms_miss) > 0) {
    stop("Could not find column `", vnms_miss[1], "` in `newdata`.")
  }
  lvls_list <- lapply(setNames(nm = vnms), function(vnm) {
    from_fit <- rownames(ranef_tmp[[vnm]])
    from_new <- as.character(unique(newdata[[vnm]]))
    list(comb = union(from_fit, from_new),
         exist = intersect(from_new, from_fit),
         new = from_new)
  })
  ranefs_prep <- mkNewReTrms_man(re.form = re_fml,
                                 newdata = newdata,
                                 xlevels = c(lapply(lvls_list, "[[", "comb"),
                                             object$gam$xlevels),
                                 re = ranef_tmp,
                                 contrasts = object$re_contrasts)
  return(list(lvls_list = lvls_list, Zt = ranefs_prep$Zt,
              new_levels = ranefs_prep$new_levels, cnms = ranefs_prep$cnms,
              row_grps = re_row_groups_man(ranefs_prep)))
}

# The group-level effects of `object` in the order of the rows of `prep$Zt`
# (`prep` from gamm4_re_prep()), with draws from the fitted (multivariate)
# Gaussian distribution for new group levels.
gamm4_re_b <- function(object, prep, ranef_tmp) {
  b <- mkNewRe_b(ranef_tmp, new_levels = prep$new_levels, cnms = prep$cnms)
  names(b) <- rownames(prep$Zt)

  # (The covariance matrices of the fits at one theta, see projpred_varcorr().)
  VarCorr_tmp <- projpred_varcorr(object$mer, object$projpred_vc)
  term_rows <- re_term_rows(
    term_vnms = names(prep$cnms),
    term_lvls = unname(prep$new_levels[names(prep$cnms)]),
    fit_cnms = object$mer@cnms, n_rows = length(b), term_cnms = prep$cnms
  )
  for (vnm in names(ranef_tmp)) {
    lvls_new <- prep$lvls_list[[vnm]]$new
    if (!getOption("projpred.mlvl_pred_new", FALSE)) {
      lvls_exist <- prep$lvls_list[[vnm]]$exist
      lvls_new <- setdiff(lvls_new, lvls_exist)
    }
    if (length(lvls_new) > 0) {
      re_check_draw_cnms(object$mer@cnms, vnm = vnm, term_rows = term_rows)
      # Grouping variables can share level names, so the rows are selected by
      # the grouping variable and the level:
      b <- re_draw_new(b, vnm = vnm, lvls_new = lvls_new, vc = VarCorr_tmp,
                       term_rows = term_rows,
                       rows_vnm = prep$row_grps == vnm)
    }
  }
  return(b)
}

# The rows of the group-level effects `b` of new data (in the order of the rows
# of the `Zt` of lme4::mkNewReTrms() or mkNewReTrms_man()) for each group-level
# term. `term_vnms` are the grouping variables of the terms in this order and
# `term_lvls` their levels; `fit_cnms` are the terms of the fit (element `cnms`
# of an lme4 fit). With the indices `term_k` of the terms in the fit (from
# re_newdata_term_k()), term t is term `term_k[t]` of the fit. With the
# coefficient names `term_cnms` of the terms (as element `cnms` of
# mkNewReTrms_man()), a term is the term of the fit with the same grouping
# variable and the same coefficient names. Without both, the i-th term of a
# grouping variable is the i-th term of that grouping variable in the fit. This
# can be wrong, because the order of the terms of one grouping variable can
# differ between the fit and new data (see re_term_ord() and
# re_check_draw_terms()).
# Returns one element per term: the index `k` of the term in the fit, its
# grouping variable `vnm` and the row indices as a matrix with one row per
# coefficient and one column per level. Returns `NULL` if a term has no match
# or the rows do not add up to `n_rows`.
re_term_rows <- function(term_vnms, term_lvls, fit_cnms, n_rows,
                         term_cnms = NULL, term_k = NULL) {
  fit_vnms <- names(fit_cnms)
  n_seen <- list()
  start <- 0L
  out <- vector("list", length(term_vnms))
  for (t in seq_along(term_vnms)) {
    vnm <- term_vnms[t]
    if (!is.null(term_k)) {
      k <- term_k[t]
      if (is.na(k) || !identical(fit_vnms[k], vnm)) {
        return(NULL)
      }
    } else if (is.null(term_cnms)) {
      i <- (n_seen[[vnm]] %||% 0L) + 1L
      n_seen[[vnm]] <- i
      k <- which(fit_vnms == vnm)[i]
    } else {
      k <- which(fit_vnms == vnm &
                   vapply(fit_cnms, identical, logical(1), term_cnms[[t]]))
      if (length(k) != 1L) {
        return(NULL)
      }
    }
    if (is.na(k)) {
      return(NULL)
    }
    nc <- length(fit_cnms[[k]])
    lvls <- term_lvls[[t]]
    rows <- start + seq_len(nc * length(lvls))
    out[[t]] <- list(k = k, vnm = vnm,
                     rows = matrix(rows, nrow = nc,
                                   dimnames = list(NULL, lvls)))
    start <- start + length(rows)
  }
  if (start != n_rows) {
    return(NULL)
  }
  return(out)
}

# The order of the group-level terms that reformulas::mkReTrms() gives, from the
# numbers of levels `nl` of the grouping factors of the terms in formula order.
# The order depends on the data: the terms of one grouping variable are in
# formula order if `nl` does not increase, else in reverse formula order.
re_term_ord <- function(nl) {
  if (any(diff(nl) > 0)) {
    return(rev(order(nl)))
  }
  return(seq_along(nl))
}

# The index of the term of the lme4 fit `object` (in `object@cnms`) for each
# group-level term of new data, in the order of the terms of
# lme4::mkNewReTrms() for the new data (`flist_new` is its element `flist`).
# The bars come from the same findbars_x() call as in lme4::mkNewReTrms().
# Returns `NULL` if the terms of the formula do not match the terms of the fit
# or of `flist_new`.
re_newdata_term_k <- function(object, flist_new) {
  bars <- reformulas::findbars_x(
    ("lme4" %:::% "reOnly")(formula(object)),
    specials = "lme4" %:::% "lme4_specials", default.special = "us",
    target = "|",
    expand_doublevert_method = ("lme4" %:::% "getDoublevertDefault")()
  )
  vnms <- vapply(bars, function(bar) deparse_combine(bar[[2]][[3]]),
                 character(1))
  if (length(vnms) == 0 || length(vnms) != length(object@cnms) ||
      !all(vnms %in% names(object@flist)) ||
      !all(vnms %in% names(flist_new))) {
    return(NULL)
  }
  n_lvls <- function(flist) {
    vapply(vnms, function(vnm) length(levels(flist[[vnm]])), integer(1))
  }
  # Term k of the fit is term ord_fit[k] of the formula:
  ord_fit <- re_term_ord(n_lvls(object@flist))
  if (!identical(unname(vnms[ord_fit]), names(object@cnms))) {
    return(NULL)
  }
  # Term t of new data is term ord_new[t] of the formula:
  ord_new <- re_term_ord(n_lvls(flist_new))
  if (!identical(unname(vnms[ord_new]),
                 names(flist_new)[attr(flist_new, "assign")])) {
    return(NULL)
  }
  return(match(ord_new, ord_fit))
}

# Stops if the draws for new levels of grouping variable `vnm` can use the
# covariance matrix of a wrong term. `term_rows` is the output of
# re_term_rows() and `term_k` the output of re_newdata_term_k(). A grouping
# variable with one term in the fit `fit_cnms` needs no check. Without
# `term_k`, the i-th term of `vnm` in new data gets the i-th term of `vnm` in
# the fit. This is correct in distribution only if all terms of `vnm` have the
# same coefficient names: then they have the same columns in `Zt`, and the sum
# of their effects has the same distribution for each assignment.
re_check_draw_terms <- function(fit_cnms, vnm, term_rows, term_k) {
  cnms_v <- fit_cnms[names(fit_cnms) == vnm]
  if (length(cnms_v) < 2) {
    return(invisible(NULL))
  }
  if (is.null(term_rows) ||
      (is.null(term_k) && length(unique(cnms_v)) > 1)) {
    stop_draw_terms(vnm)
  }
  return(invisible(NULL))
}

# The error for group-level terms of grouping variable `vnm` in new data that
# have no match in the terms of the fit.
stop_draw_terms <- function(vnm) {
  stop("projpred cannot match the group-level terms of grouping variable `",
       vnm, "` in `newdata` with the terms of the submodel fit, so it ",
       "cannot draw the group-level effects of the new levels of `", vnm,
       "`. Please report this at <https://github.com/stan-dev/projpred/",
       "issues/>.")
}

# Stops if the terms of new data have no match (`term_rows` from
# re_term_rows() is `NULL`) and grouping variable `vnm` has more than one term
# in the fit (`fit_cnms`). With one term, the draws for new levels of `vnm` use
# the covariance matrix of that term and need no match.
re_check_draw_cnms <- function(fit_cnms, vnm, term_rows) {
  if (is.null(term_rows) && sum(names(fit_cnms) == vnm) > 1) {
    stop_draw_terms(vnm)
  }
  return(invisible(NULL))
}

# The group-level effects `b` (see re_term_rows()) with draws from the
# (multivariate) Gaussian distribution of each term of grouping variable `vnm`
# (covariance matrix from `vc`, as from lme4::VarCorr(), one element per term
# of the fit) for the levels `lvls_new`. The draws of a term are independent of
# those of the other terms of `vnm`. For one term per grouping variable, the
# draws are those of one rmvnorm() call per grouping variable. Without
# `term_rows`, all rows of `vnm` get the draws of its first term. `rows_vnm`
# (logical, one element per row of `b`, or `NULL`) marks the rows of `vnm`, so
# that grouping variables can share level names.
re_draw_new <- function(b, vnm, lvls_new, vc, term_rows, rows_vnm = NULL) {
  if (is.null(term_rows)) {
    is_new <- names(b) %in% lvls_new
    if (!is.null(rows_vnm)) {
      is_new <- is_new & rows_vnm
    }
    b[is_new] <- t(mvtnorm::rmvnorm(
      n = length(lvls_new),
      # Add `[, , drop = FALSE]` to drop attributes:
      sigma = vc[[vnm]][, , drop = FALSE],
      checkSymmetry = FALSE
    ))
    return(b)
  }
  for (tr in term_rows) {
    if (tr$vnm != vnm) {
      next
    }
    is_new <- colnames(tr$rows) %in% lvls_new
    if (!any(is_new)) {
      next
    }
    b[tr$rows[, is_new]] <- t(mvtnorm::rmvnorm(
      n = sum(is_new),
      sigma = vc[[tr$k]][, , drop = FALSE],
      checkSymmetry = FALSE
    ))
  }
  return(b)
}

# For objects of class `mmblogit`, the following repair_re() method will re-use
# the estimated random effects for existing group levels and will draw the
# random effects for new group levels from a (multivariate) Gaussian
# distribution, but option `projpred.mlvl_pred_new` determines whether existing
# group levels are also considered as new group levels.
#
# License/copyright notice: repair_re.mmblogit() is inspired by and uses code
# snippets from lme4:::predict.merMod() from lme4 version 1.1-28 (see
# <https://CRAN.R-project.org/package=lme4>). See the `LICENSE` file in
# projpred's root directory for details.
#
# The copyright statement for lme4 version 1.1-28 is:
# Copyright (C) 2003-2022 The LME4 Authors (see
# <https://CRAN.R-project.org/package=lme4>).
#
# The license of lme4 version 1.1-28 is:
# "GPL (>=2)" (see <https://CRAN.R-project.org/package=lme4>).
#' @noRd
#' @export
repair_re.mmblogit <- function(object, newdata) {
  stopifnot(!is.null(newdata))
  vnms <- names(object$groups)
  stopifnot(length(vnms) == length(object$random.effects))
  if (utils::packageVersion("mclogit") < "0.9") {
    stopifnot(length(vnms) == 1)
  } else if (length(vnms) < length(object$random)) {
    stop("The length of `<mmblogit_object>$random` is greater than that of ",
         "`vnms = c(\"", paste(vnms, collapse = "\", \""), "\")`.")
  }
  # The number of latent response categories:
  nlats <- ncol(object$D)
  # Coerce the random effects into the same format as the output of ranef() from
  # packages 'lme4' and 'ordinal':
  ranef_tmp <- lapply(
    setNames(seq_along(object$random.effects), vnms),
    function(grp_idx) {
      if (utils::packageVersion("mclogit") < "0.9") {
        obj_rand <- object$random
        VarCov_idx <- 1
      } else {
        if (length(object$random) < grp_idx) {
          stop("Unexpected length of `<mmblogit_object>$random`.")
        }
        obj_rand <- object$random[[grp_idx]]
        VarCov_idx <- vnms[grp_idx]
      }
      if (length(obj_rand$groups) > 1) {
        stop("It seems like you fitted a model with a nested group-level ",
             "term. Currently, these are not supported.")
      }
      # The number of group-level coefficients per latent category (the columns
      # of the group-level model matrix, for example K - 1 for a factor with K
      # levels):
      ncoefs <- ncol(object$VarCov[[VarCov_idx]]) %/% nlats
      # The coercion itself:
      ranef_i <- matrix(
        object$random.effects[[grp_idx]],
        nrow = nlats * ncoefs,
        ncol = nlevels(object$groups[[vnms[grp_idx]]]),
        dimnames = list(colnames(object$VarCov[[VarCov_idx]]),
                        levels(object$groups[[vnms[grp_idx]]]))
      )
      return(as.data.frame(t(ranef_i)))
    }
  )
  lvls_list <- lapply(setNames(nm = vnms), function(vnm) {
    from_fit <- levels(object$groups[[vnm]])
    if (!vnm %in% names(newdata)) {
      stop("Could not find column `", vnm, "` in `newdata`.")
    }
    from_new <- unique(newdata[, vnm])
    if (is.factor(from_new)) {
      # Strictly speaking, this is not necessary (currently), but include it for
      # safety reasons, in case downstream code is changed in the future (or in
      # case the behavior of `factor`s in R is changed in general):
      from_new <- as.character(from_new)
    }
    list(comb = union(from_fit, from_new),
         exist = intersect(from_new, from_fit),
         new = from_new)
  })
  # Create the lme4-type random-effects formula needed by mkNewReTrms_man():
  if (utils::packageVersion("mclogit") < "0.9") {
    re_fml <- update(object$random$formula,
                     paste("~ . |", object$random$groups))
  } else {
    for (grp_idx in seq_along(object$random)) {
      re_fml_i <- update(object$random[[grp_idx]]$formula,
                         paste("~ . |", object$random[[grp_idx]]$groups))
      if (grp_idx == 1) {
        re_fml <- re_fml_i
      } else {
        re_fml <- update(re_fml, paste("~ . +", as.character(re_fml_i[2])))
      }
    }
  }
  # Get random effects for existing group levels (and zero for new group levels)
  # as well as the random-effects model matrix:
  ranefs_prep <- mkNewReTrms_man(re.form = re_fml,
                                 newdata = newdata,
                                 xlevels = c(lapply(lvls_list, "[[", "comb"),
                                             object$xlevels),
                                 re = ranef_tmp,
                                 D = object$D,
                                 contrasts = object$re_contrasts)
  names(ranefs_prep$b) <- rownames(ranefs_prep$Zt)
  # Grouping variables can share level names, so the rows are selected by the
  # grouping variable and the level:
  row_grps <- re_row_groups_man(ranefs_prep)

  VarCorr_tmp <- object$VarCov
  if (utils::packageVersion("mclogit") < "0.9") {
    VarCorr_tmp <- setNames(VarCorr_tmp, vnms)
  }
  for (vnm in vnms) {
    lvls_new <- lvls_list[[vnm]]$new
    if (!getOption("projpred.mlvl_pred_new", FALSE)) {
      lvls_exist <- lvls_list[[vnm]]$exist
      lvls_new <- setdiff(lvls_new, lvls_exist)
    }
    if (length(lvls_new) > 0) {
      is_new <- row_grps == vnm & names(ranefs_prep$b) %in% lvls_new
      ranefs_prep$b[is_new] <- t(mvtnorm::rmvnorm(
        n = length(lvls_new),
        sigma = VarCorr_tmp[[vnm]],
        checkSymmetry = FALSE
      ))
    }
  }
  re_vec <- drop(as(ranefs_prep$b %*% ranefs_prep$Zt, "matrix"))
  re_mat <- matrix(re_vec, nrow = nlats, ncol = nrow(newdata),
                   dimnames = list(colnames(object$D), NULL))
  return(t(re_mat))
}
