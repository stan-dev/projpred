# Common documentation ----------------------------------------------------

#' Predictions from a submodel (after projection)
#'
#' The [proj_predict()] function draws from the projected posterior
#' predictive distribution of the submodel that the reference model
#' has been projected onto. By definition, these draws have higher
#' variability than draws of the expected value of the posterior
#' predictive distribution computed by [proj_epred()]. This is because
#' the aleatoric uncertainty from the data model is incorporated in
#' [proj_predict()].
#'
#' The [proj_epred()] function draws from the distribution of the
#' expected value of the projected posterior predictive distribution.
#' By definition, these predictions have smaller variability than the
#' projected posterior predictions performed by [proj_predict()]. This
#' is because only the epistemic uncertainty in the expected value of
#' the projected posterior predictive distribution is incorporated in
#' the draws, while the aleatoric uncertainty from the data model is
#' not included. However, the estimated means of both methods averaged
#' across draws should be very similar.
#'
#' The [proj_linpred()] function draws from the projected posterior of the
#' linear predictors, that is, draws before applying any link functions
#' or other transformations. These linear predictors can also be
#' transformed to response scale with argument `transform = TRUE`, which
#' produces draws equivalent to draws produced by [proj_epred()].
#' Furthermore, [proj_linpred()] returns the corresponding log predictive
#' density values if the (original or new) dataset contains response values.
#'
#' All these predictions can be performed for the data used to fit the
#' reference model or for new data. If the projection has not been
#' performed yet, all three functions call [project()] internally to
#' perform the projection. All three functions can also handle
#' multiple submodels at once (for `object`s of class `vsel` or
#' `object`s returned by a [project()] call to an object of class
#' `vsel`; see [project()]).
#'
#' @name pred-projection
#'
#' @template args-newdata
#' @param object An object returned by [project()] or an object that can be
#'   passed to argument `object` of [project()].
#' @param filter_nterms Only applies if `object` is an object returned by
#'   [project()]. In that case, `filter_nterms` can be used to filter `object`
#'   for only those elements (submodels) with a number of predictor terms in
#'   `filter_nterms`. Therefore, needs to be a numeric vector or `NULL`. If
#'   `NULL`, use all submodels.
#' @param transform For [proj_linpred()] only (not applicable for [proj_epred()]
#'   which always uses `transform = TRUE` internally). A single logical value indicating
#'   whether the linear predictor should be transformed to response scale using
#'   the inverse-link function (`TRUE`) or not (`FALSE`). In case of the latent
#'   projection, argument `transform` is similar in spirit to argument
#'   `resp_oscale` from other functions and affects the scale of both output
#'   elements `pred` and `lpd` (see sections "Details" and "Value" below).
#' @param integrated For [proj_linpred()] and [proj_epred()] only. A single logical value
#'   indicating whether the output should be averaged across the projected
#'   posterior draws (`TRUE`) or not (`FALSE`).
#' @param nresample_clusters For [proj_predict()] with clustered projection (and
#'   nonconstant weights for the projected draws) only. Number of draws to
#'   return from the predictive distributions of the submodel(s). Not to be
#'   confused with argument `nclusters` of [project()]: `nresample_clusters`
#'   gives the number of draws (*with* replacement) from the set of clustered
#'   posterior draws after projection (with this set being determined by
#'   argument `nclusters` of [project()]).
#' @param allow_nonconst_wdraws_prj Only relevant for [proj_linpred()] and
#'   [proj_epred()] and only if `integrated` is `FALSE`. A single logical value indicating whether to
#'   allow projected draws with different (i.e., nonconstant) weights (`TRUE`)
#'   or not (`FALSE`). If `return_draws_matrix` is `TRUE`,
#'   `allow_nonconst_wdraws_prj` is internally set to `TRUE` as well.
#'   **CAUTION**: Expert use only because if set to `TRUE`, the weights of the
#'   projected draws are stored in attributes `wdraws_prj` and handling these
#'   attributes requires special care (e.g., when subsetting the returned
#'   matrices).
#' @param return_draws_matrix A single logical value indicating whether to
#'   return an object (in case of [proj_predict()]) or objects (in case of
#'   [proj_linpred()] and [proj_epred()]) of class `draws_matrix` (see
#'   [posterior::draws_matrix()]). In case of [proj_linpred()] or
#'   [proj_epred()] and projected
#'   draws with nonconstant weights (as well as `integrated` being `FALSE`),
#'   [posterior::weight_draws()] is applied internally.
#' @param .seed Pseudorandom number generation (PRNG) seed by which the same
#'   results can be obtained again if needed. Passed to argument `seed` of
#'   [set.seed()], but can also be `NA` to not call [set.seed()] at all. If not
#'   `NA`, then the PRNG state is reset (to the state before calling
#'   [proj_linpred()], [proj_epred()], or [proj_predict()]) upon exiting
#'   [proj_linpred()], [proj_epred()], or [proj_predict()]. Here, `.seed` is
#'   used for drawing new group-level effects in case of a multilevel submodel
#'   and for drawing from the predictive distributions of the submodel(s) in
#'   case of [proj_predict()]. If a clustered projection was performed, then in
#'   [proj_predict()], `.seed` is also used for drawing from the set of
#'   projected clusters of posterior draws (see argument `nresample_clusters`).
#'   If [project()] is called internally with `seed = NA` (or with `seed` being
#'   a lazily evaluated expression that uses the PRNG), then `.seed` also
#'   affects the PRNG usage there.
#' @param resp_oscale Only relevant for the latent projection. A single logical
#'   value indicating whether to draw from the posterior-projection predictive
#'   distributions on the original response scale (`TRUE`) or on latent scale
#'   (`FALSE`).
#' @param ... Arguments passed to [project()] if `object` is not already an
#'   object returned by [project()]. Otherwise, these arguments give a
#'   warning.
#'
#' @details Currently, [proj_predict()] ignores observation weights that are not
#'   equal to `1`. A corresponding warning is thrown if this is the case.
#'
#'   In case of the latent projection and `transform = FALSE`:
#'   * Output element `pred` contains the linear predictors without any
#'   modifications that may be due to the original response distribution (e.g.,
#'   for a [brms::cumulative()] model, the ordered thresholds are not taken into
#'   account).
#'   * Output element `lpd` contains the *latent* log predictive density values,
#'   i.e., those corresponding to the latent Gaussian distribution. If `newdata`
#'   is not `NULL`, this requires the latent response values to be supplied in a
#'   column called `.<response_name>` of `newdata` where `<response_name>` needs
#'   to be replaced by the name of the original response variable (if
#'   `<response_name>` contained parentheses, these have been stripped off by
#'   [init_refmodel()]; see the left-hand side of `formula(<refmodel>)`). For
#'   technical reasons, the existence of column `<response_name>` in `newdata`
#'   is another requirement (even though `.<response_name>` is actually used).
#'
#' @return In the following, \eqn{S_{\mathrm{prj}}}{S_prj}, \eqn{N},
#'   \eqn{C_{\mathrm{cat}}}{C_cat}, and \eqn{C_{\mathrm{lat}}}{C_lat} from help
#'   topic [refmodel-init-get] are used. (For [proj_linpred()] with `integrated
#'   = TRUE`, we have \eqn{S_{\mathrm{prj}} = 1}{S_prj = 1}.) Furthermore, let
#'   \eqn{C} denote either \eqn{C_{\mathrm{cat}}}{C_cat} (if `transform = TRUE`)
#'   or \eqn{C_{\mathrm{lat}}}{C_lat} (if `transform = FALSE`). Then, if the
#'   prediction is done for one submodel only (i.e., `length(nterms) == 1 ||
#'   !is.null(predictor_terms)` in the explicit or implicit call to [project()],
#'   see argument `object`):
#'   * [proj_linpred()] returns a `list` with the following elements:
#'       + Element `pred` contains the actual predictions, i.e., the linear
#'       predictors, possibly transformed to response scale (depending on
#'       argument `transform`).
#'       + Element `lpd` is non-`NULL` only if `newdata` is `NULL` or if
#'       `newdata` contains response values in the corresponding column. In that
#'       case, it contains the log predictive density values (conditional on
#'       each of the projected parameter draws if `integrated = FALSE` and
#'       averaged across the projected parameter draws if `integrated = TRUE`).
#'
#'       In case of (i) the traditional projection, (ii) the latent projection
#'       with `transform = FALSE`, or (iii) the latent projection with
#'       `transform = TRUE` and `<refmodel>$family$cats` (where `<refmodel>` is
#'       an object resulting from [init_refmodel()]; see also
#'       [extend_family()]'s argument `latent_y_unqs`) being `NULL`, both
#'       elements are \eqn{S_{\mathrm{prj}} \times N}{S_prj x N} matrices
#'       (converted to a---possibly weighted---`draws_matrix` if argument
#'       `return_draws_matrix` is `TRUE`, see the description of this argument).
#'       In case of (i) the augmented-data projection or (ii) the latent
#'       projection with `transform = TRUE` and `<refmodel>$family$cats` being
#'       not `NULL`, `pred` is an \eqn{S_{\mathrm{prj}} \times N \times C}{S_prj
#'       x N x C} array (if argument `return_draws_matrix` is `TRUE`, this array
#'       is "compressed" to an \eqn{S_{\mathrm{prj}} \times (N \cdot C)}{S_prj x
#'       (N * C)} matrix---with the columns consisting of \eqn{C} blocks of
#'       \eqn{N} rows---and then converted to a---possibly
#'       weighted---`draws_matrix`) and `lpd` is an \eqn{S_{\mathrm{prj}} \times
#'       N}{S_prj x N} matrix (converted to a---possibly
#'       weighted---`draws_matrix` if argument `return_draws_matrix` is `TRUE`).
#'       If `return_draws_matrix` is `FALSE` and `allow_nonconst_wdraws_prj` is
#'       `TRUE` and `integrated` is `FALSE` and the projected draws have
#'       nonconstant weights, then both `list` elements have the weights of
#'       these draws stored in an attribute `wdraws_prj`. (If
#'       `return_draws_matrix`, `allow_nonconst_wdraws_prj`, and `integrated`
#'       are all `FALSE`, then projected draws with nonconstant weights cause an
#'       error.)
#'   * [proj_epred()] is a wrapper around [proj_linpred()] with `transform =
#'   TRUE` and returns only the draws of the expected value of the projected
#'   posterior predictive distribution on the response scale (i.e., the `pred`
#'   element of the `list` returned by [proj_linpred()], without the `lpd`
#'   element). The structure of the returned object is the same as that of the
#'   `pred` element described for [proj_linpred()] above.
#'   * [proj_predict()] returns an \eqn{S_{\mathrm{prj}} \times N}{S_prj x N}
#'   matrix of predictions where \eqn{S_{\mathrm{prj}}}{S_prj} denotes
#'   `nresample_clusters` in case of clustered projection (or, more generally,
#'   in case of projected draws with nonconstant weights). If argument
#'   `return_draws_matrix` is `TRUE`, the returned matrix is converted to a
#'   `draws_matrix` (see [posterior::draws_matrix()]). In case of (i) the
#'   augmented-data projection or (ii) the latent projection with `resp_oscale =
#'   TRUE` and `<refmodel>$family$cats` being not `NULL`, the returned matrix
#'   (or `draws_matrix`) has an attribute called `cats` (the character vector of
#'   response categories) and the values of the matrix (or `draws_matrix`) are
#'   the predicted indices of the response categories (these indices refer to
#'   the order of the response categories from attribute `cats`).
#'
#'   If the prediction is done for more than one submodel, the output from above
#'   is returned for each submodel, giving a named `list` with one element for
#'   each submodel (the names of this `list` being the numbers of predictor
#'   terms of the submodels when counting the intercept, too).
#'
#'   For a reference model with more than one predicted distributional
#'   parameter (argument `dpars` of [init_refmodel()]), [proj_linpred()] with
#'   `transform = FALSE` returns `pred` and `lpd` as named `list`s with one
#'   element (as described above) for each distributional parameter. The
#'   element of `lpd` is `NULL` for the parameters other than `mu`. With
#'   `transform = TRUE`, the structure is the one described above.
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Projection onto an arbitrary combination of predictor terms (with a small
#' # value for `ndraws`, but only for the sake of speed in this example; this
#' # is not recommended in general):
#' prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), ndraws = 21,
#'                seed = 9182)
#'
#' # Predictions (at the training points) from the submodel onto which the
#' # reference model was projected:
#' prjl <- proj_linpred(prj)
#' prje <- proj_epred(prj)
#' prjp <- proj_predict(prj, .seed = 7364)
#'
NULL

# Function definitions ----------------------------------------------------

## The 'helper' for proj_linpred, proj_epred, and proj_predict, ie. does all
## the functionality that is common to them. It essentially checks all the arguments
## and sets them to their respective defaults and then loops over the
## projections. For each projection, it evaluates the fun-function, which
## calculates the linear predictor if called from proj_linpred and samples from
## the predictive distribution if called from proj_predict.
proj_helper <- function(object, newdata, onesub_fun, filter_nterms = NULL,
                        ..., call = rlang::caller_env()) {
  if (inherits(object, "projection") || is_proj_list(object)) {
    if (!is.null(filter_nterms)) {
      if (!is_proj_list(object)) {
        object <- list(object)
      }
      projs <- Filter(
        function(x) {
          count_terms_chosen(x$predictor_terms) %in% (filter_nterms + 1)
        },
        object
      )
      if (!length(projs)) {
        rlang::abort("Invalid `filter_nterms`.", call = call)
      }
    } else {
      projs <- object
    }
  } else {
    ## reference model or varsel object obtained, so run the projection
    projs <- with_error_call(project(object = object, ...), from = "project",
                             call = call)
  }

  if (!is_proj_list(projs)) {
    projs <- list(projs)
  }

  if (is.null(newdata)) {
    extract_y_ind <- TRUE
  } else {
    if (!inherits(newdata, c("matrix", "data.frame"))) {
      rlang::stop_input_type(newdata, c("a data frame", "a matrix"),
                             allow_null = TRUE, call = call)
    }
    # (complete.cases() as in na.fail(), which this check replaces)
    if (!all(stats::complete.cases(newdata))) {
      rlang::abort("`newdata` must not contain missing values.", call = call)
    }
    y_nm <- extract_terms_response(projs[[1]]$refmodel$formula)$response
    # Note: At this point, even for the binomial family with > 1 trials, we
    # expect only one response column name (the one for the successes), as
    # handled by get_refmodel.stanreg(), for example. Therefore, perform the
    # following check (needed for `extract_y_ind` later):
    stopifnot(length(y_nm) == 1)
    if (projs[[1]]$refmodel$family$for_latent) {
      # Remove the leading dot which was added in init_refmodel():
      y_nm <- sub("^\\.", "", y_nm)
    }
    ### Might be helpful as a starting point in the future, but commented
    ### because some prediction functions might require only those columns from
    ### the original dataset which are needed for the corresponding submodel:
    # newdata_dummy <- projs[[1]]$refmodel$fetch_data()
    # if (is.data.frame(newdata) ||
    #     (is.matrix(newdata) && !is.null(colnames(newdata)))) {
    #   if (!setequal(setdiff(colnames(newdata), y_nm),
    #                 setdiff(colnames(newdata_dummy), y_nm))) {
    #     stop("`newdata` has to contain the same columns as the original ",
    #          "dataset (apart from ", paste(y_nm, collapse = ", "), ").")
    #   }
    # } else {
    #   warning("It seems like `newdata` is a matrix without column names. ",
    #           "It is safer to provide column names.")
    # }
    ###
    extract_y_ind <- y_nm %in% colnames(newdata)
    check_newdata_vars(projs, newdata, call = call)
  }

  names(projs) <- sapply(projs, function(proj) {
    count_terms_chosen(proj$predictor_terms)
  })

  # (with_error_call(): the errors of the functions of the reference model
  # about user input, see abort_no_call())
  preds <- with_error_call(
    lapply(projs, onesub_fun, newdata = newdata,
           extract_y_ind = extract_y_ind, ..., call = call),
    call = call
  )

  return(unlist_proj(preds))
}

# Stops if `newdata` lacks a variable of the formula of the submodel of a
# `projection` object in `projs`. The response is not needed. A variable that
# the environment of the formula (or its parents) has as an object that is not
# a function is not needed either: the model frame takes it from there. This
# does not hold for a column of the training data, which `newdata` must have
# also if the environment (for example the global environment) has it. (The
# offsets and the observation weights come from extract_model_data().) Only
# the default divergence minimizer and the default `proj_predfun` (see
# init_refmodel()) are known to need the variables of the submodel formula, so
# a projection with a custom one of these functions is not checked. A
# projection with the draws of the reference model (see proj_full_ref()) is
# not checked either: its predictions come from `ref_predfun`.
check_newdata_vars <- function(projs, newdata, call = rlang::caller_env()) {
  not_found <- new.env()
  has_var <- function(v, env) {
    val <- get0(v, envir = env, inherits = TRUE, ifnotfound = not_found)
    return(!identical(val, not_found) && !is.function(val))
  }
  miss <- unique(unlist(lapply(projs, function(proj) {
    refm <- proj$refmodel
    if (is_ref_draws(proj) ||
        !uses_divmin(refm, which = c("divmin", "divmin_augdat")) ||
        !isTRUE(attr(refm$mu_fun, "projpred_default_predfun"))) {
      return(character())
    }
    fml <- formula.projection(proj)
    vars <- setdiff(all.vars(fml[[length(fml)]]), colnames(newdata))
    env <- environment(fml) %||% emptyenv()
    # A column of the training data must be in `newdata`, also if the formula
    # environment (for example the global environment) has an object of that
    # name:
    is_data_col <- vars %in% colnames(refm$fetch_data())
    return(vars[is_data_col |
                  !vapply(vars, has_var, logical(1), env = env)])
  })))
  if (length(miss) > 0) {
    rlang::abort(paste0(
      "`newdata` lacks the variable(s) ",
      paste0("`", miss, "`", collapse = ", "), ", which the ",
      if (length(projs) > 1) "submodels need" else "submodel needs", "."
    ), call = call)
  }
  return(invisible(NULL))
}

#' @rdname pred-projection
#' @export
proj_linpred <- function(object, newdata = NULL, offsetnew = NULL,
                         weightsnew = NULL, filter_nterms = NULL,
                         transform = FALSE, integrated = FALSE,
                         allow_nonconst_wdraws_prj = return_draws_matrix,
                         return_draws_matrix = FALSE, .seed = NA, ...) {
  warn_unused_dots_pred("proj_linpred()", names(formals(proj_linpred)), object,
                        ...)
  check_filter_nterms(filter_nterms)
  rlang::check_bool(transform)
  rlang::check_bool(integrated)
  rlang::check_bool(return_draws_matrix)
  rlang::check_bool(allow_nonconst_wdraws_prj)
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  # (after the RNG state is saved: `.seed` can be an expression that uses the
  # PRNG)
  check_seed(.seed)
  if (!is.na(.seed)) {
    # Set seed, but ensure the old RNG state is restored on exit:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(.seed)
  }

  if (return_draws_matrix) {
    allow_nonconst_wdraws_prj <- TRUE
  }

  ## proj_helper lapplies fun to each projection in object
  proj_helper(
    object = object, newdata = newdata,
    offsetnew = offsetnew, weightsnew = weightsnew,
    onesub_fun = proj_linpred_aux, filter_nterms = filter_nterms,
    transform = transform, integrated = integrated,
    allow_nonconst_wdraws_prj = allow_nonconst_wdraws_prj,
    return_draws_matrix = return_draws_matrix, ...
  )
}

## function applied to each projected submodel in case of proj_linpred()
proj_linpred_aux <- function(proj, newdata, offsetnew, weightsnew,
                             transform = FALSE, integrated = FALSE,
                             extract_y_ind = TRUE,
                             allow_nonconst_wdraws_prj = return_draws_matrix,
                             return_draws_matrix = FALSE,
                             ..., call = rlang::caller_env()) {
  if (n_dpars(proj$refmodel) > 1L && !transform) {
    # One latent-scale result per predicted dpar (see `R/dpars.R`):
    outs <- lapply(setNames(nm = proj$refmodel$dpars), function(dpar) {
      # (The latent response belongs to `mu`, so the other dpars get no
      # `lpd`.)
      proj_linpred_aux(
        proj_dpar(proj, dpar), newdata = newdata, offsetnew = offsetnew,
        weightsnew = weightsnew, transform = FALSE, integrated = integrated,
        extract_y_ind = extract_y_ind && dpar == "mu",
        allow_nonconst_wdraws_prj = allow_nonconst_wdraws_prj,
        return_draws_matrix = return_draws_matrix, ..., call = call
      )
    })
    return(list(pred = lapply(outs, "[[", "pred"),
                lpd = lapply(outs, "[[", "lpd")))
  }
  if (!proj[["const_wdraws_prj"]] && !allow_nonconst_wdraws_prj &&
      !integrated) {
    rlang::abort(paste0(
      "The projected draws have different (i.e., nonconstant) weights, so ",
      "please use either `allow_nonconst_wdraws_prj = TRUE` (and then ",
      "don't forget that all downstream analyses need to take the weights ",
      "into account) or `return_draws_matrix = TRUE`, the latter being ",
      "recommended."
    ), call = call)
  }
  mdat <- proj$refmodel$extract_model_data(proj$refmodel$fit, newdata = newdata,
                                           wrhs = weightsnew, orhs = offsetnew,
                                           extract_y = extract_y_ind)
  weights <- mdat$weights
  offset <- mdat$offset
  pred_sub <- proj_mu(proj, newdata = newdata, offset = offset,
                      transform = transform)
  lpreds_sub <- NULL
  # (only the response-scale functions need these variables)
  data_oscale <- NULL
  if (proj$refmodel$family$for_latent && transform) {
    # (latent predictions for the lost signal, see latent_ll_lost())
    lpreds_sub <- t(pred_sub)
    if (n_dpars(proj$refmodel) > 1L) {
      # The latent predictions and the lost signals of all predicted dpars
      # (see `R/latent_dpars.R`); only `mu` has offsets:
      projs_dpar <- lapply(setNames(nm = proj$refmodel$dpars), proj_dpar,
                           proj = proj)
      lpreds_sub <- c(list(mu = lpreds_sub), lapply(
        projs_dpar[-1], function(proj_d) {
          t(proj_mu(proj_d, newdata = newdata,
                    offset = rep(0, length(offset)), transform = FALSE))
        }
      ))
      proj$lost_sd <- lapply(projs_dpar, "[[", "lost_sd")
    }
    data_oscale <- latent_oscale_data(proj$refmodel$family,
                                      newdata %||% proj$refmodel$fetch_data(),
                                      call = call)
    pred_sub <- call_oscale(
      proj$refmodel$family$latent_ilink,
      lpreds_sub, cl_ref = proj$cl_ref, wdraws_ref = proj$wdraws_ref,
      data_oscale = data_oscale
    )
    if (length(dim(pred_sub)) < 2) {
      stop("Unexpected structure for the output of `latent_ilink`.")
    }
  }
  ynew <- mdat$y
  if (!is.null(ynew) && proj$refmodel$family$for_latent && !transform) {
    if (is.null(newdata)) {
      newdata_lat <- newdata
      if (inherits(proj$refmodel$fit, "stanreg") &&
          length(proj$refmodel$fit$offset) > 0) {
        newdata_lat <- proj$refmodel$fetch_data()
        newdata_lat$projpred_internal_offs_stanreg <- offset
      }
      ynew <- rowMeans(proj$refmodel$ref_predfun(
        fit = proj$refmodel$fit,
        newdata = newdata_lat,
        excl_offs = FALSE,
        mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)
      ))
    } else {
      ynew <- eval_lhs(formula = proj$refmodel$formula, data = newdata)
    }
  }
  lpd_out <- compute_lpd(ynew = ynew, newdata = newdata, pred_sub = pred_sub,
                         proj = proj, weights = weights,
                         transformed = transform, lpreds_sub = lpreds_sub,
                         data_oscale = data_oscale, call = call)
  if (proj$refmodel$family$for_latent && transform) {
    pred_sub <- latent_epred_lost(proj$refmodel$family, lpreds = lpreds_sub,
                                  ilpreds = pred_sub, lost_sd = proj$lost_sd,
                                  dis = proj$dis, cl_ref = proj$cl_ref,
                                  wdraws_ref = proj$wdraws_ref,
                                  data_oscale = data_oscale)
    if (all(is.na(pred_sub))) {
      message(
        "`latent_ilink` (or `latent_epred`) returned only `NA`s, so the ",
        "corresponding output will also be `NA` as long as `transform = TRUE`."
      )
    }
  }
  if (integrated) {
    if (proj$refmodel$family$for_latent && transform &&
        length(dim(pred_sub)) == 3) {
      pred_sub <- arr2augmat(pred_sub, margin_draws = 1)
    }
    ## average over the projected draws
    if (proj$refmodel$family$for_latent && transform &&
        !inherits(pred_sub, "augmat")) {
      pred_sub <- proj$wdraws_prj %*% pred_sub
    } else {
      pred_sub <- structure(pred_sub %*% proj$wdraws_prj,
                            ndiscrete = attr(pred_sub, "ndiscrete"),
                            class = oldClass(pred_sub))
    }
    if (!is.null(lpd_out)) {
      if (!(proj$refmodel$family$for_latent && transform)) {
        marg_obs <- 1
      } else {
        marg_obs <- 2
      }
      lpd_out <- as.matrix(
        apply(lpd_out, marg_obs, log_weighted_mean_exp, proj$wdraws_prj)
      )
    }
  }
  if (inherits(pred_sub, "augmat")) {
    pred_sub <- augmat2arr(pred_sub, margin_draws = 1)
  } else if (!(proj$refmodel$family$for_latent && transform)) {
    pred_sub <- t(pred_sub)
  }
  if (!is.null(lpd_out) &&
      (!proj$refmodel$family$for_latent ||
       (proj$refmodel$family$for_latent && integrated) ||
       (proj$refmodel$family$for_latent && !transform))) {
    lpd_out <- t(lpd_out)
  }
  if (!proj[["const_wdraws_prj"]] && !integrated) {
    attr(pred_sub, "wdraws_prj") <- proj[["wdraws_prj"]]
    if (!is.null(lpd_out)) {
      attr(lpd_out, "wdraws_prj") <- proj[["wdraws_prj"]]
    }
  }
  if (return_draws_matrix) {
    if (length(dim(pred_sub)) == 3) {
      pred_sub <- structure(t(arr2augmat(pred_sub, margin_draws = 1)),
                            wdraws_prj = attr(pred_sub, "wdraws_prj"))
    }
    pred_sub <- mat2drmat(pred_sub)
    if (!is.null(lpd_out)) {
      lpd_out <- mat2drmat(lpd_out)
    }
  }
  return(nlist(pred = pred_sub, lpd = lpd_out))
}

# `lpreds_sub`: for the latent projection with `transformed = TRUE`, the latent
# predictions that give `pred_sub` (for the lost signal, see latent_ll_lost()).
# `data_oscale`: as in call_oscale().
compute_lpd <- function(ynew, newdata, pred_sub, proj, weights, transformed,
                        lpreds_sub = NULL, data_oscale = NULL,
                        call = rlang::caller_env()) {
  if (!is.null(ynew)) {
    ## compute also the log-density
    target <- get_standard_y(ynew, weights, proj$refmodel$family, call = call)
    ynew <- target$y
    weights <- target$weights
    if ((!proj$refmodel$family$for_latent ||
         (proj$refmodel$family$for_latent && transformed)) &&
        !is.null(proj$refmodel$family$cats)) {
      ynew <- as.factor(ynew)
      if (!all(levels(ynew) %in% proj$refmodel$family$cats)) {
        if (proj$refmodel$family$for_augdat) {
          y_unqs_str <- "augdat_y_unqs"
        } else {
          y_unqs_str <- "latent_y_unqs"
        }
        rlang::abort(paste0(
          "The levels of the response variable (after coercing it to a ",
          "`factor`) have to be a subset of `family$cats`. Either modify ",
          "`newdata` or the function supplied to `extract_model_data` in ",
          "init_refmodel() accordingly or see the documentation for ",
          "extend_family()'s argument `", y_unqs_str, "` to solve this."
        ), call = call)
      }
      # Re-assign the original levels because some levels might be missing:
      ynew <- factor(ynew, levels = proj$refmodel$family$cats)
    } else if (proj$refmodel$family$for_latent && transformed &&
               is.null(proj$refmodel$family$cats) &&
               (is.factor(ynew) || is.character(ynew) || is.logical(ynew))) {
      rlang::abort(paste0(
        "If the original (i.e., non-latent) response is `factor`-like, ",
        "`family$cats` must not be `NULL`. See the documentation for ",
        "extend_family()'s argument `latent_y_unqs` to solve this."
      ), call = call)
    }
    if (!transformed) {
      pred_sub <- proj$refmodel$family$linkinv(pred_sub)
    }
    if (proj$refmodel$family$for_latent && transformed) {
      ll_oscale_out <- latent_ll_lost(
        proj$refmodel$family, lpreds = lpreds_sub, ilpreds = pred_sub,
        lost_sd = proj$lost_sd, dis = proj$dis, y_oscale = ynew, wobs = weights,
        cens = eval_el2_not_null(attr(proj$refmodel$family$latent_ll_oscale,
                                      "cens_var"),
                                 newdata %||% proj$refmodel$fetch_data()),
        cl_ref = proj$cl_ref, wdraws_ref = proj$wdraws_ref,
        data_oscale = data_oscale
      )
      if (!is.matrix(ll_oscale_out)) {
        stop("Unexpected structure for the output of `latent_ll_oscale`.")
      }
      if (all(is.na(ll_oscale_out))) {
        message(
          "`latent_ll_oscale` returned only `NA`s, so the corresponding ",
          "output will also be `NA` as long as `transform = TRUE`."
        )
      }
      return(ll_oscale_out)
    } else {
      if (proj$refmodel$family$for_latent && all(is.na(proj$refmodel$dis))) {
        message(
          "Cannot calculate LPD values if `transform = FALSE` and ",
          "`<refmodel>$dis` consists of only `NA`s. If it is not possible to ",
          "supply values to argument `dis` of init_refmodel(), consider ",
          "switching to `transform = TRUE` (which might require the ",
          "specification of functions needed by extend_family())."
        )
      }
      return(proj$refmodel$family$ll_fun(pred_sub, proj$dis, ynew, weights))
    }
  } else {
    return(NULL)
  }
}

#' @rdname pred-projection
#' @export
proj_predict <- function(object, newdata = NULL, offsetnew = NULL,
                         weightsnew = NULL, filter_nterms = NULL,
                         nresample_clusters = 1000, return_draws_matrix = FALSE,
                         .seed = NA, resp_oscale = TRUE, ...) {
  warn_unused_dots_pred("proj_predict()", names(formals(proj_predict)), object,
                        ...)
  check_filter_nterms(filter_nterms)
  rlang::check_number_whole(nresample_clusters, min = 1)
  rlang::check_bool(return_draws_matrix)
  rlang::check_bool(resp_oscale)
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  # (after the RNG state is saved: `.seed` can be an expression that uses the
  # PRNG)
  check_seed(.seed)
  if (!is.na(.seed)) {
    # Set seed, but ensure the old RNG state is restored on exit:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(.seed)
  }

  ## proj_helper lapplies fun to each projection in object
  proj_helper(
    object = object, newdata = newdata,
    offsetnew = offsetnew, weightsnew = weightsnew,
    onesub_fun = proj_predict_aux, filter_nterms = filter_nterms,
    nresample_clusters = nresample_clusters, resp_oscale = resp_oscale,
    return_draws_matrix = return_draws_matrix, ...
  )
}

#' @rdname pred-projection
#' @export
proj_epred <- function(object, newdata = NULL, offsetnew = NULL,
                       weightsnew = NULL, filter_nterms = NULL,
                       integrated = FALSE,
                       allow_nonconst_wdraws_prj = return_draws_matrix,
                       return_draws_matrix = FALSE, .seed = NA, ...) {
  out <- with_error_call(proj_linpred(
    object = object, newdata = newdata,
    offsetnew = offsetnew, weightsnew = weightsnew,
    filter_nterms = filter_nterms, transform = TRUE,
    integrated = integrated,
    allow_nonconst_wdraws_prj = allow_nonconst_wdraws_prj,
    return_draws_matrix = return_draws_matrix,
    .seed = .seed, ...
  ), from = "proj_linpred")
  if (is.list(out) && "pred" %in% names(out)) {
    return(out$pred)
  }
  ## Multiple submodels: each element is a list with `pred` and `lpd`.
  return(lapply(out, "[[", "pred"))
}

## function applied to each projected submodel in case of proj_predict()
proj_predict_aux <- function(proj, newdata, offsetnew, weightsnew,
                             nresample_clusters = 1000, resp_oscale = TRUE,
                             return_draws_matrix = FALSE,
                             ..., call = rlang::caller_env()) {
  if (!resp_oscale) {
    # (The latent scale belongs to the `mu` dpar.)
    stop_multi_dpar(proj$refmodel, "`proj_predict(resp_oscale = FALSE)`",
                    call = call)
  }
  if (!proj$refmodel$family$for_latent && !resp_oscale) {
    rlang::abort(paste0(
      "`resp_oscale = FALSE` can only be used in case of the latent ",
      "projection."
    ), call = call)
  }
  mdat <- proj$refmodel$extract_model_data(proj$refmodel$fit, newdata = newdata,
                                           wrhs = weightsnew, orhs = offsetnew,
                                           extract_y = FALSE)
  weights <- mdat$weights
  offset <- mdat$offset
  mu <- proj_mu(proj, newdata = newdata, offset = offset)
  if (!proj[["const_wdraws_prj"]]) {
    # In this case, the posterior draws have nonconstant weights.
    draw_inds <- sample(x = seq_along(proj$wdraws_prj),
                        size = nresample_clusters, replace = TRUE,
                        prob = proj$wdraws_prj)
  } else {
    draw_inds <- seq_along(proj$wdraws_prj)
  }
  cats_aug <- proj$refmodel$family$cats
  if (proj$refmodel$family$for_latent && resp_oscale) {
    data_oscale <- latent_oscale_data(proj$refmodel$family,
                                      newdata %||% proj$refmodel$fetch_data(),
                                      call = call)
    lpreds <- t(mu)
    if (n_dpars(proj$refmodel) > 1L) {
      # The latent predictions and the lost signals of all predicted dpars
      # (see `R/latent_dpars.R`); only `mu` has offsets:
      projs_dpar <- lapply(setNames(nm = proj$refmodel$dpars), proj_dpar,
                           proj = proj)
      lpreds <- c(list(mu = lpreds), lapply(projs_dpar[-1], function(proj_d) {
        t(proj_mu(proj_d, newdata = newdata, offset = rep(0, length(offset)),
                  transform = FALSE))
      }))
    }
    mu_oscale <- call_oscale(proj$refmodel$family$latent_ilink, lpreds,
                             cl_ref = proj$cl_ref,
                             wdraws_ref = proj$wdraws_ref,
                             data_oscale = data_oscale)
    if (length(dim(mu_oscale)) < 2) {
      stop("Unexpected structure for the output of `latent_ilink`.")
    }
    if (is.list(lpreds)) {
      # (`latent_ppd_oscale` gets the resampled latent predictions)
      mu_oscale_resamp <- latent_lpreds_resamp_lost(
        lpreds, lost_sd = lapply(projs_dpar, "[[", "lost_sd"),
        draw_inds = draw_inds
      )
    } else {
      mu_oscale_resamp <- latent_ilink_resamp_lost(
        proj$refmodel$family, lpreds = lpreds, ilpreds = mu_oscale,
        lost_sd = proj$lost_sd, draw_inds = draw_inds, cl_ref = proj$cl_ref,
        wdraws_ref = proj$wdraws_ref, data_oscale = data_oscale
      )
    }
    pppd_out <- call_oscale(
      proj$refmodel$family$latent_ppd_oscale,
      mu_oscale_resamp, dis_resamp = proj$dis[draw_inds], wobs = weights,
      cl_ref = proj$cl_ref, wdraws_ref = proj$wdraws_ref,
      idxs_prjdraws = draw_inds, data_oscale = data_oscale
    )
    if (!is.matrix(pppd_out)) {
      stop("Unexpected structure for the output of `latent_ppd_oscale`.")
    }
    if (all(is.na(mu_oscale))) {
      message(
        "`latent_ilink` returned only `NA`s, so the output will also be ",
        "`NA` as long as `resp_oscale = TRUE`."
      )
    } else if (all(is.na(pppd_out))) {
      message(
        "`latent_ppd_oscale` returned only `NA`s, so the output will also be ",
        "`NA` as long as `resp_oscale = TRUE`."
      )
    }
  } else {
    if (proj$refmodel$family$for_latent) {
      # In this case, the PPPD will be on latent scale, so the response-scale
      # categories should not be appended as an attribute to the output:
      if (!is.null(cats_aug)) {
        cats_aug <- NULL
      }
      if (all(is.na(proj$refmodel$dis))) {
        message(
          "Cannot draw from the latent Gaussian distribution if ",
          "`<refmodel>$dis` consists of only `NA`s. If it is not possible to ",
          "supply values to argument `dis` of init_refmodel(), consider ",
          "switching to `resp_oscale = TRUE` (which might require the ",
          "specification of functions needed by extend_family())."
        )
      }
    }
    pppd_out <- do.call(rbind, lapply(draw_inds, function(i) {
      proj$refmodel$family$ppd(mu[, i], proj$dis[i], weights)
    }))
  }
  if (return_draws_matrix) {
    pppd_out <- mat2drmat(pppd_out)
  }
  return(structure(pppd_out, cats = cats_aug))
}

# Needed to avoid a NOTE in `R CMD check`:
utils::globalVariables(c("fontsize", "pointsize", "linewidth", "ink",
                         "paper", "colour"))

#' Plot predictive performance
#'
#' This is the [plot()] method for `vsel` objects (returned by [varsel()] or
#' [cv_varsel()]). It visualizes the predictive performance of the reference
#' model (possibly also that of some other "baseline" model) and that of the
#' submodels along the full-data predictor ranking. With `show_cv_proportions =
#' TRUE`, the plot also gives basic information about the (CV) variability in
#' the ranking of the predictors (if available; inferred from
#' [cv_proportions()]). For a tabular representation, see [summary.vsel()] and
#' [performances()].
#'
#' @inheritParams summary.vsel
#' @param x An object of class `vsel` (returned by [varsel()] or [cv_varsel()]).
#' @param deltas A single character string: `"none"`, `"all"`, or
#'   `"uncertainty"`. If `"none"`, the submodel performance statistics are
#'   plotted on their actual scale and the uncertainty bars match this scale. If
#'   `"all"`, the submodel statistics are plotted relatively to the baseline
#'   model (see argument `baseline`) and the uncertainty bars match this scale.
#'   For the GMPD, the term "relatively" refers to the *ratio* vs. the baseline
#'   model (i.e., the submodel statistic divided by the baseline model
#'   statistic). For all other `stats`, "relatively" refers to the *difference*
#'   from the baseline model (i.e., the submodel statistic minus the baseline
#'   model statistic). If `"uncertainty"`, the `deltas = "none"` point estimates
#'   are combined with the uncertainty bars from the `deltas = "all"` plot. The
#'   older values `FALSE`, `TRUE`, and `"mixed"` are still accepted and
#'   correspond to `"none"`, `"all"`, and `"uncertainty"`, respectively.
#' @param thres_elpd Only relevant if `any(stats %in% c("elpd", "mlpd",
#'   "gmpd"))`. The threshold for the ELPD difference (taking the submodel's
#'   ELPD minus the baseline model's ELPD) above which the submodel's ELPD is
#'   considered to be close enough to the baseline model's ELPD. An equivalent
#'   rule is applied in case of the MLPD and the GMPD. See [suggest_size()] for
#'   a formalization. Supplying `NA` deactivates this.
#' @param point_size `NULL` or a single number larger than 0. If numeric, it is
#'   passed to argument `size` of [ggplot2::geom_point()] and controls the size
#'   of the points. If `NULL` (the default if global option
#'   `projpred.plot_vsel_point_size` is not set), the size is twice the
#'   `pointsize` of the theme (see section "Theming" below).
#' @param bar_thickness `NULL` or a single number larger than 0. If numeric, it
#'   is passed to argument `linewidth` of [ggplot2::geom_linerange()] and
#'   controls the thickness of the uncertainty bars. If `NULL` (the default if
#'   global option `projpred.plot_vsel_bar_thickness` is not set), the
#'   thickness is twice the `linewidth` of the theme (see section "Theming"
#'   below).
#' @param ranking_nterms_max Maximum submodel size (number of predictor terms)
#'   for which the predictor names and (with `show_cv_proportions = TRUE`) the
#'   corresponding ranking proportions are added on the x-axis. Using `NULL` is
#'   effectively the same as using `nterms_max`. Using `NA` causes the predictor
#'   names and the corresponding ranking proportions to be omitted, which
#'   requires `size_position = "primary_x_bottom"`. Note that
#'   `ranking_nterms_max` does not count the
#'   intercept, so `ranking_nterms_max = 1` corresponds to the submodel
#'   consisting of the first (non-intercept) predictor term.
#' @param ranking_abbreviate A single logical value indicating whether the
#'   predictor names in the full-data predictor ranking should be abbreviated by
#'   [abbreviate()] (`TRUE`) or not (`FALSE`). See also argument
#'   `ranking_abbreviate_args` and section "Value".
#' @param ranking_abbreviate_args A `list` of arguments (except for `names.arg`)
#'   to be passed to [abbreviate()] in case of `ranking_abbreviate = TRUE`.
#' @param ranking_repel Either `NULL`, `"text"`, or `"label"`. By `NULL`, the
#'   full-data predictor ranking and the corresponding ranking proportions (if
#'   shown, see argument `show_cv_proportions`) are placed below the x-axis. By
#'   `"text"` or `"label"`, they are placed within the plotting area, using
#'   [ggrepel::geom_text_repel()] or
#'   [ggrepel::geom_label_repel()], respectively. See also argument
#'   `ranking_repel_args`.
#' @param ranking_repel_args A `list` of arguments (except for `mapping`) to be
#'   passed to [ggrepel::geom_text_repel()] or [ggrepel::geom_label_repel()] in
#'   case of `ranking_repel = "text"` or `ranking_repel = "label"`,
#'   respectively.
#' @param ranking_colored A single logical value indicating whether the points
#'   and the uncertainty bars should be gradient-colored according to the CV
#'   ranking proportions (`TRUE`, currently only works if `show_cv_proportions`
#'   is `TRUE` as well) or not (`FALSE`). The CV ranking proportions may be
#'   cumulated (see argument `cumulate`). Note that the point and the
#'   uncertainty bar at submodel size 0 (i.e., at the intercept-only model) are
#'   always colored in gray because the intercept is forced to be selected
#'   before any predictors are selected (in other words, the reason is that for
#'   submodel size 0, the question of variability across CV folds is not
#'   appropriate in the first place).
#' @param show_cv_proportions A single logical value indicating whether the CV
#'   ranking proportions (see [cv_proportions()]) should be displayed (`TRUE`)
#'   or not (`FALSE`, the default if global option
#'   `projpred.plot_vsel_show_cv_proportions` is not set). If `TRUE` and if
#'   fold-wise predictor rankings exist (see [cv_proportions()]), the label of
#'   each predictor term from the full-data predictor ranking also gives the
#'   proportion of CV folds whose predictor ranking has this term at the same
#'   position as the full-data predictor ranking (or, with `cumulate = TRUE`,
#'   at this position or earlier). See argument `ranking_repel` for the place
#'   of these labels.
#' @param cumulate Only relevant if `show_cv_proportions` is `TRUE`. Passed to
#'   argument `cumulate` of [cv_proportions()]. Affects the ranking proportions
#'   in the predictor labels and, with `ranking_colored = TRUE`, the colors.
#' @param text_angle Passed to argument `angle` of [ggplot2::element_text()] for
#'   the x-axis tick labels. Note that the default of argument `angle` in
#'   [ggplot2::element_text()] is `NULL` (which implies no rotation) whereas we
#'   use a default of `text_angle = 45` here. If `text_angle > 0` (`< 0`), the
#'   x-axis text is automatically right-aligned (left-aligned). If `-90 <
#'   text_angle && text_angle < 90 && text_angle != 0`, the x-axis text is also
#'   top-aligned. When controlling `text_angle` via global option
#'   `projpred.plot_vsel_text_angle`, keep in mind that a global option set to
#'   `NULL` is treated like an unset global option, so
#'   `options(projpred.plot_vsel_text_angle = NULL)` would result in `text_angle
#'   = 45`, not `text_angle = 0`.
#' @param size_position A single character string specifying the position of the
#'   submodel sizes. Either `"primary_x_bottom"` for including them in the
#'   x-axis tick labels, `"primary_x_top"` for putting them above the x-axis
#'   (the current default), or `"secondary_x"` for putting them into a secondary
#'   x-axis. Currently, `"primary_x_top"` and `"secondary_x"` may not be
#'   combined with `ranking_nterms_max = NA` (i.e., only `"primary_x_bottom"`
#'   works with `ranking_nterms_max = NA`).
#' @param show_fulldata_path A single logical value. If `TRUE`, the plot
#'   also shows (as gray triangles, moved slightly to the right) the LOO CV
#'   results of the submodels along the full-data predictor ranking. Only for
#'   [cv_varsel()] output with `cv_method = "LOO"` and `validate_search =
#'   TRUE`. See section "Search overfit" below.
#' @param show_subtitle A single logical value. If `TRUE` (the default if
#'   global option `projpred.plot_vsel_show_subtitle` is not set), the subtitle
#'   of the plot explains the plot elements: the uncertainty bars, the open
#'   circle, and the gray triangles. If `FALSE`, the plot has no subtitle, for
#'   example when a figure caption explains these elements.
#'
#' @inherit summary.vsel details
#'
#' @return A \pkg{ggplot2} plotting object (of class `gg` and `ggplot`). If
#'   `ranking_abbreviate` is `TRUE`, the output of [abbreviate()] is stored in
#'   an attribute called `projpred_ranking_abbreviated` (to allow the
#'   abbreviations to be easily mapped back to the original predictor names).
#'
#' @details
#'
#' # Y-axis titles
#'
#' The facet strips on the left name the statistics (for example, "MLPD"), also
#' for one statistic, so that the names have the same size in all plots. The
#' y-axis title gives the rest. With `deltas = "all"`, it says "Difference vs."
#' (or "Ratio vs." for the GMPD) and names the baseline model. With `deltas =
#' "uncertainty"`, it says that the bars show the difference (ratio for the
#' GMPD) vs. the baseline model. In the latent projection, it also gives the
#' scale (see argument `resp_oscale`). With `deltas = "none"` and without the
#' latent projection, the plot has no y-axis title.
#'
#' # Theming
#'
#' The plot takes its colors and sizes from the `geom` element of the
#' \pkg{ggplot2} theme (see [ggplot2::element_geom()]), so a theme change also
#' changes the plot. For example, `theme_grey(ink = "white", paper = "black")`
#' gives a dark plot. The theme fields are:
#'
#' * `colour` (or, if it is not set, `ink`): the points, the lines, the
#' uncertainty bars, the dotted line of the baseline model, and the labels of
#' `ranking_repel`. With `ranking_colored = TRUE`, the color scale of the CV
#' ranking proportions gives the color of the points and the uncertainty bars.
#' The gray elements (the results along the full-data predictor ranking, the
#' line of `thres_elpd`, and the submodel sizes above the x-axis) are mixtures
#' of this color and `paper`.
#' * `pointsize` and `linewidth`: the size of the points and the thickness of
#' the uncertainty bars (twice the theme value), unless `point_size` or
#' `bar_thickness` are given.
#' * `fontsize`: the submodel sizes above the x-axis (70% of the theme value).
#'
#' The reference model line (dark red) and the line of `thres_elpd` for the
#' baseline model (dark green) have fixed colors. The plot sets the theme
#' elements `strip.placement`, `strip.background.y`, and `strip.text.y.left`,
#' so the facet strips on the left look like y-axis titles. The strip text gets
#' the size of the y-axis title of the theme set with [ggplot2::theme_set()]. A
#' complete theme added with `+` (for example, `+ theme_bw()`) replaces these
#' settings and the angle of the x-axis text (`text_angle`);
#' [ggplot2::theme_set()] does not.
#'
#' # Horizontal lines
#'
#' As long as the reference model's performance is computable, it is always
#' shown in the plot as a dashed red horizontal line. If `baseline = "best"`,
#' the baseline model's performance is shown as a dotted horizontal line.
#' If `!is.na(thres_elpd)` and `any(stats %in% c("elpd", "mlpd", "gmpd"))`, the
#' value supplied to `thres_elpd` (which is automatically adapted internally in
#' case of the MLPD or the GMPD or `deltas = "none"` or `deltas =
#' "uncertainty"`) is shown as a dot-dashed gray horizontal line for the
#' reference model and, if `baseline = "best"`, as a long-dashed green
#' horizontal line for the baseline model.
#'
#' # Search overfit
#'
#' With `validate_search = TRUE`, the search is repeated in each LOO CV fold,
#' so the results include the selection of the predictor terms. With
#' `show_fulldata_path = TRUE`, the plot also shows (gray triangles) the
#' results of the submodels along the full-data predictor ranking. For a
#' submodel size, the gray value minus the main value estimates the search
#' overfit: how much better the full-data predictor ranking seems because its
#' search used all observations. The subtitle names the source of the gray
#' results:
#'
#' * By default, [cv_varsel()] stores the fast PSIS-LOO CV along the full-data
#'   search path, as with `validate_search = FALSE`. It projects only once
#'   with all observations and uses PSIS-LOO weights on the projected draws.
#'   So the gray minus main difference also contains a difference of the
#'   two methods, which the submodel of size 0 (no search) shows. Its size
#'   depends on the projected draws (`ndraws_pred`, `nclusters_pred`) and on
#'   `refit_prj`.
#' * With `cv_varsel(fulldata_path = TRUE)`, each fold also evaluates the
#'   submodels along the full-data predictor ranking, in the same way as the
#'   submodels along the predictor ranking of the fold. For a submodel size
#'   where the first terms of both rankings are the same set, both submodels
#'   are the same, so the difference is zero there.
#'
#' The searches of the folds can use weight perturbation (see [cv_varsel()]),
#' so they are not exactly the full-data search without one observation. For
#' `deltas = "all"` and `deltas = "uncertainty"`, both series use the same
#' baseline model (from the results with validated search if `baseline =
#' "best"`).
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Run varsel() (here without cross-validation, with L1 search, and with small
#' # values for `nterms_max` and `nclusters_pred`, but only for the sake of
#' # speed in this example; this is not recommended in general):
#' vs <- varsel(fit, method = "L1", nterms_max = 3, nclusters_pred = 10,
#'              seed = 5555)
#' print(plot(vs))
#'
#' @export
plot.vsel <- function(
    x,
    nterms_max = NULL,
    stats = "elpd",
    deltas = "none",
    alpha = 2 * pnorm(-1),
    baseline = if (!inherits(x$refmodel, "datafit")) "ref" else "best",
    thres_elpd = NA,
    resp_oscale = TRUE,
    point_size = getOption("projpred.plot_vsel_point_size", NULL),
    bar_thickness = getOption("projpred.plot_vsel_bar_thickness", NULL),
    ranking_nterms_max = getOption("projpred.plot_vsel_ranking_nterms_max",
                                   NULL),
    ranking_abbreviate = getOption("projpred.plot_vsel_ranking_abbreviate",
                                   FALSE),
    ranking_abbreviate_args = getOption("projpred.plot_vsel_ranking_abbreviate_args",
                                        list()),
    ranking_repel = getOption("projpred.plot_vsel_ranking_repel", NULL),
    ranking_repel_args = getOption("projpred.plot_vsel_ranking_repel_args",
                                   list()),
    ranking_colored = getOption("projpred.plot_vsel_ranking_colored", FALSE),
    show_cv_proportions = getOption("projpred.plot_vsel_show_cv_proportions",
                                    FALSE),
    cumulate = FALSE,
    text_angle = getOption("projpred.plot_vsel_text_angle", 45),
    size_position = getOption("projpred.plot_vsel_size_position",
                              "primary_x_top"),
    show_fulldata_path = getOption(
      "projpred.plot_vsel_show_fulldata_path", FALSE
    ),
    show_subtitle = getOption("projpred.plot_vsel_show_subtitle", TRUE),
    ...
) {
  # Parse input:
  object <- x
  # internally, `deltas` is `FALSE`, `TRUE`, or `"mixed"`:
  deltas <- parse_deltas_plot(deltas)
  stats_parsed <- parse_stats(stats)
  stats <- stats_parsed$nms
  custom_stats <- stats_parsed$custom
  rlang::check_number_whole(nterms_max, min = 1, allow_infinite = TRUE,
                            allow_null = TRUE)
  check_alpha(alpha)
  rlang::check_number_decimal(thres_elpd, allow_na = TRUE)
  rlang::check_bool(resp_oscale)
  check_positive_or_null(point_size)
  check_positive_or_null(bar_thickness)
  rlang::check_number_whole(ranking_nterms_max, min = 0,
                            allow_infinite = TRUE, allow_na = TRUE,
                            allow_null = TRUE)
  rlang::check_bool(ranking_abbreviate)
  # rlang::arg_match() alone accepts a vector with all the choices, so
  # rlang::check_string() comes first:
  rlang::check_string(ranking_repel, allow_null = TRUE)
  if (!is.null(ranking_repel)) {
    ranking_repel <- rlang::arg_match(ranking_repel, c("text", "label"))
  }
  # The `*_args` lists go to do.call() with c(), so `NULL` and atomic vectors
  # also work:
  args_lists <- list(ranking_abbreviate_args = ranking_abbreviate_args,
                     ranking_repel_args = ranking_repel_args)
  for (arg_nm in names(args_lists)) {
    arg_val <- args_lists[[arg_nm]]
    if (!is.null(arg_val) && !is.list(arg_val) && !is.atomic(arg_val)) {
      rlang::stop_input_type(arg_val, "a list, an atomic vector, or `NULL`",
                             arg = arg_nm)
    }
  }
  rlang::check_bool(ranking_colored)
  rlang::check_bool(show_cv_proportions)
  rlang::check_bool(cumulate)
  rlang::check_number_decimal(text_angle, allow_infinite = FALSE,
                              allow_null = TRUE)
  rlang::check_string(size_position)
  size_position <- rlang::arg_match(size_position, c("primary_x_bottom",
                                                     "primary_x_top",
                                                     "secondary_x"))
  rlang::check_bool(show_fulldata_path)
  rlang::check_bool(show_subtitle)
  validate_vsel_object_stats(object, stats, resp_oscale = resp_oscale,
                             custom_stats = custom_stats)
  baseline <- validate_baseline(object, baseline, deltas)
  stop_fulldata_path_dots("plot.vsel()", ...)
  warn_unused_dots("plot()", names(formals(plot.vsel)), ...,
                   allowed = c("B", "seed", "warn_negvar"))
  fd_source <- fulldata_path_source(object)
  if (show_fulldata_path && is.null(fd_source)) {
    if (missing(show_fulldata_path)) {
      # from the global option: plot without these results
      show_fulldata_path <- FALSE
    } else {
      rlang::abort(paste0(
        "`show_fulldata_path = TRUE` needs the results of the ",
        "submodels along the full-data predictor ranking. cv_varsel() ",
        "computes them for `cv_method = \"LOO\"` with `validate_search = ",
        "TRUE`."
      ))
    }
  }
  if (!is.null(ranking_repel) && !requireNamespace("ggrepel", quietly = TRUE)) {
    warning("Package 'ggrepel' is needed for a non-`NULL` argument ",
            "`ranking_repel`, but could not be found. Setting `ranking_repel` ",
            "to `NULL` now.")
    ranking_repel <- NULL
  }

  # Define `nfeat_baseline` and a slightly modified variant that can be used for
  # .tabulate_stats()'s argument `nfeat_baseline`:
  nfeat_baseline <- get_nfeat_baseline(object, baseline, stats[1],
                                       custom_stats = custom_stats,
                                       resp_oscale = resp_oscale)
  nfeat_baseline_mixed <- NULL
  if (isTRUE(deltas)) {
    nfeat_baseline_for_tab <- nfeat_baseline
  } else {
    nfeat_baseline_for_tab <- NULL
    if (identical(deltas, "mixed")) {
      nfeat_baseline_mixed <- nfeat_baseline
    }
  }

  # Compute the predictive performance statistics:
  stats_table_all <- .tabulate_stats(object, stats, alpha = alpha,
                                     nfeat_baseline = nfeat_baseline_for_tab,
                                     nfeat_baseline_diff = nfeat_baseline_mixed,
                                     resp_oscale = resp_oscale,
                                     custom_stats = custom_stats, ...)
  if (show_fulldata_path) {
    # the submodels along the full-data predictor ranking, evaluated in the
    # LOO-CV folds; the baseline is the same as above
    stats_table_fd <- .tabulate_stats(object, stats, alpha = alpha,
                                      nfeat_baseline = nfeat_baseline_for_tab,
                                      nfeat_baseline_diff = nfeat_baseline_mixed,
                                      resp_oscale = resp_oscale,
                                      custom_stats = custom_stats,
                                      fulldata_path = TRUE, ...)
  }
  if (identical(deltas, "mixed")) {
    if (show_fulldata_path) {
      stats_table_fd <- mix_deltas(stats_table_fd, stats_table_all,
                                   nfeat_baseline)
    }
    stats_table_all <- mix_deltas(stats_table_all, stats_table_all,
                                  nfeat_baseline)
  }
  stats_ref <- subset(stats_table_all, stats_table_all$size == Inf)
  stats_sub <- subset(stats_table_all, stats_table_all$size != Inf)
  stats_bs <- subset(stats_table_all, stats_table_all$size == nfeat_baseline)

  # Catch unexpected output from .tabulate_stats():
  if (NROW(stats_sub) == 0) {
    rlang::abort(paste0(
      ifelse(length(stats) > 1, "Statistics ", "Statistic "),
      paste0(unique(stats), collapse = ", "), " not available."
    ))
  }

  # Define `nterms_max`:
  max_size <- max(stats_sub$size)
  if (max_size == 0) {
    rlang::abort(paste0(
      "plot.vsel() cannot be used if there is just the intercept-only ",
      "submodel."
    ))
  }
  if (is.null(nterms_max)) {
    nterms_max <- max_size
  } else {
    # Don't exceed the maximum submodel size:
    nterms_max <- min(nterms_max, max_size)
  }
  nterms_max <- as.integer(nterms_max)

  # Define some "pretty" text strings for the plot:
  if (baseline == "ref") {
    baseline_pretty <- "reference model"
  } else {
    baseline_pretty <- "best submodel"
  }
  # The y-axis titles, one per statistic (the facet strips on the left):
  stats_pretty <- c(elpd = "ELPD", mlpd = "MLPD", gmpd = "GMPD", mse = "MSE",
                    rmse = "RMSE", R2 = "R2", acc = "Accuracy",
                    pctcorr = "Accuracy", auc = "AUC")
  stat_labs <- setNames(unname(stats_pretty[stats]), stats)
  stat_labs[names(custom_stats)] <- vapply(custom_stats, "[[", character(1),
                                           "label")
  if (all(stats != "gmpd")) {
    diff_pretty <- "difference"
  } else if (all(stats == "gmpd")) {
    diff_pretty <- "ratio"
  } else {
    diff_pretty <- "difference (ratio for GMPD)"
  }
  scale_pretty <- NULL
  if (object$refmodel$family$for_latent) {
    scale_pretty <- if (resp_oscale) "response scale" else "latent scale"
  }
  # The facet strips on the left name the statistics (also for one statistic,
  # so that the names have the same size in all plots), and the y-axis title
  # gives the rest:
  ylab <- NULL
  if (isTRUE(deltas)) {
    ylab <- paste0(diff_pretty, " vs. ", baseline_pretty)
  } else if (identical(deltas, "mixed")) {
    ylab <- paste0("bars: ", diff_pretty, " vs. ", baseline_pretty)
  }
  if (!is.null(scale_pretty)) {
    ylab <- if (is.null(ylab)) {
      scale_pretty
    } else {
      paste0(ylab, " (", scale_pretty, ")")
    }
  }
  if (!is.null(ylab)) {
    ylab <- paste0(toupper(substr(ylab, 1, 1)), substring(ylab, 2))
  }

  # The following block defines the x-axis breaks (in doing so, we ensure that
  # these are integers):
  n_opts <- 4:6
  n_possible <- Filter(function(x) nterms_max %% x == 0, n_opts)
  n_alt <- n_opts[which.min(n_opts - (nterms_max %% n_opts))]
  nb <- ifelse(length(n_possible) > 0, min(n_possible), n_alt)
  # Using as.integer() only to make it clear that `by` is an integer (just like
  # `breaks` and `minor_breaks`):
  by <- as.integer(ceiling(nterms_max / min(nterms_max, nb)))
  breaks <- seq(0L, by * min(nterms_max, nb), by)
  breaks <- breaks[breaks <= nterms_max]
  minor_breaks <- if (by %% 2 == 0) {
    seq(by %/% 2L, by * min(nterms_max, nb), by)
  } else {
    NULL
  }
  if (is.null(ranking_nterms_max)) {
    ranking_nterms_max <- nterms_max
  } else if (!is.na(ranking_nterms_max)) {
    ranking_nterms_max <- min(ranking_nterms_max, nterms_max)
    ranking_nterms_max <- as.integer(ranking_nterms_max)
  }
  if (!is.na(ranking_nterms_max)) {
    breaks <- sort(union(breaks, seq_len(ranking_nterms_max)))
    minor_breaks <- setdiff(minor_breaks, breaks)
  }

  if (!is.na(thres_elpd)) {
    # Table of thresholds used in extended suggest_size() heuristics (only in
    # case of ELPD, MLPD, and GMPD):
    thres_tab_basic <- data.frame(
      statistic = c("elpd", "mlpd", "gmpd"),
      thres = c(thres_elpd, thres_elpd / object$nobs_test,
                exp(thres_elpd / object$nobs_test))
    )
  }

  # The x offset of the results along the full-data predictor ranking
  # (`show_fulldata_path`):
  nudge_fd <- 0.2

  # Start x-axis label (title):
  xlab <- "Submodel size (number of predictor terms)"

  if (!is.na(ranking_nterms_max)) {
    # Predictor ranking(s):
    rk <- ranking(object, nterms_max = ranking_nterms_max)
    if (!show_cv_proportions) {
      rk["foldwise"] <- list(NULL)
    }
    if (!is.null(rk[["foldwise"]])) {
      pr_rk <- diag(cv_proportions(rk, cumulate = cumulate))
    } else {
      pr_rk <- rep(NA, length(rk[["fulldata"]]))
    }
    rk_dfr <- data.frame(
      size = c(0L, seq_along(rk[["fulldata"]])),
      rk_fulldata = c("(Intercept)", rk[["fulldata"]]),
      cv_props_diag = c(NA, pr_rk)
    )
    rk_dfr[["cv_props_diag_num"]] <- rk_dfr[["cv_props_diag"]]
    rk_dfr[["cv_props_diag"]] <- paste(round(100 * rk_dfr[["cv_props_diag"]]),
                                       "%")
    rk_dfr[["cv_props_diag"]][1] <- "" # empty model
    rk_dfr_empty <- do.call(rbind, lapply(
      setdiff(breaks, rk_dfr[["size"]]),
      function(br_j) {
        data.frame(size = br_j, rk_fulldata = "", cv_props_diag = "",
                   cv_props_diag_num = NA)
      }
    ))
    rk_dfr <- rbind(rk_dfr, rk_dfr_empty)
    if (ranking_abbreviate) {
      rk_fulldata_abbv <- do.call(abbreviate, c(
        list(names.arg = rk_dfr[["rk_fulldata"]]),
        ranking_abbreviate_args
      ))
      rk_dfr[["rk_fulldata"]] <- rk_fulldata_abbv
    }
    rk_dfr[["rkfulldt_cvpropdiag"]] <- rk_dfr[["rk_fulldata"]]
    if (!is.null(rk[["foldwise"]])) {
      rk_dfr[["rkfulldt_cvpropdiag"]] <- paste(rk_dfr[["rkfulldt_cvpropdiag"]],
                                               rk_dfr[["cv_props_diag"]],
                                               sep = "\n")
    }
    if (identical(size_position, "primary_x_bottom")) {
      rk_dfr[["size_rkfulldt_cvpropdiag"]] <- paste(
        rk_dfr[["size"]], rk_dfr[["rkfulldt_cvpropdiag"]], sep = "\n"
      )
    } else if (identical(size_position, "primary_x_top")) {
      rk_dfr[["size_rkfulldt_cvpropdiag"]] <- rk_dfr[["rkfulldt_cvpropdiag"]]
    } else if (identical(size_position, "secondary_x")) {
      rk_dfr[["size_rkfulldt_cvpropdiag"]] <- rk_dfr[["rkfulldt_cvpropdiag"]]
      xlab_sec <- xlab
      xlab <- NULL
    } else {
      rlang::abort("Unexpected value for argument `size_position`.")
    }

    # Continue x-axis label (title):
    xlab_rk <- "Corresponding predictor from full-data predictor ranking"
    if (identical(ranking_repel, "text")) {
      xlab_rk <- paste("Text:", xlab_rk)
    } else if (identical(ranking_repel, "label")) {
      xlab_rk <- paste("Label:", xlab_rk)
    }
    if (!is.null(xlab)) {
      xlab <- paste(xlab, xlab_rk, sep = "\n")
    } else {
      xlab <- xlab_rk
    }
    if (!is.null(rk[["foldwise"]])) {
      if (cumulate) {
        cumul_pretty <- " cumulated "
      } else {
        cumul_pretty <- " "
      }
      xlab_cumul <- paste0("Corresponding main diagonal element from",
                           cumul_pretty, "CV ranking proportions matrix")
      if (identical(ranking_repel, "text")) {
        xlab_cumul <- paste("Text:", xlab_cumul)
      } else if (identical(ranking_repel, "label")) {
        xlab_cumul <- paste("Label:", xlab_cumul)
      }
      xlab <- paste(xlab, xlab_cumul, sep = "\n")
    }
  } else {
    if (identical(size_position, "primary_x_top") ||
        identical(size_position, "secondary_x")) {
      rlang::abort(paste0(
        "Currently, `size_position = \"primary_x_top\"` and `size_position ",
        "= \"secondary_x\"` are not compatible with `ranking_nterms_max = ",
        "NA`. Please switch to `size_position = \"primary_x_bottom\"` if ",
        "`ranking_nterms_max = NA` is desired."
      ))
    } else if (!identical(size_position, "primary_x_bottom")) {
      rlang::abort("Unexpected value for argument `size_position`.")
    }
  }

  # Define the data for the plot:
  data_gg <- subset(stats_sub, stats_sub$size <= nterms_max)
  if (!is.na(ranking_nterms_max) &&
      (!is.null(ranking_repel) ||
       (ranking_colored && !is.null(rk[["foldwise"]])) ||
       identical(size_position, "primary_x_top"))) {
    colnms_orig <- names(data_gg)
    data_gg[["row_idx"]] <- seq_len(nrow(data_gg))
    cols_add <- c("cv_props_diag_num", "rkfulldt_cvpropdiag")
    data_gg <- merge(data_gg,
                     rk_dfr[, c("size", cols_add), drop = FALSE],
                     by = "size", all.x = TRUE, all.y = FALSE, sort = FALSE)
    data_gg <- data_gg[order(data_gg[["row_idx"]]), , drop = FALSE]
    data_gg[["row_idx"]] <- NULL
    data_gg <- data_gg[, c(colnms_orig, cols_add), drop = FALSE]
    if (identical(size_position, "primary_x_top")) {
      data_gg[["size_chr"]] <- as.character(data_gg[["size"]])
      data_gg[["size_chr"]][
        data_gg[["statistic"]] !=
          utils::tail(levels(as.factor(data_gg[["statistic"]])), 1)
      ] <- ""
    }
  }

  # Create the plot:
  pp <- ggplot(data = data_gg,
               mapping = aes(x = .data[["size"]], y = .data[["value"]],
                             ymin = .data[["lq"]], ymax = .data[["uq"]]))
  if (!all(is.na(stats_ref$se))) {
    # In this case, add the predictive performance of the reference model.
    pp <- pp +
      # The reference model's dashed red horizontal line:
      geom_hline(aes(yintercept = .data[["value"]]),
                 data = stats_ref,
                 color = "darkred", linetype = 2)
    if (!is.na(thres_elpd)) {
      # The thresholds used in extended suggest_size() heuristics:
      thres_tab_ref <- merge(thres_tab_basic,
                             stats_ref[, c("statistic", "value")],
                             by = "statistic")
      is_elpd_mlpd_ref <- thres_tab_ref$statistic %in% c("elpd", "mlpd")
      thres_tab_ref$thres[is_elpd_mlpd_ref] <-
        thres_tab_ref$value[is_elpd_mlpd_ref] +
        thres_tab_ref$thres[is_elpd_mlpd_ref]
      is_gmpd_ref <- thres_tab_ref$statistic %in% c("gmpd")
      thres_tab_ref$thres[is_gmpd_ref] <-
        thres_tab_ref$value[is_gmpd_ref] *
        thres_tab_ref$thres[is_gmpd_ref]
      pp <- pp +
        geom_hline(aes(yintercept = .data[["thres"]],
                       colour = from_theme(mix_ink_paper(colour %||% ink,
                                                         paper, 0.5))),
                   data = thres_tab_ref, linetype = "dotdash")
    }
  }
  if (baseline != "ref") {
    # In this case, add the predictive performance of the baseline model.
    pp <- pp +
      # The baseline model's dotted horizontal line:
      geom_hline(aes(yintercept = .data[["value"]]),
                 data = stats_bs, linetype = 3)
    if (!is.na(thres_elpd)) {
      # The thresholds used in extended suggest_size() heuristics:
      thres_tab_bs <- merge(thres_tab_basic,
                            stats_bs[, c("statistic", "value")],
                            by = "statistic")
      is_elpd_mlpd_bs <- thres_tab_bs$statistic %in% c("elpd", "mlpd")
      thres_tab_bs$thres[is_elpd_mlpd_bs] <-
        thres_tab_bs$value[is_elpd_mlpd_bs] +
        thres_tab_bs$thres[is_elpd_mlpd_bs]
      is_gmpd_bs <- thres_tab_bs$statistic %in% c("gmpd")
      thres_tab_bs$thres[is_gmpd_bs] <-
        thres_tab_bs$value[is_gmpd_bs] *
        thres_tab_bs$thres[is_gmpd_bs]
      pp <- pp +
        geom_hline(aes(yintercept = .data[["thres"]]),
                   data = thres_tab_bs,
                   color = "darkgreen", linetype = "longdash")
    }
  }
  if (!is.na(ranking_nterms_max) && ranking_colored &&
      !is.null(rk[["foldwise"]])) {
    aes_linerg_pt <- aes(color = .data[["cv_props_diag_num"]])
    alpha_linerg <- 1
  } else {
    aes_linerg_pt <- NULL
    alpha_linerg <- 0.55
  }
  if (!is.na(ranking_nterms_max) && is.null(ranking_repel)) {
    tick_labs_x <- rk_dfr[order(match(rk_dfr[["size"]], breaks), na.last = NA),
                          "size_rkfulldt_cvpropdiag"]
  } else {
    tick_labs_x <- waiver()
  }
  # The point size and the bar thickness come from the theme unless the user
  # gives them:
  if (is.null(point_size)) {
    aes_pt <- aes(size = from_theme(pointsize * 2))
    prm_pt <- list()
  } else {
    aes_pt <- NULL
    prm_pt <- list(size = point_size)
  }
  if (is.null(bar_thickness)) {
    aes_bar <- aes(linewidth = from_theme(linewidth * 2))
    prm_bar <- list()
  } else {
    aes_bar <- NULL
    prm_bar <- list(linewidth = bar_thickness)
  }
  # The submodel-specific graphical elements. The point of the size whose
  # results are those of the reference model (see full_ref_size()) is open:
  size_full <- full_ref_size(object)
  is_full_pt <- !is.null(size_full) & data_gg[["size"]] %in% size_full
  if (show_fulldata_path) {
    # gray, moved to the right by `nudge_fd`
    data_gg_fd <- subset(stats_table_fd, stats_table_fd$size != Inf &
                           stats_table_fd$size <= nterms_max)
    pos_fd <- position_nudge(x = nudge_fd)
    aes_gray <- aes(colour = from_theme(mix_ink_paper(colour %||% ink, paper,
                                                      0.6)))
    pp <- pp +
      vsel_layer(geom_linerange, merge_aes(aes_gray, aes_bar),
                 c(prm_bar, list(data = data_gg_fd, alpha = 0.55,
                                 position = pos_fd))) +
      geom_line(aes_gray, data = data_gg_fd, position = pos_fd) +
      vsel_layer(geom_point, merge_aes(aes_gray, aes_pt),
                 c(prm_pt, list(data = data_gg_fd, shape = 17,
                                position = pos_fd)))
  }
  pp <- pp +
    vsel_layer(geom_linerange, merge_aes(aes_linerg_pt, aes_bar),
               c(prm_bar, list(alpha = alpha_linerg))) +
    geom_line() +
    vsel_layer(geom_point, merge_aes(aes_linerg_pt, aes_pt),
               c(prm_pt, list(data = data_gg[!is_full_pt, , drop = FALSE])))
  if (any(is_full_pt)) {
    pp <- pp +
      vsel_layer(geom_point, merge_aes(aes_linerg_pt, aes_pt),
                 c(prm_pt, list(data = data_gg[is_full_pt, , drop = FALSE],
                                shape = 1, stroke = 1)))
  }
  if (identical(size_position, "primary_x_top")) {
    pp <- pp +
      geom_text(aes(y = -Inf, label = .data[["size_chr"]],
                    size = from_theme(fontsize * 0.7),
                    colour = from_theme(mix_ink_paper(colour %||% ink,
                                                      paper, 0.3))),
                vjust = -0.5)
  }
  # Miscellaneous stuff (axes, theming, faceting, etc.):
  if (!is.na(ranking_nterms_max) && ranking_colored &&
      !is.null(rk[["foldwise"]])) {
    ### Option 1:
    pp <- pp +
      scale_color_gradient(name = "Proportion\nof CV folds",
                           labels = scales::label_percent(suffix = " %"),
                           limits = c(0, 1),
                           low = "#ededed", high = "#0f365c")
    ###
    ### Option 2 (requires the 'RColorBrewer' package):
    # pp <- pp +
    #   scale_color_distiller(name = "Proportion\nof CV folds",
    #                        labels = scales::label_percent(suffix = " %"),
    #                        direction = 1)
    ###
  }
  stats_bs_ci <- c("auc", names(Filter(function(cs) {
    cs$type == "aggregate"
  }, custom_stats)))
  if (all(stats %in% stats_bs_ci)) {
    ci_type <- "bootstrap "
  } else if (all(stats %in% c("gmpd"))) {
    ci_type <- "exponentiated normal-approximation "
  } else if (all(stats %in% c("mse", "rmse")) && isFALSE(deltas)) {
    ci_type <- "log-normal-approximation "
  } else if (all(stats %in% c("acc", "pctcorr")) && isFALSE(deltas)) {
    ci_type <- "logit-normal-approximation "
  } else if (all(!stats %in% c(stats_bs_ci, "gmpd", "mse", "rmse", "acc",
                               "pctcorr")) ||
             (all(!stats %in% c(stats_bs_ci, "gmpd")) &&
              (identical(deltas, "mixed") || isTRUE(deltas)))) {
    ci_type <- "normal-approximation "
  } else {
    ci_type <- ""
  }
  # The subtitle explains the plot elements in short lines; the y-axis title
  # says what the bars show (statistic, difference vs. the baseline model):
  interval_description <- paste0(
    "Bars: ", round(100 * (1 - alpha), 1), "% ", ci_type, "intervals"
  )
  if (any(is_full_pt)) {
    interval_description <- paste0(interval_description,
                                   "\nOpen circle: reference model")
  }
  if (show_fulldata_path) {
    interval_description <- paste0(
      interval_description, "\nGray triangles: full-data ranking, ",
      if (identical(fd_source, "folds")) {
        "LOO-CV in the folds"
      } else {
        "PSIS-LOO, one projection"
      }
    )
  }
  if (identical(size_position, "secondary_x")) {
    tick_labs_x_sec <- as.character(rk_dfr[
      order(match(rk_dfr[["size"]], breaks), na.last = NA),
      "size"
    ])
    x_axis_sec <- dup_axis(name = xlab_sec, labels = tick_labs_x_sec)
  } else {
    x_axis_sec <- waiver()
  }
  facet_labeller <- labeller(statistic = stat_labs)
  hjust_val <- 0.5
  vjust_val <- 0.5
  if (!is.null(text_angle)) {
    if (text_angle > 0) {
      hjust_val <- 1
      if (text_angle < 90) {
        vjust_val <- 1
      }
    } else if (text_angle < 0) {
      hjust_val <- 0
      if (text_angle > -90) {
        vjust_val <- 1
      }
    }
  }
  pp <- pp +
    scale_x_continuous(breaks = breaks, minor_breaks = minor_breaks,
                       limits = c(min(breaks), max(breaks) +
                                    show_fulldata_path * nudge_fd),
                       labels = tick_labs_x,
                       sec.axis = x_axis_sec) +
    labs(x = xlab, y = ylab, title = "Predictive performance",
         subtitle = if (show_subtitle) interval_description else NULL) +
    theme(axis.text.x.bottom = element_text(angle = text_angle,
                                            hjust = hjust_val,
                                            vjust = vjust_val))
  # The facet strips on the left act as the y-axis titles of the statistics, so
  # their text gets the size of the y-axis title. The strip text inherits from
  # `strip.text`, not from `axis.title`, so the factor comes from the theme set
  # with theme_set():
  thm_cur <- theme_get()
  size_title <- calc_element("axis.title.y.left", thm_cur)$size
  size_strip <- calc_element("strip.text.y", thm_cur)$size
  rel_strip <- 1
  if (is.numeric(size_title) && is.numeric(size_strip) && size_strip > 0) {
    rel_strip <- size_title / size_strip
  }
  pp <- pp +
    theme(strip.placement = "outside",
          strip.background.y = element_blank(),
          strip.text.y.left = element_text(angle = 90,
                                           size = rel(rel_strip))) +
    facet_grid(statistic ~ ., scales = "free_y", labeller = facet_labeller,
               switch = "y")
  if (!is.na(ranking_nterms_max) && !is.null(ranking_repel)) {
    if (identical(ranking_repel, "text")) {
      geom_repel_fun <- ggrepel::geom_text_repel
    } else if (identical(ranking_repel, "label")) {
      geom_repel_fun <- ggrepel::geom_label_repel
    }
    # The labels follow the theme (`ranking_repel_args` can override this):
    aes_repel <- aes(label = .data[["rkfulldt_cvpropdiag"]],
                     colour = from_theme(colour %||% ink))
    if (identical(ranking_repel, "label")) {
      aes_repel <- merge_aes(aes_repel, aes(fill = from_theme(paper)))
    }
    pp <- pp +
      do.call(geom_repel_fun, c(list(mapping = aes_repel), ranking_repel_args))
  }
  if (!is.na(ranking_nterms_max) && ranking_abbreviate) {
    attr(pp, "projpred_ranking_abbreviated") <- rk_fulldata_abbv[
      rk_fulldata_abbv != ""
    ]
  }
  return(pp)
}

# For plot.vsel(): a mixture of the colors `ink` and `paper` (`amount` is the
# proportion of `paper`), for use in from_theme()
mix_ink_paper <- function(ink, paper, amount) {
  # with the alpha channel, so that a transparent `paper` (as in theme_void())
  # gives a transparent `ink`
  rgba_mix <- (1 - amount) * grDevices::col2rgb(ink, alpha = TRUE) +
    amount * grDevices::col2rgb(paper, alpha = TRUE)
  if (all(rgba_mix[4, ] == 255)) {
    return(grDevices::rgb(rgba_mix[1, ], rgba_mix[2, ], rgba_mix[3, ],
                          maxColorValue = 255))
  }
  grDevices::rgb(rgba_mix[1, ], rgba_mix[2, ], rgba_mix[3, ], rgba_mix[4, ],
                 maxColorValue = 255)
}

# For plot.vsel(): merge `aes()` mappings (some may be `NULL`)
merge_aes <- function(...) {
  mappings <- Filter(Negate(is.null), list(...))
  if (length(mappings) == 0) {
    return(NULL)
  }
  Reduce(utils::modifyList, mappings)
}

# For plot.vsel(): call a geom function with a mapping and a list of parameters
vsel_layer <- function(geom_fun, mapping, params) {
  do.call(geom_fun, c(list(mapping = mapping), params))
}

# plot.vsel()'s `deltas`: `"none"`, `"all"`, and `"uncertainty"` (or the older
# values `FALSE`, `TRUE`, and `"mixed"`) give `FALSE`, `TRUE`, and `"mixed"`.
parse_deltas_plot <- function(deltas, call = rlang::caller_env()) {
  if (isFALSE(deltas) || identical(deltas, "none")) {
    return(FALSE)
  }
  if (isTRUE(deltas) || identical(deltas, "all")) {
    return(TRUE)
  }
  if (identical(deltas, "uncertainty") || identical(deltas, "mixed")) {
    return("mixed")
  }
  rlang::stop_input_type(deltas, c("\"none\"", "\"all\"", "\"uncertainty\""),
                         arg = "deltas", call = call)
}

# summary.vsel()'s `deltas`: `"none"` and `"all"` (or the older values `FALSE`
# and `TRUE`) give `FALSE` and `TRUE`.
parse_deltas_summary <- function(deltas, call = rlang::caller_env()) {
  if (isFALSE(deltas) || identical(deltas, "none")) {
    return(FALSE)
  }
  if (isTRUE(deltas) || identical(deltas, "all")) {
    return(TRUE)
  }
  if (identical(deltas, "uncertainty") || identical(deltas, "mixed")) {
    rlang::abort(paste0(
      "`deltas = \"", deltas, "\"` is only available in plot.vsel(). A ",
      "table has no uncertainty bars to combine with the point estimates. ",
      "Use \"none\" or \"all\"."
    ), call = call)
  }
  rlang::stop_input_type(deltas, c("\"none\"", "\"all\""), arg = "deltas",
                         call = call)
}

# For plot.vsel()'s `deltas = "uncertainty"`: the uncertainty bounds of the
# difference (ratio for the GMPD) to the baseline model, shifted (multiplied)
# by the baseline value from `stats_table_bs`
mix_deltas <- function(stats_table, stats_table_bs, nfeat_baseline) {
  stats_bs_init <- subset(stats_table_bs,
                          stats_table_bs$size == nfeat_baseline)
  names(stats_bs_init)[names(stats_bs_init) == "value"] <- "value_bs"
  stats_table <- merge(stats_table,
                       stats_bs_init[, c("statistic", "value_bs")],
                       by = "statistic", all.x = TRUE, all.y = FALSE,
                       sort = FALSE)
  is_gmpd_entry <- stats_table[["statistic"]] == "gmpd"
  cols_for_log_exp <- c("diff.lq", "diff.uq", "value_bs")
  for (col_for_log in cols_for_log_exp) {
    stats_table[[col_for_log]][is_gmpd_entry] <-
      log(stats_table[[col_for_log]][is_gmpd_entry])
  }
  stats_table[["lq"]] <- stats_table[["diff.lq"]] + stats_table[["value_bs"]]
  stats_table[["uq"]] <- stats_table[["diff.uq"]] + stats_table[["value_bs"]]
  for (col_for_exp in c(cols_for_log_exp, "lq", "uq")) {
    stats_table[[col_for_exp]][is_gmpd_entry] <-
      exp(stats_table[[col_for_exp]][is_gmpd_entry])
  }
  stats_table
}

#' Summary of a [varsel()] or [cv_varsel()] run
#'
#' This is the [`summary()`][base::summary()] method for `vsel` objects
#' (returned by [varsel()] or [cv_varsel()]). Apart from some general
#' information about the [varsel()] or [cv_varsel()] run, it shows the full-data
#' predictor ranking, basic information about the (CV) variability in the
#' ranking of the predictors (if available; inferred from [cv_proportions()]),
#' and estimates for user-specified predictive performance statistics. For a
#' graphical representation, see [plot.vsel()]. For extracting the predictive
#' performance results printed at the bottom of the output created by this
#' [`summary()`][base::summary()] method, see [performances()].
#'
#' @param object An object of class `vsel` (returned by [varsel()] or
#'   [cv_varsel()]).
#' @param nterms_max Maximum submodel size (number of predictor terms) for which
#'   the performance statistics are calculated. Using `NULL` is effectively the
#'   same as `length(ranking(object)$fulldata)`. Note that `nterms_max` does not
#'   count the intercept, so use `nterms_max = 0` for the intercept-only model.
#'   For [plot.vsel()], `nterms_max` must be at least `1`.
#' @param stats One or more character strings (or [custom_stat()] objects, see
#'   below) determining which performance statistics (i.e., utilities or
#'   losses) to estimate based on the
#'   observations in the evaluation (or "test") set (in case of
#'   cross-validation, these are all observations because they are partitioned
#'   into multiple test sets; in case of [varsel()] with `d_test = NULL`, these
#'   are again all observations because the test set is the same as the training
#'   set). Available statistics are:
#'   * `"elpd"`: expected log (pointwise) predictive density (for a new
#'   dataset) (ELPD). Estimated by the sum of the observation-specific log
#'   predictive density values (with each of these predictive density values
#'   being a---possibly weighted---average across the parameter draws). For the
#'   corresponding uncertainty interval, a normal approximation is used.
#'   * `"mlpd"`: mean log predictive density (MLPD), that is, the ELPD divided
#'   by the number of observations. For the corresponding uncertainty interval,
#'   a normal approximation is used.
#'   * `"gmpd"`: geometric mean predictive density (GMPD), that is, [exp()] of
#'   the MLPD. The GMPD is especially helpful for discrete response families
#'   (because there, the GMPD is bounded by zero and one). For the corresponding
#'   standard error, the delta method is used. The corresponding uncertainty
#'   interval type is "exponentiated normal approximation" because the
#'   uncertainty interval bounds are the exponentiated uncertainty interval
#'   bounds of the MLPD.
#'   * `"mse"`: mean squared error (only available in the situations mentioned
#'   in section "Details" below). For the corresponding uncertainty interval, a
#'   log-normal approximation is used if `deltas = "none"` and a normal
#'   approximation is used if `deltas = "all"` (or `"uncertainty"` in
#'   [plot.vsel()]).
#'   * `"rmse"`: root mean squared error (only available in the situations
#'   mentioned in section "Details" below). For the corresponding standard
#'   error, the delta method is used. For the corresponding uncertainty
#'   interval, a log-normal approximation is used if `deltas = "none"` and a
#'   normal approximation is used if `deltas = "all"` (or `"uncertainty"` in
#'   [plot.vsel()]).
#'   * `"R2"`: R-squared, i.e., coefficient of determination (only available in
#'   the situations mentioned in section "Details" below). For the corresponding
#'   standard error, the delta method is used. For the corresponding uncertainty
#'   interval, a normal approximation is used.
#'   * `"acc"` (or its alias, `"pctcorr"`): classification accuracy (only
#'   available in the situations mentioned in section "Details" below). By
#'   "classification accuracy", we mean the proportion of correctly classified
#'   observations. For this, the response category ("class") with highest
#'   probability (the probabilities are model-based) is taken as the prediction
#'   ("classification") for an observation. For the corresponding uncertainty
#'   interval, a logit-normal approximation is used if `deltas = "none"`. The
#'   standard error on the logit scale comes from the delta method. A normal
#'   approximation is used if `deltas = "all"` (or `"uncertainty"` in
#'   [plot.vsel()]). It is also used if `deltas = "none"` and the estimate is
#'   not strictly between 0 and 1 (an estimate outside of \[0, 1\] is possible
#'   with subsampled LOO-CV).
#'   * `"auc"`: area under the ROC curve (only available in the situations
#'   mentioned in section "Details" below). For the corresponding standard error
#'   and lower and upper uncertainty interval bounds, bootstrapping is used. Not
#'   supported in case of subsampled LOO-CV (see argument `nloo` of
#'   [cv_varsel()]).
#'
#'   For a user-defined statistic, use [custom_stat()]. `stats` then takes one
#'   [custom_stat()] object, or a `list` of single character strings (built-in
#'   statistics) and [custom_stat()] objects, for example
#'   `stats = list("elpd", custom_stat(...))`.
#' @param type One or more items from `"mean"`, `"se"`, `"lower"`, `"upper"`,
#'   `"diff"`, `"diff.lower"`, `"diff.upper"`, and `"diff.se"` indicating which
#'   of these to compute for each item from `stats` (mean, standard error, lower
#'   and upper uncertainty interval bounds, mean difference to the corresponding
#'   statistic of the reference model, lower and upper uncertainty interval
#'   bound for this difference, and standard error of this difference,
#'   respectively; note that for the GMPD, `"diff"`, `"diff.lower"`,
#'   `"diff.upper"`, and `"diff.se"` actually refer to the ratio vs. the
#'   reference model, not the difference). The uncertainty interval bounds
#'   belong to uncertainty intervals with (nominal) coverage `1 - alpha`. Items
#'   `"diff"`, `"diff.lower"`, `"diff.upper"`, and `"diff.se"` are only
#'   supported if `deltas = "none"`.
#' @param deltas A single character string: `"none"` or `"all"`. If `"none"`,
#'   the submodel performance statistics are estimated on their actual scale. If
#'   `"all"`, the submodel statistics are estimated relatively to the baseline
#'   model (see argument `baseline`). For the GMPD, the term "relatively" refers
#'   to the *ratio* vs. the baseline model (i.e., the submodel statistic divided
#'   by the baseline model statistic). For all other `stats`, "relatively"
#'   refers to the *difference* from the baseline model (i.e., the submodel
#'   statistic minus the baseline model statistic). The older values `FALSE`
#'   and `TRUE` are still accepted and correspond to `"none"` and `"all"`,
#'   respectively. Value `"uncertainty"` of [plot.vsel()] is not available
#'   here, because a table has no uncertainty bars to combine with the point
#'   estimates.
#' @param alpha A single number larger than 0 and smaller than 1, determining
#'   the (nominal) coverage `1 - alpha` of the uncertainty intervals. For
#'   example, in case of a normal-approximation
#'   uncertainty interval, `alpha = 2 * pnorm(-1)` corresponds to a uncertainty
#'   interval stretching by one standard error on either side of the point
#'   estimate.
#' @param baseline For [summary.vsel()]: Only relevant if `deltas = "all"`.
#'   For [plot.vsel()]: Always relevant. Either `"ref"` or `"best"`, indicating
#'   whether the baseline is the reference model or the best submodel found (in
#'   terms of `stats[1]`), respectively. In case of subsampled LOO-CV, `baseline
#'   = "best"` is not supported.
#' @param resp_oscale Only relevant for the latent projection. A single logical
#'   value indicating whether to calculate the performance statistics on the
#'   original response scale (`TRUE`) or on latent scale (`FALSE`).
#' @param cumulate Passed to argument `cumulate` of [cv_proportions()]. Affects
#'   column `cv_proportions_diag` of the summary table.
#' @param ... Arguments passed to the internal function which is used for
#'   bootstrapping (if applicable; see argument `stats`). Currently, relevant
#'   arguments are `B` (the number of bootstrap samples, defaulting to `2000`)
#'   and `seed` (see [set.seed()], but defaulting to `NA` so that [set.seed()]
#'   is not called within that function at all). Other arguments give a
#'   warning.
#'
#' @details The `stats` options `"mse"`, `"rmse"`, and `"R2"` are only available
#'   for:
#'   * the traditional projection,
#'   * the latent projection with `resp_oscale = FALSE`,
#'   * the latent projection with `resp_oscale = TRUE` in combination with
#'   `<refmodel>$family$cats` being `NULL`, except for a reference model of
#'   family `cox` (see below).
#'
#'   The `stats` option `"acc"` (= `"pctcorr"`) is only available for:
#'   * the [binomial()] family in case of the traditional projection,
#'   * all families in case of the augmented-data projection,
#'   * the [binomial()] family (on the original response scale) in case of the
#'   latent projection with `resp_oscale = TRUE` in combination with
#'   `<refmodel>$family$cats` being `NULL`,
#'   * all families (on the original response scale) in case of the latent
#'   projection with `resp_oscale = TRUE` in combination with
#'   `<refmodel>$family$cats` being not `NULL`.
#'
#'   The `stats` option `"auc"` is only available for:
#'   * the [binomial()] family in case of the traditional projection,
#'   * the [binomial()] family (on the original response scale) in case of the
#'   latent projection with `resp_oscale = TRUE` in combination with
#'   `<refmodel>$family$cats` being `NULL`.
#'
#'   Note that the `stats` option `"auc"` is not supported in case of subsampled
#'   LOO-CV (see argument `nloo` of [cv_varsel()]).
#'
#'   For a reference model of family `cox` (for example from \pkg{brms}), the
#'   latent projection with `resp_oscale = TRUE` allows only the `stats`
#'   options `"elpd"`, `"mlpd"`, and `"gmpd"`, as well as custom performance
#'   statistics.
#'
#' @return An object of class `vselsummary`. The elements of this object are not
#'   meant to be accessed directly but instead via helper functions
#'   ([print.vselsummary()] and [performances.vselsummary()]).
#'
#' @seealso [print.vselsummary()], [performances.vselsummary()]
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Run varsel() (here without cross-validation, with L1 search, and with small
#' # values for `nterms_max` and `nclusters_pred`, but only for the sake of
#' # speed in this example; this is not recommended in general):
#' vs <- varsel(fit, method = "L1", nterms_max = 3, nclusters_pred = 10,
#'              seed = 5555)
#' print(summary(vs), digits = 1)
#'
#' @export
summary.vsel <- function(
    object,
    nterms_max = NULL,
    stats = "elpd",
    type = c("mean", "se", "diff", "diff.se"),
    deltas = "none",
    alpha = 2 * pnorm(-1),
    baseline = if (!inherits(object$refmodel, "datafit")) "ref" else "best",
    resp_oscale = TRUE,
    cumulate = FALSE,
    ...
) {
  # internally, `deltas` is `FALSE` or `TRUE`:
  deltas <- parse_deltas_summary(deltas)
  stats_parsed <- parse_stats(stats)
  stats <- stats_parsed$nms
  custom_stats <- stats_parsed$custom
  rlang::check_number_whole(nterms_max, min = 0, allow_infinite = TRUE,
                            allow_null = TRUE)
  if (is.character(type) && anyNA(type)) {
    rlang::abort("`type` must not contain `NA`.")
  }
  type <- rlang::arg_match(type, c("mean", "se", "lower", "upper", "diff",
                                   "diff.lower", "diff.upper", "diff.se"),
                           multiple = TRUE)
  if (length(type) == 0) {
    rlang::abort("`type` must contain at least one element.")
  }
  check_alpha(alpha)
  rlang::check_bool(resp_oscale)
  rlang::check_bool(cumulate)
  validate_vsel_object_stats(object, stats, resp_oscale = resp_oscale,
                             custom_stats = custom_stats)
  baseline <- validate_baseline(object, baseline, deltas)
  stop_fulldata_path_dots("summary.vsel()", ...)
  # Methods that pass their `...` to summary.vsel() give their name in the
  # internal argument `fun_dots`, so that the warning names the function that
  # the user called:
  warn_unused_dots(list(...)[["fun_dots"]] %||% "summary()",
                   names(formals(summary.vsel)), ...,
                   allowed = c("B", "seed", "warn_negvar",
                               "nfeat_baseline_diff", "fun_dots"))

  # Initialize output:
  out <- c(
    object$refmodel[c("formula", "family")],
    object[c("nobs_train", "type_test", "nobs_test", "method", "cv_method",
             "nloo", "K", "validate_search", "clust_used_search",
             "clust_used_eval", "nprjdraws_search", "nprjdraws_eval",
             "refit_prj")]
  )
  if (isTRUE(out$validate_search)) {
    out$search_included <- "search included (i.e., fold-wise searches)"
  } else {
    out$search_included <- "search not included (i.e., a full-data search only)"
  }
  class(out) <- "vselsummary"
  # The Pareto k values above the threshold, for print.vselsummary():
  out$pareto_k_high <- pareto_k_high(object)

  # Predictor ranking(s) and associated ranking proportions from fold-wise
  # predictor rankings (if existing):
  rk <- ranking(object)
  if (!is.null(rk[["foldwise"]]) && ncol(rk[["foldwise"]]) > 0) {
    pr_rk <- diag(cv_proportions(rk, cumulate = cumulate))
  } else {
    pr_rk <- rep(NA, length(rk[["fulldata"]]))
  }

  # The full table of the performance statistics from `stats`:
  if (deltas) {
    nfeat_baseline_for_tab <- get_nfeat_baseline(object, baseline, stats[1],
                                                 custom_stats = custom_stats,
                                                 resp_oscale = resp_oscale)
  } else {
    nfeat_baseline_for_tab <- NULL
  }
  stats_table_all <- .tabulate_stats(object, stats, alpha = alpha,
                                     nfeat_baseline = nfeat_baseline_for_tab,
                                     resp_oscale = resp_oscale,
                                     custom_stats = custom_stats, ...)

  # Extract the reference model performance results from `stats_table_all`:
  stats_table_ref <- subset(stats_table_all, stats_table_all$size == Inf)

  # Extract the submodel performance results from `stats_table_all`:
  stats_table_sub <- subset(stats_table_all, stats_table_all$size != Inf)
  stats_table_sub <- do.call(
    rbind,
    lapply(split(stats_table_sub, stats_table_sub$statistic), utils::head,
           n = length(object$predictor_ranking) + 1)
  )
  row.names(stats_table_sub) <- NULL

  # Initialize the output table for the reference model performance:
  perf_ref <- as.data.frame(matrix(nrow = 1, ncol = 0))

  # Initialize the output table for the submodel performance:
  perf_sub <- data.frame(size = unique(stats_table_sub$size),
                         ranking_fulldata = c("(Intercept)", rk[["fulldata"]]),
                         cv_proportions_diag = c(NA, pr_rk))

  # For renaming columns of the two output tables (one for the reference model
  # performance and for the submodel performance):
  colnms_ref <- mk_colnms_smmry(type = type, stats = stats, deltas = NULL)
  colnms_sub <- mk_colnms_smmry(type = type, stats = stats, deltas = deltas)

  # Fill the output table for the reference model performance (essentially, we
  # reshape `stats_table_ref`, thereby selecting only the requested `type`s and
  # renaming the output columns):
  for (i in seq_along(stats)) {
    perf_ref_add <- subset(stats_table_ref,
                           stats_table_ref$statistic == stats[i],
                           colnms_ref[["nms_old"]])
    colnames(perf_ref_add) <- colnms_ref[["nms_new"]][[i]]
    perf_ref <- cbind(perf_ref, perf_ref_add)
  }
  row.names(perf_ref) <- NULL

  # Fill the output table for the submodel performance (essentially, we reshape
  # `stats_table_sub`, thereby selecting only the requested `type`s and renaming
  # the output columns):
  for (i in seq_along(stats)) {
    perf_sub_add <- subset(stats_table_sub,
                           stats_table_sub$statistic == stats[i],
                           colnms_sub[["nms_old"]])
    colnames(perf_sub_add) <- colnms_sub[["nms_new"]][[i]]
    perf_sub <- cbind(perf_sub, perf_sub_add)
  }
  row.names(perf_sub) <- NULL

  # Output (and also cut `perf_sub` at `nterms_max` (if provided)):
  if (is.null(nterms_max)) {
    nterms_max <- max(perf_sub$size)
  }
  out$nterms <- nterms_max
  out$perf_sub <- subset(perf_sub, perf_sub$size <= nterms_max)
  # The size whose results are those of the reference model (see global option
  # `projpred.full_size_ref`), if it is in the table:
  out$full_ref_size <- full_ref_size(object)
  if (isTRUE(out$full_ref_size > nterms_max)) {
    out$full_ref_size <- NULL
  }
  stopifnot(nrow(perf_ref) == 1)
  out$perf_ref <- as.matrix(perf_ref)[1, ]
  out$resp_oscale <- resp_oscale
  out$deltas <- deltas
  out$cumulate <- cumulate
  return(out)
}

# The submodel size of the `vsel` object `object` whose results are those of the
# reference model (the submodel with all search terms, see full_size_ref_ok()),
# or `NULL`. Objects from projpred versions without element `full_ref` give
# `NULL`.
full_ref_size <- function(object) {
  if (!isTRUE(object$full_ref)) {
    return(NULL)
  }
  return(length(object$predictor_ranking))
}

# Helper function for renaming columns of the two main output tables of
# `vselsummary` objects (these two main output tables are one table for the
# reference model performance and one table for the submodel performance):
mk_colnms_smmry <- function(type, stats, deltas) {
  # Pre-process `type`:
  if (is.null(deltas) || isTRUE(deltas)) {
    type <- setdiff(type, c("diff", "diff.lower", "diff.upper", "diff.se"))
  }
  type_dot <- paste0(".", type)
  type_dot[type_dot == ".mean"] <- ""
  # The column names of `stats_table_all`, but only those corresponding to the
  # requested `type`s:
  nms_old <- type
  nms_old[nms_old == "mean"] <- "value"
  nms_old[nms_old == "upper"] <- "uq"
  nms_old[nms_old == "lower"] <- "lq"
  nms_old[nms_old == "diff.upper"] <- "diff.uq"
  nms_old[nms_old == "diff.lower"] <- "diff.lq"
  # The clean column names that should be used in the output table:
  nms_new <- lapply(stats, paste0, type_dot)
  return(nlist(nms_old, nms_new))
}

#' Print summary of a [varsel()] or [cv_varsel()] run
#'
#' This is the [print()] method for summary objects created by [summary.vsel()].
#' It displays a summary of the results from a [varsel()] or [cv_varsel()] run.
#'
#' @param x An object of class `vselsummary`.
#' @param digits Passed to [print.data.frame()] (for the table containing the
#'   submodel performance evaluation results) and [print.default()] (for the
#'   vector containing the reference model performance evaluation results).
#' @param ... Arguments passed to [print.data.frame()] (for the table containing
#'   the submodel performance evaluation results) and [print.default()] (for the
#'   vector containing the reference model performance evaluation results).
#'
#' @details In the submodel predictive performance table printed at (or towards)
#'   the bottom, column `ranking_fulldata` contains the full-data predictor
#'   ranking and column `cv_proportions_diag` contains the main diagonal of the
#'   matrix returned by [cv_proportions()] (with `cumulate` as set in the
#'   [summary.vsel()] call that created `x`). To retrieve the fold-wise
#'   predictor rankings, use the [ranking()] function, possibly followed by
#'   [cv_proportions()] for computing the ranking proportions (which can be
#'   visualized by [plot.cv_proportions()]).
#'
#' @return The output of [summary.vsel()] (invisible).
#'
#' @export
print.vselsummary <- function(x, digits = getOption("projpred.digits", 2),
                              ...) {
  # (the range of argument `digits` of format())
  rlang::check_number_whole(digits, min = 1, max = 22)
  if (x$family$for_latent) {
    cat("------\nResponse-scale family:\n")
    print(structure(x$family[c("family_oscale", "link_oscale")],
                    class = "family"))
    cat("------\nLatent-scale family:\n")
  }
  print(x$family)
  if (x$family$for_latent) {
    cat("------\n")
  }
  cat("Formula: ")
  print(x$formula, showEnv = FALSE)
  if (x$type_test != "test_hold-out") {
    cat("Observations: ", x$nobs_train, "\n", sep = "")
  } else {
    cat("Observations (training set): ", x$nobs_train, "\n", sep = "")
    cat("Observations (test set): ", x$nobs_test, "\n", sep = "")
  }
  if (x$family$for_augdat) {
    prj_meth <- "augmented-data"
  } else if (x$family$for_latent) {
    prj_meth <- "latent"
  } else {
    prj_meth <- "traditional"
  }
  cat("Projection method: ", prj_meth, "\n", sep = "")
  if (!is.null(x$cv_method)) {
    cv_meth_pretty <- sub("^kfold$", "K-fold", x$cv_method)
    cv_meth_pretty <- sub("^LOO$", "PSIS-LOO", cv_meth_pretty)
    if (x$cv_method == "kfold") {
      K_pretty <- paste("K =", x$K, "and ")
    } else {
      K_pretty <- ""
    }
    cat("CV method: ", cv_meth_pretty, " CV with ", K_pretty, x$search_included,
        "\n", sep = "")
    if (isTRUE(x$nloo < x$nobs_train)) {
      cat("Subsampled observations (for PSIS-LOO CV): ", x$nloo, "\n", sep = "")
    }
  }
  cat("Search method: ", x$method, "\n", sep = "")
  cat("Maximum submodel size for the search: ", x$nterms, "\n", sep = "")
  if (x$clust_used_search) {
    clust_search_pretty <- " (from clustered projection)"
  } else {
    clust_search_pretty <- ""
  }
  if (x$clust_used_eval) {
    clust_eval_pretty <- " (from clustered projection)"
  } else {
    clust_eval_pretty <- ""
  }
  cat("Number of projected draws in the search: ", x$nprjdraws_search,
      clust_search_pretty, "\n", sep = "")
  cat("Number of projected draws in the performance evaluation: ",
      x$nprjdraws_eval, clust_eval_pretty, "\n", sep = "")
  # Refitted projections along the predictor ranking(s) (it is probably clearer
  # to just refer to the argument name):
  cat("Argument `refit_prj`: ", x$refit_prj, "\n", sep = "")
  pk_txt <- c(
    ref = paste("Pareto k (reference model): %d of %d values > %s. See",
                "loo::pareto_k_table(<vsel>$loo_ref).\n"),
    eval = paste0("Pareto k (projected ",
                  if (isTRUE(x$clust_used_eval)) "clusters" else "draws",
                  ", performance evaluation): %d of %d values > %s.\n")
  )
  for (nm in names(pk_txt)) {
    pk <- x$pareto_k_high[[nm]]
    if (!is.null(pk) && pk[["n_high"]] > 0) {
      cat(sprintf(pk_txt[[nm]], pk[["n_high"]], pk[["n"]],
                  as.character(round(pk[["threshold"]], 2))))
    }
  }
  cat("\n")
  if (x$family$for_latent) {
    if (x$resp_oscale) {
      scale_string <- " (response scale)"
    } else {
      scale_string <- " (latent scale)"
    }
  } else {
    scale_string <- ""
  }
  deltas_string <- if (isTRUE(x$deltas)) "\"all\"" else "\"none\""
  cat("Submodel performance evaluation summary", scale_string, " with ",
      "`deltas = ", deltas_string, "` and `cumulate = ", x$cumulate, "`:\n",
      sep = "")
  print(x$perf_sub, row.names = FALSE, digits = digits, ...)
  if (!is.null(x$full_ref_size)) {
    cat("Size ", x$full_ref_size, " (all search terms) shows the results of ",
        "the reference model, not of a projection (see global option ",
        "`projpred.full_size_ref`).\n", sep = "")
  }
  cat("\n")
  cat("Reference model performance evaluation summary", scale_string, " with ",
      "`deltas = ", deltas_string, "`:\n", sep = "")
  print(x$perf_ref, digits = digits, ...)
  return(invisible(x))
}

#' Print results (summary) of a [varsel()] or [cv_varsel()] run
#'
#' This is the [print()] method for `vsel` objects (returned by [varsel()] or
#' [cv_varsel()]). It displays a summary of a [varsel()] or [cv_varsel()] run by
#' first calling [summary.vsel()] and then [print.vselsummary()].
#'
#' @param x An object of class `vsel` (returned by [varsel()] or [cv_varsel()]).
#' @param digits Passed to argument `digits` of [print.vselsummary()].
#' @param ... Arguments passed to [summary.vsel()].
#'
#' @return The output of [summary.vsel()] (invisible).
#'
#' @export
print.vsel <- function(x, digits = getOption("projpred.digits", 2), ...) {
  smmry <- with_error_call(summary(x, ..., fun_dots = "print()"),
                           from = "summary")
  print(smmry, digits = digits)
  return(invisible(smmry))
}

#' Suggest submodel size
#'
#' This function can suggest an appropriate submodel size based on a decision
#' rule described in section "Details" below. Note that this decision is quite
#' heuristic and should be interpreted with caution. It is recommended to
#' examine the results via [plot.vsel()], [cv_proportions()],
#' [plot.cv_proportions()], and/or [summary.vsel()] and to make the final
#' decision based on what is most appropriate for the problem at hand.
#'
#' @param object An object of class `vsel` (returned by [varsel()] or
#'   [cv_varsel()]).
#' @param stat Performance statistic (i.e., utility or loss) used for the
#'   decision: a single character string or a single [custom_stat()] object.
#'   See argument `stats` of [summary.vsel()] and [plot.vsel()] for possible
#'   choices.
#' @param pct A number giving the proportion (*not* percents) of the *relative*
#'   null model utility one is willing to sacrifice. See section "Details" below
#'   for more information.
#' @param type Either `"upper"` or `"lower"` determining whether the decision is
#'   based on the upper or lower uncertainty interval bound, respectively. See
#'   section "Details" below for more information.
#' @param thres_elpd Only relevant if `stat %in% c("elpd", "mlpd", "gmpd"))`.
#'   The threshold for the ELPD difference (taking the submodel's ELPD minus the
#'   baseline model's ELPD) above which the submodel's ELPD is considered to be
#'   close enough to the baseline model's ELPD. An equivalent rule is applied in
#'   case of the MLPD and the GMPD. See section "Details" for a formalization.
#'   Supplying `NA` deactivates this.
#' @param warnings Mainly for internal use. A single logical value indicating
#'   whether to throw warnings if automatic suggestion fails. Usually there is
#'   no reason to set this to `FALSE`.
#' @param ... Arguments passed to [summary.vsel()], except for `object`, `stats`
#'   (which is set to `stat`), `type`, and `deltas` (which is set to `"all"`).
#'   See section "Details" below for some important arguments which may be
#'   passed here.
#'
#' @details In general (beware of special cases below), the suggested model
#'   size is the smallest model size \eqn{j \in \{0, 1, ...,
#'   \texttt{nterms\_max}\}}{{j = 0, 1, ..., nterms_max}} for which either the
#'   lower or upper bound (depending on argument `type`) of the uncertainty
#'   interval (with nominal coverage `1 - alpha`; see argument `alpha` of
#'   [summary.vsel()]) for \eqn{U_j - U_{\mathrm{base}}}{U_j - U_base} (with
#'   \eqn{U_j} denoting the \eqn{j}-th submodel's true utility and
#'   \eqn{U_{\mathrm{base}}}{U_base} denoting the baseline model's true utility)
#'   falls above (or is equal to) \deqn{\texttt{pct} \cdot (u_0 -
#'   u_{\mathrm{base}})}{pct * (u_0 - u_base)} where \eqn{u_0} denotes the null
#'   model's estimated utility and \eqn{u_{\mathrm{base}}}{u_base} the baseline
#'   model's estimated utility. The baseline model is either the reference model
#'   or the best submodel found (see argument `baseline` of [summary.vsel()]).
#'
#'   In doing so, loss statistics like the root mean squared error (RMSE) and
#'   the mean squared error (MSE) are converted to utilities by multiplying them
#'   by `-1`, so a call such as `suggest_size(object, stat = "rmse", type =
#'   "upper")` finds the smallest model size whose upper uncertainty interval
#'   bound for the *negative* RMSE or MSE exceeds (or is equal to) the cutoff
#'   (or, equivalently, has the lower uncertainty interval bound for the RMSE or
#'   MSE below---or equal to---the cutoff). This is done to make the
#'   interpretation of argument `type` the same regardless of argument `stat`.
#'
#'   For the geometric mean predictive density (GMPD), the decision rule above
#'   is applied on [log()] scale. In other words, if the true GMPD is denoted by
#'   \eqn{U^\ast_j}{U^*_j} for the \eqn{j}-th submodel and
#'   \eqn{U^\ast_{\mathrm{base}}}{U^*_base} for the baseline model (so that
#'   \eqn{U_j} and \eqn{U_{\mathrm{base}}}{U_base} from above are given by
#'   \eqn{U_j = \log(U^\ast_j)}{U_j = log(U^*_j)} and
#'   \eqn{U_{\mathrm{base}} = \log(U^\ast_{\mathrm{base}})}{U_base =
#'   log(U^*_base)}), then [suggest_size()] yields the smallest model size whose
#'   lower or upper (depending on argument `type`) uncertainty interval bound
#'   for \eqn{\frac{U^\ast_j}{U^\ast_{\mathrm{base}}}}{U^*_j / U^*_base} exceeds
#'   (or is equal to)
#'   \deqn{(\frac{u^\ast_0}{u^\ast_{\mathrm{base}}})^{\texttt{pct}}}{(u^*_0 /
#'   u^*_base)^(pct)} where \eqn{u^\ast_0}{u^*_0} denotes the null
#'   model's estimated GMPD and \eqn{u^\ast_{\mathrm{base}}}{u^*_base} the
#'   baseline model's estimated GMPD.
#'
#'   If `!is.na(thres_elpd)` and `stat = "elpd"`, the decision rule above is
#'   extended: The suggested model size is then the smallest model size \eqn{j}
#'   fulfilling the rule above *or* \eqn{u_j - u_{\mathrm{base}} >
#'   \texttt{thres\_elpd}}{u_j - u_base > thres_elpd}. Correspondingly, in case
#'   of `stat = "mlpd"` (and `!is.na(thres_elpd)`), the suggested model size is
#'   the smallest model size \eqn{j} fulfilling the rule above *or* \eqn{u_j -
#'   u_{\mathrm{base}} > \frac{\texttt{thres\_elpd}}{N}}{u_j - u_base >
#'   thres_elpd / N} with \eqn{N} denoting the number of observations.
#'   Correspondingly, in case of `stat = "gmpd"` (and `!is.na(thres_elpd)`), the
#'   suggested model size is the smallest model size \eqn{j} fulfilling the rule
#'   above *or* \eqn{\frac{u^\ast_j}{u^\ast_{\mathrm{base}}} >
#'   \exp(\frac{\texttt{thres\_elpd}}{N})}{u^*_j / u^*_base > exp(thres_elpd /
#'   N)}.
#'
#'   For example (disregarding the special extensions in case of
#'   `!is.na(thres_elpd)` with `stat %in% c("elpd", "mlpd", "gmpd")`), `alpha =
#'   2 * pnorm(-1)`, `pct = 0`, and `type = "upper"` means that we select the
#'   smallest model size for which the upper bound of the `1 - 2 * pnorm(-1)`
#'   (approximately 68.3 %) uncertainty interval for \eqn{U_j -
#'   U_{\mathrm{base}}}{U_j - U_base}
#'   (\eqn{\frac{U^\ast_j}{U^\ast_{\mathrm{base}}}}{U^*_j / U^*_base} in case of
#'   the GMPD) exceeds (or is equal to) zero (one in case of the GMPD), that is
#'   (if `stat` is a performance statistic for which a normal-approximation
#'   uncertainty interval is used, see argument `stats` of [summary.vsel()] and
#'   [plot.vsel()]), for which the submodel's utility estimate is at most one
#'   standard error smaller than the baseline model's utility estimate (with
#'   that standard error referring to the utility *difference*).
#'
#'   Apart from the two [summary.vsel()] arguments mentioned above (`alpha` and
#'   `baseline`), `resp_oscale` is another important [summary.vsel()] argument
#'   that may be passed via `...`.
#'
#' @return A single numeric value, giving the suggested submodel size (or `NA`
#'   if the suggestion failed).
#'
#'   The intercept is not counted by [suggest_size()], so a suggested size of
#'   zero stands for the intercept-only model.
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Run varsel() (here without cross-validation, with L1 search, and with small
#' # values for `nterms_max` and `nclusters_pred`, but only for the sake of
#' # speed in this example; this is not recommended in general):
#' vs <- varsel(fit, method = "L1", nterms_max = 3, nclusters_pred = 10,
#'              seed = 5555)
#' print(suggest_size(vs))
#'
#' @export
suggest_size <- function(object, ...) {
  UseMethod("suggest_size")
}

#' @rdname suggest_size
#' @export
suggest_size.vsel <- function(
    object,
    stat = "elpd",
    pct = 0,
    type = "upper",
    thres_elpd = NA,
    warnings = TRUE,
    ...
) {
  rlang::check_string(type)
  type <- rlang::arg_match(type, c("upper", "lower"))
  rlang::check_number_decimal(pct, allow_infinite = FALSE)
  rlang::check_number_decimal(thres_elpd, allow_na = TRUE)
  rlang::check_bool(warnings)
  # suggest_size() sets these arguments of summary.vsel() itself:
  dots_set <- intersect(...names(), c("stats", "deltas"))
  if (length(dots_set) > 0) {
    rlang::abort(paste0(
      "suggest_size() sets the summary.vsel() argument",
      if (length(dots_set) > 1) "s " else " ",
      paste0("`", dots_set, "`", collapse = " and "), " itself. Remove ",
      if (length(dots_set) > 1) "them" else "it", " from the call.",
      if ("stats" %in% dots_set) " Use `stat` for the statistic." else ""
    ))
  }
  stat_parsed <- parse_stats(stat, arg = "stat")
  if (length(stat_parsed$nms) > 1) {
    rlang::abort(paste0("`stat` must be one statistic, not ",
                        length(stat_parsed$nms), "."))
  }
  stats <- with_error_call(
    summary.vsel(object, stats = stat, type = c("mean", "upper", "lower"),
                 deltas = "all", ..., fun_dots = "suggest_size()"),
    from = "summary.vsel"
  )
  stats <- stats$perf_sub
  stat <- stat_parsed$nms

  if (is_util(stat, stat_parsed$custom)) {
    sgn <- 1
  } else {
    sgn <- -1
    if (type == "upper") {
      type <- "lower"
    } else {
      type <- "upper"
    }
  }
  bound <- paste0(stat, ".", type)

  util_null <- sgn * unlist(unname(subset(stats, stats$size == 0, stat)))
  if (stat != "gmpd") {
    util_cutoff <- pct * util_null
  } else {
    util_cutoff <- util_null^pct
  }
  if (is.na(thres_elpd)) {
    thres_elpd <- Inf
  }
  nobs_test <- object$nobs_test
  res <- stats[
    (sgn * stats[, bound] >= util_cutoff) |
      (stat == "elpd" & stats[, stat] > thres_elpd) |
      (stat == "mlpd" & stats[, stat] > thres_elpd / nobs_test) |
      (stat == "gmpd" & stats[, stat] > exp(thres_elpd / nobs_test)),
    "size", drop = FALSE
  ]

  if (nrow(res) == 0) {
    ## no submodel satisfying the criterion found
    suggested_size <- object$nterms_max
    if (object$nterms_max != object$nterms_all && warnings) {
      warning("Could not suggest submodel size within the searched range. ",
              "Investigate plot.vsel() to identify if the search was ",
              "terminated too early or the criterion is too strict. ",
              "If this is the case, run variable selection with ",
              "larger value for `nterms_max` or use less strict criterion.")
    }
  } else {
    suggested_size <- min(res)
    # We don't use `na.rm = TRUE` in min() to be as cautious as possible. In
    # fact, we could refine this to remove `NA`s after the first non-`NA` value
    # (meaning that if there is no non-`NA` value, no `NA`s will be removed),
    # but this gets overly complicated and it's better to be as cautious as
    # possible (because `NA`s after the first non-`NA` value are also strange).
  }

  return(suggested_size)
}

#' Predictive performance results
#'
#' Retrieves the predictive performance summaries after running [varsel()] or
#' [cv_varsel()]. These summaries are computed by [summary.vsel()], so the main
#' method of [performances()] is [performances.vselsummary()] (objects of class
#' `vselsummary` are returned by [summary.vsel()]). As a shortcut method,
#' [performances.vsel()] is provided as well (objects of class `vsel` are
#' returned by [varsel()] and [cv_varsel()]). For a graphical representation,
#' see [plot.vsel()].
#'
#' @param object The object from which to retrieve the predictive performance
#'   results. Possible classes may be inferred from the names of the
#'   corresponding methods (see also the description).
#' @param ... For [performances.vsel()]: arguments passed to [summary.vsel()].
#'   For [performances.vselsummary()]: ignored, with a warning.
#'
#' @return An object of class `performances` which is a `list` with the
#'   following elements:
#'   * `submodels`: The predictive performance results for the submodels, as a
#'     `data.frame`.
#'   * `reference_model`: The predictive performance results for the reference
#'     model, as a named vector.
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Run varsel() (here without cross-validation, with L1 search, and with small
#' # values for `nterms_max` and `nclusters_pred`, but only for the sake of
#' # speed in this example; this is not recommended in general):
#' vs <- varsel(fit, method = "L1", nterms_max = 3, nclusters_pred = 10,
#'              seed = 5555)
#' print(performances(vs))
#'
#' @export
performances <- function(object, ...) {
  UseMethod("performances")
}

#' @rdname performances
#' @export
performances.vselsummary <- function(object, ...) {
  warn_unused_dots("performances()", names(formals(performances.vselsummary)),
                   ...)
  perf_sub <- object[["perf_sub"]]
  perf_cols <- setdiff(names(perf_sub),
                       c("ranking_fulldata", "cv_proportions_diag"))
  perf_sub <- perf_sub[, perf_cols, drop = FALSE]
  return(structure(list(submodels = perf_sub,
                        reference_model = object[["perf_ref"]]),
                   class = "performances"))
}

#' @rdname performances
#' @export
performances.vsel <- function(object, ...) {
  return(performances(with_error_call(
    summary(object, ..., fun_dots = "performances()"), from = "summary"
  )))
}

# Make the parameter name(s) for the intercept(s) adhere to the naming scheme
# `nm_scheme`:
mknms_icpt <- function(nms, nm_scheme) {
  if (nm_scheme == "brms") {
    nms <- gsub("\\(Intercept\\)", "Intercept", nms)
  }
  return(nms)
}

# Replace the names of an object containing population-level effects so that
# these names adhere to the naming scheme `nm_scheme`:
replace_population_names <- function(population_effects, nm_scheme) {
  if (nm_scheme == "brms") {
    # Use brms's naming convention:
    names(population_effects) <- mknms_icpt(
      names(population_effects),
      nm_scheme = nm_scheme
    )
    names(population_effects) <- paste0("b_", names(population_effects),
                                        recycle0 = TRUE)
  }
  return(population_effects)
}

# Escape special characters in each element of a character vector, to give a
# character vector of the same length which may be used in regular expressions.
# Copied over from brms::escape_all() (GitHub commit
# e42e8da64fc48919085fabd6cba40b7b86668f4b) with Paul Bürkner's consent.
# Slightly refactored afterwards.
esc_chars <- function(chr_vec) {
  for (chr_spcl in c(".", "*", "+", "?", "^", "$", "(", ")", "[", "]", "|")) {
    chr_vec <- gsub(chr_spcl, paste0("\\", chr_spcl), chr_vec, fixed = TRUE)
  }
  return(chr_vec)
}

# Helper function for removing underscores in response category names (as done
# by brms) contained in a special character vector. Unfortunately, for these
# special character vectors, this replacement doesn't seem to be feasible with
# regular expressions, so we need to iterate over the elements of such a special
# character vector as well as over the category names and perform the
# replacement manually:
rm_underscore <- function(nms, nms_lats, preceding_char = ".") {
  preceding_char_esc <- esc_chars(preceding_char)
  unlist(lapply(strsplit(nms, "~"), function(nm_split) {
    paste(unlist(lapply(nm_split, function(nm_split_part) {
      for (nm_lat in grep("_", nms_lats, value = TRUE)) {
        nm_lat_esc <- esc_chars(nm_lat)
        nm_lat_regex <- paste0(preceding_char_esc, "(", nm_lat_esc, ")")
        if (grepl(nm_lat_regex, nm_split_part)) {
          nm_split_part <- paste0(sub(nm_lat_regex, "", nm_split_part),
                                  preceding_char, gsub("_", "", nm_lat))
        }
      }
      return(nm_split_part)
    })), collapse = "~")
  }))
}

# Make the parameter names for variance components adhere to the naming scheme
# `nm_scheme`:
mknms_VarCorr <- function(nms, nms_lats = NULL, nm_scheme, coef_nms) {
  if (!is.null(nms_lats)) {
    stopifnot(nm_scheme == "brms")
    # Remove underscores in the response category names (as done by brms):
    if (any(grepl("_", nms_lats))) {
      nms <- rm_underscore(nms, nms_lats = nms_lats)
      coef_nms <- lapply(coef_nms, rm_underscore, nms_lats = nms_lats,
                         preceding_char = "")
      nms_lats <- gsub("_", "", nms_lats)
    }
  }
  grp_nms <- names(coef_nms)
  # We will have to search for the substrings "\\sd\\." and "\\cor\\.", so make
  # sure that they don't occur in the coefficient or group names:
  stopifnot(!any(grepl("\\.sd\\.|\\.cor\\.", grp_nms)))
  stopifnot(!any(unlist(lapply(
    coef_nms, grepl, pattern = "\\.sd\\.|\\.cor\\."
  ))))
  if (nm_scheme == "brms") {
    nms <- mknms_icpt(nms, nm_scheme = nm_scheme)
    # Escape special characters in the group names and collapse them with "|":
    grp_nms_esc <- paste(esc_chars(grp_nms), collapse = "|")
    # Move the substrings "\\.sd\\." and "\\.cor\\." up front (i.e. in front of
    # the group name), replace their dots, and replace the dot following the
    # group name by double underscores:
    nms <- sub(paste0("(", grp_nms_esc, ")\\.(sd|cor)\\."),
               "\\2_\\1__",
               nms)
  }
  for (coef_nms_i in coef_nms) {
    if (nm_scheme == "brms") {
      coef_nms_i <- mknms_icpt(coef_nms_i, nm_scheme = nm_scheme)
    }
    # Escape special characters in the coefficient names and collapse them
    # with "|":
    coef_nms_i_esc <- paste(esc_chars(coef_nms_i), collapse = "|")
    if (nm_scheme == "brms") {
      # Replace dots between coefficient names by double underscores:
      nms <- gsub(paste0("(", coef_nms_i_esc, ")\\."),
                  "\\1__",
                  nms)
    } else if (nm_scheme == "rstanarm") {
      # For the substring "\\.sd\\.":
      nms <- sub(paste0("\\.sd\\.(", coef_nms_i_esc, ")$"),
                 ":\\1,\\1",
                 nms)
      # For the substring "\\.cor\\.":
      nms <- sub(
        paste0("\\.cor\\.(", coef_nms_i_esc, ")\\.(", coef_nms_i_esc, ")$"),
        ":\\2,\\1",
        nms
      )
    }
  }
  if (nm_scheme == "rstanarm") {
    nms <- paste0("Sigma[", nms, "]")
  }
  if (!is.null(nms_lats)) {
    # Escape special characters in the latent category names and collapse them
    # with "|":
    nms_lats_esc <- paste(esc_chars(nms_lats), collapse = "|")
    # Put the string `mu` in front of the latent category names and replace the
    # following tilde by an underscore:
    nms <- gsub(paste0("(", nms_lats_esc, ")~"), "mu\\1_", nms)
  }
  return(nms)
}

# Make the parameter names for group-level effects adhere to the naming scheme
# `nm_scheme`:
mknms_ranef <- function(nms, nms_lats = NULL, nm_scheme, coef_nms) {
  if (!is.null(nms_lats)) {
    stopifnot(nm_scheme == "brms")
    # Remove underscores in the response category names (as done by brms):
    if (any(grepl("_", nms_lats))) {
      nms <- rm_underscore(nms, nms_lats = nms_lats)
      coef_nms <- lapply(coef_nms, rm_underscore, nms_lats = nms_lats,
                         preceding_char = "")
      nms_lats <- gsub("_", "", nms_lats)
    }
  }
  if (nm_scheme == "brms") {
    nms <- mknms_icpt(nms, nm_scheme = nm_scheme)
  }
  for (coef_nms_idx in seq_along(coef_nms)) {
    coef_nms_i <- coef_nms[[coef_nms_idx]]
    if (nm_scheme == "brms") {
      coef_nms_i <- mknms_icpt(coef_nms_i, nm_scheme = nm_scheme)
    }
    # Escape special characters in the coefficient names and collapse them with
    # "|":
    coef_nms_i_esc <- paste(esc_chars(coef_nms_i), collapse = "|")
    if (nm_scheme == "brms") {
      # Put the part following the group name in square brackets, reorder its
      # two subparts (coefficient name and group level), and separate them by
      # comma:
      nms <- sub(paste0("\\.(", coef_nms_i_esc, ")\\.(.*)$"),
                 "[\\2,\\1]",
                 nms)
    } else if (nm_scheme == "rstanarm") {
      grp_nm_i <- names(coef_nms)[coef_nms_idx]
      # Escape special characters in the group name:
      grp_nm_i_esc <- esc_chars(grp_nm_i)
      # Re-arrange as required:
      nms <- sub(paste0("^(", grp_nm_i_esc, ")\\.(", coef_nms_i_esc, ")\\."),
                 "\\2 \\1:",
                 nms)
    }
  }
  if (nm_scheme == "brms") {
    nms <- paste0("r_", nms)
  } else if (nm_scheme == "rstanarm") {
    nms <- paste0("b[", nms, "]")
  }
  if (!is.null(nms_lats)) {
    # Escape special characters in the latent category names and collapse them
    # with "|":
    nms_lats_esc <- paste(esc_chars(nms_lats), collapse = "|")
    # Put the string `mu` in front of the latent category names, remove the
    # following tilde, and place all this in front of the first square bracket:
    nms <- gsub(paste0("\\[(.*),(", nms_lats_esc, ")~"),
                "__mu\\2[\\1,",
                nms)
  }
  return(nms)
}

# Make the parameter names for the thresholds of an ordinal model adhere to the
# naming scheme `nm_scheme`:
mknms_thres <- function(nms, nm_scheme) {
  if (nm_scheme == "brms") {
    nms <- paste0("b_Intercept[", seq_along(nms), "]")
  }
  return(nms)
}

# Make the non-multilevel parameter names of a categorical model adhere to the
# naming scheme `nm_scheme`:
mknms_categ <- function(dimnms, nm_scheme) {
  # rstanarm currently doesn't support categorical models:
  stopifnot(nm_scheme == "brms")
  nmsdf <- expand.grid(dimnms, stringsAsFactors = FALSE)
  nmsdf[, 1] <- paste0("mu", gsub("_", "", nmsdf[, 1]))
  nmsdf[, 2] <- mknms_icpt(nmsdf[, 2], nm_scheme = nm_scheme)
  nmsdf <- cbind("b", nmsdf)
  return(apply(nmsdf, 1, paste, collapse = "_"))
}

#' @noRd
#' @export
coef.subfit <- function(object, ...) {
  return(with(object, c(
    "(Intercept)" = alpha,
    setNames(beta, colnames(x))
  )))
}

# To process the multilevel variance components (from a submodel fit). With
# `nm_scheme = "brms"`, the output holds the standard deviations and the
# correlations. With `nm_scheme = "rstanarm"`, it holds the variances and the
# covariances, as rstanarm does: per group, the lower triangle of the
# covariance matrix (diagonal included) in column-major order.
proc_VarCorr <- function(group_vc_raw, nms_lats = NULL, nm_scheme, ...) {
  group_vc <- unlist(lapply(group_vc_raw, function(vc_obj) {
    if (nm_scheme == "rstanarm" && is.null(nms_lats)) {
      cov_mat <- matrix(as.vector(unclass(vc_obj)), nrow = nrow(vc_obj),
                        ncol = ncol(vc_obj))
      coef_nms_vc <- rownames(vc_obj)
      # Note: which() returns the indices in column-major order.
      idxs <- which(lower.tri(cov_mat, diag = TRUE), arr.ind = TRUE)
      # The names use the keys "sd" (diagonal) and "cor" (off-diagonal) that
      # mknms_VarCorr() expects, although the values are the variances and the
      # covariances:
      nms_vc <- ifelse(
        idxs[, "row"] == idxs[, "col"],
        paste0("sd.", coef_nms_vc[idxs[, "row"]]),
        paste0("cor.", coef_nms_vc[idxs[, "col"]], ".",
               coef_nms_vc[idxs[, "row"]])
      )
      return(setNames(cov_mat[idxs], nms_vc))
    }
    # The vector of standard deviations:
    if (is.null(nms_lats)) {
      vc_out <- c("sd" = attr(vc_obj, "stddev"))
    } else {
      vc_out <- c("sd" = sqrt(diag(vc_obj)))
    }
    # The correlation matrix:
    if (is.null(nms_lats)) {
      cor_mat <- attr(vc_obj, "correlation")
      has_cor <- !is.null(cor_mat)
    } else {
      cor_mat <- cov2cor(vc_obj)
      has_cor <- ncol(cor_mat) > 1
    }
    if (has_cor) {
      # Auxiliary object: A matrix of the same dimension as cor_mat, but
      # containing the paste()-d dimnames:
      cor_mat_nms <- matrix(
        apply(expand.grid(rownames(cor_mat),
                          colnames(cor_mat)),
              1,
              paste,
              collapse = "."),
        nrow = nrow(cor_mat),
        ncol = ncol(cor_mat)
      )
      # Note: With upper.tri() (and also with lower.tri()), the indexed matrix
      # is coerced to a vector in column-major order:
      vc_out <- c(
        vc_out,
        "cor" = setNames(
          cor_mat[upper.tri(cor_mat)],
          cor_mat_nms[upper.tri(cor_mat_nms)]
        )
      )
    }
    return(vc_out)
  }))
  names(group_vc) <- mknms_VarCorr(names(group_vc), nms_lats = nms_lats,
                                   nm_scheme = nm_scheme, ...)
  return(group_vc)
}

# To process the raw group-level effects themselves (from a submodel fit):
proc_ranef <- function(group_ef_raw, nms_lats = NULL, ncoefs, grps_lvls, VarCov,
                       ...) {
  if (!is.null(nms_lats)) {
    coef_nms <- list(...)$coef_nms
    stopifnot(!is.null(coef_nms))
    nlats <- length(nms_lats)
    group_ef_raw <- lapply(setNames(nm = names(group_ef_raw)), function(vnm) {
      ranef_tmp <- group_ef_raw[[vnm]]
      if (utils::packageVersion("mclogit") < "0.9") {
        ncoefs_vnm <- ncoefs
      } else {
        ncoefs_vnm <- ncoefs[vnm]
      }
      # Coerce the random effects into the same format as the output of ranef()
      # from packages 'lme4' and 'ordinal':
      ranef_tmp <- matrix(ranef_tmp,
                          nrow = nlats * ncoefs_vnm,
                          ncol = length(grps_lvls[[vnm]]),
                          dimnames = list(coef_nms[[vnm]],
                                          grps_lvls[[vnm]]))
      return(as.data.frame(t(ranef_tmp)))
    })
  }
  group_ef <- unlist(lapply(group_ef_raw, function(ranef_df) {
    ranef_mat <- as.matrix(ranef_df)
    setNames(
      as.vector(ranef_mat),
      apply(expand.grid(rownames(ranef_mat),
                        colnames(ranef_mat)),
            1,
            function(row_col_nm) {
              paste(rev(row_col_nm), collapse = ".")
            })
    )
  }))
  names(group_ef) <- mknms_ranef(names(group_ef), nms_lats = nms_lats, ...)
  return(group_ef)
}

# The coefficient names of the indicator columns that expand_dbl_bars() writes
# for the levels of a factor: `as.numeric(f == "b")` becomes `fb`, the name of
# the column in stats::model.matrix().
dummy_coef_nms <- function(nms) {
  if (is.null(nms)) {
    return(nms)
  }
  vapply(nms, function(nm) {
    if (!startsWith(nm, "as.numeric(")) {
      return(nm)
    }
    e <- tryCatch(str2lang(nm), error = function(e) NULL)
    if (is.call(e) && identical(e[[1]], as.name("as.numeric")) &&
        length(e) == 2 && is.call(e[[2]]) &&
        identical(e[[2]][[1]], as.name("==")) && is.character(e[[2]][[3]])) {
      return(paste0(
        paste(deparse(e[[2]][[2]], width.cutoff = 500L), collapse = " "),
        e[[2]][[3]]
      ))
    }
    return(nm)
  }, character(1), USE.NAMES = FALSE)
}

# The group-level covariance matrices `vc` (one element per group-level term,
# as from lme4::VarCorr()) with the coefficient names of dummy_coef_nms().
vc_dummy_nms <- function(vc) {
  lapply(vc, function(vc_k) {
    if (!is.null(dimnames(vc_k))) {
      dimnames(vc_k) <- lapply(dimnames(vc_k), dummy_coef_nms)
    }
    if (!is.null(attr(vc_k, "stddev"))) {
      names(attr(vc_k, "stddev")) <- dummy_coef_nms(names(attr(vc_k,
                                                               "stddev")))
    }
    if (!is.null(attr(vc_k, "correlation"))) {
      dimnames(attr(vc_k, "correlation")) <- lapply(
        dimnames(attr(vc_k, "correlation")), dummy_coef_nms
      )
    }
    vc_k
  })
}

# The group-level effects `re` (as from lme4::ranef()) with the coefficient
# names of dummy_coef_nms().
ranef_dummy_nms <- function(re) {
  lapply(re, function(re_g) {
    names(re_g) <- dummy_coef_nms(names(re_g))
    re_g
  })
}

# An (internal) generic for extracting the coefficients and any other parameter
# estimates from a submodel fit.
get_subparams <- function(x, ...) {
  UseMethod("get_subparams")
}

#' @noRd
#' @export
get_subparams.lm <- function(x, ...) {
  return(replace_population_names(coef(x), ...))
}

#' @noRd
#' @export
get_subparams.subfit <- function(x, ...) {
  return(get_subparams.lm(x, ...))
}

#' @noRd
#' @export
get_subparams.glm <- function(x, ...) {
  return(get_subparams.lm(x, ...))
}

#' @noRd
#' @export
get_subparams.glmmPQL <- function(x, ...) {
  ### TODO (glmmPQL): Implement the get_subparams.glmmPQL() method:
  stop("Under construction (the get_subparams.glmmPQL() method needs to be ",
       "implemented.")
  ###
}

#' @noRd
#' @export
get_subparams.lmerMod <- function(x, ...) {
  population_effects <- replace_population_names(lme4::fixef(x), ...)

  # (The covariance matrices of the fits at one theta, see projpred_varcorr().)
  # One element per group-level term, with the name of its grouping factor
  # (lme4::VarCorr() makes the names of several terms of one grouping factor
  # unique, for example `g` and `g.1`):
  group_vc_raw <- unclass(projpred_varcorr(x))
  names(group_vc_raw) <- names(x@cnms)
  group_vc_raw <- vc_dummy_nms(group_vc_raw)
  group_vc <- proc_VarCorr(group_vc_raw,
                           coef_nms = lapply(group_vc_raw, rownames), ...)

  subparams <- c(population_effects, group_vc)

  if (!getOption("projpred.mlvl_pred_new", FALSE)) {
    group_ef <- proc_ranef(ranef_dummy_nms(lme4::ranef(x, condVar = FALSE)),
                           coef_nms = lapply(group_vc_raw, rownames), ...)
    subparams <- c(subparams, group_ef)
  }

  return(subparams)
}

#' @noRd
#' @export
get_subparams.glmerMod <- function(x, ...) {
  return(get_subparams.lmerMod(x, ...))
}

#' @noRd
#' @export
get_subparams.projpred_mlvl <- function(x, ...) {
  population_effects <- replace_population_names(x$coefficients, ...)

  # The structure of lme4::VarCorr() and lme4::ranef() for random intercepts:
  int_nm <- "(Intercept)"
  group_vc_raw <- lapply(x$sd, function(s) {
    structure(matrix(s^2, 1, 1, dimnames = list(int_nm, int_nm)),
              stddev = setNames(s, int_nm),
              correlation = matrix(1, 1, 1, dimnames = list(int_nm, int_nm)))
  })
  group_vc <- proc_VarCorr(group_vc_raw,
                           coef_nms = lapply(group_vc_raw, rownames), ...)

  subparams <- c(population_effects, group_vc)

  if (!getOption("projpred.mlvl_pred_new", FALSE)) {
    group_ef_raw <- lapply(x$ranef, function(b) {
      data.frame(setNames(list(unname(b)), int_nm), row.names = names(b),
                 check.names = FALSE)
    })
    group_ef <- proc_ranef(group_ef_raw,
                           coef_nms = lapply(group_vc_raw, rownames), ...)
    subparams <- c(subparams, group_ef)
  }

  return(subparams)
}

# The parameters in the order of get_subparams.clmm(): thresholds, regression
# coefficients, group-level standard deviation, group-level intercepts.
#' @noRd
#' @export
get_subparams.projpred_mlvl_cumul <- function(x, ...) {
  thres <- x$alpha
  names(thres) <- mknms_thres(names(thres), ...)
  return(c(thres, get_subparams.projpred_mlvl(x, ...)))
}

#' @noRd
#' @export
get_subparams.gamm4 <- function(x, ...) {
  # A gamm4 fit has two parts: `x$gam` (an mgcv `gam` object) holds the
  # population-level and the smooth coefficients in the basis of mgcv, and
  # `x$mer` (an lme4 fit) holds the group-level terms. The penalized parts of
  # the smooth terms are also group-level terms of `x$mer` (named in element
  # `lmer.name` of the smooths); these are left out here, as.matrix.projection()
  # gives the smooth SDs.
  population_effects <- get_subparams.lm(x$gam, ...)

  group_vc_raw <- projpred_varcorr(x$mer, x$projpred_vc)
  sm_nms <- unlist(lapply(x$gam$smooth, "[[", "lmer.name"))
  is_grp <- !names(group_vc_raw) %in% sm_nms
  group_vc_raw <- unclass(group_vc_raw)[is_grp]
  # Each term gets the name of its grouping factor (see
  # get_subparams.lmerMod()):
  names(group_vc_raw) <- names(x$mer@cnms)[is_grp]
  group_vc_raw <- vc_dummy_nms(group_vc_raw)
  coef_nms <- lapply(group_vc_raw, rownames)
  group_vc <- proc_VarCorr(group_vc_raw, coef_nms = coef_nms, ...)

  subparams <- c(population_effects, group_vc)

  if (!getOption("projpred.mlvl_pred_new", FALSE)) {
    group_ef_raw <- lme4::ranef(x$mer, condVar = FALSE)
    group_ef_raw <- unclass(group_ef_raw)[names(group_ef_raw) %in%
                                            names(group_vc_raw)]
    group_ef <- proc_ranef(ranef_dummy_nms(group_ef_raw), coef_nms = coef_nms,
                           ...)
    subparams <- c(subparams, group_ef)
  }

  return(subparams)
}

#' @noRd
#' @export
get_subparams.polr <- function(x, ...) {
  thres <- x$zeta
  names(thres) <- mknms_thres(names(thres), ...)
  return(c(thres, get_subparams.lm(x, ...)))
}

#' @noRd
#' @export
get_subparams.clmm <- function(x, ...) {
  thres <- x$alpha
  names(thres) <- mknms_thres(names(thres), ...)

  group_vc_raw <- vc_dummy_nms(ordinal::VarCorr(x))
  group_vc <- proc_VarCorr(group_vc_raw,
                           coef_nms = lapply(group_vc_raw, rownames), ...)

  subparams <- c(thres, replace_population_names(x$beta, ...), group_vc)

  if (!getOption("projpred.mlvl_pred_new", FALSE)) {
    group_ef <- proc_ranef(ranef_dummy_nms(ordinal::ranef(x)),
                           coef_nms = lapply(group_vc_raw, rownames), ...)
    subparams <- c(subparams, group_ef)
  }

  return(subparams)
}

#' @noRd
#' @export
get_subparams.multinom <- function(x, ...) {
  coefs <- coef(x)
  nms <- mknms_categ(dimnames(coefs), ...)
  return(setNames(as.vector(coefs), nms))
}

#' @noRd
#' @export
get_subparams.mmblogit <- function(x, ...) {
  coefs <- x$coefmat
  group_vc_raw <- x$VarCov
  if (utils::packageVersion("mclogit") < "0.9") {
    group_vc_raw <- setNames(group_vc_raw, names(x$groups))
  }
  group_vc_raw <- lapply(group_vc_raw, function(vc_obj) {
    nms_lats_coefs <- rownames(vc_obj)
    stopifnot(identical(nms_lats_coefs, colnames(vc_obj)))
    tilde_check <- gregexpr("~", nms_lats_coefs)
    stopifnot(all(lengths(tilde_check) == 1))
    stopifnot(all(unlist(tilde_check) != -1))
    rownames(vc_obj) <- colnames(vc_obj) <-
      sub("~1$", "~(Intercept)", nms_lats_coefs)
    return(vc_obj)
  })
  group_vc <- proc_VarCorr(group_vc_raw, nms_lats = colnames(x$D),
                           coef_nms = lapply(group_vc_raw, rownames), ...)

  nms <- mknms_categ(dimnames(coefs), ...)
  subparams <- c(setNames(as.vector(coefs), nms), group_vc)

  if (!getOption("projpred.mlvl_pred_new", FALSE)) {
    # The number of group-level coefficients per latent category:
    ncoefs_all <- vapply(group_vc_raw, ncol, integer(1)) %/% ncol(x$D)
    group_ef <- proc_ranef(setNames(x$random.effects, names(x$groups)),
                           nms_lats = colnames(x$D),
                           ncoefs = ncoefs_all,
                           grps_lvls = lapply(x$groups, levels),
                           coef_nms = lapply(group_vc_raw, rownames), ...)
    subparams <- c(subparams, group_ef)
  }

  return(subparams)
}

#' Extract projected parameter draws and coerce to matrix
#'
#' This is the [as.matrix()] method for `projection` objects (returned by
#' [project()], possibly as elements of a `list`). It extracts the projected
#' parameter draws and returns them as a matrix. In case of different (i.e.,
#' nonconstant) weights for the projected draws, see
#' [as_draws_matrix.projection()] for a better solution.
#'
#' @param x An object of class `projection` (returned by [project()], possibly
#'   as elements of a `list`).
#' @param nm_scheme The naming scheme for the columns of the output matrix.
#'   Either `NULL`, `"rstanarm"`, or `"brms"`, where `NULL` chooses `"rstanarm"`
#'   or `"brms"` based on the class of the reference model fit (and uses
#'   `"rstanarm"` if the reference model fit is of an unknown class).
#' @param allow_nonconst_wdraws_prj A single logical value indicating whether to
#'   allow projected draws with different (i.e., nonconstant) weights (`TRUE`)
#'   or not (`FALSE`). **CAUTION**: Expert use only because if set to `TRUE`,
#'   the weights of the projected draws are stored in an attribute `wdraws_prj`
#'   and handling this attribute requires special care (e.g., when subsetting
#'   the returned matrix).
#' @param ... Ignored, with a warning.
#'
#' @details For a multilevel submodel, the group-level variance components
#'   follow the naming scheme and the parametrization of the corresponding
#'   package: With `nm_scheme = "rstanarm"`, the columns
#'   `Sigma[<group>:<a>,<a>]` and `Sigma[<group>:<b>,<a>]` contain the
#'   group-level variances and covariances (per group, the lower triangle of
#'   the covariance matrix in column-major order). With `nm_scheme = "brms"`,
#'   the columns `sd_<group>__<a>` and `cor_<group>__<a>__<b>` contain the
#'   group-level standard deviations and correlations. For the fits of
#'   Gaussian submodels with random intercepts on a fixed basis (see section
#'   "Draw-wise divergence minimizers" of [projpred-package]), the standard
#'   deviation of a projected draw is the root mean square of its group-level
#'   effects plus their mean conditional variance.
#'
#'   In case of the augmented-data projection for a multilevel submodel
#'   of a [brms::categorical()] reference model, the multilevel parameters (and
#'   therefore also their names) slightly differ from those in the \pkg{brms}
#'   reference model fit (see section "Augmented-data projection" in
#'   [extend_family()]'s documentation).
#'
#'   For a submodel with smooth terms (fitted on the fixed basis of global
#'   option `projpred.smooth_fixed_basis` or with [mgcv::gam()]), the columns
#'   of the smooth terms use the basis and the parameter names of the
#'   reference model fit if the fit gives them: a \pkg{brms} fit with
#'   `nm_scheme = "brms"` (columns `bs_<label>_<k>`, `sds_<label>_<k>` and
#'   `s_<label>_<k>[<i>]`) or a [rstanarm::stan_gamm4()] fit with `nm_scheme =
#'   "rstanarm"` (columns `<term>.<i>` and `smooth_sd[<name>]`). The change of
#'   basis does not change the projection. A constant part of a smooth term
#'   goes into the intercept. The SD columns come from the smoothing parameters
#'   and the scale of each `gam()` fit (by default, `gam()` estimates the
#'   smoothing parameters with GCV, or with UBRE for a known scale), as in the
#'   mixed-model form of the smooth term, so they are point estimates for each
#'   projected draw. For the fits on the fixed basis, one smoothing parameter
#'   serves all projected draws, so the SD of a block of coefficients is the
#'   root mean square of the coefficients of the block in each projected draw
#'   (in the basis of the reference model fit, where the coefficients of a
#'   block have the prior N(0, SD^2)); these fits also give the SDs of the
#'   null spaces of [rstanarm::stan_gamm4()]. Otherwise, the columns of the
#'   smooth terms are the coefficients in the basis of the submodel fit.
#'
#'   For a submodel with smooth and group-level terms (fitted with
#'   [gamm4::gamm4()]), the columns of the smooth terms are as for a `gam()`
#'   submodel, and the group-level columns are as for a multilevel submodel.
#'   The SD columns of the smooth terms are the SDs of the variance components
#'   of the smooth terms in the \pkg{lme4} part of the `gamm4()` fit.
#'
#'   For the latent projection, column `sigma` contains the projected latent
#'   dispersion. If `<refmodel>$dis` consists of only `NA`s (see argument `dis`
#'   of [init_refmodel()]), there is no column `sigma`.
#'
#'   With more than one predicted distributional parameter (argument `dpars`
#'   of [init_refmodel()]), the columns of `mu` come first, then those of each
#'   other parameter. For a parameter such as `zi`, the names have the prefix
#'   `zi_` with `nm_scheme = "rstanarm"`, and the \pkg{brms} names with
#'   `nm_scheme = "brms"` (for example `b_zi_x1`, `sd_g__zi_Intercept` and
#'   `r_g__zi[a,Intercept]`). Smooth terms are supported only for `mu`. There
#'   are no columns for the centered intercepts of \pkg{brms} (such as
#'   `Intercept_zi`), and none for correlations of group-level effects across
#'   the parameters, because the projection fits each parameter on its own.
#'
#' @return An \eqn{S_{\mathrm{prj}} \times Q}{S_prj x Q} matrix of projected
#'   draws, with \eqn{S_{\mathrm{prj}}}{S_prj} denoting the number of projected
#'   draws and \eqn{Q} the number of parameters. If `allow_nonconst_wdraws_prj`
#'   is set to `TRUE`, the weights of the projected draws are stored in an
#'   attribute `wdraws_prj`. (If `allow_nonconst_wdraws_prj` is `FALSE`,
#'   projected draws with nonconstant weights cause an error.)
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Projection onto an arbitrary combination of predictor terms (with a small
#' # value for `ndraws`, but only for the sake of speed in this example; this
#' # is not recommended in general):
#' prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), ndraws = 21,
#'                seed = 9182)
#'
#' # Applying the as.matrix() generic to the output of project() dispatches to
#' # the projpred::as.matrix.projection() method:
#' prj_mat <- as.matrix(prj)
#'
#' # Since the draws have all the same weight here, we can treat them like
#' # ordinary MCMC draws, e.g., we can summarize them using the `posterior`
#' # package:
#' print(posterior::summarize_draws(
#'   posterior::as_draws_matrix(prj_mat),
#'   "median", "mad", function(x) quantile(x, probs = c(0.025, 0.975))
#' ))
#' # Or visualize them using the `bayesplot` package:
#' if (requireNamespace("bayesplot", quietly = TRUE)) {
#'   print(bayesplot::mcmc_intervals(prj_mat))
#' }
#'
#' @method as.matrix projection
#' @export
as.matrix.projection <- function(x, nm_scheme = NULL,
                                 allow_nonconst_wdraws_prj = FALSE, ...) {
  warn_unused_dots("as.matrix()", names(formals(as.matrix.projection)), ...)
  rlang::check_bool(allow_nonconst_wdraws_prj)
  if (inherits(x$refmodel, "datafit")) {
    rlang::abort(paste0(
      "as.matrix.projection() does not work for objects based on ",
      "`datafit`s."
    ))
  }
  stop_ref_draws(x, "as.matrix() and as_draws_matrix()")
  if (!x[["const_wdraws_prj"]] && !allow_nonconst_wdraws_prj) {
    rlang::abort(paste0(
      "The projected draws have different (i.e., nonconstant) weights, so ",
      "please use either `allow_nonconst_wdraws_prj = TRUE` (and then ",
      "don't forget that all downstream analyses need to take the weights ",
      "into account) or posterior::as_draws_matrix(), the latter being ",
      "recommended."
    ))
  }
  if (identical(nm_scheme, "auto")) {
    rlang::abort(paste0("`nm_scheme = \"auto\"` is no longer supported. Use ",
                        "`nm_scheme = NULL` instead."))
  }
  rlang::check_string(nm_scheme, allow_null = TRUE)
  if (!is.null(nm_scheme)) {
    nm_scheme <- rlang::arg_match(nm_scheme, c("rstanarm", "brms"))
  }
  nm_scheme_given <- !is.null(nm_scheme)
  nm_scheme_arg <- nm_scheme
  if (is.null(nm_scheme)) {
    if (inherits(x$refmodel$fit, "brmsfit")) {
      nm_scheme <- "brms"
    } else {
      nm_scheme <- "rstanarm"
    }
  }
  if (n_dpars(x$refmodel) > 1L) {
    # (more than one predicted dpar, see `R/dpars.R`)
    return(as_matrix_dpars(
      x, nm_scheme_arg = nm_scheme_arg, nm_scheme = nm_scheme,
      allow_nonconst_wdraws_prj = allow_nonconst_wdraws_prj
    ))
  }
  res <- do.call(rbind, lapply(x$outdmin, get_subparams, nm_scheme = nm_scheme))
  if (all(vapply(x$outdmin, inherits, logical(1), what = "gamm4"))) {
    # The smooth terms of the `gam` parts (see get_subparams.gamm4()).
    # gamm4::gamm4() (0.3-0) sets the smoothing parameter of a variance
    # component of 0 in the lme4 part to 1e10; attribute `projpred_sp_zero`
    # tells smooth_sds() that such a smoothing parameter means an SD of 0:
    gam_fits <- lapply(x$outdmin, function(fit_s) {
      structure(fit_s$gam, projpred_sp_zero = 1e10)
    })
  } else if (all(vapply(x$outdmin, inherits, logical(1), what = "gam")) ||
             all(vapply(x$outdmin, inherits, logical(1),
                        what = "subfit_smooth")) ||
             all(vapply(x$outdmin, inherits, logical(1),
                        what = "projpred_gamm_fixed"))) {
    gam_fits <- x$outdmin
  } else {
    gam_fits <- NULL
  }
  if (!is.null(gam_fits)) {
    res <- smooth_to_ref_basis(res, fits = gam_fits, refmodel = x$refmodel,
                               nm_scheme = nm_scheme,
                               warn_no_basis = nm_scheme_given)
  }
  # If `<refmodel>$dis` is all `NA` (latent projection), there is no `sigma`
  # column:
  if (x$refmodel$family$family == "gaussian" &&
      !(x$refmodel$family$for_latent && all(is.na(x$refmodel$dis)))) {
    res <- cbind(res, sigma = x$dis)
  }
  if (!x[["const_wdraws_prj"]]) {
    attr(res, "wdraws_prj") <- x[["wdraws_prj"]]
  }
  return(res)
}

#' Extract projected parameter draws and coerce to `draws_matrix` (see package
#' \pkg{posterior})
#'
#' These are the [posterior::as_draws()] and [posterior::as_draws_matrix()]
#' methods for `projection` objects (returned by [project()], possibly as
#' elements of a `list`). They extract the projected parameter draws and return
#' them as a `draws_matrix`. In case of different (i.e., nonconstant) weights
#' for the projected draws, a `draws_matrix` allows for a safer handling of
#' these weights (safer in contrast to the matrix returned by
#' [as.matrix.projection()]), in particular by providing the natural input for
#' [posterior::resample_draws()] (see section "Examples" below).
#'
#' @param x An object of class `projection` (returned by [project()], possibly
#'   as elements of a `list`).
#' @param ... Arguments passed to [as.matrix.projection()], except for
#'   `allow_nonconst_wdraws_prj`.
#'
#' @inherit as.matrix.projection details
#'
#' @return An \eqn{S_{\mathrm{prj}} \times Q}{S_prj x Q} `draws_matrix` (see
#'   [posterior::draws_matrix()]) of projected draws, with
#'   \eqn{S_{\mathrm{prj}}}{S_prj} denoting the number of projected draws and
#'   \eqn{Q} the number of parameters. If the projected draws have nonconstant
#'   weights, [posterior::weight_draws()] is applied internally.
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Projection onto an arbitrary combination of predictor terms (with a small
#' # value for `nclusters`, but only for illustrative purposes; this is not
#' # recommended in general):
#' prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), nclusters = 5,
#'                seed = 9182)
#'
#' # Applying the posterior::as_draws_matrix() generic to the output of
#' # project() dispatches to the projpred::as_draws_matrix.projection()
#' # method:
#' prj_draws <- posterior::as_draws_matrix(prj)
#'
#' # Resample the projected draws according to their weights:
#' set.seed(3456)
#' prj_draws_resampled <- posterior::resample_draws(prj_draws, ndraws = 1000)
#'
#' # The values from the following two objects should be the same (in general,
#' # this only holds approximately):
#' print(proportions(table(rownames(prj_draws_resampled))))
#' print(weights(prj_draws))
#'
#' # Treat the resampled draws like ordinary draws, e.g., summarize them:
#' print(posterior::summarize_draws(
#'   prj_draws_resampled,
#'   "median", "mad", function(x) quantile(x, probs = c(0.025, 0.975))
#' ))
#' # Or visualize them using the `bayesplot` package:
#' if (requireNamespace("bayesplot", quietly = TRUE)) {
#'   print(bayesplot::mcmc_intervals(prj_draws_resampled))
#' }
#'
#' @exportS3Method posterior::as_draws_matrix projection
as_draws_matrix.projection <- function(x, ...) {
  xmat <- with_error_call(
    as.matrix(x, allow_nonconst_wdraws_prj = TRUE, ...),
    from = "as.matrix"
  )
  return(mat2drmat(xmat))
}

#' @rdname as_draws_matrix.projection
#' @exportS3Method posterior::as_draws projection
as_draws.projection <- function(x, ...) {
  return(with_error_call(as_draws_matrix.projection(x, ...),
                         from = "as_draws_matrix.projection"))
}

# Helper function for converting a matrix `xmat` (possibly possessing an
# argument `wdraws_prj`) to a `draws_matrix` (which will be weighted if `xmat`
# possesses an argument `wdraws_prj`).
mat2drmat <- function(xmat) {
  drmat <- posterior::as_draws_matrix(structure(xmat, wdraws_prj = NULL))
  wdr <- attr(xmat, "wdraws_prj")
  if (!is.null(wdr)) {
    drmat <- posterior::weight_draws(drmat, weights = wdr)
  }
  return(drmat)
}

#' Create cross-validation folds
#'
#' These are helper functions to create cross-validation (CV) folds, i.e., to
#' split up the indices from 1 to `n` into `K` subsets ("folds") for
#' \eqn{K}-fold CV. These functions are potentially useful when creating the
#' input for arguments `cvfits` and `cvfun` of [init_refmodel()] (or argument
#' `cvfits` of [cv_varsel.refmodel()]). Function [cvfolds()] is defunct and
#' gives an error; use [cv_folds()] instead. The return value of [cv_folds()]
#' and [cv_ids()] is different, see below for details.
#'
#' @name cv-indices
#'
#' @param n Number of observations.
#' @param K Number of folds. Must be at least 2 and not exceed `n`.
#' @param out Format of the output, either `"foldwise"` or `"indices"`. See
#'   below for details.
#' @param seed Pseudorandom number generation (PRNG) seed by which the same
#'   results can be obtained again if needed. Passed to argument `seed` of
#'   [set.seed()], but can also be `NA` to not call [set.seed()] at all. If not
#'   `NA`, then the PRNG state is reset (to the state before calling
#'   [cv_folds()] or [cv_ids()]) upon exiting [cv_folds()] or [cv_ids()].
#'
#' @return [cv_folds()] returns a vector of length `n` such that each element is
#'   an integer between 1 and `K` denoting which fold the corresponding data
#'   point belongs to. The return value of [cv_ids()] depends on the `out`
#'   argument. If `out = "foldwise"`, the return value is a `list` with `K`
#'   elements, each being a `list` with elements `tr` and `ts` giving the
#'   training and test indices, respectively, for the corresponding fold. If
#'   `out = "indices"`, the return value is a `list` with elements `tr` and `ts`
#'   each being a `list` with `K` elements giving the training and test indices,
#'   respectively, for each fold.
#'
#' @examples
#' n <- 100
#' set.seed(1234)
#' y <- rnorm(n)
#' cv <- cv_ids(n, K = 5)
#' # Mean within the test set of each fold:
#' cvmeans <- sapply(cv, function(fold) mean(y[fold$ts]))
#'
NULL

#' @rdname cv-indices
#' @export
cv_folds <- function(n, K, seed = NA) {
  validate_num_folds(K, n)

  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  check_seed(seed)
  if (!is.na(seed)) {
    # Set seed, but ensure the old RNG state is restored on exit:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(seed)
  }

  ## create and shuffle the indices
  folds <- rep_len(seq_len(K), length.out = n)
  folds <- sample(folds, n, replace = FALSE)

  return(folds)
}

#' @rdname cv-indices
#' @export
cvfolds <- function(n, K, seed = NA) {
  .Defunct(msg = "cvfolds() is defunct. Use cv_folds() instead.")
}

#' @rdname cv-indices
#' @export
cv_ids <- function(n, K, out = c("foldwise", "indices"), seed = NA) {
  validate_num_folds(K, n)
  out <- rlang::arg_match(out)

  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  check_seed(seed)
  if (!is.na(seed)) {
    # Set seed, but ensure the old RNG state is restored on exit:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(seed)
  }

  # shuffle the indices
  ind <- sample(seq_len(n), n, replace = FALSE)

  if (out == "foldwise") {
    cv <- lapply(seq_len(K), function(i) {
      ts <- sort(ind[seq(i, n, K)]) # test set
      tr <- setdiff(seq_len(n), ts) # training set
      list(tr = tr, ts = ts)
    })
  } else if (out == "indices") {
    cv <- list()
    cv$tr <- list()
    cv$ts <- list()
    for (i in seq_len(K)) {
      ts <- sort(ind[seq(i, n, K)]) # test set
      tr <- setdiff(seq_len(n), ts) # training set
      cv$tr[[i]] <- tr
      cv$ts[[i]] <- ts
    }
  }

  return(cv)
}

#' Defunct: predictor terms of a [varsel()], [cv_varsel()] or [project()] run
#'
#' The [solution_terms()] generic and its methods are defunct and give an error.
#' Use [ranking()] instead of [solution_terms.vsel()] (output element
#' `fulldata` of [ranking()] is the full-data predictor ranking), and
#' [predictor_terms()] instead of [solution_terms.projection()].
#'
#' @param object An object of class `vsel` or `projection`.
#' @param ... Ignored.
#'
#' @return None; these functions give an error.
#'
#' @export
solution_terms <- function(object, ...) {
  .Defunct(msg = paste("solution_terms() is defunct. Use ranking()$fulldata",
                       "for a `vsel` object and predictor_terms() for a",
                       "`projection` object instead."))
}

# The methods stay registered (not exported) although the generic does not
# dispatch; a plain `@export` would export them as functions.
#' @rdname solution_terms
#' @exportS3Method solution_terms vsel
solution_terms.vsel <- function(object, ...) {
  .Defunct(msg = paste("solution_terms.vsel() is defunct. Use",
                       "ranking(object)$fulldata instead."))
}

#' @rdname solution_terms
#' @exportS3Method solution_terms projection
solution_terms.projection <- function(object, ...) {
  .Defunct(msg = paste("solution_terms.projection() is defunct. Use",
                       "predictor_terms() instead."))
}

#' Predictor terms used in a [project()] run
#'
#' For a `projection` object (returned by [project()], possibly as elements of a
#' `list`), this function extracts the combination of predictor terms onto which
#' the projection was performed.
#'
#' @param object An object of class `projection` (returned by [project()],
#'   possibly as elements of a `list`) from which to retrieve the predictor
#'   terms.
#' @param ... Ignored, with a warning.
#'
#' @return A character vector of predictor terms.
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Projection onto an arbitrary combination of predictor terms (with a small
#' # value for `nclusters`, but only for the sake of speed in this example;
#' # this is not recommended in general):
#' prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), nclusters = 10,
#'                seed = 9182)
#' print(predictor_terms(prj)) # gives `c("X1", "X3", "X5")`
#'
#' @export
predictor_terms <- function(object, ...) {
  UseMethod("predictor_terms")
}

#' @rdname predictor_terms
#' @export
predictor_terms.projection <- function(object, ...) {
  warn_unused_dots("predictor_terms()",
                   names(formals(predictor_terms.projection)), ...)
  return(object[["predictor_terms"]])
}

#' Formula of a submodel
#'
#' For a `projection` object (returned by [project()]), this method gives the
#' formula of the submodel of the projection. For a `vsel` object (returned by
#' [varsel()] or [cv_varsel()]), it gives the formula of the submodel of a given
#' size, without a projection. The formula has the form that \pkg{projpred}
#' uses for the submodel fits. Use it, for example, to set up the submodel in
#' another package. For a `list` of `projection` objects, use [lapply()].
#'
#' @param x An object of class `projection` (returned by [project()]) or `vsel`
#'   (returned by [varsel()] or [cv_varsel()]).
#' @param nterms Only for a `vsel` object: a single non-negative whole number,
#'   the submodel size (number of predictor terms, not counting the
#'   intercept). The submodel has the first `nterms` terms of the full-data
#'   predictor ranking (see
#'   [ranking()]), as in [project()] with argument `nterms`. If `NULL`, the
#'   size that [suggest_size()] suggests with its default arguments, at most
#'   the length of the ranking (as in [project()]). For several sizes, use
#'   `lapply(sizes, function(k) formula(x, nterms = k))`.
#' @param ... Ignored, with a warning.
#'
#' @details The right-hand side has an intercept and the predictor terms of
#'   the submodel (for a `projection` object, see [predictor_terms()]), with
#'   two changes that \pkg{projpred} applies to its submodel fits:
#'   * The group-level terms of one grouping factor are merged into one term.
#'   For example, `(1 | g) + (x1 | g)` becomes `(x1 | g)`, and
#'   `(1 || g) + (0 + x1 || g)` (uncorrelated group-level effects) becomes
#'   `(x1 || g)`.
#'   * A linear main-effect term is dropped if the submodel also has a smooth
#'   term of the same variable. For example, `x1 + s(x1)` becomes `s(x1)`,
#'   and `x1 + f + s(x1, by = f)` becomes `f + s(x1, by = f)`. A factor smooth
#'   covers only its factor: `x1 + f + s(x1, f, bs = "fs")` becomes
#'   `x1 + s(x1, f, bs = "fs")`.
#'
#'   The term labels of the formula can differ from [predictor_terms()] in the
#'   order of the variables of an interaction (for example, `x2:x1` instead of
#'   `x1:x2`).
#'
#'   The left-hand side is the response of the formula of the reference model
#'   object (element `formula` of the output of [get_refmodel()]). It has only
#'   the response variable, so it can differ from the left-hand side of the
#'   reference model fit:
#'   * For a two-column binomial response (`cbind(successes, failures)`), the
#'   left-hand side is only the first column. The projection still uses the
#'   numbers of trials (`successes + failures`): \pkg{projpred} keeps them in
#'   the reference model object (element `wobs`), not in the formula. The
#'   latent projection takes them from element `latent_oscale_vars` of the
#'   family (see [extend_family()]).
#'   * For a \pkg{brms} reference model, the left-hand side is only the
#'   response variable, without addition terms such as `trials()` or
#'   `weights()`. The projection still uses them: \pkg{projpred} keeps the
#'   numbers of trials (or the weights) in the reference model object (element
#'   `wobs`), not in the formula.
#'   * For the latent projection, the left-hand side is the latent response.
#'
#'   Observation weights and offsets are not part of the formula.
#'   \pkg{projpred} fits the submodels with the offsets of the reference model
#'   (as an argument of the submodel fitter) and adds the offsets to the
#'   predictions. If you fit the submodel in another package, add the offsets
#'   there.
#'
#'   The environment of the formula is that of the reference model formula,
#'   with one exception. For `mo()` terms, \pkg{projpred} gives the reference
#'   model formula an additional environment that holds only \pkg{projpred}'s
#'   `mo()`. Its parent is the original environment (the global environment if
#'   the formula had none). The formula gets the original environment, so `mo`
#'   in the formula is the `mo()` that this environment finds (for example,
#'   `brms::mo()`), or none. Thus \pkg{brms} can use the formula, but
#'   [stats::model.frame()] cannot evaluate its `mo()` terms.
#'
#'   For a `vsel` object, the formula is that of `project(x, nterms = nterms)`,
#'   for both values of argument `refit_prj` of [project()].
#'
#'   For a `projection` object: with `refit_prj = FALSE` in [project()], the
#'   submodel fits come from the search. After an L1 search, these fits are
#'   the L1-penalized fits of the search path. A fit of this formula in another
#'   package gives other coefficients.
#'
#' @return A [`formula`].
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 500, refresh = 0, seed = 9876
#' )
#'
#' # Projection onto an arbitrary combination of predictor terms (with a small
#' # value for `nclusters`, but only for the sake of speed in this example;
#' # this is not recommended in general):
#' prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), nclusters = 10,
#'                seed = 9182)
#' print(formula(prj)) # gives `y ~ X1 + X3 + X5`
#'
#' @export
formula.projection <- function(x, ...) {
  warn_unused_dots("formula()", names(formals(formula.projection)), ...)
  return(submodl_formula(predictor_terms(x), x[["refmodel"]]))
}

#' @rdname formula.projection
#' @export
formula.vsel <- function(x, nterms = NULL, ...) {
  warn_unused_dots("formula()", names(formals(formula.vsel)), ...)
  nterms <- vsel_nterms(x, nterms, single = TRUE)
  return(submodl_formula(x[["predictor_ranking"]][seq_len(nterms)],
                         x[["refmodel"]]))
}

# The formula of the submodel with the predictor terms `prd_trms`, in the form
# of the submodel fits (see formula.projection()), with the left-hand side and
# the environment of the formula of the reference model `refmodel` (without the
# environment of mo_formula_env()).
submodl_formula <- function(prd_trms, refmodel) {
  return(mo_formula_env_drop(flatten_formula(
    make_formula(prd_trms, formula = refmodel$formula), duplicates = FALSE,
    dummies = refmodel$dbl_bar_dummies
  )))
}

#' Predictor ranking(s)
#'
#' Extracts the *predictor ranking(s)* from an object of class `vsel` (returned
#' by [varsel()] or [cv_varsel()]). A predictor ranking is simply a character
#' vector of predictor terms ranked by predictive relevance (with the most
#' relevant term first). In any case, objects of class `vsel` contain the
#' predictor ranking based on the *full-data* search. If an object of class
#' `vsel` is based on a cross-validation (CV) with fold-wise searches (i.e., if
#' it was created by [cv_varsel()] with `validate_search = TRUE`), then it also
#' contains *fold-wise* predictor rankings.
#'
#' @param object The object from which to retrieve the predictor ranking(s).
#'   Possible classes may be inferred from the names of the corresponding
#'   methods (see also the description).
#' @param nterms_max Maximum submodel size (number of predictor terms) for the
#'   predictor ranking(s), i.e., the submodel size at which to cut off the
#'   predictor ranking(s). Using `NULL` is effectively the same as setting
#'   `nterms_max` to the full model size, i.e., this means to not cut off the
#'   predictor ranking(s) at all. Note that `nterms_max` does not count the
#'   intercept, so `nterms_max = 1` corresponds to the submodel consisting of
#'   the first (non-intercept) predictor term.
#' @param ... Ignored, with a warning.
#'
#' @return An object of class `ranking` which is a `list` with the following
#'   elements:
#'   * `fulldata`: The predictor ranking from the full-data search.
#'   * `foldwise`: The predictor rankings from the fold-wise
#'   searches in the form of a character matrix (only available if `object` is
#'   based on a CV with fold-wise searches, otherwise element `foldwise` is
#'   `NULL`). The rows of this matrix correspond to the CV folds and the columns
#'   to the submodel sizes. Each row contains the predictor ranking from the
#'   search of that CV fold.
#'
#' @seealso [cv_proportions()]
#'
#' @examples
#' # For an example, see `?plot.cv_proportions`.
#'
#' @export
ranking <- function(object, ...) {
  UseMethod("ranking")
}

#' @rdname ranking
#' @export
ranking.vsel <- function(object, nterms_max = NULL, ...) {
  warn_unused_dots("ranking()", names(formals(ranking.vsel)), ...)
  if (is.null(object$projpred_version) && !is.null(object$cv_method)) {
    warning(
      "It seems like a projpred version <= 2.5.0 was used for creating the ",
      "`vsel` object. Thus, even if there are fold-wise searches, the ",
      "corresponding fold-wise predictor rankings cannot be extracted."
    )
  }
  rlang::check_number_whole(nterms_max, min = 0, allow_infinite = TRUE,
                            allow_null = TRUE)
  out <- list(fulldata = object[["predictor_ranking"]],
              foldwise = object[["predictor_ranking_cv"]])
  if (!is.null(nterms_max)) {
    nterms_max <- min(nterms_max, length(out[["fulldata"]]))
    out[["fulldata"]] <- utils::head(out[["fulldata"]], nterms_max)
    if (!is.null(out[["foldwise"]])) {
      out[["foldwise"]] <- out[["foldwise"]][, seq_len(nterms_max),
                                             drop = FALSE]
    }
  }
  if (!is.null(out[["foldwise"]]) &&
      length(out[["fulldata"]]) != ncol(out[["foldwise"]])) {
    stop("Unexpected dimensions of ranking() output. Please notify the ",
         "package maintainer.")
  }
  class(out) <- "ranking"
  return(out)
}

#' Ranking proportions from fold-wise predictor rankings
#'
#' Calculates the *ranking proportions* from the fold-wise predictor rankings in
#' a cross-validation (CV) with fold-wise searches. For a given predictor
#' \eqn{x} and a given submodel size \eqn{j}, the ranking proportion is the
#' proportion of CV folds which have predictor \eqn{x} at position \eqn{j} of
#' their predictor ranking. While these ranking proportions are helpful for
#' investigating variability in the predictor ranking, they can also be
#' *cumulated* across submodel sizes. The cumulated ranking proportions are more
#' helpful when it comes to model selection.
#'
#' @param object For [cv_proportions.ranking()]: an object of class `ranking`
#'   (returned by [ranking()]). For [cv_proportions.vsel()]: an object of class
#'   `vsel` (returned by [varsel()] or [cv_varsel()]) that [ranking()] will be
#'   applied to internally before then calling [cv_proportions.ranking()].
#' @param cumulate A single logical value indicating whether the ranking
#'   proportions should be cumulated across increasing submodel sizes (`TRUE`)
#'   or not (`FALSE`).
#' @param ... For [cv_proportions.vsel()]: arguments passed to [ranking.vsel()]
#'   and [cv_proportions.ranking()]. For [cv_proportions.ranking()]: ignored,
#'   with a warning.
#'
#' @return A numeric matrix containing the ranking proportions. This matrix has
#'   `nterms_max` rows and `nterms_max` columns, with `nterms_max` as specified
#'   in the (possibly implicit) [ranking()] call. The rows correspond to the
#'   submodel sizes and the columns to the predictor terms (sorted according to
#'   the full-data predictor ranking). If `cumulate` is `FALSE`, then the
#'   returned matrix is of class `cv_proportions`. If `cumulate` is `TRUE`, then
#'   the returned matrix is of classes `cv_proportions_cumul` and
#'   `cv_proportions` (in this order).
#'
#'   Note that if `cumulate` is `FALSE`, then the values in the returned matrix
#'   only need to sum to 1 (column-wise and row-wise) if `nterms_max` (see
#'   above) is equal to the full model size. Likewise, if `cumulate` is `TRUE`,
#'   then the value `1` only needs to occur in each column of the returned
#'   matrix if `nterms_max` is equal to the full model size.
#'
#'   The [cv_proportions()] function is only applicable if the `ranking` object
#'   includes fold-wise predictor rankings (i.e., if it is based on a `vsel`
#'   object created by [cv_varsel()] with `validate_search = TRUE`). If the
#'   `ranking` object contains only a full-data predictor ranking (i.e., if it
#'   is based on a `vsel` object created by [varsel()] or by [cv_varsel()], but
#'   the latter with `validate_search = FALSE`), then an error is thrown because
#'   in that case, there are no fold-wise predictor rankings from which to
#'   calculate ranking proportions.
#'
#' @seealso [plot.cv_proportions()]
#'
#' @examples
#' # For an example, see `?plot.cv_proportions`.
#'
#' @export
cv_proportions <- function(object, ...) {
  UseMethod("cv_proportions")
}

#' @rdname cv_proportions
#' @export
cv_proportions.ranking <- function(object, cumulate = FALSE, ...) {
  warn_unused_dots("cv_proportions()", names(formals(cv_proportions.ranking)),
                   ...)
  rlang::check_bool(cumulate)
  cv_paths <- object[["foldwise"]]
  if (is.null(cv_paths)) {
    rlang::abort(paste0(
      "Could not find fold-wise predictor rankings from which to calculate ",
      "ranking proportions. The reason is probably that `object` is not ",
      "based on a cross-validation or that the search has been excluded ",
      "from the cross-validation."
    ))
  }
  if (ncol(cv_paths) == 0) {
    rlang::abort(
      "Needing `nterms_max >= 1` in the (possibly implicit) ranking() call."
    )
  }
  # Calculate the ranking proportions. Note that the following code assumes that
  # all CV folds have equal weight.
  cv_props <- do.call(cbind, lapply(
    setNames(nm = object[["fulldata"]]),
    function(predictor_j) {
      # We need `na.rm = TRUE` for subsampled PSIS-LOO CV:
      colMeans(cv_paths == predictor_j, na.rm = TRUE)
    }
  ))
  rownames(cv_props) <- seq_len(nrow(cv_props))
  classes_out <- "cv_proportions"
  if (cumulate) {
    cv_props <- do.call(cbind, apply(cv_props, 2, cumsum, simplify = FALSE))
    rownames(cv_props) <- paste0("<=", rownames(cv_props))
    classes_out <- c("cv_proportions_cumul", classes_out)
  }
  # Setting the `dimnames` names here (not before the `if (cumulate)` part)
  # because `simplify = FALSE` in apply() makes it impossible to keep these:
  names(dimnames(cv_props)) <- c("size", "predictor")
  class(cv_props) <- classes_out
  return(cv_props)
}

#' @rdname cv_proportions
#' @export
cv_proportions.vsel <- function(object, ...) {
  dots <- split_dots("cv_proportions()", list(...), list(
    rk = setdiff(names(formals(ranking.vsel)), c("object", "...")),
    cvp = setdiff(names(formals(cv_proportions.ranking)), c("object", "..."))
  ))
  rk <- with_error_call(do.call("ranking", c(list(quote(object)), dots$rk)),
                        from = "ranking")
  return(do.call("cv_proportions", c(list(quote(rk)), dots$cvp)))
}

#' Plot ranking proportions from fold-wise predictor rankings
#'
#' Plots the ranking proportions (see [cv_proportions()]) from the fold-wise
#' predictor rankings in a cross-validation with fold-wise searches. This is a
#' visualization of the *transposed* matrix returned by [cv_proportions()]. The
#' proportions printed as text inside of the colored tiles are rounded to whole
#' percentage points (the plotted proportions themselves are not rounded). The
#' size of this text is 70% of the font size of the `geom` element of the
#' \pkg{ggplot2} theme. To change it, change the theme, for example with
#' argument `base_size` of [ggplot2::theme_grey()] or with argument `fontsize`
#' of [ggplot2::element_geom()] (see the examples).
#'
#' @param x For [plot.cv_proportions()]: an object of class `cv_proportions`
#'   (returned by [cv_proportions()], possibly with `cumulate = TRUE`). For
#'   [plot.ranking()]: an object of class `ranking` (returned by [ranking()])
#'   that [cv_proportions()] will be applied to internally before then calling
#'   [plot.cv_proportions()].
#' @param text_angle Passed to argument `angle` of [ggplot2::element_text()] for
#'   the y-axis tick labels. In case of long predictor names, `text_angle = 45`
#'   might be helpful (for example).
#' @param ... For [plot.ranking()]: arguments passed to
#'   [cv_proportions.ranking()] and [plot.cv_proportions()]. For
#'   [plot.cv_proportions()]: ignored, with a warning.
#'
#' @return A \pkg{ggplot2} plotting object (of class `gg` and `ggplot`).
#'
#' @author Idea and original code by Aki Vehtari. Slight modifications of the
#'   original code by Frank Weber, Yann McLatchie, and Sölvi Rögnvaldsson. Final
#'   implementation in \pkg{projpred} by Frank Weber.
#'
#' @examplesIf requireNamespace("rstanarm", quietly = TRUE)
#' # Data:
#' dat_gauss <- data.frame(y = df_gaussian$y, df_gaussian$x)
#'
#' # The `stanreg` fit which will be used as the reference model (with small
#' # values for `chains` and `iter`, but only for technical reasons in this
#' # example; this is not recommended in general):
#' fit <- rstanarm::stan_glm(
#'   y ~ X1 + X2 + X3 + X4 + X5, family = gaussian(), data = dat_gauss,
#'   QR = TRUE, chains = 2, iter = 1000, refresh = 0, seed = 9876
#' )
#'
#' # Run cv_varsel() (with L1 search and small values for `K`, `nterms_max`, and
#' # `nclusters_pred`, but only for the sake of speed in this example; this is
#' # not recommended in general):
#' cvvs <- cv_varsel(fit, method = "L1", cv_method = "kfold", K = 2,
#'                   nterms_max = 3, nclusters_pred = 10, seed = 5555)
#'
#' # Extract predictor rankings:
#' rk <- ranking(cvvs)
#'
#' # Compute ranking proportions:
#' pr_rk <- cv_proportions(rk)
#'
#' # Visualize the ranking proportions:
#' gg_pr_rk <- plot(pr_rk)
#' print(gg_pr_rk)
#'
#' # Since the object returned by plot.cv_proportions() is a standard ggplot2
#' # plotting object, you can modify the plot easily, e.g., to remove the
#' # legend:
#' print(gg_pr_rk + ggplot2::theme(legend.position = "none"))
#'
#' # A smaller text inside of the tiles (for example, for many submodel sizes):
#' print(gg_pr_rk + ggplot2::theme(geom = ggplot2::element_geom(fontsize = 8)))
#'
#' @export
plot.cv_proportions <- function(
    x,
    text_angle = getOption("projpred.plot_cv_proportions_text_angle", NULL),
    ...
) {
  warn_unused_dots("plot()", names(formals(plot.cv_proportions)), ...)
  rlang::check_number_decimal(text_angle, allow_infinite = FALSE,
                              allow_null = TRUE)
  cv_props_long <- data.frame(
    msize = factor(rep(rownames(x), times = ncol(x)), levels = rownames(x)),
    pterm = factor(rep(colnames(x), each = nrow(x)), levels = colnames(x)),
    propcv = as.vector(x)
  )
  cv_props_long$txtcolor <- ifelse(cv_props_long$propcv > 0.5, "white", "black")
  gg_cv_props <- ggplot(data = cv_props_long,
                        mapping = aes(x = .data[["msize"]],
                                      y = .data[["pterm"]])) +
    geom_tile(mapping = aes(fill = .data[["propcv"]]),
              width = 1, height = 1, linewidth = 1, color = "white") +
    # Note: The original code for this function specified argument `fontface`
    # in the aes() call of geom_text(), but incorrectly (as constantly `1`):
    geom_text(mapping = aes(label = paste(round(100 * .data[["propcv"]]), "%"),
                            color = I(.data[["txtcolor"]]),
                            size = from_theme(fontsize * 0.7))) +
    scale_y_discrete(limits = rev(levels(cv_props_long$pterm))) +
    # Filling color:
    ### Option 1:
    scale_fill_gradient(name = "Proportion\nof CV folds",
                        labels = scales::label_percent(suffix = " %"),
                        limits = c(0, 1),
                        low = "#ededed", high = "#0f365c") +
    ###
    ### Option 2 (requires the 'RColorBrewer' package):
    # scale_fill_distiller(name = "Proportion\nof CV folds",
    #                      labels = scales::label_percent(suffix = " %"),
    #                      direction = 1) +
    ###
    labs(x = "Submodel size (number of predictor terms)", y = "Predictor") +
    coord_cartesian(expand = FALSE) +
    theme(axis.text.y = element_text(angle = text_angle))
  return(gg_cv_props)
}

#' @rdname plot.cv_proportions
#' @export
plot.ranking <- function(x, ...) {
  dots <- split_dots("plot()", list(...), list(
    cvp = setdiff(names(formals(cv_proportions.ranking)), c("object", "...")),
    plt = setdiff(names(formals(plot.cv_proportions)), c("x", "..."))
  ))
  cv_props <- with_error_call(
    do.call("cv_proportions", c(list(quote(x)), dots$cvp)),
    from = "cv_proportions"
  )
  return(do.call("plot", c(list(quote(cv_props)), dots$plt)))
}
