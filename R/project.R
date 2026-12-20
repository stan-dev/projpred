#' Projection onto submodel(s)
#'
#' Project the posterior of the reference model onto the parameter space of a
#' single submodel consisting of a specific combination of predictor terms or
#' (after variable selection) onto the parameter space of a single or multiple
#' submodels of specific sizes.
#'
#' @param object An object which can be used as input to [get_refmodel()] (in
#'   particular, objects of class `refmodel`).
#' @param nterms Only relevant if `object` is of class `vsel` (returned by
#'   [varsel()] or [cv_varsel()]). Ignored if `!is.null(predictor_terms)`.
#'   Number of terms for the submodel (the corresponding combination of
#'   predictor terms is taken from `object`): a non-negative whole number, at
#'   most the length of the predictor ranking. If a numeric vector, then the
#'   projection is performed for each element of this vector. If `NULL` (and
#'   `is.null(predictor_terms)`), then the value suggested by [suggest_size()]
#'   is taken (with default arguments for [suggest_size()], implying that this
#'   suggested size is based on the ELPD). Note that `nterms` does not count the
#'   intercept, so use `nterms = 0` for the intercept-only model.
#' @param predictor_terms If not `NULL`, then this needs to be a character
#'   vector of predictor terms for the submodel onto which the projection will
#'   be performed. Argument `nterms` is ignored in that case. For an `object`
#'   which is not of class `vsel`, `predictor_terms` must not be `NULL`. If a
#'   submodel has a linear term and a smooth term or a `mo()` term of the same
#'   variable (for example, `x` and `s(x)`, or `x` and `mo(x)`), the projection
#'   drops the linear term and gives a message. The coefficient of this linear
#'   term is not identifiable.
#' @param refit_prj A single logical value indicating whether to fit the
#'   submodels (again) (`TRUE`) or---if `object` is of class `vsel`---to re-use
#'   the submodel fits from the full-data search that was run when creating
#'   `object` (`FALSE`). For an `object` which is not of class `vsel`,
#'   `refit_prj` must be `TRUE`. See also section "Details" below.
#' @param ndraws Only relevant if `refit_prj` is `TRUE`. Number of posterior
#'   draws to be projected. Ignored if `nclusters` is not `NULL` or if the
#'   reference model is of class `datafit` (in which case one cluster is used).
#'   If both (`nclusters` and `ndraws`) are `NULL`, the number of posterior
#'   draws from the reference model is used for `ndraws`. See also section
#'   "Details" below.
#' @param nclusters Only relevant if `refit_prj` is `TRUE`. Number of clusters
#'   of posterior draws to be projected. Ignored if the reference model is of
#'   class `datafit` (in which case one cluster is used). For the meaning of
#'   `NULL`, see argument `ndraws`. See also section "Details" below.
#' @param seed Pseudorandom number generation (PRNG) seed by which the same
#'   results can be obtained again if needed. Passed to argument `seed` of
#'   [set.seed()], but can also be `NA` to not call [set.seed()] at all. If not
#'   `NA`, then the PRNG state is reset (to the state before calling
#'   [project()]) upon exiting [project()]. Here, `seed` is used for clustering
#'   the reference model's posterior draws (if `!is.null(nclusters)`) and for
#'   drawing new group-level effects when predicting from a multilevel submodel
#'   and having global option `projpred.mlvl_pred_new` set to `TRUE`. (Such a
#'   prediction takes place when calculating output elements `dis` and `ce`.)
#' @param verbose A single integer value from the set \eqn{\{0, 1, 2\}}{{0, 1,
#'   2}} (if `!is.null(predictor_terms)`, \eqn{1} and \eqn{2} have the same
#'   effect), indicating how much information (if any) to print out during the
#'   computations. Higher values indicate that more information should be
#'   printed, `0` deactivates the verbose mode. Internally, argument `verbose`
#'   is coerced to integer via `as.integer()`, so technically, a single logical
#'   value or a single numeric value work as well.
#' @param refmodel Only for an `object` of class `vsel`. `NULL` or a
#'   reference model object (of class `refmodel`, see [get_refmodel()]) with
#'   the same observations as `object` ([project()] checks their number), for
#'   example the reference model of the same fit for another projection
#'   approach (`get_refmodel(fit, latent = TRUE)`). If not `NULL`, [project()]
#'   projects from this reference model instead of the reference model of
#'   `object`, onto the submodels of the predictor ranking of `object` (or
#'   onto `predictor_terms`), with the size from [suggest_size()] for `object`
#'   if `nterms` is `NULL`. The terms of these submodels must be terms of the
#'   formula of `refmodel`, and `refit_prj` must be `TRUE`. The submodel with
#'   all terms is projected (see section "Details").
#' @param ... Arguments passed to [get_refmodel()] (if [get_refmodel()] is
#'   actually used; see argument `object`) as well as to the divergence
#'   minimizer (if `refit_prj` is `TRUE`). A name close to an argument of
#'   [project()] (a misspelled argument) gives a warning.
#'
#' @details Arguments `ndraws` and `nclusters` are automatically truncated at
#'   the number of posterior draws in the reference model (which is `1` for
#'   `datafit`s). Using less draws or clusters in `ndraws` or `nclusters` than
#'   posterior draws in the reference model may result in slightly inaccurate
#'   projection performance. Increasing these arguments affects the computation
#'   time linearly.
#'
#'   If `refit_prj = FALSE` (which is only possible if `object` is of class
#'   `vsel`), [project()] retrieves the submodel fits from the full-data search
#'   that was run when creating `object`. Usually, the search relies on a rather
#'   coarse clustering or thinning of the reference model's posterior draws (by
#'   default, [varsel()] and [cv_varsel()] use `nclusters = 20`). Consequently,
#'   [project()] with `refit_prj = FALSE` then inherits this coarse clustering
#'   or thinning.
#'
#'   If `object` is of class `vsel` and its results for the submodel with all
#'   search terms are those of the reference model (see section "Submodel with
#'   all terms of the reference model" in [projpred-package]), [project()]
#'   returns `ndraws` thinned draws of the reference model for this submodel
#'   size, not a projection, and gives a warning. With `nclusters`, the number
#'   of these thinned draws is `nclusters`. `refit_prj` has no effect for this
#'   size. To project onto this submodel, use argument `predictor_terms`. With
#'   argument `refmodel`, [project()] projects onto this submodel too, because
#'   the results of `object` belong to its own reference model.
#'
#' @return If the projection is performed onto a single submodel (i.e.,
#'   `length(nterms) == 1 || !is.null(predictor_terms)`), an object of class
#'   `projection` which is a `list` containing the following elements:
#'   \describe{
#'     \item{`dis`}{Projected draws for the dispersion parameter (for the
#'     reference model draws of section "Details": the dispersion draws of the
#'     reference model).}
#'     \item{`lost_sd`}{For the latent projection, the SD of the lost signal
#'     for each projected draw (see argument `latent_lost` of
#'     [extend_family()]). Zeros for the reference model draws of section
#'     "Details", for `latent_lost = "none"`, and for other projections.}
#'     \item{`ce`}{The cross-entropy part of the Kullback-Leibler (KL)
#'     divergence from the reference model to the submodel. For some families,
#'     this is not the actual cross-entropy, but a reduced one where terms which
#'     would cancel out when calculating the KL divergence have been dropped. In
#'     case of the Gaussian family, that reduced cross-entropy is further
#'     modified, yielding merely a proxy.}
#'     \item{`wdraws_prj`}{Weights for the projected draws.}
#'     \item{`predictor_terms`}{A character vector of the submodel's predictor
#'     terms.}
#'     \item{`outdmin`}{A `list` containing the submodel fits (one fit per
#'     projected draw). This is the same as the return value of the
#'     `div_minimizer` function (see [init_refmodel()]), except if [project()]
#'     was used with an `object` of class `vsel` based on an L1 search as well
#'     as with `refit_prj = FALSE`, in which case this is the output from an
#'     internal *L1-penalized* divergence minimizer. For the reference model
#'     draws of section "Details", this is an object of class
#'     `projpred_ref_draws` with the indices of these draws.}
#'     \item{`cl_ref`}{A numeric vector of length equal to the number of
#'     posterior draws in the reference model, containing the cluster indices of
#'     these draws.}
#'     \item{`wdraws_ref`}{A numeric vector of length equal to the number of
#'     posterior draws in the reference model, giving the weights of these
#'     draws. These weights should be treated as not being normalized (i.e.,
#'     they don't necessarily sum to `1`).}
#'     \item{`const_wdraws_prj`}{A single logical value indicating whether the
#'     projected draws have constant weights (`TRUE`) or not (`FALSE`).}
#'     \item{`clust_used`}{A single logical value indicating whether the
#'     projected draws come from clustering (`TRUE`) or from thinning
#'     (`FALSE`) of the reference model draws.}
#'     \item{`nprjdraws`}{The number of projected draws (clusters or thinned
#'     draws).}
#'     \item{`refmodel`}{The reference model object.}
#'   }
#'   If the projection is performed onto more than one submodel, the output from
#'   above is returned for each submodel, giving a `list` with one element for
#'   each submodel.
#'
#'   The elements of an object of class `projection` are not meant to be
#'   accessed directly but instead via helper functions (see the main vignette
#'   and [projpred-package]; see also [as_draws_matrix.projection()], argument
#'   `return_draws_matrix` of [proj_linpred()], and argument
#'   `nresample_clusters` of [proj_predict()] for the intended use of the
#'   weights stored in element `wdraws_prj`).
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
#'
#' # Projection onto the best submodel with 2 predictor terms (with a small
#' # value for `nclusters`, but only for the sake of speed in this example;
#' # this is not recommended in general):
#' prj_from_vs <- project(vs, nterms = 2, nclusters = 10, seed = 9182)
#'
#' # Projection onto an arbitrary combination of predictor terms (with a small
#' # value for `nclusters`, but only for the sake of speed in this example;
#' # this is not recommended in general):
#' prj <- project(fit, predictor_terms = c("X1", "X3", "X5"), nclusters = 10,
#'                seed = 9182)
#'
#' @export
project <- function(
    object,
    nterms = NULL,
    predictor_terms = NULL,
    refit_prj = TRUE,
    ndraws = 400,
    nclusters = NULL,
    seed = NA,
    verbose = getOption("projpred.verbose", as.integer(interactive())),
    refmodel = NULL,
    ...
) {
  # A new record of the fallbacks of the monotonic projection (see
  # mo_smooth_fallback()):
  mo_fallback_message(start = TRUE)
  # Parse input -------------------------------------------------------------

  stop_defunct_args("project()",
                    c(solution_terms = "argument `predictor_terms`"), ...)
  prd_trms_given <- !is.null(predictor_terms)

  if (!is.null(predictor_terms) && !is.character(predictor_terms)) {
    rlang::stop_input_type(predictor_terms, "a character vector",
                           allow_null = TRUE)
  }
  if (anyNA(predictor_terms)) {
    rlang::abort("`predictor_terms` must not contain `NA`.")
  }
  rlang::check_bool(refit_prj)
  rlang::check_number_whole(ndraws, min = 1, allow_infinite = TRUE,
                            allow_null = TRUE)
  rlang::check_number_whole(nclusters, min = 1, allow_infinite = TRUE,
                            allow_null = TRUE)
  check_verbose(verbose)
  verbose <- as.integer(verbose)

  ## `object` ---------------------------------------------------------------

  if (inherits(object, "datafit")) {
    rlang::abort("project() does not support an `object` of class `datafit`.")
  }
  if (!inherits(object, "vsel") && is.null(predictor_terms)) {
    rlang::abort(paste0(
      "Please provide an `object` of class `vsel` or use argument ",
      "`predictor_terms`."
    ))
  }
  if (!inherits(object, "vsel") && !refit_prj) {
    rlang::abort(paste0(
      "Please provide an `object` of class `vsel` or use ",
      "`refit_prj = TRUE`."
    ))
  }

  other_refm <- !is.null(refmodel)
  if (other_refm) {
    check_other_refmodel(object, refmodel, refit_prj)
  } else {
    refmodel <- with_error_call(get_refmodel(object, ...),
                                from = c("get_refmodel", "init_refmodel"))
  }
  if (!other_refm && !inherits(object, c("vsel", "refmodel"))) {
    dots_prj <- dots_after_refmodel(list(...))
    if (length(dots_prj) < ...length()) {
      # Project from `refmodel`, without the arguments of init_refmodel():
      return(do.call("project", c(
        list(quote(refmodel), nterms = nterms,
             predictor_terms = predictor_terms, refit_prj = refit_prj,
             ndraws = ndraws, nclusters = nclusters, seed = seed,
             verbose = verbose),
        dots_prj
      )))
    }
  }
  warn_old_options()
  warn_unused_dots("project()", names(formals(project)), ..., strict = FALSE)

  ## `seed` -----------------------------------------------------------------

  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  # (after the RNG state is saved: `seed` can be an expression that uses the
  # PRNG)
  check_seed(seed)
  if (!is.na(seed)) {
    # Set seed, but ensure the old RNG state is restored on exit:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(seed)
  }
  # Activate the cache of the projection inputs (see proj_cache_store()). This
  # follows the `on.exit()` call above, which has no `add = TRUE`:
  proj_cache_enter()
  on.exit(proj_cache_exit(), add = TRUE)

  ## `refit_prj` ------------------------------------------------------------

  if (refit_prj && inherits(refmodel, "datafit")) {
    warning("Automatically setting `refit_prj` to `FALSE` since the reference ",
            "model is of class `datafit`.")
    refit_prj <- FALSE
  }

  if (!is.null(predictor_terms)) {
    # The table of possible predictor terms:
    if (!is.null(object$predictor_ranking)) {
      vars <- object$predictor_ranking
    } else {
      vars <- split_formula(refmodel$formula, data = refmodel$fetch_data(),
                            add_lower_terms = FALSE)
      vars <- setdiff(vars, "1")
    }
    # A term in another notation (spacing, order of the variables of an
    # interaction) gets the notation of the table:
    predictor_terms <- match_term_notation(predictor_terms, vars)
  }
  if (!refit_prj &&
      !is.null(predictor_terms) &&
      any(
        object$predictor_ranking[seq_along(predictor_terms)] != predictor_terms
      )) {
    warning("The given `predictor_terms` are not part of the predictor ",
            "ranking (from `object`), so `refit_prj` is automatically set to ",
            "`TRUE`.")
    refit_prj <- TRUE
  }

  ## `predictor_terms` and `nterms` -----------------------------------------

  if (!is.null(predictor_terms)) {
    # In this case, `predictor_terms` is given, so `nterms` is ignored.

    if (verbose == 1L) {
      verbose <- verbose + 1L
    }

    # Reduce `predictor_terms` to those predictor terms that can be found in the
    # table of possible predictor terms (`vars`, see above):
    if (!all(predictor_terms %in% vars)) {
      warning(
        "The following element(s) of `predictor_terms` could not be found in ",
        "the table of possible predictor terms: `c(\"",
        paste(setdiff(predictor_terms, vars), collapse = "\", \""), "\")`. ",
        "These elements are ignored. (The table of predictor terms is either ",
        "`object$predictor_ranking` or the vector of terms in the reference ",
        "model, depending on whether `object$predictor_ranking` is `NULL` or ",
        "not. Here, the table of predictor terms is: `c(\"",
        paste(vars, collapse = "\", \""), "\")`.)"
      )
    }
    predictor_terms <- intersect(predictor_terms, vars)

    nterms <- length(predictor_terms)
  } else {
    # In this case, `predictor_terms` is not given, so it is fetched from
    # `object$predictor_ranking` and `nterms` becomes relevant.

    predictor_terms <- object$predictor_ranking
    nterms <- vsel_nterms(object, nterms,
                          nterms_alt = "`nterms` or `predictor_terms`")
  }

  ## `nclusters` ------------------------------------------------------------

  if (inherits(refmodel, "datafit")) {
    nclusters <- 1
  }

  ## Submodel with all terms of the reference model -------------------------

  # For a `vsel` object whose results at the size of the submodel with all
  # search terms are those of the reference model (see full_size_ref_ok()),
  # project() gives the reference model draws at that size (see
  # proj_full_ref()):
  is_ref_size <- rep(FALSE, length(nterms))
  if (!prd_trms_given && !other_refm && inherits(object, "vsel")) {
    is_ref_size <- nterms %in% full_ref_size(object)
  }
  nterms_prj <- nterms[!is_ref_size]
  if (other_refm && length(nterms_prj) > 0) {
    check_other_refmodel_terms(
      utils::head(predictor_terms, max(nterms_prj)), refmodel
    )
  }

  ## Warnings ---------------------------------------------------------------

  if (length(nterms_prj) > 0) {
    nterms_max <- max(nterms_prj)
    # Message about the linear terms that proj_to_submodl() drops (a linear
    # term next to a smooth term or a mo() term of the same variable).
    fml_max <- make_formula(predictor_terms[seq_len(nterms_max)])
    dups_smooth <- smooth_covered_terms(fml_max)
    if (length(dups_smooth) > 0 &&
        getOption("projpred.mssg_smooth_linear", TRUE)) {
      tt_max <- extract_terms_response(fml_max)
      smooths <- tt_max$additive_terms
      smooths <- smooths[vapply(smooths, function(smooth) {
        any(smooth_args(smooth) %in% dups_smooth)
      }, logical(1))]
      mos <- tt_max$individual_terms
      mos <- mos[vapply(mos, function(trm) {
        any(mo_term_vars(trm) %in% dups_smooth)
      }, logical(1))]
      kinds <- c(if (length(smooths) > 0) "smooth",
                 if (length(mos) > 0) "mo()")
      message("The projection drops the linear term(s) `",
              paste(dups_smooth, collapse = "`, `"), "` from a submodel that ",
              "also has the ", paste(kinds, collapse = " or "), " term(s) `",
              paste(c(smooths, mos), collapse = "`, `"), "`. The coefficient ",
              "of such a linear term is not identifiable.")
    }
    prd_trms_max <- predictor_terms[seq_len(nterms_max)]
    if (getOption("projpred.warn_instable_projections", TRUE) &&
        (refmodel$family$family == "gaussian" ||
         refmodel$family$for_latent) &&
        formula_contains_group_terms(make_formula(prd_trms_max)) &&
        mlvl_uses_lmer(prd_trms_max, refmodel) &&
        is_full_projection(prd_trms_max,
                           object = if (other_refm) NULL else object,
                           refmodel = refmodel)) {
      warning(warn_instable_full_text())
    }
  }

  # Projection --------------------------------------------------------------

  submodls <- vector("list", length(nterms))
  if (length(nterms_prj) > 0) {
    if (refit_prj) {
      # Unsupported cases of monotonic projections of mo() terms:
      check_mo_monotone(refmodel,
                        terms_ = utils::head(predictor_terms, nterms_max),
                        nterms = nterms_prj)
    }
    submodls[!is_ref_size] <- with_error_call(perf_eval(
      search_path = list(predictor_ranking = predictor_terms,
                         p_sel = object$search_path$p_sel,
                         outdmins = object$search_path$outdmins),
      nterms = nterms_prj, refmodel = refmodel, refit_prj = refit_prj,
      ndraws = ndraws, nclusters = nclusters, return_submodls = TRUE,
      verbose = verbose + (1L * as.logical(verbose)), ...
    ))
    # The additive submodels with unconstrained projections of mo() terms (see
    # mo_smooth_fallback()):
    mo_fallback_message()
  }
  if (any(is_ref_size)) {
    # Clusters of draws are not draws of the reference model, so `nclusters`
    # gives the number of thinned draws:
    sub_ref <- proj_full_ref(
      refmodel, predictor_terms = predictor_terms,
      ndraws = nclusters %||% ndraws,
      throw_mssg_ndraws = is.null(nclusters) &&
        getOption("projpred.mssg_ndraws", TRUE)
    )
    warning(
      "For size ", full_ref_size(object), ", the submodel has all terms of ",
      "the reference model, so project() returns ", sub_ref$nprjdraws,
      " draws of the reference model, not a projection (see section ",
      "\"Submodel with all terms of the reference model\" in `?projpred`).",
      if (!is.null(nclusters)) {
        paste0(" These are thinned draws: argument `nclusters` gives their ",
               "number.")
      }
    )
    submodls[is_ref_size] <- list(sub_ref)
  }

  # Output ------------------------------------------------------------------

  projs <- lapply(submodls, function(submodl) {
    proj_k <- submodl
    proj_k$refmodel <- refmodel
    class(proj_k) <- "projection"
    return(proj_k)
  })
  # If there is only a single submodel size, just return the `projection` object
  # instead of returning it in a list of length 1:
  return(unlist_proj(projs))
}

# The submodel size(s) for the `vsel` object `object` (for project() and
# formula.vsel()). If `nterms` is `NULL`, this is the size from suggest_size(),
# at most the length of the predictor ranking; `nterms_alt` names the arguments
# that the user can give instead. Otherwise, this is `nterms` after the checks.
# With `single = TRUE`, `nterms` must be a single size.
vsel_nterms <- function(object, nterms, single = FALSE,
                        nterms_alt = "`nterms`", call = rlang::caller_env()) {
  n_rk <- length(object[["predictor_ranking"]])
  if (is.null(nterms)) {
    sgg_size <- try(suggest_size(object, warnings = FALSE), silent = TRUE)
    if (inherits(sgg_size, "try-error") || is.null(sgg_size) ||
        is.na(sgg_size)) {
      rlang::abort(paste0(
        "Could not suggest a submodel size automatically; please specify ",
        nterms_alt, "."
      ), call = call)
    }
    return(min(sgg_size, n_rk))
  }
  if (!is.numeric(nterms) || length(nterms) == 0 ||
      (single && length(nterms) != 1) || !all(is.finite(nterms)) ||
      any(nterms < 0) || !all(is_wholenumber(nterms))) {
    if (single) {
      rlang::abort(
        "Argument `nterms` must be a single non-negative whole number.",
        call = call
      )
    }
    rlang::abort(
      "Argument `nterms` must contain non-negative whole numbers.",
      call = call
    )
  }
  # is_wholenumber() has a tolerance, so `nterms` can be near a whole number:
  if (is.double(nterms)) {
    nterms <- round(nterms)
  }
  if (max(nterms) > n_rk) {
    rlang::abort(paste0(
      "Argument `nterms` (", max(nterms), ") is larger than the number of ",
      "terms in the predictor ranking (", n_rk, ")."
    ), call = call)
  }
  return(nterms)
}

# The checks of argument `refmodel` of project() (with `object` and `refit_prj`
# as there).
check_other_refmodel <- function(object, refmodel, refit_prj,
                                 call = rlang::caller_env()) {
  if (!inherits(object, "vsel")) {
    rlang::abort("Argument `refmodel` needs an `object` of class `vsel`.",
                 call = call)
  }
  if (inherits(refmodel, "datafit")) {
    rlang::abort("`refmodel` must not be of class `datafit`.", call = call)
  }
  if (!inherits(refmodel, "refmodel")) {
    rlang::stop_input_type(refmodel, "a reference model object",
                           allow_null = TRUE, call = call)
  }
  if (!isTRUE(refit_prj)) {
    rlang::abort(paste0(
      "Argument `refmodel` needs `refit_prj = TRUE` (the submodel fits of the ",
      "search belong to the reference model of `object`)."
    ), call = call)
  }
  if (!isTRUE(refmodel$nobs == object$refmodel$nobs)) {
    rlang::abort(paste0(
      "Argument `refmodel` must have the same number of observations as the ",
      "reference model of `object` (", object$refmodel$nobs, ", not ",
      refmodel$nobs, ")."
    ), call = call)
  }
  return(invisible(NULL))
}

# Stops if the predictor terms `prd_trms` of a submodel are not terms of the
# formula of the reference model `refmodel` (argument `refmodel` of project()).
check_other_refmodel_terms <- function(prd_trms, refmodel,
                                       call = rlang::caller_env()) {
  trms_refm <- split_formula(refmodel$formula, data = refmodel$fetch_data())
  missing_trms <- setdiff(term_parts(prd_trms), term_parts(trms_refm))
  if (length(missing_trms) > 0) {
    rlang::abort(paste0(
      "The submodel has terms that are not in the formula of argument ",
      "`refmodel`: `", paste(missing_trms, collapse = "`, `"), "`."
    ), call = call)
  }
  return(invisible(NULL))
}

# The parts of the terms of the submodel with the predictor terms `trms` (as in
# flat_term_labels(), see norm_term_labels()): a term without a bar stays as it
# is; a group term `lhs | g` or `lhs || g` (also `g1/g2` and `g1:g2`) gives one
# part `t | g` for each term `t` of `lhs`, and `1 | g` for its group-level
# intercept. So the merged group terms of one grouping factor in a submodel
# and in a reference model can be compared term by term. The type of the bar
# (correlated or not) does not count. norm_term_labels() normalizes each term
# and each grouping factor separately, because it splits a label at each `:`.
term_parts <- function(trms) {
  fml <- flatten_formula(make_formula(unique(split_plus(trms))),
                         duplicates = FALSE)
  return(unique(unlist(lapply(labels(terms(fml)), function(lab) {
    e <- str2lang(lab)
    if (!is.call(e) || !deparse_combine(e[[1]]) %in% c("|", "||")) {
      return(norm_term_labels(lab))
    }
    bars <- reformulas::findbars(stats::as.formula(call("~", call("(", e))))
    lapply(bars, function(bar) {
      tt <- terms(stats::as.formula(call("~", bar[[2]])))
      lhs <- c(if (attr(tt, "intercept") == 1) "1",
               norm_term_labels(attr(tt, "term.labels")))
      if (length(lhs) == 0) {
        return(character(0))
      }
      return(paste(lhs, "|", norm_term_labels(deparse_combine(bar[[3]]))))
    })
  }))))
}

# Whether the submodel with the predictor terms `prd_trms` has all of the search
# terms of `object` (if `object` is a `vsel` object) or all of the terms of the
# reference model (as in the table of possible predictor terms in project()).
# A linear term next to a smooth term of the same variable does not count,
# because the projection drops such a linear term.
is_full_projection <- function(prd_trms, object, refmodel) {
  if (inherits(object, "vsel")) {
    search_terms_all <- object$args_search$search_terms %||%
      split_formula(refmodel$formula, data = refmodel$fetch_data())
  } else {
    search_terms_all <- split_formula(refmodel$formula,
                                      data = refmodel$fetch_data(),
                                      add_lower_terms = FALSE)
  }
  dmms <- refmodel$dbl_bar_dummies
  return(all(flat_term_labels(search_terms_all, dummies = dmms) %in%
               flat_term_labels(prd_trms, dummies = dmms)))
}

# The term labels (see norm_term_labels()) of the submodel with the predictor
# terms `trms`. A linear term next to a smooth term of the same variable does
# not count, because the projection drops such a linear term. `dummies` as in
# flatten_formula() (needed where the labels must describe the fitted columns).
flat_term_labels <- function(trms, dummies = NULL) {
  fml <- flatten_formula(make_formula(unique(split_plus(trms))),
                         duplicates = FALSE, dummies = dummies)
  return(norm_term_labels(labels(terms(fml))))
}

# The output of project() for the submodel with all terms of the reference
# model (with the predictor terms `predictor_terms`) if its results are those of
# the reference model (see full_size_ref_ok()): `ndraws` thinned draws of the
# reference model, with the elements of an init_submodl() output. Element
# `outdmin` has class `projpred_ref_draws` and holds the indices `draws` of the
# reference model draws, from which proj_mu() predicts.
# Element `dis` holds the dispersion draws of the reference model, and `ce` is
# the cross-entropy of these draws with themselves (see ce_ref_self()).
proj_full_ref <- function(refmodel, predictor_terms, ndraws,
                          throw_mssg_ndraws = getOption("projpred.mssg_ndraws",
                                                        TRUE)) {
  p_ref <- get_refdist(refmodel, ndraws = ndraws, nclusters = NULL,
                       throw_mssg_ndraws = throw_mssg_ndraws)
  used <- which(!is.na(p_ref$cl))
  draws <- integer(p_ref$nprjdraws)
  draws[p_ref$cl[used]] <- used
  outdmin <- structure(list(draws = draws), class = "projpred_ref_draws")
  return(structure(
    nlist(dis = p_ref$dis, lost_sd = rep(0, p_ref$nprjdraws),
          ce = ce_ref_self(p_ref, refmodel),
          wdraws_prj = p_ref$wdraws_prj,
          const_wdraws_prj = p_ref$const_wdraws_prj, predictor_terms,
          outdmin, cl_ref = p_ref$cl, wdraws_ref = p_ref$wdraws_orig,
          clust_used = p_ref$clust_used, nprjdraws = p_ref$nprjdraws),
    class = "submodl"
  ))
}

# Whether the `projection` object `proj` holds reference model draws (see
# proj_full_ref()).
is_ref_draws <- function(proj) {
  return(inherits(proj$outdmin, "projpred_ref_draws"))
}

# Stops in the function(s) `fun_txt` for a `projection` object `proj` with
# reference model draws (see proj_full_ref()), which have no projected
# parameters.
stop_ref_draws <- function(proj, fun_txt, call = rlang::caller_env()) {
  if (is_ref_draws(proj)) {
    rlang::abort(paste0(
      fun_txt, " cannot be used for this `projection` object: it holds ",
      "draws of the reference model, not projected draws, because the ",
      "submodel has all terms of the reference model. Use the parameter ",
      "draws of the reference model fit instead."
    ), call = call)
  }
  return(invisible(NULL))
}

# The predictions of the `projection` object `proj` for `newdata` (`NULL` for
# the training data) with the offsets `offset`, as `proj$refmodel$mu_fun()`
# gives them for submodel fits. For reference model draws (see
# proj_full_ref()), these are the predictions of the reference model fit for
# these draws. (mu_fun() itself cannot make them: its copy for the parallel CV
# folds has no fit, see refmodel_for_folds().)
proj_mu <- function(proj, newdata = NULL, offset, transform = TRUE) {
  refm <- proj$refmodel
  if (!is_ref_draws(proj)) {
    return(refm$mu_fun(proj$outdmin, newdata = newdata, offset = offset,
                       transform = transform))
  }
  sgn <- if (refm$family$family %in% fams_neg_linpred()) -1 else 1
  if (is.null(newdata)) {
    # The predictions include the offsets of the training data; replace them
    # by `offset`:
    pred <- refm$ref_predfun(refm$fit, excl_offs = FALSE)
    pred <- pred[, proj$outdmin$draws, drop = FALSE] +
      sgn * (offset - refm$offset)
  } else {
    newdata <- as.data.frame(newdata)
    if ("projpred_internal_offs_stanreg" %in%
        names(refm$fetch_data(obs = 1L))) {
      # The offset column of an rstanarm fit (see get_refmodel.stanreg()):
      newdata$projpred_internal_offs_stanreg <- offset
    }
    # The predictions include the offsets of `newdata`; replace them by
    # `offset`. (With `wrhs`, extract_model_data() needs no observation
    # weights in `newdata`.)
    pred <- refm$ref_predfun(refm$fit, newdata = newdata, excl_offs = FALSE)
    offs_new <- refm$extract_model_data(
      refm$fit, newdata = newdata, wrhs = rep(1, nrow(newdata)),
      extract_y = FALSE
    )$offset
    pred <- pred[, proj$outdmin$draws, drop = FALSE] +
      sgn * (offset - offs_new)
  }
  if (transform) {
    pred <- refm$family$linkinv(pred)
  }
  return(pred)
}

#' Print information about [project()] output
#'
#' This is the [print()] method for objects of class `projection`. This method
#' mainly exists to avoid cluttering the console when printing such objects
#' accidentally.
#'
#' @param x An object of class `projection` (returned by [project()], possibly
#'   as elements of a `list`).
#' @param ... Currently ignored.
#'
#' @return The input object `x` (invisible).
#'
#' @export
print.projection <- function(x, ...) {
  cat_cls(x)
  # Print information about `x` (only information that is unique to `x`; for the
  # rest, print.refmodel() can be used).
  if (x$clust_used) {
    clust_pretty <- " (from clustered projection)"
  } else {
    clust_pretty <- ""
  }
  if (is_ref_draws(x)) {
    cat("Number of reference model draws (the submodel has all terms of the ",
        "reference model): ", x$nprjdraws, "\n", sep = "")
  } else {
    cat("Number of projected draws: ", x$nprjdraws, clust_pretty, "\n",
        sep = "")
  }
  cat("Predictor terms: ",
      paste(paste0("\"", predictor_terms(x), "\""), collapse = ", "),
      "\n", sep = "")
  cat("\n")
  cat("More information can be printed via `print(get_refmodel(<x>))`, where ",
      "`<x>` denotes the object that is currently printed.", "\n", sep = "")
  return(invisible(x))
}
