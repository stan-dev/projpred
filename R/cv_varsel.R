# General functions for CV ------------------------------------------------

#' Run search and performance evaluation with cross-validation
#'
#' Run the *search* part and the *evaluation* part for a projection predictive
#' variable selection. The search part determines the predictor ranking (also
#' known as solution path), i.e., the best submodel for each submodel size
#' (number of predictor terms). The evaluation part determines the predictive
#' performance of the submodels along the predictor ranking. In contrast to
#' [varsel()], [cv_varsel()] performs a cross-validation (CV) by running the
#' search part with the training data of each CV fold separately (an exception
#' is explained in section "Note" below) and by running the evaluation part on
#' the corresponding test set of each CV fold. A special method is
#' [cv_varsel.vsel()] because it re-uses the search results from an earlier
#' [cv_varsel()] (or [varsel()]) run (see section "Speed" of the main vignette).
#'
#' @inheritParams varsel
#' @param cv_method The CV method, either `"LOO"` or `"kfold"`. In the `"LOO"`
#'   case, a Pareto-smoothed importance sampling leave-one-out CV (PSIS-LOO CV)
#'   is performed, which avoids refitting the reference model `nloo` times (in
#'   contrast to a standard LOO-CV). In the `"kfold"` case, a \eqn{K}-fold CV is
#'   performed. See also section "Note" below.
#' @param nloo Only relevant if `cv_method = "LOO"` and `validate_search =
#'   TRUE`. If `nloo > 0` is smaller than the number of all observations, full
#'   LOO-CV (i.e., PSIS-LOO CV with `validate_search = TRUE` and with `nloo = n`
#'   where `n` denotes the number of all observations) is approximated by
#'   subsampled LOO-CV, i.e., by combining the fast (i.e., `validate_search =
#'   FALSE`) LOO result for the selected models and `nloo` leave-one-out
#'   searches using the difference estimator with simple random sampling (SRS)
#'   without replacement (WOR) (Magnusson et al., 2020). Smaller `nloo` values
#'   lead to faster computation, but higher uncertainty in the evaluation part.
#'   If `NULL`, all observations are used (as by default). Note that performance
#'   statistic `"auc"` (see argument `stats` of [summary.vsel()] and
#'   [plot.vsel()]) is not supported in case of subsampled LOO-CV. Furthermore,
#'   option `"best"` for argument `baseline` of [summary.vsel()] and
#'   [plot.vsel()] is not supported in case of subsampled LOO-CV.
#' @param K Only relevant if `cv_method = "kfold"` and if `cvfits` is `NULL`
#'   (which is the case for reference model objects created by
#'   [get_refmodel.stanreg()] or [brms::get_refmodel.brmsfit()]). Number of
#'   folds in \eqn{K}-fold CV.
#' @param cvfits Only relevant if `cv_method = "kfold"`. The same as argument
#'   `cvfits` of [init_refmodel()], but repeated here so that output from
#'   [run_cvfun()] can be inserted here straightforwardly.
#' @param validate_search A single logical value indicating whether to
#'   cross-validate also the search part, i.e., whether to run the search
#'   separately for each CV fold (`TRUE`) or not (`FALSE`). With `FALSE`,
#'   the computation is faster, but the predictive performance estimates
#'   of the selected submodels are optimistically biased. However, these fast
#'   biased estimates can be useful to obtain initial information on the
#'   usefulness of projection predictive variable selection.
#' @param fulldata_path A single logical value. Only for `cv_method = "LOO"`
#'   and `validate_search = TRUE`. If `TRUE`, each LOO fold also evaluates the
#'   submodels along the full-data predictor ranking, in the same way as the
#'   submodels along its own predictor ranking (see section "Note"). This
#'   takes more time.
#' @param loo_perturb_alpha A single positive number. It sets the concentration
#'   \eqn{\alpha} of the weight perturbation in the fold-wise searches of LOO CV
#'   (see section "Note"). With a smaller value, the weights have a larger
#'   variation. `Inf` turns the weight perturbation off. The weights apply only
#'   with `cv_method = "LOO"`, `validate_search = TRUE` and `refit_prj = TRUE`,
#'   and not to fold-wise predictor rankings that [cv_varsel.vsel()] re-uses.
#'   For [cv_varsel.vsel()], `NULL` (the default) uses the value stored in
#'   `object` if this value is finite or if [cv_varsel.vsel()] re-uses the
#'   fold-wise predictor rankings, and 10 otherwise.
#' @param seed Pseudorandom number generation (PRNG) seed by which the same
#'   results can be obtained again if needed. Passed to argument `seed` of
#'   [set.seed()], but can also be `NA` to not call [set.seed()] at all. If not
#'   `NA`, then the PRNG state is reset (to the state before calling
#'   [cv_varsel()]) upon exiting [cv_varsel()]. Here, `seed` is used for
#'   clustering the reference model's posterior draws (if `!is.null(nclusters)`
#'   or `!is.null(nclusters_pred)`), for subsampling PSIS-LOO CV folds (if
#'   `nloo` is smaller than the number of observations), for sampling the folds
#'   in \eqn{K}-fold CV, for the weights of the weight perturbation (see section
#'   "Note"), and for drawing new group-level effects when predicting from a
#'   multilevel submodel.
#' @param parallel A single logical value indicating whether to run costly parts
#'   of the CV in parallel (`TRUE`) or not (`FALSE`). See also section "Note"
#'   below as well as section "Parallelization" in [projpred-package].
#' @param ... For [cv_varsel.default()]: Arguments passed to [get_refmodel()] as
#'   well as to [cv_varsel.refmodel()]. For [cv_varsel.vsel()]: Arguments passed
#'   to [cv_varsel.refmodel()]. For [cv_varsel.refmodel()]: Arguments passed to
#'   the divergence minimizer (see argument `div_minimizer` of [init_refmodel()]
#'   as well as section "Draw-wise divergence minimizers" of [projpred-package])
#'   when refitting the submodels for the performance evaluation (if `refit_prj`
#'   is `TRUE`). A name close to an argument of [cv_varsel()] (a misspelled
#'   argument) gives a warning.
#'
#' @inherit varsel details return
#'
#' @note If `validate_search` is `FALSE`, the search is not included in the CV
#'   so that only a single full-data search is run. If the number of
#'   observations is large, the fast PSIS-LOO CV along the full-data search path
#'   is likely to be accurate. If the number of observations is small or
#'   moderate, the fast PSIS-LOO CV along the full-data search path is likely to
#'   have optimistic bias in the middle of the search path. This result can be
#'   used to guide further actions and the optimistic bias can be greatly
#'   reduced by using `validate_search = TRUE`.
#'
#'   With `cv_method = "LOO"` and `validate_search = TRUE`, the search runs
#'   again in each LOO fold. With `refit_prj = TRUE` (the default), the search
#'   of each LOO fold uses weight perturbation with Bayesian bootstrap
#'   observation weights. This makes the LOO estimates jump less between
#'   neighboring submodel sizes, which reduces their variance. Furthermore, the
#'   standard errors then include more of the variation that comes from the
#'   selection. For fold \eqn{i}, the weights are \eqn{n} times a
#'   Dirichlet(\eqn{\alpha}, ..., \eqn{\alpha}) draw, with the weight of
#'   observation \eqn{i} set to 0. A first-order approximation shifts the draws
#'   of the reference model toward the posterior under these weights. The search
#'   paths then vary more between the folds, which makes the performance
#'   estimates of the submodel sizes more stable. The actual performance
#'   evaluation of each fold does not use the weights. It projects onto the
#'   submodels of the fold-wise search path, so the weights change only which
#'   submodels it evaluates. With `refit_prj = FALSE`, the performance
#'   evaluation re-uses the submodel fits of the search, so the search does not
#'   use the weights either. Argument `loo_perturb_alpha` sets \eqn{\alpha}
#'   (default 10). The `vsel` object stores the value that the fold-wise
#'   searches used (`Inf` if they did not use weights). [cv_varsel.vsel()]
#'   re-uses the fold-wise predictor rankings only for the same value.
#'
#'   With `cv_method = "LOO"` and `validate_search = TRUE`, [cv_varsel()] also
#'   stores the fast PSIS-LOO CV along the full-data search path (as with
#'   `validate_search = FALSE`). `plot(<vsel>, show_fulldata_path = TRUE)`
#'   shows these results with the results of the validated search (see
#'   [plot.vsel()]). With `fulldata_path = TRUE`, each LOO fold also evaluates
#'   the submodels along the full-data predictor ranking, in the same way as
#'   the submodels along its own predictor ranking, and the plot shows these
#'   results instead. For a submodel size where the first terms of both
#'   rankings are the same set, the fold re-uses its own results. So the extra
#'   cost is mainly the projections of the other submodel sizes. With `method =
#'   "L1"` and `refit_prj = FALSE`, the submodels of the search are not
#'   projections, so `fulldata_path = TRUE` has no effect (with a warning), and
#'   the plot shows the fast PSIS-LOO results.
#'
#'   PSIS uses the Pareto-\eqn{\hat{k}} diagnostic to assess the reliability of
#'   PSIS-LOO CV. Global option `projpred.warn_psis` (default `TRUE`) controls
#'   whether the Pareto-\eqn{\hat{k}} diagnostics may result in warnings. See
#'   [loo::loo-glossary] for how to interpret the Pareto-\eqn{\hat{k}} values
#'   and the warning thresholds. For PSIS-LOO CV, the `vsel` object keeps the
#'   diagnostics, also when they give no warning:
#'   * Element `loo_ref` holds the PSIS-LOO CV results of the reference model
#'   (for the latent projection, on the original response scale), as
#'   [loo::loo()] returns them (class `psis_loo`). The functions of \pkg{loo}
#'   apply to it, for example `loo::pareto_k_table(<vsel>$loo_ref)`.
#'   * Element `psis_eval_diagnostics` holds the diagnostics (element
#'   `diagnostics` of a `psis` object) of the reference model's PSIS-LOO
#'   weights for the projected draws (or clusters) of the performance
#'   evaluation. It exists for `validate_search = FALSE` and for subsampled
#'   PSIS-LOO CV, where these weights enter the estimates. The importance
#'   ratios do not depend on the submodel, so all submodel sizes share these
#'   diagnostics. Attribute `is_method` gives the importance sampling method;
#'   for `"sis"` (see below), the Pareto-\eqn{\hat{k}} values are `NA`.
#'
#'   [print.vselsummary()] gives a line for each of these two sets of
#'   Pareto-\eqn{\hat{k}} values that has values above the threshold.
#'   \pkg{projpred} does not support the usually recommended moment-matching (see [loo::loo_moment_match()] and
#'   [brms::loo_moment_match()]), mixture importance sampling
#'   (`vignette("loo2-mixis", package="loo")`), or `reloo`-ing
#'   ([brms::reloo()]). If the reference model PSIS-LOO CV Pareto-\eqn{\hat{k}}
#'   values are good, but there are high Pareto-\eqn{\hat{k}} values for the
#'   projected models, you can try increasing the number of draws used for the
#'   PSIS-LOO CV (`nclusters`, or `ndraws` with `nclusters = NULL`, in case of
#'   `refit_prj = FALSE`; `ndraws_pred` in case of `refit_prj = TRUE`). If
#'   increasing the number of draws does not help and if the reference model
#'   PSIS-LOO CV Pareto-\eqn{\hat{k}} values are high,
#'   and the reference model PSIS-LOO CV results change substantially when using
#'   moment-matching, mixture importance sampling, or `reloo`-ing, we recommend
#'   to use \eqn{K}-fold CV within `projpred`.
#'
#'   For PSIS-LOO CV, \pkg{projpred} calls [loo::loo()] and [loo::psis()] (or,
#'   exceptionally, [loo::sis()], see below) with `r_eff = NA`. This is only a problem if there
#'   was extreme autocorrelation between the MCMC iterations when the reference
#'   model was built. In those cases however, the reference model should not
#'   have been used anyway, so we don't expect \pkg{projpred}'s `r_eff = NA` to
#'   be a problem.
#'
#'   PSIS cannot be used if the number of draws or clusters is too small. In
#'   such cases, \pkg{projpred} resorts to standard importance sampling (SIS)
#'   and shows a message about this. Throughout the documentation, the term
#'   "PSIS" is used even though in fact, \pkg{projpred} resorts to SIS in these
#'   special cases. If SIS is used, check that the reference model PSIS-LOO CV
#'   Pareto-\eqn{\hat{k}} values are good.
#'
#'   With `parallel = TRUE`, costly parts of \pkg{projpred}'s CV can be run in
#'   parallel. Costly parts are the fold-wise searches and performance
#'   evaluations in case of `validate_search = TRUE`. For PSIS-LOO CV with the
#'   latent projection and a lost signal (see argument `latent_lost` of
#'   [extend_family()]), the response-scale performance evaluation along the
#'   full-data predictor ranking also runs on the workers (in blocks of
#'   observations; without workers, it runs sequentially without a warning).
#'   (Note that in case of
#'   \eqn{K}-fold CV, the \eqn{K} reference model refits are not affected by
#'   argument `parallel`; only \pkg{projpred}'s CV is affected.) The
#'   parallelization uses the workers of the current plan of the
#'   \pkg{future} package (set up with, e.g.,
#'   `future::plan(future.mirai::mirai_multisession, workers = 4)` or
#'   `future::plan(future::multisession, workers = 4)`), see section
#'   "Parallelization" in [projpred-package]. Without such workers, the CV
#'   runs sequentially, with a warning. Each CV fold has its own random
#'   number stream (also with `parallel = FALSE`), so for a given seed, the
#'   results depend neither on argument `parallel` nor on the number of
#'   workers. For GLMs, this CV parallelization should work reliably, but for
#'   other models (such as GLMMs), it may lead to excessive memory usage
#'   which in turn may crash the R session (on Unix systems, setting an
#'   appropriate memory limit via `unix::rlimit_as()` may avoid crashing the
#'   whole machine). However, the problem of excessive memory usage is less
#'   pronounced for the CV parallelization than for the projection
#'   parallelization described in [projpred-package]. In that regard, the CV
#'   parallelization is recommended over the projection parallelization.
#'
#' @references
#'
#' Magnusson, Måns, Michael Riis Andersen, Johan Jonasson, Aki Vehtari. 2020.
#' "Leave-One-Out Cross-Validation for Bayesian Model Comparison in Large Data."
#' In *Proceedings of the 23rd International Conference on Artificial
#' Intelligence and Statistics*, edited by Silvia Chiappa and Roberto Calandra,
#' 108:341--351. Proceedings of Machine Learning Research. PMLR.
#' <https://proceedings.mlr.press/v108/magnusson20a.html>.
#'
#' McLatchie, Yann, Sölvi Rögnvaldsson, Frank Weber, and Aki Vehtari. 2025.
#' "Advances in Projection Predictive Inference." *Statistical Science*, 40
#' (1):128--147. \doi{10.1214/24-STS949}.
#'
#' Piironen, Juho, Markus Paasiniemi, and Aki Vehtari. 2020. "Projective
#' Inference in High-Dimensional Problems: Prediction and Feature Selection."
#' *Electronic Journal of Statistics*, 14 (1):2155--2197.
#' \doi{10.1214/20-EJS1711}.
#'
#' Vehtari, Aki, Andrew Gelman, and Jonah Gabry. 2017. "Practical Bayesian Model
#' Evaluation Using Leave-One-Out Cross-Validation and WAIC." *Statistics and
#' Computing*, 27 (5):1413--32. \doi{10.1007/s11222-016-9696-4}.
#'
#' Vehtari, Aki, Daniel Simpson, Andrew Gelman, Yuling Yao, and Jonah Gabry.
#' 2024. "Pareto Smoothed Importance Sampling." *Journal of Machine Learning
#' Research*, 25 (72):1--58. <https://jmlr.org/papers/v25/19-556.html>.
#'
#' @seealso [varsel()]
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
#' # Now see, for example, `?print.vsel`, `?plot.vsel`, `?suggest_size.vsel`,
#' # and `?ranking` for possible post-processing functions.
#'
#' @export
cv_varsel <- function(object, ...) {
  UseMethod("cv_varsel")
}

#' @rdname cv_varsel
#' @export
cv_varsel.default <- function(object, ...) {
  refmodel <- with_error_call(get_refmodel(object, ...),
                              from = c("get_refmodel", "init_refmodel"))
  return(do.call("cv_varsel", c(list(quote(refmodel)),
                                dots_after_refmodel(list(...)))))
}

#' @rdname cv_varsel
#' @export
cv_varsel.vsel <- function(
    object,
    cv_method = object$cv_method %||% "LOO",
    nloo = object$nloo,
    K = object$K %||% if (!inherits(object, "datafit")) 5 else 10,
    cvfits = object$cvfits,
    validate_search = object$validate_search %||% TRUE,
    loo_perturb_alpha = NULL,
    ...
) {
  rlang::check_bool(validate_search)
  ## the following arguments should not change
  arg_nms_internal <- c("method", "ndraws", "nclusters", "nterms_max",
                        "search_control", "penalty", "search_terms",
                        "search_screen")
  dots <- list(...)
  arg_nms_internal_used <- intersect(arg_nms_internal, names(dots))
  for (arg in arg_nms_internal_used) {
    if (!identical(object[["args_search"]][[arg]], dots[[arg]])) {
      message("Argument `", arg, "` ignored. Using the argument value stored ",
              "in the `vsel` object.")
    }
    ## remove duplicate arguments
    dots[[arg]] <- NULL
  }

  refmodel <- get_refmodel(object)
  rk_foldwise <- ranking(object)[["foldwise"]]
  # `loo_perturb_alpha` of the fold-wise searches in `object`. `NULL` (for
  # example after varsel()) means that the searches used no weights:
  alpha_prev <- object$loo_perturb_alpha %||% Inf
  if (validate_search && !is.null(rk_foldwise)) {
    if (!identical(cv_method, object[["cv_method"]]) ||
        (identical(cv_method, object[["cv_method"]]) &&
         identical(cv_method, "kfold") &&
         (is.null(cvfits) || !identical(cvfits, object[["cvfits"]]))) ||
        (identical(cv_method, object[["cv_method"]]) &&
         (identical(cv_method, "LOO") || identical(cv_method, "loo")) &&
         (!identical(nloo, refmodel[["nobs"]]) ||
          (!is.null(loo_perturb_alpha) &&
           !isTRUE(loo_perturb_alpha == alpha_prev))))) {
      # In these cases, previous fold-wise predictor rankings cannot be re-used
      # for the `validate_search = TRUE` run requested here:
      message("In this case, the previous fold-wise search results cannot be ",
              "re-used, so the fold-wise searches are run again.")
      rk_foldwise <- NULL
    }
    if (identical(cv_method, object[["cv_method"]]) &&
        identical(cv_method, "kfold") &&
        identical(cvfits, object[["cvfits"]]) &&
        inherits(refmodel[["fit"]], "brmsfit") &&
        getOption("projpred.mlvl_proj_ref_new", FALSE) &&
        formula_contains_group_terms(refmodel[["formula"]])) {
      # In this case, the call(s) to ref_predfun() that is/are performed when
      # initializing the fold-wise reference model objects via init_refmodel()
      # (within cvrefbuilder()) involve(s) using the PRNG, so in order to be
      # able to re-use previous fold-wise predictor rankings, argument
      # `brms_seed` of brms:::get_refmodel.brmsfit() needs to be set:
      warning("Please make sure that you have set argument `brms_seed` of ",
              "brms:::get_refmodel.brmsfit() to some non-`NULL` value.")
    }
  }
  if (is.null(loo_perturb_alpha)) {
    # Re-used fold-wise rankings keep their value. New fold-wise searches use
    # the finite value of `object`, or else the default 10:
    loo_perturb_alpha <- if (!is.null(rk_foldwise) || is.finite(alpha_prev)) {
      alpha_prev
    } else {
      10
    }
  }

  return(do_call("cv_varsel", c(
    list(
      object = refmodel,
      method = object[["args_search"]][["method"]],
      ndraws = object[["args_search"]][["ndraws"]],
      nclusters = object[["args_search"]][["nclusters"]],
      nterms_max = object[["args_search"]][["nterms_max"]],
      search_control = object[["args_search"]][["search_control"]],
      penalty = object[["args_search"]][["penalty"]],
      search_terms = object[["args_search"]][["search_terms"]],
      search_screen = object[["args_search"]][["search_screen"]],
      cv_method = cv_method,
      nloo = nloo,
      K = K,
      cvfits = cvfits,
      validate_search = validate_search,
      loo_perturb_alpha = loo_perturb_alpha,
      search_out = nlist(search_path = object[["search_path"]], rk_foldwise)
    ),
    dots
  )))
}

#' @rdname cv_varsel
#' @export
cv_varsel.refmodel <- function(
    object,
    method = "forward",
    cv_method = if (!inherits(object, "datafit")) "LOO" else "kfold",
    ndraws = NULL,
    nclusters = 20,
    ndraws_pred = 400,
    nclusters_pred = NULL,
    refit_prj = !inherits(object, "datafit"),
    nterms_max = NULL,
    penalty = NULL,
    verbose = getOption("projpred.verbose", as.integer(interactive())),
    nloo = if (cv_method == "LOO") object$nobs else NULL,
    K = if (!inherits(object, "datafit")) 5 else 10,
    cvfits = object$cvfits,
    search_control = NULL,
    validate_search = TRUE,
    loo_perturb_alpha = 10,
    fulldata_path = FALSE,
    seed = NA,
    search_terms = NULL,
    search_screen = NULL,
    search_out = NULL,
    parallel = getOption("projpred.parallel_cv", FALSE),
    ...
) {
  # (more than one predicted dpar, see `R/dpars.R`)
  check_multi_dpar_search(object, method = method,
                          loo = isTRUE(toupper(cv_method) == "LOO"))
  # A new record of the fallbacks of the monotonic projection (see
  # mo_smooth_fallback()):
  mo_fallback_message(start = TRUE)
  stop_defunct_args("cv_varsel()", args_search_control(), ...)
  warn_old_options()
  warn_unused_dots("cv_varsel()", names(formals(cv_varsel.refmodel)), ...,
                   strict = FALSE)
  check_args_vsel(ndraws = ndraws, nclusters = nclusters,
                  ndraws_pred = ndraws_pred, nclusters_pred = nclusters_pred,
                  refit_prj = refit_prj, nterms_max = nterms_max,
                  verbose = verbose, search_terms = search_terms,
                  search_control = search_control, penalty = penalty)
  rlang::check_bool(validate_search)
  rlang::check_bool(fulldata_path)
  rlang::check_bool(parallel)
  rlang::check_number_decimal(loo_perturb_alpha)
  if (!(loo_perturb_alpha > 0)) {
    rlang::abort(paste0(
      "`loo_perturb_alpha` must be a number larger than 0 (or `Inf`), not ",
      "the number ", format(loo_perturb_alpha, digits = 15), "."
    ))
  }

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

  refmodel <- object

  # Parse arguments which also exist in varsel():
  args <- parse_args_varsel(
    refmodel = refmodel, method = method, refit_prj = refit_prj,
    nterms_max = nterms_max, nclusters = nclusters, search_terms = search_terms,
    verbose = verbose, search_screen = search_screen,
    # A re-used search gave the warning for an ignored `ndraws` when it was
    # made:
    ndraws = if (is.null(search_out)) ndraws
  )
  method <- args$method
  refit_prj <- args$refit_prj
  nterms_max <- args$nterms_max
  nclusters <- args$nclusters
  search_terms <- args$search_terms
  search_terms_was_null <- args$search_terms_was_null
  search_screen <- args$search_screen
  nterms_all <- args$nterms_all
  verbose <- args$verbose
  full_ref <- args$full_ref
  # Parse arguments specific to cv_varsel():
  args <- parse_args_cv_varsel(
    refmodel = refmodel, cv_method = cv_method, nloo = nloo, K = K,
    cvfits = cvfits, validate_search = validate_search, refit_prj = refit_prj,
    search_out = search_out
  )
  cv_method <- args$cv_method
  nloo <- args$nloo
  K <- args$K
  cvfits <- args$cvfits
  if (fulldata_path && !(cv_method == "LOO" && validate_search)) {
    rlang::abort(paste0(
      "`fulldata_path = TRUE` needs `cv_method = \"LOO\"` and ",
      "`validate_search = TRUE`."
    ))
  }
  if (fulldata_path && !refit_prj && method == "L1") {
    warning("With `method = \"L1\"` and `refit_prj = FALSE`, the submodels ",
            "of the search are not projections, so `fulldata_path = TRUE` ",
            "has no effect.")
  }
  # Only the fold-wise searches of LOO CV with `refit_prj = TRUE` use the weight
  # perturbation. The `vsel` object stores the value that the searches used.
  # For reused fold-wise rankings, cv_varsel.vsel() passes their value. The
  # perturbation shifts the latent predictor of `mu` only, so it is off for
  # more than one predicted dpar (see `R/dpars.R`).
  if (cv_method != "LOO" || !validate_search || !refit_prj ||
      n_dpars(object) > 1L) {
    loo_perturb_alpha <- Inf
  }
  loo_perturb_alpha <- as.numeric(loo_perturb_alpha)

  # Full-data search:
  if (!is.null(search_out)) {
    search_path_fulldata <- search_out[["search_path"]]
  } else {
    search_path_fulldata <- with_error_call(.select(
      refmodel = refmodel, ndraws = ndraws, nclusters = nclusters,
      method = method, nterms_max = nterms_max, penalty = penalty,
      verbose = if ((validate_search || cv_method == "kfold") && verbose >= 2L) {
        verbose - 1L
      } else {
        verbose
      },
      # NOTE: If `!validate_search`, this is still a full-data search, but in
      # that case, there are no fold-wise searches, so declaring this as a
      # full-data search could be confusing:
      verbose_txt_add = if (validate_search) "using the full dataset " else "",
      search_control = search_control, search_terms = search_terms,
      search_terms_was_null = search_terms_was_null,
      search_screen = search_screen, skip_full = full_ref,
      ndraws_kl = ndraws_pred, ...
    ))
  }
  full_ref <- full_ref &&
    ranking_is_full(search_path_fulldata$predictor_ranking, nterms_all)

  if (!is.null(search_out) && validate_search) {
    # Extract the fold-wise predictor rankings (to avoid passing the large
    # object `search_out` itself) and coerce them to a `list` (in a row-wise
    # manner) which is needed for the K-fold CV parallelization:
    search_out_rks <- search_out[["rk_foldwise"]]
    if (!is.null(search_out_rks)) {
      n_folds <- nrow(search_out_rks)
      search_out_rks <- lapply(seq_len(n_folds), function(row_idx) {
        search_out_rks[row_idx, ]
      })
    }
  } else {
    search_out_rks <- NULL
  }

  summaries_fast <- NULL
  psis_eval_diagnostics <- NULL
  if (cv_method == "LOO") {
    sel_cv <- with_error_call(loo_varsel(
      refmodel = refmodel, method = method, nterms_max = nterms_max,
      ndraws = ndraws, nclusters = nclusters, ndraws_pred = ndraws_pred,
      nclusters_pred = nclusters_pred, refit_prj = refit_prj, penalty = penalty,
      verbose = verbose, search_control = search_control, nloo = nloo,
      validate_search = validate_search, loo_perturb_alpha = loo_perturb_alpha,
      search_path_fulldata = if (validate_search) {
        # Not needed in this case, so for computational efficiency, avoiding
        # passing the large object `search_path_fulldata` to loo_varsel():
        NULL
      } else {
        search_path_fulldata
      },
      search_terms = search_terms,
      search_terms_was_null = search_terms_was_null,
      search_out_rks = search_out_rks, parallel = parallel,
      search_screen = search_screen, full_ref = full_ref,
      rk_fulldata = if (validate_search && fulldata_path) {
        search_path_fulldata$predictor_ranking
      },
      ...
    ))
    # The fast pass below gets the reference-model part of this call (see
    # loo_ref_parts()), except with global option
    # `projpred.mlvl_proj_ref_new = TRUE`, where the part uses random numbers
    # and each call computes it. The `vsel` object does not keep the part.
    ref_parts <- if (!getOption("projpred.mlvl_proj_ref_new", FALSE)) {
      sel_cv[["ref_parts"]]
    }
    sel_cv["ref_parts"] <- list(NULL)
    if (validate_search) {
      # Fast PSIS-LOO CV along the full-data search path (no refits in the
      # folds): the approximation of the subsampled LOO-CV and the cheap
      # results along the full-data path for plot.vsel(). The first
      # loo_varsel() call already gave the warnings for the PSIS weights of the
      # reference model. The warnings and the diagnostics for the projected
      # draws are given only for subsampled LOO-CV, where the approximation
      # enters the estimates.
      sel_fast <- with_error_call(loo_varsel(
        refmodel = refmodel, method = method, nterms_max = nterms_max,
        ndraws = ndraws, nclusters = nclusters, ndraws_pred = ndraws_pred,
        nclusters_pred = nclusters_pred, refit_prj = refit_prj, penalty = penalty,
        verbose = if (verbose >= 2L) verbose - 1L else verbose,
        verbose_txt_add = "using the full dataset ",
        search_control = search_control,
        nloo = refmodel$nobs,    # fast LOO-CV (using all observations)
        validate_search = FALSE, # fast LOO-CV (using all observations)
        loo_perturb_alpha = Inf,
        search_path_fulldata = search_path_fulldata,
        search_terms = search_terms,
        search_terms_was_null = search_terms_was_null,
        search_out_rks = search_out_rks, parallel = parallel,
        search_screen = search_screen, full_ref = full_ref, warn_psis = FALSE,
        warn_psis_prj = nloo < refmodel$nobs, ref_parts = ref_parts, ...
      ))
      summaries_fast <- sel_fast[["summaries"]]
    }
    # The diagnostics of the reference model's PSIS-LOO weights for the
    # projected draws (or clusters) of the performance evaluation. They exist
    # for the evaluation without fold-wise searches, and they enter the
    # estimates with validated search only for subsampled LOO-CV:
    if (!validate_search) {
      psis_eval_diagnostics <- sel_cv[["psis_eval_diagnostics"]]
    } else if (nloo < refmodel$nobs) {
      psis_eval_diagnostics <- sel_fast[["psis_eval_diagnostics"]]
    }
  } else if (cv_method == "kfold") {
    sel_cv <- with_error_call(kfold_varsel(
      refmodel = refmodel, method = method, nterms_max = nterms_max,
      ndraws = ndraws, nclusters = nclusters, ndraws_pred = ndraws_pred,
      nclusters_pred = nclusters_pred, refit_prj = refit_prj, penalty = penalty,
      verbose = verbose, search_control = search_control, K = K,
      cvfits = cvfits, validate_search = validate_search,
      search_path_fulldata = if (validate_search) {
        # Not needed in this case, so for computational efficiency, avoiding
        # passing the large object `search_path_fulldata` to loo_varsel():
        NULL
      } else {
        # For K-fold CV, `validate_search = FALSE` may not be combined with
        # `refit_prj = FALSE`, so element `predictor_ranking` is all we need:
        search_path_fulldata["predictor_ranking"]
      },
      search_terms = search_terms, search_out_rks = search_out_rks,
      parallel = parallel, search_screen = search_screen, full_ref = full_ref,
      ...
    ))
  }

  if (!validate_search && cv_method == "LOO") {
    ce_out <- sel_cv$ce
  } else {
    ce_out <- rep(NA_real_, length(search_path_fulldata$predictor_ranking) + 1L)
  }

  # Defined here for `nobs_test` later:
  y_wobs_test <- sel_cv$y_wobs_test

  # Information about the clustering/thinning used for the search:
  refdist_info_search <- search_path_fulldata$p_sel[c("clust_used",
                                                      "nprjdraws")]
  # Information about the clustering/thinning used for the performance
  # evaluation:
  if (refit_prj) {
    refdist_info_eval <- sel_cv[c("clust_used_eval", "nprjdraws_eval")]
  } else {
    refdist_info_eval <- refdist_info_search
  }

  # The object to be returned:
  vs <- nlist(refmodel,
              nobs_train = refmodel$nobs,
              search_path = search_path_fulldata,
              predictor_ranking = search_path_fulldata$predictor_ranking,
              predictor_ranking_cv = sel_cv$predictor_ranking_cv,
              ce = ce_out,
              type_test = cv_method,
              y_wobs_test,
              nobs_test = nrow(y_wobs_test),
              summaries = sel_cv$summaries,
              summaries_fast,
              summaries_fulldata_path = sel_cv$summaries_fulldata_path,
              loo_ref = sel_cv[["loo_ref"]],
              psis_eval_diagnostics,
              nterms_all,
              nterms_max,
              full_ref,
              method,
              cv_method,
              nloo,
              loo_inds = sel_cv$inds,
              K,
              validate_search,
              # `Inf` if the fold-wise searches did not use the weights:
              loo_perturb_alpha,
              cvfits,
              args_search = nlist(
                method, ndraws, nclusters, nterms_max,
                search_control = if (
                  method == "forward" && is.null(search_control)
                ) list(...) else search_control,
                penalty,
                search_terms =
                  if (search_terms_was_null) NULL else search_terms,
                search_screen
              ),
              clust_used_search = refdist_info_search$clust_used,
              clust_used_eval = refdist_info_eval$clust_used,
              nprjdraws_search = refdist_info_search$nprjdraws,
              nprjdraws_eval = refdist_info_eval$nprjdraws,
              refit_prj,
              projpred_version = utils::packageVersion("projpred"))
  class(vs) <- "vsel"
  # The additive submodels with unconstrained projections of mo() terms (see
  # mo_smooth_fallback()):
  mo_fallback_message()
  return(vs)
}

# Auxiliary function for parsing the arguments specific to cv_varsel()
#
# This is similar in spirit to parse_args_varsel(), in that it prevents the main
# function from becoming too long and complicated to maintain.
#
# @param refmodel See argument `object` of cv_varsel().
# @param cv_method See argument `cv_method` of cv_varsel().
# @param nloo See argument `nloo` of cv_varsel().
# @param K See argument `K` of cv_varsel().
# @param cvfits See argument `cvfits` of cv_varsel().
# @param validate_search See argument `validate_search` of cv_varsel().
#
# @return A list with the processed elements `cv_method`, `nloo`, `K`, and
#   `cvfits`.
parse_args_cv_varsel <- function(refmodel, cv_method, nloo, K, cvfits,
                                 validate_search, refit_prj, search_out,
                                 call = rlang::caller_env()) {
  rlang::check_string(cv_method, call = call)
  if (identical(cv_method, "loo")) {
    cv_method <- toupper(cv_method)
  }
  cv_method <- rlang::arg_match(cv_method, c("LOO", "kfold"),
                                error_call = call)
  if (cv_method == "LOO" && inherits(refmodel, "datafit")) {
    warning("For an `object` of class `datafit`, `cv_method` is automatically ",
            "set to \"kfold\".")
    cv_method <- "kfold"
  }

  if (cv_method == "kfold") {
    if (!is.null(cvfits)) {
      if (!is.list(cvfits)) {
        rlang::stop_input_type(cvfits, "a list", allow_null = TRUE,
                               call = call)
      }
      if (identical(names(cvfits), "fits")) {
        rlang::abort(paste0(
          "`cvfits` with a sub-list called `fits` is no longer supported. ",
          "Move the content of `cvfits$fits` one level up."
        ), call = call)
      }
      K <- length(cvfits)
    }
    rlang::check_number_whole(K, min = 2, call = call)
    if (K > NROW(refmodel$y)) {
      rlang::abort("`K` cannot exceed the number of observations.", call = call)
    }
    if (!validate_search && !refit_prj) {
      # Not allowed because this would induce a dependency between training and
      # test data:
      rlang::abort(paste0(
        "For K-fold CV, `validate_search = FALSE` may not be combined with ",
        "`refit_prj = FALSE`."
      ), call = call)
    }
    nloo <- NULL
  } else {
    stopifnot(!is.null(refmodel[["nobs"]]))
    rlang::check_number_whole(nloo, min = 1, allow_infinite = TRUE,
                              allow_null = TRUE, call = call)
    nloo <- min(nloo, refmodel[["nobs"]])
    if (!validate_search && nloo < refmodel[["nobs"]]) {
      rlang::abort(paste0(
        "Subsampled PSIS-LOO CV is not supported for ",
        "`validate_search = FALSE`."
      ), call = call)
    }
  }

  # Restrictions in case of previous search results which should be re-used:
  if (!is.null(search_out)) {
    if (validate_search && !is.null(search_out[["rk_foldwise"]]) &&
        !refit_prj) {
      # In this case, we would need the fold-wise submodel fits (along the
      # fold-wise predictor rankings), which are currently not available:
      rlang::abort(paste0(
        "If `validate_search = TRUE`, then in general, `refit_prj = FALSE` ",
        "cannot be combined with the re-use of previous search results."
      ), call = call)
    }
  }

  return(nlist(cv_method, nloo, K, cvfits))
}

# PSIS-LOO CV -------------------------------------------------------------

# The part of loo_varsel() that depends only on the reference model: the
# log-likelihood values of the reference model for the PSIS-LOO CV weights
# (`loglik_forPSIS`), the PSIS-LOO results (`loo_ref`, without the PSIS
# object), the log weights `lw`, the number of observations `n`, and for the
# latent projection, the response-scale data (`data_oscale_all`), the
# expected values (`mu_offs_oscale`) and the latent response values with the
# PSIS weights (`y_lat`; `NULL` otherwise). It uses random numbers only
# through ref_predfun() with global option `projpred.mlvl_proj_ref_new = TRUE`
# (new group-level effects for the latent response values). With
# `warn_psis = TRUE`, it gives the warnings about the Pareto k values.
loo_ref_parts <- function(refmodel, warn_psis = TRUE,
                          call = rlang::caller_env()) {
  data_oscale_all <- NULL
  mu_offs_oscale <- NULL
  y_lat <- NULL
  # Log-likelihood values for the reference model (necessary for the PSIS-LOO CV
  # weights, but also for performance statistics like ELPD, MLPD, and GMPD):
  if (refmodel$family$for_latent) {
    data_oscale_all <- latent_oscale_data(refmodel$family,
                                          refmodel$fetch_data(), call = call)
    # (With more than one predicted dpar, the response-scale functions get
    # the list of the latent predictors of all dpars, see `R/latent_dpars.R`.)
    multi_dpar <- n_dpars(refmodel) > 1L
    lpreds_ref <- if (multi_dpar) {
      lapply(dpar_preds_all(refmodel), function(dp) t(dp$mu_offs))
    } else {
      t(refmodel$mu_offs)
    }
    mu_offs_oscale <- call_oscale(
      refmodel$family$latent_ilink,
      lpreds_ref, cl_ref = seq_along(refmodel$wdraws_ref),
      wdraws_ref = refmodel$wdraws_ref, data_oscale = data_oscale_all
    )
    if (length(dim(mu_offs_oscale)) < 2) {
      stop("Unexpected structure for the output of `latent_ilink`.")
    }
    loglik_forPSIS <- call_oscale(
      refmodel$family$latent_ll_oscale,
      if (multi_dpar) lpreds_ref else mu_offs_oscale, dis = refmodel$dis,
      y_oscale = refmodel$y_oscale,
      wobs = refmodel$wobs,
      cens = eval_el2_not_null(attr(refmodel$family$latent_ll_oscale,
                                    "cens_var"),
                               refmodel$fetch_data()),
      cl_ref = seq_along(refmodel$wdraws_ref), wdraws_ref = refmodel$wdraws_ref,
      data_oscale = data_oscale_all
    )
    if (!is.matrix(loglik_forPSIS)) {
      stop("Unexpected structure for the output of `latent_ll_oscale`.")
    }
    if (all(is.na(loglik_forPSIS))) {
      rlang::abort(paste0(
        "In case of the latent projection, `cv_method = \"LOO\"` requires ",
        "a function `latent_ll_oscale` that does not return only `NA`s."
      ), call = call)
    }
    # From here on, `mu_offs_oscale` is only used for the expected values
    # (with more than one predicted dpar, the output of `latent_ilink`):
    if (!multi_dpar) {
      mu_offs_oscale <- latent_epred_apply(
        refmodel$family, mu_offs_oscale, dis = refmodel$dis,
        cl_ref = seq_along(refmodel$wdraws_ref),
        wdraws_ref = refmodel$wdraws_ref, data_oscale = data_oscale_all
      )
    }
    if (length(dim(mu_offs_oscale)) == 3) {
      # In this case, `mu_offs_oscale` is a 3-dimensional array (S x N x C), so
      # coerce it to an augmented-rows matrix:
      mu_offs_oscale <- arr2augmat(mu_offs_oscale, margin_draws = 1)
      # In the corresponding `else` case, `mu_offs_oscale` is a matrix (S x N).
      # Transposing it to an N x S matrix would be more consistent with
      # projpred's internal convention, but avoiding the transposition is
      # computationally more efficient.
    }
  } else {
    # The linear predictor gives the exact log-likelihood where the inverse
    # link clamps `mu_offs` (binomial and Poisson families, augmented-data
    # projection):
    eta_offs <- NULL
    if (refmodel$family$for_augdat ||
        refmodel$family$family %in% c("binomial", "poisson")) {
      eta_offs <- ref_eta_offs(refmodel)
    }
    loglik_forPSIS <- t(refmodel$family$ll_fun(
      refmodel$mu_offs, refmodel$dis, refmodel$y, refmodel$wobs,
      eta = eta_offs
    ))
  }
  n <- ncol(loglik_forPSIS)

  # PSIS-LOO CV weights:
  if (length(unique(refmodel$wdraws_ref)) != 1) {
    rlang::abort(paste0(
      "Currently, projpred requires the reference model's posterior draws ",
      "to have constant weights."
    ), call = call)
  }
  if (nrow(loglik_forPSIS) <= 1) {
    rlang::abort(paste0(
      "Currently, more than one posterior draw from the reference model is ",
      "needed (because projpred relies on loo::psis() for PSIS-LOO CV)."
    ), call = call)
  }
  # Call loo::loo() (which calls loo::psis() for the weights) and while doing
  # so, catch messages and warnings via capt_mssgs_warns() to filter out some
  # of them. Without the diagnostics, suppressWarnings() drops all warnings, so
  # that they also do not reach a calling handler (such as the one of testthat):
  mssgs_warns_capt <- capt_mssgs_warns(
    loo_ref <- if (warn_psis) {
      loo::loo(loglik_forPSIS, r_eff = NA, save_psis = TRUE, cores = 1)
    } else {
      suppressWarnings(
        loo::loo(loglik_forPSIS, r_eff = NA, save_psis = TRUE, cores = 1)
      )
    }
  )
  psisloo <- loo_ref$psis_object
  # The `vsel` object keeps the PSIS-LOO results of the reference model in the
  # form that loo::loo() gives with `save_psis = FALSE`:
  loo_ref["psis_object"] <- list(NULL)
  # Filter out the Pareto k-value warning (we throw a customized one instead):
  mssgs_warns_capt <- grep(
    "Some Pareto k diagnostic values are (too|slightly) high", mssgs_warns_capt,
    value = TRUE, invert = TRUE
  )
  if (warn_psis && length(mssgs_warns_capt) > 0) {
    warning(mssgs_warns_capt)
  }
  pareto_k <- loo::pareto_k_values(psisloo)
  # Within projpred, moment matching and mixture importance sampling (as well
  # as reference model refits leaving out each problematic observation in
  # turn, i.e., brms's `reloo` argument) currently cannot be used because all
  # these techniques result in new MCMC draws for the reference model, meaning
  # that the projection would have to be adapted. Therefore, it is easier to
  # recommend K-fold CV (for the reference model refits, i.e., brms's `reloo`
  # argument, another reason is that they can quickly become as costly as
  # K-fold CV).
  if (warn_psis) {
    warn_pareto(
      pareto_k, S = dim(psisloo)[1], n = n,
      warn_txt = paste0("Some (%d / %d) Pareto k's for the reference model's ",
                        "PSIS-LOO weights are > %s.")
    )
  }
  lw <- weights(psisloo)

  if (refmodel$family$for_latent) {
    # Need to re-calculate the latent response values in `refmodel$y` by
    # incorporating the PSIS weights because `refmodel$y` resulted from applying
    # `colMeans(posterior_linpred())` to the original (full-data) reference
    # model fit, so using `refmodel$y` would induce a dependency between
    # training and test data. Without offsets, the latent linear predictors
    # with offsets are `mu_offs` (the latent projection has the identity
    # link), so ref_predfun() does not run again, except with global option
    # `projpred.mlvl_proj_ref_new` (see init_refmodel()):
    if (all(refmodel$offset == 0) &&
        identical(refmodel$family$link, "identity") &&
        isFALSE(attr(refmodel, "projpred_mlvl_proj_ref_new")) &&
        !getOption("projpred.mlvl_proj_ref_new", FALSE)) {
      eta_lat_offs <- refmodel$mu_offs
    } else {
      eta_lat_offs <- refmodel$ref_predfun(
        refmodel$fit, excl_offs = FALSE,
        mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)
      )
    }
    y_lat_E <- loo::E_loo(
      t(eta_lat_offs),
      psis_object = psisloo,
      log_ratios = -loglik_forPSIS
    )
    # The k-values are h-specific (expectation-specific) here (see Vehtari et
    # al., 2024, <https://jmlr.org/papers/v25/19-556.html>, beginning of
    # section 3, section 3.2.8, appendix D, and appendix E). Use at least the
    # k-value of the ratios from loo::psis() (`pareto_k`): loo::E_loo() of loo
    # 2.10.1 can give `NA` where loo::psis() gives `Inf`, for example if most
    # of the ratios underflow to 0.
    if (warn_psis) {
      warn_pareto(
        pmax(y_lat_E$pareto_k, pareto_k, na.rm = TRUE), S = dim(psisloo)[1],
        n = n,
        warn_txt = paste0(
          "In the recalculation of the latent response values, some (%d / ",
          "%d) expectation-specific Pareto k-values are > %s.\n",
          "In general, we recommend K-fold CV in this case."
        )
      )
    }
    y_lat <- y_lat_E$value
  }
  return(nlist(loglik_forPSIS, loo_ref, lw, n, data_oscale_all,
               mu_offs_oscale, y_lat))
}

# The response-scale part of the PSIS-LOO CV without fold-wise searches in
# loo_varsel() (latent projection), for the observations `inds`: for each
# submodel size in `sizes` with predictions in `perf_eval_out`, the
# response-scale log predictive densities and expected values of the projected
# draws (with the lost signal, see latent_oscale_lost()), weighted with the
# PSIS-LOO weights `lw_sub` (one column per observation of `inds`). Returns a
# list with elements `loo` and `mu` that have one element per size (`NULL` for
# a size without predictions): the PSIS-LOO log predictive densities and the
# expected values (a vector, or a matrix with one column per category for
# category probabilities), for the observations `inds`.
#
# The observations are independent (the response-scale functions work column
# by column, and lost_ll_integrate() integrates each observation on its own),
# so the observations can go to the parallel workers in blocks. The results do
# not depend on the blocks. Without workers, and without a lost signal (then
# the computation is short: no integration), all observations form one block
# in this R session.
loo_oscale_blocks <- function(refmodel, inds, sizes, perf_eval_out, lw_sub,
                              refdist_eval, data_oscale_inds, parallel) {
  out <- list(loo = vector("list", length(sizes)),
              mu = vector("list", length(sizes)))
  sizes <- sizes[!vapply(perf_eval_out[["mu_by_size"]][sizes], is.null,
                         logical(1))]
  if (length(sizes) == 0) {
    return(out)
  }
  family <- refmodel$family
  cens <- eval_el2_not_null(attr(family$latent_ll_oscale, "cens_var"),
                            refmodel$fetch_data(obs = inds))
  lost_sd <- lapply(sizes, function(k) perf_eval_out[["lost_sd_sub"]][[k]])
  # The latent predictions per size (with more than one predicted dpar, the
  # named list of the predictions of all dpars, see `R/latent_dpars.R`):
  mu_nm <- if (n_dpars(refmodel) > 1L) "mu_dpars_by_size" else "mu_by_size"
  mu_sizes <- perf_eval_out[[mu_nm]][sizes]
  # (the same number as the chunks of par_lapply(), so each chunk holds one
  # block)
  n_blocks <- 1L
  if (parallel && any(vapply(lost_sd, has_lost_signal_dpars, logical(1))) &&
      par_has_workers()) {
    n_blocks <- as.integer(max(1, min(
      length(inds), future::nbrOfWorkers() *
        getOption("projpred.parallel_chunks_per_worker", 1L)
    )))
  }
  if (n_blocks == 1L) {
    # (without copies of the prediction matrices)
    blocks <- list(list(
      mu = mu_sizes, lw = lw_sub,
      y_oscale = refmodel$y_oscale[inds], wobs = refmodel$wobs[inds],
      cens = cens, data_oscale = data_oscale_inds
    ))
  } else {
    rows_pos <- function(m, pos) {
      if (is.matrix(m)) {
        return(m[pos, , drop = FALSE])
      }
      return(lapply(m, function(m_d) m_d[pos, , drop = FALSE]))
    }
    blocks <- lapply(parallel::splitIndices(length(inds), n_blocks),
                     function(pos) {
      list(
        mu = lapply(mu_sizes, rows_pos, pos = pos),
        lw = lw_sub[, pos, drop = FALSE],
        y_oscale = refmodel$y_oscale[inds[pos]],
        wobs = refmodel$wobs[inds[pos]],
        cens = if (is.null(dim(cens))) cens[pos] else cens[pos, , drop = FALSE],
        data_oscale = oscale_rows(data_oscale_inds, pos)
      )
    })
  }
  args <- list(
    family = family, lost_sd = lost_sd,
    dis = lapply(sizes, function(k) perf_eval_out[["dis_sub"]][[k]]),
    cl_ref = refdist_eval$cl, wdraws_ref = refdist_eval$wdraws_orig
  )
  if (n_blocks == 1L) {
    res <- list(do_call(loo_oscale_block, c(blocks, args)))
  } else {
    res <- do_call(par_lapply, c(list(.X = blocks, .FUN = loo_oscale_block),
                                 args, list(.backend = "future")))
  }
  for (j in seq_along(sizes)) {
    out$loo[[sizes[j]]] <- unlist(lapply(res, function(r) r$loo[[j]]),
                                  use.names = FALSE)
    mu_j <- lapply(res, function(r) r$mu[[j]])
    out$mu[[sizes[j]]] <- if (is.matrix(mu_j[[1]])) {
      do.call(rbind, mu_j)
    } else {
      unlist(mu_j, use.names = FALSE)
    }
  }
  return(out)
}

# One block of loo_oscale_blocks(): `block` holds the latent predictions `mu`
# (one matrix with one row per observation of the block and one column per
# projected draw, for each size; with more than one predicted dpar, a named
# list of such matrices, one per dpar), the PSIS-LOO log weights `lw` (one
# column per observation), and `y_oscale`, `wobs`, `cens` and `data_oscale` of
# the observations. `lost_sd` and `dis` have one element per size.
loo_oscale_block <- function(block, family, lost_sd, dis, cl_ref,
                             wdraws_ref) {
  w <- exp(block$lw)
  loo <- vector("list", length(block$mu))
  mu <- vector("list", length(block$mu))
  for (j in seq_along(block$mu)) {
    lpreds <- if (is.matrix(block$mu[[j]])) {
      t(block$mu[[j]])
    } else {
      lapply(block$mu[[j]], t)
    }
    ilpreds <- call_oscale(family$latent_ilink, lpreds, cl_ref = cl_ref,
                           wdraws_ref = wdraws_ref,
                           data_oscale = block$data_oscale)
    oscale_j <- latent_oscale_lost(
      family, lpreds = lpreds, ilpreds = ilpreds, lost_sd = lost_sd[[j]],
      dis = dis[[j]], y_oscale = block$y_oscale, wobs = block$wobs,
      cens = block$cens, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
      data_oscale = block$data_oscale
    )
    loo[[j]] <- apply(oscale_j$ll + block$lw, 2, log_sum_exp)
    ep <- oscale_j$epred
    if (length(dim(ep)) == 3) {
      # category probabilities (S x N x C)
      mu[[j]] <- matrix(
        vapply(seq_len(dim(ep)[3]), function(cat_idx) {
          colSums(w * array(ep[, , cat_idx], dim = dim(w)))
        }, numeric(ncol(w))),
        nrow = ncol(w)
      )
    } else {
      mu[[j]] <- colSums(w * unclass(ep))
    }
  }
  return(list(loo = loo, mu = mu))
}

# Workhorse function for a variable selection with PSIS-LOO CV
#
# Argument `validate_search` indicates whether the search is performed
# separately for each LOO-CV fold (i.e., separately for each observation).
# Argument `rk_fulldata` (only with `validate_search = TRUE`) is the full-data
# predictor ranking: each fold then also evaluates the submodels along this
# ranking, in the same way as the submodels along its own ranking (output
# element `summaries_fulldata_path`). Argument `ref_parts` is the output of
# loo_ref_parts() for `refmodel`, or `NULL` (then loo_varsel() calls it);
# output element `ref_parts` holds it. For all other arguments, see the
# documentation of cv_varsel().
loo_varsel <- function(refmodel, method, nterms_max, ndraws,
                       nclusters, ndraws_pred, nclusters_pred, refit_prj,
                       penalty, verbose, search_control, nloo, validate_search,
                       search_path_fulldata, search_terms,
                       search_terms_was_null, search_out_rks, parallel,
                       loo_perturb_alpha, search_screen = NULL,
                       full_ref = FALSE, rk_fulldata = NULL,
                       warn_psis = TRUE, warn_psis_prj = warn_psis,
                       ref_parts = NULL, ...,
                       call = rlang::caller_env()) {
  ## Pre-processing ---------------------------------------------------------

  has_grp <- formula_contains_group_terms(refmodel$formula)

  if (inherits(refmodel, "datafit")) {
    rlang::abort(paste0(
      "LOO can be performed only if the reference model is a genuine ",
      "probabilistic model for which the log-likelihood can be evaluated."
    ), call = call)
  }

  # cv_varsel() already sets `Inf` for `validate_search = FALSE` and
  # `refit_prj = FALSE`. Re-used fold-wise rankings need no new search.
  perturb_alpha <- loo_perturb_alpha
  if (!validate_search || !refit_prj || !is.null(search_out_rks)) {
    perturb_alpha <- Inf
  }
  # (more than one predicted dpar, see `R/dpars.R`; cv_varsel() turns the
  # perturbation off for it)
  multi_dpar <- n_dpars(refmodel) > 1L
  stopifnot(!multi_dpar || !is.finite(perturb_alpha))
  # one_obs() gets these objects through fun_with_objs(), so they must exist:
  perturb_seed <- NULL
  perturb_ll <- NULL
  perturb_eta_range <- NULL
  # (before loo_ref_parts(), which can use random numbers, see there)
  if (is.finite(perturb_alpha)) {
    perturb_seed <- perturb_base_seed()
  }

  # The part that depends only on the reference model (see loo_ref_parts()).
  # cv_varsel() passes the parts of its first loo_varsel() call to the
  # second one:
  if (is.null(ref_parts)) {
    ref_parts <- loo_ref_parts(refmodel, warn_psis = warn_psis, call = call)
  }
  loglik_forPSIS <- ref_parts$loglik_forPSIS
  loo_ref <- ref_parts$loo_ref
  lw <- ref_parts$lw
  n <- ref_parts$n
  data_oscale_all <- ref_parts$data_oscale_all
  mu_offs_oscale <- ref_parts$mu_offs_oscale

  if (is.finite(perturb_alpha)) {
    # one_obs() does not hold `loglik_forPSIS`; it gets this copy.
    perturb_ll <- loglik_forPSIS
    # The range of `eta` is the same for all folds (see perturb_refmodel()):
    perturb_eta_range <- range(refmodel$eta)
  }

  if (refmodel$family$for_latent) {
    refmodel$y <- ref_parts$y_lat
  }

  loo_ref_oscale <- unname(loo_ref$pointwise[, "elpd_loo"])

  if (validate_search && nloo < n) {
    # Select which LOO-folds get more accurate computation using simple
    # random sampling without resampling (Magnusson et al., 2020)
    inds <- sample.int(n, size = nloo, replace = FALSE)
  } else {
    inds <- seq_len(n)
  }

  # Initialize objects where to store the results:
  psis_eval_diagnostics <- NULL
  loo_sub <- replicate(nterms_max + 1L, rep(NA, n), simplify = FALSE)
  mu_sub <- replicate(
    nterms_max + 1L,
    structure(rep(NA, nrow(refmodel$mu_offs)),
              ndiscrete = attr(refmodel$mu_offs, "ndiscrete"),
              class = sub("augmat", "augvec", oldClass(refmodel$mu_offs),
                          fixed = TRUE)),
    simplify = FALSE
  )
  if (refmodel$family$for_latent) {
    loo_sub_oscale <- loo_sub
    # In general, we could use `mu_sub_oscale <- mu_sub` here, but the case
    # where refmodel$family$latent_ilink() returns a 3-dimensional array (S x N
    # x C) needs special care.
    if (!is.null(refmodel$family$cats)) {
      mu_sub_oscale <- replicate(
        nterms_max + 1L,
        structure(rep(NA, n * length(refmodel$family$cats)),
                  ndiscrete = length(refmodel$family$cats),
                  class = "augvec"),
        simplify = FALSE
      )
    } else {
      mu_sub_oscale <- mu_sub
    }
  }
  # The same for the submodels along the full-data predictor ranking
  # (`rk_fulldata`):
  store_fd <- list(loo = loo_sub, mu = mu_sub)
  if (refmodel$family$for_latent) {
    store_fd$loo_oscale <- loo_sub_oscale
    store_fd$mu_oscale <- mu_sub_oscale
  }
  has_fd <- FALSE

  if (!validate_search) {
    ## Case `validate_search = FALSE` -----------------------------------------

    # NOTE: The case where `inds` is an actual subset of the set of all
    # observation indices should never occur here in the
    # `validate_search = FALSE` case. Thus, in principle, the code could be
    # simplified here, but keeping `inds` in case this might be helpful in the
    # future.
    if (nloo < n) {
      stop("`nloo < n` is unexpected if `validate_search = FALSE`")
    }

    # "Run" the performance evaluation for the submodels along the predictor
    # ranking (in fact, we only prepare the performance evaluation by computing
    # precursor quantities, but for users, this difference is not perceivable):
    # * Step 1: Re-project (using the full dataset) onto the submodels along the
    #   full-data predictor ranking and evaluate their predictive performance.
    perf_eval_out <- perf_eval(
      search_path = search_path_fulldata, refmodel = refmodel,
      refit_prj = refit_prj, ndraws = ndraws_pred, nclusters = nclusters_pred,
      return_preds = TRUE, return_p_ref = TRUE, return_dis_sub = TRUE,
      indices_test = inds, verbose = verbose, full_ref = full_ref, ...
    )
    clust_used_eval <- perf_eval_out[["clust_used"]]
    nprjdraws_eval <- perf_eval_out[["nprjdraws"]]
    refdist_eval <- perf_eval_out[["p_ref"]]
    # * Step 2: Weight the full-data performance evaluation results according to
    #   the PSIS-LOO CV weights.
    verb_out("-----\nWeighting the full-data performance evaluation results ",
             "using the PSIS-LOO CV weights ...", verbose = verbose)
    if (refmodel$family$for_latent) {
      lpreds_eval <- t(refdist_eval$mu_offs)
      if (multi_dpar) {
        # (the latent predictors of all dpars, see `R/latent_dpars.R`)
        lpreds_eval <- c(list(mu = lpreds_eval), lapply(
          refdist_eval$dpars, function(p_d) t(unclass(p_d$mu_offs))
        ))
      }
      if (multi_dpar) {
        # (`latent_ll_oscale` gets the latent predictors)
        refdist_eval_mu_offs_oscale <- lapply(lpreds_eval, function(lp) {
          lp[, inds, drop = FALSE]
        })
      } else {
        refdist_eval_mu_offs_oscale <- call_oscale(
          refmodel$family$latent_ilink,
          lpreds_eval, cl_ref = refdist_eval$cl,
          wdraws_ref = refdist_eval$wdraws_orig, data_oscale = data_oscale_all
        )
        if (length(dim(refdist_eval_mu_offs_oscale)) == 3) {
          refdist_eval_mu_offs_oscale <-
            refdist_eval_mu_offs_oscale[, inds, , drop = FALSE]
        } else {
          refdist_eval_mu_offs_oscale <-
            refdist_eval_mu_offs_oscale[, inds, drop = FALSE]
        }
      }
      data_oscale_inds <- if (!is.null(data_oscale_all)) {
        data_oscale_all[inds, , drop = FALSE]
      }
      log_lik_ref <- call_oscale(
        refmodel$family$latent_ll_oscale,
        refdist_eval_mu_offs_oscale, dis = refdist_eval$dis,
        y_oscale = refmodel$y_oscale[inds], wobs = refmodel$wobs[inds],
        cens = eval_el2_not_null(attr(refmodel$family$latent_ll_oscale,
                                      "cens_var"),
                                 refmodel$fetch_data(obs = inds)),
        cl_ref = refdist_eval$cl, wdraws_ref = refdist_eval$wdraws_orig,
        data_oscale = data_oscale_inds
      )
      if (all(is.na(log_lik_ref))) {
        rlang::abort(paste0(
          "In case of the latent projection, `validate_search = FALSE` ",
          "requires a function `latent_ll_oscale` that does not return ",
          "only `NA`s."
        ), call = call)
      }
    } else {
      inds_aug <- inds
      if (refmodel$family$for_augdat) {
        inds_aug <- inds_aug + rep(
          (seq_along(refmodel$family$cats) - 1L) * n,
          each = length(inds_aug)
        )
      }
      log_lik_ref <- t(refmodel$family$ll_fun(
        refdist_eval$mu_offs[inds_aug, , drop = FALSE], refdist_eval$dis,
        refmodel$y[inds], refmodel$wobs[inds]
      ))
    }
    if (nrow(log_lik_ref) > 1) {
      # Take into account that clustered draws usually have different weights:
      lwref_lwdraws <- -log_lik_ref + log(refdist_eval$wdraws_prj)
      # This re-weighting requires a re-normalization (as.array() is applied to
      # have stricter consistency checks, see `?sweep`):
      lwref_lwdraws <- sweep(lwref_lwdraws, 2, as.array(apply(lwref_lwdraws, 2,
                                                              log_sum_exp)))
      # Internally, loo::psis() doesn't perform the Pareto smoothing if the
      # number of draws is small (as indicated by object `no_psis_eval`, see
      # below). In projpred, this can occur, e.g., if users request a number
      # of projected draws (for performance evaluation, either after
      # clustering or thinning the reference model's posterior draws) that is
      # much smaller than the default of 400. In order to throw a customized
      # warning message (and to avoid the calculation of Pareto k-values, see
      # loo issue stan-dev/loo#227), object `no_psis_eval` indicates whether
      # loo::psis() would perform the Pareto smoothing or not (for the
      # decision rule, see loo:::n_pareto() and loo:::enough_tail_samples(),
      # keeping in mind that we have `r_eff = 1` for all observations here).
      S_for_psis_eval <- nrow(log_lik_ref)
      no_psis_eval <- ceiling(min(0.2 * S_for_psis_eval,
                                  3 * sqrt(S_for_psis_eval))) < 5
      if (no_psis_eval) {
        if (warn_psis_prj && getOption("projpred.warn_psis", TRUE)) {
          message(
            "Using standard importance sampling (SIS) due to a small number ",
            "of ", if (clust_used_eval) "clusters" else "draws", "."
          )
        }
        # Use loo::sis().
        # In principle, we could rely on loo::psis() here (because in such a
        # case, it would internally switch to SIS automatically), but using
        # loo::sis() explicitly is safer because if the loo package changes
        # its decision rule, we would get a mismatch between our customized
        # warning here and the IS method used by loo. See also loo issue
        # stan-dev/loo#227.
        importance_sampling_nm <- "sis"
      } else {
        # Use loo::psis().
        # Usually, we have a small number of projected draws here (400 by
        # default), which means that the 'loo' package will automatically
        # perform the regularization from Vehtari et al. (2024,
        # <https://jmlr.org/papers/v25/19-556.html>, appendix G).
        importance_sampling_nm <- "psis"
      }
      importance_sampling_func <- get(importance_sampling_nm,
                                      asNamespace("loo"))
      # (Without the diagnostics, all warnings are dropped, see above.)
      mssgs_warns_capt <- capt_mssgs_warns(
        sub_psisloo <- if (warn_psis_prj) {
          importance_sampling_func(lwref_lwdraws, cores = 1, r_eff = NA)
        } else {
          suppressWarnings(
            importance_sampling_func(lwref_lwdraws, cores = 1, r_eff = NA)
          )
        }
      )
      # Filter out Pareto k-value warnings (we throw a customized one instead):
      mssgs_warns_capt <- grep(
        "Some Pareto k diagnostic values are (too|slightly) high",
        mssgs_warns_capt, value = TRUE, invert = TRUE
      )
      if (warn_psis_prj && length(mssgs_warns_capt) > 0) {
        warning(mssgs_warns_capt)
      }

      if (warn_psis_prj && importance_sampling_nm == "psis") {
        pareto_k_eval <- loo::pareto_k_values(sub_psisloo)
        warn_pareto(
          pareto_k_eval, S = dim(sub_psisloo)[1], n = n,
          warn_txt = paste0(
            "Some (%d / %d) Pareto k's for the reference model's PSIS-LOO ",
            "weights given ", txt_clust_draws(clust_used_eval, nprjdraws_eval),
            " are > %s."
          )
        )
      }
      lw_sub <- weights(sub_psisloo)
      # The diagnostics of these weights, without the weights themselves.
      # loo::sis() gives no Pareto k values (its `pareto_k` values are 0):
      diag_eval <- sub_psisloo$diagnostics
      if (importance_sampling_nm == "sis") {
        diag_eval$pareto_k[] <- NA_real_
      }
      psis_eval_diagnostics <- structure(
        diag_eval, dims = dim(sub_psisloo), is_method = importance_sampling_nm
      )
    } else {
      lw_sub <- matrix(0, nrow = nrow(log_lik_ref), ncol = ncol(log_lik_ref))
    }
    sizes_eval <- seq_len(1 + length(search_path_fulldata$predictor_ranking))
    if (refmodel$family$for_latent) {
      # The response-scale part (see loo_oscale_block()), in blocks of
      # observations. The block results do not depend on the blocks, so with
      # parallel workers, the blocks run on the workers:
      oscale_blocks <- loo_oscale_blocks(
        refmodel = refmodel, inds = inds, sizes = sizes_eval,
        perf_eval_out = perf_eval_out, lw_sub = lw_sub,
        refdist_eval = refdist_eval, data_oscale_inds = data_oscale_inds,
        parallel = parallel
      )
    }
    for (k in sizes_eval) {
      # TODO: For consistency, replace `k` in this `for` loop by `j`.
      mu_k <- perf_eval_out[["mu_by_size"]][[k]]
      if (is.null(mu_k)) {
        # The submodel with all search terms gets the results of the reference
        # model below (see perf_eval()):
        next
      }
      log_lik_sub <- perf_eval_out[["lppd_by_size"]][[k]]
      loo_sub[[k]][inds] <- apply(log_lik_sub + lw_sub, 2, log_sum_exp)
      if (refmodel$family$for_latent) {
        loo_sub_oscale[[k]][inds] <- oscale_blocks$loo[[k]]
        mu_oscale_k <- oscale_blocks$mu[[k]]
        if (is.matrix(mu_oscale_k)) {
          for (cat_idx in seq_len(ncol(mu_oscale_k))) {
            mu_sub_oscale[[k]][inds + (cat_idx - 1L) * n] <-
              mu_oscale_k[, cat_idx]
          }
        } else {
          mu_sub_oscale[[k]][inds] <- mu_oscale_k
        }
      }
      for (run_index in seq_along(inds)) {
        i_flx <- inds[run_index]
        run_index_flx <- run_index
        if (!is.null(refmodel$family$cats) && !refmodel$family$for_latent) {
          i_flx <- i_flx + (seq_along(refmodel$family$cats) - 1L) * n
          run_index_flx <- run_index_flx +
            (seq_along(refmodel$family$cats) - 1L) * nloo
        }
        mu_sub[[k]][i_flx] <- mu_k[run_index_flx, , drop = FALSE] %*%
          exp(lw_sub[, run_index])
      }
    }
    verb_out("-----", verbose = verbose)
    # Needed for cutting off post-processed results later:
    prv_len_rk <- length(search_path_fulldata$predictor_ranking)
  } else {
    ## Case `validate_search = TRUE` ------------------------------------------

    search_out_rks_was_null <- is.null(search_out_rks)
    if (search_out_rks_was_null) {
      refdist_sel <- get_refdist(refmodel, ndraws = ndraws,
                                 nclusters = nclusters)
    } else {
      refdist_sel <- NULL
    }
    cl_sel <- refdist_sel$cl
    if (refit_prj) {
      refdist_pred <- get_refdist(refmodel, ndraws = ndraws_pred,
                                  nclusters = nclusters_pred)
    } else {
      refdist_pred <- NULL
    }
    cl_pred <- refdist_pred$cl

    if (verbose) {
      if (refit_prj) {
        vtxt_clust_used_eval <- refdist_pred[["clust_used"]]
        vtxt_nprjdraws_eval <- refdist_pred[["nprjdraws"]]
      } else {
        # NOTE: `!refit_prj` cannot occur in combination with
        # `!search_out_rks_was_null`, so it is correct and safe to use
        # `refdist_sel` here.
        vtxt_clust_used_eval <- refdist_sel[["clust_used"]]
        vtxt_nprjdraws_eval <- refdist_sel[["nprjdraws"]]
      }
      verb_out("-----\nRunning ",
               if (!search_out_rks_was_null) {
                 ""
               } else {
                 paste0(method, " search with ",
                        txt_clust_draws(refdist_sel[["clust_used"]],
                                        refdist_sel[["nprjdraws"]]),
                        " and ")
               },
               "the performance evaluation with ",
               txt_clust_draws(vtxt_clust_used_eval, vtxt_nprjdraws_eval),
               " (`refit_prj = ", refit_prj, "`) for each of the `nloo = ",
               nloo, "` LOO-CV folds separately ...")
    }
    # `lw_i` is column `inds[run_index]` of `lw`. `rk` is element `run_index`
    # of `search_out_rks`, or `NULL` for a new search. So the parallel workers
    # get only the parts of their folds, not all of `lw` and
    # `search_out_rks`:
    one_obs <- function(run_index,
                        lw_i,
                        rk,
                        verbose_obs = max(verbose - 1L, 0L),
                        ...) {
      # Observation index:
      i <- inds[run_index]
      # In the parallel case, `refmodel` has no copies of `mu` in `mu_offs`
      # and `eta` (see refmodel_for_folds()):
      refmodel <- refmodel_restore_draws(refmodel)

      # For (extra-)verbose mode:
      vtxt_obs_i <- paste0(
        "for LOO-CV fold ", run_index, " out of `nloo = ", nloo, "` ",
        "(", round(100 * run_index / nloo), " %) ",
        if (nloo < n) {
          paste0("(this is observation ", i, ") ")
        } else {
          ""
        }
      )

      # Run the search with the reweighted clusters (or thinned draws) (so the
      # *reweighted* fitted response values from the reference model act as
      # artifical response values in the projection (or L1-penalized
      # projection)).  As in K-fold CV, the left-out observation is not used
      # in the projections of its fold; it is used only for the evaluation
      # (via `refmodel_fulldata`):
      refmodel_fold <- refmodel
      refmodel_fold$wobs[i] <- 0
      perturb_failed <- FALSE
      if (!search_out_rks_was_null) {
        search_path <- list(predictor_ranking = rk)
      } else {
        # The search of fold i uses random observation weights and reference
        # draws shifted toward the posterior under these weights. The
        # performance evaluation below uses `refmodel_fold`, without weights.
        refmodel_search <- refmodel_fold
        if (is.finite(perturb_alpha)) {
          refmodel_search <- perturb_refmodel(
            refmodel_fold, i = i, ll = perturb_ll, lw_i = lw_i,
            alpha = perturb_alpha, eta_range = perturb_eta_range,
            seed = as.integer((as.numeric(perturb_seed) + i) %%
                                .Machine$integer.max)
          )
          perturb_failed <- is.null(refmodel_search)
          if (perturb_failed) {
            # The shifted draws are not finite, so search without the weights.
            refmodel_search <- refmodel_fold
          }
        }
        search_path <- .select(
          refmodel = refmodel_search, ndraws = ndraws, nclusters = nclusters,
          reweighting_args = list(cl_ref = cl_sel, wdraws_ref = exp(lw_i)),
          method = method, nterms_max = nterms_max, penalty = penalty,
          verbose = verbose_obs, verbose_line_length = 3,
          verbose_txt_add = vtxt_obs_i, search_control = search_control,
          search_terms = search_terms, est_runtime = FALSE,
          # The evaluation uses the search fits only with `refit_prj = FALSE`:
          return_outdmins = !refit_prj, search_screen = search_screen,
          skip_full = full_ref, ndraws_kl = ndraws_pred, ...,
          # (no error call: the folds can run on parallel workers)
          call = NULL
        )
      }

      # Run the performance evaluation for the submodels along the predictor
      # ranking:
      check_fold_full(full_ref, search_path$predictor_ranking, search_terms)
      perf_eval_out <- perf_eval(
        search_path = search_path, refmodel = refmodel_fold,
        refit_prj = refit_prj, ndraws = ndraws_pred, nclusters = nclusters_pred,
        reweighting_args = list(cl_ref = cl_pred, wdraws_ref = exp(lw_i)),
        refmodel_fulldata = refmodel,
        indices_test = i, verbose = verbose_obs, verbose_line_length = 3,
        verbose_txt_add = vtxt_obs_i, full_ref = full_ref, ce_full = FALSE, ...
      )

      # The submodels along the full-data predictor ranking, evaluated in the
      # same way. Where the first terms of both rankings are the same set, the
      # submodels and so the results are the same, so only the other sizes are
      # projected:
      # (With `refit_prj = FALSE`, the L1 search gives the submodels of the L1
      # path, which are not projections, so there are no such results.)
      summaries_sub_fd <- NULL
      if (!is.null(rk_fulldata) && (refit_prj || method != "L1")) {
        rk_i <- search_path[["predictor_ranking"]]
        rk_fd <- utils::head(rk_fulldata, length(rk_i))
        if (length(rk_fd) != length(rk_i)) {
          stop("Unexpected length of the full-data predictor ranking. Please ",
               "notify the package maintainer.")
        }
        # the sizes where the two rankings give other submodels (other sets of
        # terms)
        sizes_fd <- which(!vapply(seq_along(rk_fd), function(k) {
          setequal(rk_i[seq_len(k)], rk_fd[seq_len(k)])
        }, logical(1)))
        summaries_sub_fd <- perf_eval_out[["sub_summaries"]]
        if (length(sizes_fd) > 0) {
          search_path_fd <- list(predictor_ranking = rk_fd)
          if (!refit_prj) {
            # project with the (reweighted) draws of the search of this fold
            search_path_fd$p_sel <- search_path$p_sel
            search_path_fd$outdmins <- vector("list", length(rk_fd) + 1L)
          }
          eval_fd <- function(...) {
            perf_eval(
              search_path = search_path_fd, nterms = sizes_fd,
              refmodel = refmodel_fold, refit_prj = refit_prj,
              ndraws = ndraws_pred, nclusters = nclusters_pred,
              reweighting_args = list(cl_ref = cl_pred,
                                      wdraws_ref = exp(lw_i)),
              refmodel_fulldata = refmodel, indices_test = i,
              verbose = verbose_obs, verbose_line_length = 3,
              verbose_txt_add = paste0(
                vtxt_obs_i, "along the full-data predictor ranking "
              ),
              full_ref = full_ref, ce_full = FALSE, ...
            )
          }
          # With `refit_prj = FALSE`, the projections use the fitting arguments
          # of the search, as the submodels of the forward search do:
          perf_eval_fd <- if (refit_prj) {
            eval_fd(...)
          } else {
            eval_fd(search_control = search_control, ...)
          }
          summaries_sub_fd[sizes_fd + 1L] <- perf_eval_fd[["sub_summaries"]]
        }
      }

      return(nlist(predictor_ranking = search_path[["predictor_ranking"]],
                   summaries_sub = perf_eval_out[["sub_summaries"]],
                   summaries_sub_fd,
                   clust_used_eval = perf_eval_out[["clust_used"]],
                   nprjdraws_eval = perf_eval_out[["nprjdraws"]],
                   perturb_failed))
    }
    # The parallel workers get one_obs() with its enclosing environment, so
    # keep only the objects that one_obs() uses:
    one_obs <- fun_with_objs(one_obs, c(
      "cl_pred", "cl_sel", "full_ref", "inds", "method", "n", "nclusters",
      "nclusters_pred", "ndraws", "ndraws_pred", "nloo", "nterms_max",
      "penalty", "perturb_alpha", "perturb_ll", "perturb_eta_range",
      "perturb_seed", "refit_prj", "refmodel", "rk_fulldata", "search_control",
      "search_out_rks_was_null", "search_screen", "search_terms", "verbose"
    ))
    if (!parallel) {
      # Sequential case. Each fold gets its own RNG stream, as in the
      # parallel case:
      if (verbose == 1L) {
        pb <- utils::txtProgressBar(min = 0, max = nloo, style = 3, initial = 0,
                                    file = stderr())
      }
      res_cv <- seq_lapply_rng(length(inds), function(run_index) {
        if (verbose == 1L) {
          on.exit(utils::setTxtProgressBar(pb, run_index))
        }
        one_obs(run_index, lw_i = lw[, inds[run_index]],
                rk = search_out_rks[[run_index]], ...)
      })
      if (verbose == 1L) {
        close(pb)
      }
    } else {
      # Parallel case. The workers get a copy of the reference model without
      # its fits (see refmodel_for_folds()), and each fold gets its own RNG
      # stream. Without parallel workers (par_backend() then gives `NULL` and
      # a warning), par_lapply() runs the folds in this R session, with the
      # same results:
      assign("refmodel", refmodel_for_folds(refmodel),
             envir = environment(one_obs))
      args_obs <- lapply(seq_along(inds), function(run_index) {
        list(run_index = run_index, lw_i = lw[, inds[run_index]],
             rk = search_out_rks[[run_index]])
      })
      res_cv <- par_lapply(args_obs, call_with_args, .fun = one_obs,
                           verbose_obs = FALSE, ..., .backend = par_backend(),
                           .rng = TRUE, .progress = verbose > 0)
    }
    n_perturb_failed <- sum(vapply(res_cv, "[[", logical(1), "perturb_failed"))
    if (n_perturb_failed > 0) {
      warning("In ", n_perturb_failed, " LOO fold(s), the weight perturbation ",
              "gave non-finite reference draws, so these folds searched ",
              "without it. A larger `loo_perturb_alpha` may avoid this.")
    }
    # For storing the fold-wise predictor rankings:
    predictor_ranking_mat <- matrix(nrow = n, ncol = nterms_max)
    # Needed for checking that the length of the predictor ranking is the same
    # across all CV folds and for cutting off post-processed results later:
    prv_len_rk <- NULL
    # For checking that `clust_used_eval` is the same across all CV folds (and
    # also for storing it):
    clust_used_eval <- NULL
    # For checking that `nprjdraws_eval` is the same across all CV folds (and
    # also for storing it):
    nprjdraws_eval <- NULL
    for (run_index in seq_along(inds)) {
      i <- inds[run_index]

      summaries_sub <- res_cv[[run_index]][["summaries_sub"]]
      i_aug <- i
      if (!is.null(refmodel$family$cats)) {
        i_aug <- i_aug + (seq_along(refmodel$family$cats) - 1L) * n
      }
      i_flx <- i_aug
      if (refmodel$family$for_latent && !is.null(refmodel$family$cats)) {
        i_flx <- i
      }
      for (k in seq_along(summaries_sub)) {
        if (is.null(summaries_sub[[k]])) {
          # The submodel with all search terms (see perf_eval()):
          next
        }
        loo_sub[[k]][i] <- summaries_sub[[k]]$lppd
        mu_sub[[k]][i_flx] <- summaries_sub[[k]]$mu
        if (!is.null(summaries_sub[[k]]$oscale)) {
          loo_sub_oscale[[k]][i] <- summaries_sub[[k]]$oscale$lppd
          mu_sub_oscale[[k]][i_aug] <- summaries_sub[[k]]$oscale$mu
        }
      }
      # The same for the submodels along the full-data predictor ranking (in
      # place, without a function call, so that the vectors are not copied):
      summaries_sub_fd <- res_cv[[run_index]][["summaries_sub_fd"]]
      has_fd <- has_fd || !is.null(summaries_sub_fd)
      for (k in seq_along(summaries_sub_fd)) {
        smmry_k <- summaries_sub_fd[[k]]
        if (is.null(smmry_k)) {
          next
        }
        store_fd$loo[[k]][i] <- smmry_k$lppd
        store_fd$mu[[k]][i_flx] <- smmry_k$mu
        if (!is.null(smmry_k$oscale)) {
          store_fd$loo_oscale[[k]][i] <- smmry_k$oscale$lppd
          store_fd$mu_oscale[[k]][i_aug] <- smmry_k$oscale$mu
        }
      }

      rk_i <- res_cv[[run_index]][["predictor_ranking"]]
      if (is.null(prv_len_rk)) {
        prv_len_rk <- length(rk_i)
      } else if (getOption("projpred.additional_checks", FALSE)) {
        stopifnot(identical(length(rk_i), prv_len_rk))
      }
      predictor_ranking_mat[i, seq_along(rk_i)] <- rk_i

      if (is.null(clust_used_eval)) {
        clust_used_eval <- res_cv[[run_index]][["clust_used_eval"]]
      } else if (getOption("projpred.additional_checks", FALSE)) {
        stopifnot(identical(res_cv[[run_index]][["clust_used_eval"]],
                            clust_used_eval))
      }
      if (is.null(nprjdraws_eval)) {
        nprjdraws_eval <- res_cv[[run_index]][["nprjdraws_eval"]]
      } else if (getOption("projpred.additional_checks", FALSE)) {
        stopifnot(identical(res_cv[[run_index]][["nprjdraws_eval"]],
                            nprjdraws_eval))
      }
    }
    verb_out("-----", verbose = verbose)
  }

  ## Post-processing --------------------------------------------------------

  # Submodel predictive performance. `store` is a list with the pointwise
  # results of each size: elements `loo` and `mu` (and, for the latent
  # projection, `loo_oscale` and `mu_oscale`), as `store_fd`:
  summ_from_store <- function(store) {
    lapply(seq_len(prv_len_rk + 1L), function(k) {
      summ_k <- list(lppd = store$loo[[k]], mu = store$mu[[k]])
      if (refmodel$family$for_latent) {
        summ_k$oscale <- list(lppd = store$loo_oscale[[k]],
                              mu = store$mu_oscale[[k]])
      }
      return(summ_k)
    })
  }
  store_sub <- list(loo = loo_sub, mu = mu_sub)
  if (refmodel$family$for_latent) {
    store_sub$loo_oscale <- loo_sub_oscale
    store_sub$mu_oscale <- mu_sub_oscale
  }
  summ_sub <- summ_from_store(store_sub)

  # Reference model predictive performance:
  if (has_grp && getOption("projpred.mlvl_pred_new", FALSE)) {
    # Need to use `mlvl_allrandom = TRUE` (`refmodel$mu_offs` is based on
    # `mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)`):
    eta_offs_mlvlRan <- refmodel$ref_predfun(refmodel$fit, excl_offs = FALSE)
    mu_offs_mlvlRan <- refmodel$family$linkinv(eta_offs_mlvlRan)
  } else {
    mu_offs_mlvlRan <- refmodel$mu_offs
  }
  mu_ref <- as.vector(do.call(rbind, lapply(seq_len(n), function(i) {
    # For the augmented-data projection, `mu_offs_mlvlRan` is an augmented-rows
    # matrix whereas the columns of `lw` refer to the original (non-augmented)
    # observations. Since `i` refers to the columns of `lw` (we have
    # `n == ncol(lw)`), the indices for `mu_offs_mlvlRan` need to be adapted:
    i_aug <- i
    if (!is.null(refmodel$family$cats)) {
      i_aug <- i_aug + (seq_along(refmodel$family$cats) - 1L) * n
    }
    i_flx <- i_aug
    if (refmodel$family$for_latent && !is.null(refmodel$family$cats)) {
      i_flx <- i
    }
    return(as.vector(mu_offs_mlvlRan[i_flx, , drop = FALSE] %*% exp(lw[, i])))
  })))
  mu_ref <- structure(
    mu_ref,
    ndiscrete = attr(mu_offs_mlvlRan, "ndiscrete"),
    class = sub("augmat", "augvec", oldClass(mu_offs_mlvlRan), fixed = TRUE)
  )
  if (refmodel$family$for_latent) {
    loglik_lat <- t(refmodel$family$ll_fun(
      mu_offs_mlvlRan, refmodel$dis, refmodel$y, refmodel$wobs
    ))
    lppd_ref <- apply(loglik_lat + lw, 2, log_sum_exp)
  } else {
    if (has_grp && getOption("projpred.mlvl_pred_new", FALSE)) {
      # Need to use `mlvl_allrandom = TRUE` (`loo_ref_oscale` is based on
      # `mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)`):
      # `eta` as in `loglik_forPSIS`:
      loglik_mlvlRan <- t(refmodel$family$ll_fun(
        mu_offs_mlvlRan, refmodel$dis, refmodel$y, refmodel$wobs,
        eta = eta_offs_mlvlRan
      ))
      lppd_ref <- apply(loglik_mlvlRan + lw, 2, log_sum_exp)
    } else {
      lppd_ref <- loo_ref_oscale
    }
  }
  summ_ref <- list(lppd = lppd_ref, mu = mu_ref)
  if (refmodel$family$for_latent) {
    if (has_grp && getOption("projpred.mlvl_pred_new", FALSE)) {
      # Need to use `mlvl_allrandom = TRUE` (`mu_offs_oscale` is based on
      # `mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)`):
      mu_offs_mlvlRan_oscale <- call_oscale(
        refmodel$family$latent_ilink,
        t(mu_offs_mlvlRan), cl_ref = seq_along(refmodel$wdraws_ref),
        wdraws_ref = refmodel$wdraws_ref, data_oscale = data_oscale_all
      )
      mu_offs_mlvlRan_oscale_odim <- mu_offs_mlvlRan_oscale
      mu_offs_mlvlRan_oscale <- latent_epred_apply(
        refmodel$family, mu_offs_mlvlRan_oscale, dis = refmodel$dis,
        cl_ref = seq_along(refmodel$wdraws_ref),
        wdraws_ref = refmodel$wdraws_ref, data_oscale = data_oscale_all
      )
      if (length(dim(mu_offs_mlvlRan_oscale)) == 3) {
        mu_offs_mlvlRan_oscale <- arr2augmat(mu_offs_mlvlRan_oscale,
                                             margin_draws = 1)
      }
    } else {
      mu_offs_mlvlRan_oscale <- mu_offs_oscale
    }
    mu_ref_oscale <- as.vector(do.call(rbind, lapply(seq_len(n), function(i) {
      i_aug <- i
      if (!is.null(refmodel$family$cats)) {
        i_aug <- i_aug + (seq_along(refmodel$family$cats) - 1L) * n
      }
      if (inherits(mu_offs_mlvlRan_oscale, "augmat")) {
        return(as.vector(mu_offs_mlvlRan_oscale[i_aug, , drop = FALSE] %*%
                           exp(lw[, i])))
      } else {
        # In principle, we could use the same code for averaging across the
        # draws as above in the `augmat` case. However, that would require
        # `mu_offs_mlvlRan_oscale <- t(mu_offs_mlvlRan_oscale)` beforehand, so
        # the following should be more efficient:
        return(exp(lw[, i]) %*% mu_offs_mlvlRan_oscale[, i_aug, drop = FALSE])
      }
    })))
    mu_ref_oscale <- structure(
      mu_ref_oscale,
      ndiscrete = attr(mu_offs_mlvlRan_oscale, "ndiscrete"),
      class = sub("augmat", "augvec", oldClass(mu_offs_mlvlRan_oscale),
                  fixed = TRUE)
    )
    if (has_grp && getOption("projpred.mlvl_pred_new", FALSE)) {
      # Need to use `mlvl_allrandom = TRUE` (`loo_ref_oscale` is based on
      # `mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)`):
      loglik_mlvlRan <- call_oscale(
        refmodel$family$latent_ll_oscale,
        mu_offs_mlvlRan_oscale_odim, dis = refmodel$dis,
        y_oscale = refmodel$y_oscale, wobs = refmodel$wobs,
        cens = eval_el2_not_null(attr(refmodel$family$latent_ll_oscale,
                                      "cens_var"),
                                 refmodel$fetch_data()),
        cl_ref = seq_along(refmodel$wdraws_ref),
        wdraws_ref = refmodel$wdraws_ref, data_oscale = data_oscale_all
      )
      lppd_ref_oscale <- apply(loglik_mlvlRan + lw, 2, log_sum_exp)
    } else {
      lppd_ref_oscale <- loo_ref_oscale
    }
    summ_ref$oscale <- list(lppd = lppd_ref_oscale, mu = mu_ref_oscale)
  }

  # The submodels along the full-data predictor ranking (validated folds):
  summ_sub_fd <- if (has_fd) summ_from_store(store_fd)

  if (full_ref) {
    # The submodel with all search terms gives the results of the reference
    # model (see full_size_ref_ok()):
    summ_sub[prv_len_rk + 1L] <- list(summ_ref)
    if (has_fd) {
      summ_sub_fd[prv_len_rk + 1L] <- list(summ_ref)
    }
  }

  # Combined submodel and reference model predictive performance:
  summaries <- list(sub = summ_sub, ref = summ_ref)
  summaries_fulldata_path <- if (has_fd) list(sub = summ_sub_fd, ref = summ_ref)

  if (!validate_search) {
    out_list <- nlist(ce = perf_eval_out[["ce"]])
  } else {
    out_list <- nlist(predictor_ranking_cv = predictor_ranking_mat[
      , seq_len(prv_len_rk), drop = FALSE
    ])
  }
  out_list <- c(out_list,
                nlist(summaries, summaries_fulldata_path,
                      y_wobs_test = as.data.frame(refmodel[nms_y_wobs_test()]),
                      clust_used_eval, nprjdraws_eval, inds, loo_ref,
                      psis_eval_diagnostics, ref_parts))
  return(out_list)
}

# The number of Pareto k values above the threshold of warn_pareto() in the
# `vsel` object `object`: for the PSIS-LOO weights of the reference model
# (`ref`) and for these weights of the projected draws or clusters of the
# performance evaluation (`eval`). Each element is a vector with elements
# `n_high`, `n` and `threshold`, or `NULL` without the diagnostics (for example
# for K-fold CV, for standard importance sampling or for a `vsel` object of an
# older projpred version).
pareto_k_high <- function(object) {
  count_high <- function(pareto_k, S) {
    threshold <- .ps_khat_threshold(S)
    return(c(n_high = sum(pareto_k > threshold, na.rm = TRUE),
             n = length(pareto_k), threshold = threshold))
  }
  out <- list(ref = NULL, eval = NULL)
  loo_ref <- object[["loo_ref"]]
  if (!is.null(loo_ref)) {
    out$ref <- count_high(loo::pareto_k_values(loo_ref),
                          S = attr(loo_ref, "dims")[1])
  }
  diag_eval <- object[["psis_eval_diagnostics"]]
  if (!is.null(diag_eval) && identical(attr(diag_eval, "is_method"), "psis")) {
    out$eval <- count_high(diag_eval$pareto_k, S = attr(diag_eval, "dims")[1])
  }
  return(out)
}

# Warns if some of the Pareto k values `pareto_k` (estimated from `S` draws)
# are above the threshold for `S` draws. `warn_txt` is the sprintf() format for
# the number of these k values, `n` and the threshold.
warn_pareto <- function(pareto_k, S, n, warn_txt) {
  if (!getOption("projpred.warn_psis", TRUE)) return()
  khat_threshold <- .ps_khat_threshold(S)
  n_high <- sum(pareto_k > khat_threshold)
  if (n_high == 0) return()
  warning(sprintf(warn_txt, n_high, n, as.character(round(khat_threshold, 2))),
          call. = FALSE)
  return()
}

#' Pareto-smoothing k-hat threshold
#'
#' The threshold of posterior::ps_khat_threshold(), capped at 0.7 as in the loo
#' package (which does not export its version). With more draws, the estimates
#' can have a small probability of a large error also for k > 0.7, but it is
#' difficult to get accurate MCSE estimates, because the bias dominates.
#' @param S sample size
#' @param ... unused
#' @return threshold
#' @noRd
.ps_khat_threshold <- function(S, ...) {
  min(posterior::ps_khat_threshold(S), 0.7)
}

# K-fold CV ---------------------------------------------------------------

kfold_varsel <- function(refmodel, method, nterms_max, ndraws, nclusters,
                         ndraws_pred, nclusters_pred, refit_prj, penalty,
                         verbose, search_control, K, cvfits, validate_search,
                         search_path_fulldata, search_terms, search_out_rks,
                         parallel, search_screen = NULL, full_ref = FALSE,
                         ..., call = rlang::caller_env()) {
  # Fetch the K reference model fits (or fit them now if not already done) and
  # create objects of class `refmodel` from them (and also store the `omitted`
  # indices):
  list_cv <- get_kfold(refmodel, K = K, cvfits = cvfits, verbose = verbose,
                       call = call)
  K <- length(list_cv)
  # (more than one predicted dpar, see `R/dpars.R`)
  if (!all(vapply(list_cv, function(fold) {
    identical(fold$refmodel$dpars, refmodel$dpars)
  }, logical(1)))) {
    rlang::abort(paste0(
      "The reference model objects of the CV folds (see argument ",
      "`cvrefbuilder` of init_refmodel()) must have the same predicted ",
      "distributional parameters (argument `dpars`) as the full-data ",
      "reference model."
    ), call = call)
  }

  search_out_rks_was_null <- is.null(search_out_rks)
  if (search_out_rks_was_null) {
    search_out_rks <- replicate(K, NULL, simplify = FALSE)
  }

  if (refmodel$family$for_latent) {
    # Need to set the latent response values in `refmodel$y` to `NA`s because
    # `refmodel$y` resulted from applying `colMeans(posterior_linpred())` to the
    # original (full-data) reference model fit, so using the `fold$omitted`
    # subset of `refmodel$y` as (latent) response values in fold k of K would
    # induce a dependency between training and test data:
    refmodel$y <- rep(NA, refmodel$nobs)
  }
  y_wobs_test <- as.data.frame(refmodel[nms_y_wobs_test()])

  if (verbose) {
    # Here in kfold_varsel(), we have no get_refdist() (or get_p_clust()) output
    # available, so use clust_info() as a workaround:
    clust_info_sel <- clust_info(
      ndraws = ndraws,
      nclusters = nclusters,
      S = length(refmodel$wdraws_ref)
    )
    vtxt_clust_used_sel <- clust_info_sel[["clust_used"]]
    vtxt_nprjdraws_sel <- clust_info_sel[["nprjdraws"]]
    if (refit_prj) {
      clust_info_eval <- clust_info(
        ndraws = ndraws_pred,
        nclusters = nclusters_pred,
        S = length(refmodel$wdraws_ref)
      )
      vtxt_clust_used_eval <- clust_info_eval[["clust_used"]]
      vtxt_nprjdraws_eval <- clust_info_eval[["nprjdraws"]]
    } else {
      # NOTE: `!refit_prj` cannot occur in combination with
      # `!search_out_rks_was_null || !validate_search`, so it is correct and
      # safe to use `vtxt_clust_used_sel` and `vtxt_nprjdraws_sel` here.
      vtxt_clust_used_eval <- vtxt_clust_used_sel
      vtxt_nprjdraws_eval <- vtxt_nprjdraws_sel
    }
    verb_out("-----\nRunning ",
             if (!search_out_rks_was_null || !validate_search) {
               ""
             } else {
               paste0(method, " search with ",
                      txt_clust_draws(vtxt_clust_used_sel, vtxt_nprjdraws_sel),
                      " and ")
             },
             "the performance evaluation with ",
             txt_clust_draws(vtxt_clust_used_eval, vtxt_nprjdraws_eval),
             " (`refit_prj = ", refit_prj, "`) for each of the K = ", K,
             " CV folds separately ...")
  }
  one_fold <- function(fold,
                       rk,
                       k,
                       verbose_fold = max(verbose - 1L, 0L),
                       ...) {
    # In the parallel case, `refmodel` and `fold$refmodel` have no copies of
    # `mu` in `mu_offs` and `eta` (see refmodel_for_folds()):
    refmodel <- refmodel_restore_draws(refmodel)
    fold$refmodel <- refmodel_restore_draws(fold$refmodel)
    # For (extra-)verbose mode:
    vtxt_fold_k <- paste0("for CV fold ", k, " out of K = ", K, " (",
                          round(100 * k / K), " %) ")

    # Run the search for the current fold:
    if (!validate_search) {
      search_path <- search_path_fulldata
    } else if (!search_out_rks_was_null) {
      search_path <- list(predictor_ranking = rk)
    } else {
      search_path <- .select(
        refmodel = fold$refmodel, ndraws = ndraws, nclusters = nclusters,
        method = method, nterms_max = nterms_max, penalty = penalty,
        verbose = verbose_fold, verbose_line_length = 3,
        verbose_txt_add = vtxt_fold_k, search_control = search_control,
        search_terms = search_terms, est_runtime = FALSE,
        # The evaluation uses the search fits only with `refit_prj = FALSE`:
        return_outdmins = !refit_prj, search_screen = search_screen,
        skip_full = full_ref, ndraws_kl = ndraws_pred, ...,
        # (no error call: the folds can run on parallel workers)
        call = NULL
      )
    }

    # Run the performance evaluation for the submodels along the predictor
    # ranking:
    check_fold_full(full_ref, search_path$predictor_ranking, search_terms)
    perf_eval_out <- perf_eval(
      search_path = search_path, refmodel = fold$refmodel,
      refit_prj = refit_prj, ndraws = ndraws_pred, nclusters = nclusters_pred,
      refmodel_fulldata = refmodel, indices_test = fold$omitted,
      verbose = verbose_fold, verbose_line_length = 3,
      verbose_txt_add = vtxt_fold_k, full_ref = full_ref, ce_full = FALSE, ...
    )

    # Performance evaluation for the reference model of the current fold
    # (`fold$eta_test` holds its predictions for the left-out observations;
    # with more than one predicted dpar, a list, see `R/dpars.R`):
    mu_dpars_test <- NULL
    if (is.list(fold$eta_test)) {
      mu_dpars_test <- fold$eta_test
      fold$eta_test <- fold$eta_test[["mu"]]
    }
    mu_test <- fold$refmodel$family$linkinv(fold$eta_test)
    if (!is.null(mu_dpars_test)) {
      mu_dpars_test[["mu"]] <- mu_test
    }
    summaries_ref <- weighted_summary_means(
      y_wobs_test = y_wobs_test[fold$omitted, , drop = FALSE],
      data_aux_test = refmodel$fetch_data(obs = fold$omitted),
      family = fold$refmodel$family,
      wdraws = fold$refmodel$wdraws_ref,
      mu = mu_test,
      dis = fold$refmodel$dis,
      cl_ref = seq_along(fold$refmodel$wdraws_ref),
      # The linear predictor gives the exact log-likelihood where the inverse
      # link clamps `mu_test` (as in `loglik_forPSIS` of loo_ref_parts()):
      eta = if (!fold$refmodel$family$for_latent) fold$eta_test,
      mu_dpars = mu_dpars_test
    )
    summaries_sub <- perf_eval_out[["sub_summaries"]]
    if (full_ref) {
      # The submodel with all search terms gives the results of the reference
      # model of the fold (see full_size_ref_ok()):
      summaries_sub[length(summaries_sub)] <- list(summaries_ref)
    }

    return(nlist(predictor_ranking = search_path[["predictor_ranking"]],
                 summaries_sub,
                 summaries_ref, clust_used_eval = perf_eval_out[["clust_used"]],
                 nprjdraws_eval = perf_eval_out[["nprjdraws"]]))
  }
  # The parallel workers get one_fold() with its enclosing environment, so
  # keep only the objects that one_fold() uses (in particular not `list_cv`;
  # each task gets only its folds):
  one_fold <- fun_with_objs(one_fold, c(
    "K", "full_ref", "method", "nclusters", "nclusters_pred", "ndraws",
    "ndraws_pred",
    "nterms_max", "penalty", "refit_prj", "refmodel", "search_control",
    "search_out_rks_was_null", "search_path_fulldata", "search_screen",
    "search_terms", "validate_search", "verbose", "y_wobs_test"
  ))
  # The folds need the reference model fits only for the predictions of the
  # fold reference models for the left-out observations, so compute these
  # here (also in the sequential case, so that both cases use the random
  # numbers in the same way). In the parallel case, the workers then get the
  # fold reference models and the full-data reference model without their
  # fits (see refmodel_for_folds()), and the formulas of the fold reference
  # models without the other objects of their environments (see
  # formula_for_folds()):
  list_cv <- lapply(list_cv, function(fold) {
    # (With more than one predicted dpar, the list of the latent predictions
    # of all dpars, see `R/dpars.R`. The `ref_predfun` of a `datafit` has no
    # argument `dpar`.)
    newdata_test <- refmodel$fetch_data(obs = fold$omitted)
    if (n_dpars(fold$refmodel) > 1L) {
      fold$eta_test <- fold$refmodel$ref_predfun(
        fold$refmodel$fit, newdata = newdata_test, excl_offs = FALSE,
        dpar = "all"
      )
    } else {
      fold$eta_test <- fold$refmodel$ref_predfun(
        fold$refmodel$fit, newdata = newdata_test, excl_offs = FALSE
      )
    }
    if (parallel) {
      fold$refmodel <- refmodel_for_folds(
        fold$refmodel, formula_env = environment(refmodel$formula)
      )
    }
    return(fold)
  })
  if (parallel) {
    assign("refmodel", refmodel_for_folds(refmodel),
           envir = environment(one_fold))
  }
  if (!parallel) {
    # Sequential case. Each fold gets its own RNG stream, as in the parallel
    # case:
    if (verbose == 1L) {
      pb <- utils::txtProgressBar(min = 0, max = K, style = 3, initial = 0,
                                  file = stderr())
    }
    res_cv <- seq_lapply_rng(K, function(k) {
      if (verbose == 1L) {
        on.exit(utils::setTxtProgressBar(pb, k))
      }
      one_fold(fold = list_cv[[k]], rk = search_out_rks[[k]], k = k, ...)
    })
    if (verbose == 1L) {
      close(pb)
    }
  } else {
    # Parallel case. Each fold gets its own RNG stream. Without parallel
    # workers (par_backend() then gives `NULL` and a warning), par_lapply()
    # runs the folds in this R session, with the same results:
    args_folds <- lapply(seq_len(K), function(k) {
      list(fold = list_cv[[k]], rk = search_out_rks[[k]], k = k)
    })
    res_cv <- par_lapply(args_folds, call_with_args, .fun = one_fold,
                         verbose_fold = FALSE, ..., .backend = par_backend(),
                         .rng = TRUE, .progress = verbose > 0)
  }
  verb_out("-----", verbose = verbose)
  predictor_ranking_cv <- do.call(rbind,
                                  lapply(res_cv, "[[", "predictor_ranking"))
  clust_used_eval <- element_unq(res_cv, nm = "clust_used_eval")
  nprjdraws_eval <- element_unq(res_cv, nm = "nprjdraws_eval")

  # Handle the submodels' performance evaluation results:
  sub_foldwise <- lapply(res_cv, "[[", "summaries_sub")
  sub_foldwise <- simplify2array(sub_foldwise, higher = FALSE, except = NULL)
  sub <- apply(sub_foldwise, 1, rbind2list)
  idxs_sorted_by_fold <- unlist(lapply(list_cv, function(fold) {
    fold$omitted
  }))
  idxs_sorted_by_fold_aug <- idxs_sorted_by_fold
  if (!is.null(refmodel$family$cats)) {
    idxs_sorted_by_fold_aug <- idxs_sorted_by_fold_aug + rep(
      (seq_along(refmodel$family$cats) - 1L) * refmodel$nobs,
      each = length(idxs_sorted_by_fold_aug)
    )
  }
  idxs_sorted_by_fold_flx <- idxs_sorted_by_fold_aug
  if (refmodel$family$for_latent && !is.null(refmodel$family$cats)) {
    idxs_sorted_by_fold_flx <- idxs_sorted_by_fold
  }
  sub <- lapply(sub, function(summ) {
    summ$mu <- summ$mu[order(idxs_sorted_by_fold_flx)]
    summ$lppd <- summ$lppd[order(idxs_sorted_by_fold)]

    if (!is.null(summ$oscale)) {
      summ$oscale$mu <- summ$oscale$mu[order(idxs_sorted_by_fold_aug)]
      summ$oscale$lppd <- summ$oscale$lppd[order(idxs_sorted_by_fold)]
    }
    return(summ)
  })

  # Handle the reference model's performance evaluation results:
  ref <- rbind2list(lapply(res_cv, "[[", "summaries_ref"))
  ref$mu <- ref$mu[order(idxs_sorted_by_fold_flx)]
  ref$lppd <- ref$lppd[order(idxs_sorted_by_fold)]
  if (!is.null(ref$oscale)) {
    ref$oscale$mu <- ref$oscale$mu[order(idxs_sorted_by_fold_aug)]
    ref$oscale$lppd <- ref$oscale$lppd[order(idxs_sorted_by_fold)]
  }

  if (!validate_search) {
    out_list <- list()
  } else {
    out_list <- nlist(predictor_ranking_cv)
  }
  out_list <- c(out_list,
                nlist(summaries = nlist(sub, ref), y_wobs_test, clust_used_eval,
                      nprjdraws_eval))
  return(out_list)
}

# Refit the reference model K times (once for each fold; `cvfun` case) or fetch
# the K reference model fits if already computed (`cvfits` case). This function
# will return a list of length K, where each element is a list with elements
# `refmodel` (output of init_refmodel()) and `omitted` (vector of indices of
# those observations which were left out for the corresponding fold).
get_kfold <- function(refmodel, K, cvfits, verbose,
                      call = rlang::caller_env()) {
  if (is.null(cvfits)) {
    if (!is.null(refmodel$cvfun)) {
      # In this case, cvfun() provided (and `cvfits` not), so run cvfun() now.
      if (verbose && !inherits(refmodel, "datafit")) {
        verb_out("-----\nRefitting the reference model K = ", K, " times ",
                 "(using the fold-wise training data) ...")
      }
      folds <- cv_folds(refmodel$nobs, K = K,
                        seed = sample.int(.Machine$integer.max, 1))
      if (getOption("projpred.warn_kfold_refits", TRUE)) {
        cvfits <- refmodel$cvfun(folds)
      } else {
        cvfits <- suppressWarnings(refmodel$cvfun(folds))
      }
      verb_out("-----", verbose = verbose)
    } else {
      rlang::abort(paste0(
        "For a reference model which is not of class `datafit`, either ",
        "`cvfits` or `cvfun` needs to be provided for K-fold CV (see ",
        "`?init_refmodel`)."
      ), call = call)
    }
  } else {
    folds <- attr(cvfits, "folds")
  }
  stopifnot(!is.null(folds))
  return(lapply(seq_len(K), function(k) {
    cvfit <- cvfits[[k]]
    # Add the omitted observation indices for this fold (and the fold index `k`
    # itself):
    omitted_idxs <- which(folds == k)
    if (is.list(cvfit)) {
      cvfit$omitted <- omitted_idxs
      cvfit$projpred_k <- k
    } else {
      attr(cvfit, "omitted") <- omitted_idxs
      attr(cvfit, "projpred_k") <- k
    }
    return(list(refmodel = refmodel$cvrefbuilder(cvfit),
                omitted = omitted_idxs))
  }))
}

#' Create `cvfits` from `cvfun`
#'
#' A helper function that can be used to create input for
#' [cv_varsel.refmodel()]'s argument `cvfits` by running first [cv_folds()] and
#' then the reference model object's `cvfun` (see [init_refmodel()]). This is
#' helpful if \eqn{K}-fold CV is run multiple times based on the same \eqn{K}
#' reference model refits.
#'
#' @param object An object of class `refmodel` (returned by [get_refmodel()] or
#'   [init_refmodel()]) or an object that can be passed to argument `object` of
#'   [get_refmodel()].
#' @param K Number of folds. Must be at least 2 and not exceed the number of
#'   observations. Ignored if `folds` is not `NULL`.
#' @param folds Either `NULL` for determining the CV folds automatically via
#'   [cv_folds()] (using argument `K`) or a numeric (in fact, integer) vector
#'   giving the fold index for each observation. In the latter case, argument
#'   `K` is ignored.
#' @param seed Pseudorandom number generation (PRNG) seed by which the same
#'   results can be obtained again if needed. Passed to argument `seed` of
#'   [set.seed()], but can also be `NA` to not call [set.seed()] at all. If not
#'   `NA`, then the PRNG state is reset (to the state before calling
#'   [run_cvfun()]) upon exiting [run_cvfun()].
#' @param ... For [run_cvfun.default()]: Arguments passed to [get_refmodel()].
#'   For [run_cvfun.refmodel()]: ignored. A name close to an argument of
#'   [run_cvfun()] (a misspelled argument) gives a warning.
#'
#' @return An object that can be used as input for [cv_varsel.refmodel()]'s
#'   argument `cvfits`.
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
#' # Define the reference model object explicitly (not really necessary here
#' # because the get_refmodel() call is quite fast in this example, but in
#' # general, this approach is faster than defining the reference model object
#' # multiple times implicitly):
#' ref <- get_refmodel(fit)
#'
#' # Run the reference model object's `cvfun` (with a small value for `K`, but
#' # only for the sake of speed in this example; this is not recommended in
#' # general):
#' cv_fits <- run_cvfun(ref, K = 2, seed = 184)
#'
#' # Run cv_varsel() (with L1 search and small values for `nterms_max` and
#' # `nclusters_pred`, but only for the sake of speed in this example; this is
#' # not recommended in general) and use `cv_fits` there:
#' cvvs_L1 <- cv_varsel(ref, method = "L1", cv_method = "kfold",
#'                      cvfits = cv_fits, nterms_max = 3, nclusters_pred = 10,
#'                      seed = 5555)
#' # Now see, for example, `?print.vsel`, `?plot.vsel`, `?suggest_size.vsel`,
#' # and `?ranking` for possible post-processing functions.
#'
#' # The purpose of run_cvfun() is to create an object that can be used in
#' # multiple cv_varsel() calls, e.g., to check the sensitivity to the search
#' # method (L1 or forward):
#' cvvs_fw <- cv_varsel(ref, method = "forward", cv_method = "kfold",
#'                      cvfits = cv_fits, nterms_max = 3, nclusters = 5,
#'                      nclusters_pred = 10, seed = 5555)
#'
#' # Stratified K-fold CV is straightforward:
#' n_strat <- 3L
#' set.seed(692)
#' # Some example strata:
#' strat_fac <- sample(paste0("lvl", seq_len(n_strat)), size = nrow(dat_gauss),
#'                     replace = TRUE,
#'                     prob = diff(c(0, pnorm(seq_len(n_strat - 1L) - 0.5), 1)))
#' table(strat_fac)
#' # Use loo::kfold_split_stratified() to create the folds vector:
#' folds_strat <- loo::kfold_split_stratified(K = 2, x = strat_fac)
#' table(folds_strat, strat_fac)
#' # Call run_cvfun(), but this time with argument `folds` instead of `K` (here,
#' # specifying argument `seed` would not be necessary because of the set.seed()
#' # call above, but we specify it nonetheless for the sake of generality):
#' cv_fits_strat <- run_cvfun(ref, folds = folds_strat, seed = 391)
#' # Now use `cv_fits_strat` analogously to `cv_fits` from above.
#'
#' @export
run_cvfun <- function(object, ...) {
  UseMethod("run_cvfun")
}

#' @rdname run_cvfun
#' @export
run_cvfun.default <- function(object, ...) {
  refmodel <- with_error_call(get_refmodel(object, ...),
                              from = c("get_refmodel", "init_refmodel"))
  return(run_cvfun(refmodel, ...))
}

#' @rdname run_cvfun
#' @export
run_cvfun.refmodel <- function(object,
                               K = if (!inherits(object, "datafit")) 5 else 10,
                               folds = NULL, seed = NA, ...) {
  warn_unused_dots("run_cvfun()", names(formals(run_cvfun.refmodel)), ...,
                   strict = FALSE, passes = FALSE)
  if (is.null(object$cvfun)) {
    rlang::abort(paste0(
      "The reference model has no `cvfun` (see argument `cvfun` of ",
      "init_refmodel())."
    ))
  }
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
  # (after set.seed(): `folds` can be an expression that uses the PRNG)
  if (is.null(folds)) {
    validate_num_folds(K, object$nobs)
  } else if (!is.numeric(folds) || length(folds) != object$nobs ||
             anyNA(folds) || any(folds < 1) ||
             any(folds != round(folds))) {
    rlang::abort(paste0(
      "`folds` must be `NULL` or a vector of ", object$nobs, " fold ",
      "indices (whole numbers larger than or equal to 1), one per ",
      "observation."
    ))
  }

  refmodel <- object

  if (is.null(folds)) {
    folds <- cv_folds(refmodel$nobs, K = K)
  }
  if (getOption("projpred.warn_kfold_refits", TRUE)) {
    cvfits <- refmodel$cvfun(folds)
  } else {
    cvfits <- suppressWarnings(refmodel$cvfun(folds))
  }
  return(structure(cvfits, folds = folds))
}
