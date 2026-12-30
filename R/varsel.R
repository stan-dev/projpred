#' Run search and performance evaluation without cross-validation
#'
#' Run the *search* part and the *evaluation* part for a projection predictive
#' variable selection. The search part determines the predictor ranking (also
#' known as solution path), i.e., the best submodel for each submodel size
#' (number of predictor terms). The evaluation part determines the predictive
#' performance of the submodels along the predictor ranking. A special method is
#' [varsel.vsel()] which re-uses the search results from an earlier
#' [varsel()] (or [cv_varsel()]) run (see section "Speed" of the main vignette).
#'
#' @param object An object of class `refmodel` (returned by [get_refmodel()] or
#'   [init_refmodel()]) or an object that can be passed to argument `object` of
#'   [get_refmodel()].
#' @param d_test A `list` of the structure outlined in section "Argument
#'   `d_test`" below, providing test data for evaluating the predictive
#'   performance of the submodels as well as of the reference model. If `NULL`,
#'   the training data is used.
#' @param method The method for the search part. Possible options are
#'   `"forward"` for forward search and `"L1"` for L1 search. See also section
#'   "Details" below.
#' @param refit_prj For the evaluation part, should the projections onto the
#' submodels along the predictor ranking be performed again using `ndraws_pred`
#' draws or `nclusters_pred` clusters (`TRUE`) or should their projections from
#' the search part, which used `ndraws` draws or `nclusters` clusters, be re-used
#' (`FALSE`)?
#' @param ndraws Number of posterior draws used in the search part. Ignored
#'   with a warning if `nclusters` is not `NULL` (the default is 20) or in case
#'   of L1 search (because L1 search always uses a single cluster). To use
#'   `ndraws`, set `nclusters = NULL`. If both (`nclusters` and `ndraws`) are
#'   `NULL`, the number of posterior draws from the reference model is used for
#'   `ndraws`. See also section "Details" below.
#' @param nclusters Number of clusters of posterior draws used in the search
#'   part. Ignored in case of L1 search (because L1 search always uses a single
#'   cluster). For the meaning of `NULL`, see argument `ndraws`. See also
#'   section "Details" below.
#' @param ndraws_pred Only relevant if `refit_prj` is `TRUE`. Number of
#'   posterior draws used in the evaluation part. Ignored if `nclusters_pred` is
#'   not `NULL`. If both (`nclusters_pred` and `ndraws_pred`) are `NULL`, the
#'   number of posterior draws from the reference model is used for
#'   `ndraws_pred`. See also section "Details" below. For a latent reference
#'   model with more than one predicted distributional parameter (argument
#'   `dpars` of [init_refmodel()]), the search and the evaluation also use
#'   `ndraws_pred` for the number of reference model draws of the KL criterion
#'   (see argument `latent_kl_oscale` of [extend_family()]), also if
#'   `refit_prj` is `FALSE` or `nclusters_pred` is not `NULL`.
#' @param nclusters_pred Only relevant if `refit_prj` is `TRUE`. Number of
#'   clusters of posterior draws used in the evaluation part. For the meaning of
#'   `NULL`, see argument `ndraws_pred`. See also section "Details" below.
#' @param nterms_max Maximum submodel size (number of predictor terms) up to
#'   which the search is continued. If `NULL`, then `min(19, D)` is used where
#'   `D` is the number of terms in the reference model (or in `search_terms`, if
#'   supplied). Note that `nterms_max` does not count the intercept, so use
#'   `nterms_max = 0` for the intercept-only model. (Correspondingly, `D` above
#'   does not count the intercept.) If the search reaches the submodel with all
#'   search terms and these are all terms of the reference model, this submodel
#'   gets the predictive performance of the reference model, without a
#'   projection (see section "Submodel with all terms of the reference model" in
#'   [projpred-package]).
#' @param penalty Only relevant for L1 search. A numeric vector determining the
#'   relative penalties or costs for the predictors. A value of `0` means that
#'   those predictors have no cost and will therefore be selected first, whereas
#'   `Inf` means those predictors will never be selected. If `NULL`, then `1` is
#'   used for each predictor.
#' @param search_control A `list` of "control" arguments (i.e., tuning
#'   parameters) for the search. In case of forward search, these arguments are
#'   passed to the divergence minimizer (see argument `div_minimizer` of
#'   [init_refmodel()] as well as section "Draw-wise divergence minimizers" of
#'   [projpred-package]). In case of forward search, `NULL` causes `...` to be
#'   used not only for the performance evaluation, but also for the search. In
#'   case of L1 search, possible arguments are:
#'   * `lambda_min_ratio`: Ratio between the smallest and largest lambda in the
#'   L1-penalized search (default: `1e-5`). This parameter essentially
#'   determines how long the search is carried out, i.e., how large submodels
#'   are explored. No need to change this unless the program gives a warning
#'   about this.
#'   * `nlambda`: Number of values in the lambda grid for L1-penalized search
#'   (default: `150`). No need to change this unless the program gives a warning
#'   about this.
#'   * `thresh`: Convergence threshold when computing the L1 path (default:
#'   `1e-6`). Usually, there is no need to change this.
#' @param search_terms Only relevant for forward search. A custom character
#'   vector of predictor term blocks to consider for the search. Section
#'   "Details" below describes more precisely what "predictor term block" means.
#'   The intercept (`"1"`) is always included internally via `union()`, so
#'   there's no difference between including it explicitly or omitting it. The
#'   default `search_terms` considers all the terms in the reference model's
#'   formula and, for each smooth term, the linear terms of its variables
#'   (except the factor of a factor smooth) and its `by` factor. A smooth term
#'   can enter the search only after or together with those linear terms of
#'   its variables (including the factor of a factor smooth and the `by`
#'   factor) that are search terms without a smooth term; the smooth term then
#'   adds the nonlinear part. To search a smooth term without its linear terms,
#'   leave these linear terms out of `search_terms`. If a linear term of custom
#'   `search_terms` can enter the search only after a smooth term that contains
#'   it, where it adds nothing, the forward search drops it from the elements
#'   that also have this smooth term, with a message. (A factor smooth contains
#'   only the linear term of its factor.) The same holds for a `mo()` term of
#'   the variable of the linear term if the submodels have an intercept.
#'   Element `args_search` of the output then holds the changed `search_terms`.
#' @param search_screen Only relevant for forward search. `NULL` (default) for
#'   the plain forward search, or a single positive integer m for a screened
#'   forward search: in each step, a cheap criterion ranks the candidates, and
#'   only the m best candidates get an exact projection. This reduces the
#'   number of projections from about p per step to at most m per step. The
#'   selected terms and their order can differ from those of the plain forward
#'   search. All screens need the default divergence minimizer. The criterion
#'   depends on the model:
#'   * Traditional projection with [binomial()] (logit link) or [poisson()]
#'   (log link) submodels without multilevel terms, additive terms and
#'   interactions with a factor: the score statistic of each candidate at the
#'   current submodel, which approximates the reduction of the KL divergence.
#'   The model matrix of the search terms must be possible to build (for
#'   example, no missing values and no zero-variance columns). With offsets,
#'   the score statistic uses the reference and submodel means with offsets.
#'   We recommend m = 3.
#'   * Augmented-data projection with the [brms::cumulative()] family (logit
#'   or probit link), without offsets, multilevel terms and additive terms,
#'   and with one model-matrix column per search term (for example, no
#'   factors with more than two levels): the reduction of a weighted residual
#'   sum of squares of the latent predictor. We recommend m = 10.
#'   * Latent projection with multilevel terms, without offsets and additive
#'   terms: the residual sum of squares of one [lme4::lmer()] fit per
#'   candidate to the mean latent predictor of the projected draws. We
#'   recommend m = 3.
#'
#'   In the other cases, `search_screen` is ignored and the plain forward
#'   search runs. For Gaussian submodels with
#'   the identity link, `search_screen` is ignored if projpred uses its
#'   cross-product forward search for them.
#' @param search_out Intended for internal use.
#' @param verbose A single integer value from the set \eqn{\{0, 1, 2, 3,
#'   4\}}{{0, 1, 2, 3, 4}} (for [varsel()], \eqn{3} and \eqn{4} have the same
#'   effect), indicating how much information (if any) to print out during the
#'   computations. Higher values indicate that more information should be
#'   printed, `0` deactivates the verbose mode. Internally, argument `verbose`
#'   is coerced to integer via `as.integer()`, so technically, a single logical
#'   value or a single numeric value work as well.
#' @param seed Pseudorandom number generation (PRNG) seed by which the same
#'   results can be obtained again if needed. Passed to argument `seed` of
#'   [set.seed()], but can also be `NA` to not call [set.seed()] at all. If not
#'   `NA`, then the PRNG state is reset (to the state before calling [varsel()])
#'   upon exiting [varsel()]. Here, `seed` is used for clustering the reference
#'   model's posterior draws (if `!is.null(nclusters)` or
#'   `!is.null(nclusters_pred)`) and for drawing new group-level effects when
#'   predicting from a multilevel submodel.
#' @param ... For [varsel.default()]: Arguments passed to [get_refmodel()] as
#'   well as to [varsel.refmodel()]. For [varsel.vsel()]: Arguments passed to
#'   [varsel.refmodel()]. For [varsel.refmodel()]: Arguments passed to the
#'   divergence minimizer (see argument `div_minimizer` of [init_refmodel()] as
#'   well as section "Draw-wise divergence minimizers" of [projpred-package])
#'   when refitting the submodels for the performance evaluation (if `refit_prj`
#'   is `TRUE`). A name close to an argument of [varsel()] (a misspelled
#'   argument) gives a warning.
#'
#' @details
#'
#' # Argument `d_test`
#'
#' If not `NULL`, then `d_test` needs to be a `list` with the following
#' elements:
#' * `data`: a `data.frame` containing the predictor variables for the test set.
#' In case of the latent projection, this `data.frame` is also used for
#' evaluating attribute `cens_var` of the `latent_ll_oscale` function, so if
#' `cens_var` is not `NULL`, `data` also needs to contain the data for the
#' variable from `cens_var`.
#' * `offset`: a numeric vector containing the offset values for the test set
#' (if there is no offset, use a vector of zeros).
#' * `weights`: a numeric vector containing the observation weights for the test
#' set (if there are no observation weights, use a vector of ones).
#' * `y`: a vector or a `factor` containing the response values for the test
#' set. In case of the latent projection, this has to be a vector containing the
#' *latent* response values, but it can also be a vector full of `NA`s if
#' latent-scale post-processing is not needed.
#' * `y_oscale`: Only needs to be provided in case of the latent projection
#' where this needs to be a vector or a `factor` containing the *original*
#' (i.e., non-latent) response values for the test set.
#'
#' @details Arguments `ndraws`, `nclusters`, `nclusters_pred`, and `ndraws_pred`
#'   are automatically truncated at the number of posterior draws in the
#'   reference model (which is `1` for `datafit`s). Using less draws or clusters
#'   in `ndraws`, `nclusters`, `nclusters_pred`, or `ndraws_pred` than posterior
#'   draws in the reference model may result in slightly inaccurate projection
#'   performance. Increasing these arguments affects the computation time
#'   linearly.
#'
#'   For argument `method`, there are some restrictions: For a reference model
#'   with multilevel or additive formula terms or a reference model set up for
#'   the augmented-data projection, only the forward search is available.
#'   Furthermore, argument `search_terms` requires a forward search to take
#'   effect.
#'
#'   L1 search is faster than forward search, but forward search may be more
#'   accurate. Furthermore, forward search may find a sparser model with
#'   comparable performance to that found by L1 search, but it may also
#'   overfit when more predictors are added. This overfit can be detected
#'   by running search validation (see [cv_varsel()]).
#'
#'   An L1 search may select an interaction term before all involved lower-order
#'   interaction terms (including main-effect terms) have been selected. In
#'   \pkg{projpred} versions > 2.6.0, the resulting predictor ranking is
#'   automatically modified so that the lower-order interaction terms come
#'   before this interaction term, but if this is conceptually undesired, choose
#'   the forward search instead.
#'
#'   The elements of the `search_terms` character vector don't need to be
#'   individual predictor terms. Instead, they can be building blocks consisting
#'   of several predictor terms connected by the `+` symbol. To understand how
#'   these building blocks work, it is important to know how \pkg{projpred}'s
#'   forward search works: It starts with an empty vector `chosen` which will
#'   later contain already selected predictor terms. Then, the search iterates
#'   over model sizes \eqn{j \in \{0, ..., J\}}{j = 0, ..., J} (with \eqn{J}
#'   denoting the maximum submodel size, not counting the intercept). The
#'   candidate models at model size \eqn{j} are constructed from those elements
#'   from `search_terms` which yield model size \eqn{j} when combined with the
#'   `chosen` predictor terms. Note that sometimes, there may be no candidate
#'   models for model size \eqn{j}. Also note that internally, `search_terms` is
#'   expanded to include the intercept (`"1"`), so the first step of the search
#'   (model size 0) always consists of the intercept-only model as the only
#'   candidate.
#'
#'   As a `search_terms` example, consider a reference model with formula `y ~
#'   x1 + x2 + x3`. Then, to ensure that `x1` is always included in the
#'   candidate models, specify `search_terms = c("x1", "x1 + x2", "x1 + x3",
#'   "x1 + x2 + x3")` (or, in a simpler way that leads to the same results,
#'   `search_terms = c("x1", "x1 + x2", "x1 + x3")`, for which helper function
#'   [force_search_terms()] exists; `search_terms = force_search_terms("x1")`
#'   takes the other terms from the reference model). This search would start
#'   with `y ~ 1` as the only candidate at model size 0. At model size 1,
#'   `y ~ x1` would be the only candidate. At model size 2, `y ~ x1 + x2` and
#'   `y ~ x1 + x3` would be the two candidates. At the last model size of 3,
#'   `y ~ x1 + x2 + x3` would be the only candidate. As another example, to
#'   exclude `x1` from the search, specify
#'   `search_terms = c("x2", "x3", "x2 + x3")` (or, in a simpler way
#'   that leads to the same results, `search_terms = c("x2", "x3")`).
#'
#'   The elements of `search_terms` are not exclusive alternatives. A
#'   candidate model consists of the `chosen` predictor terms and the terms of
#'   one element, so terms from different elements can be in the same
#'   submodel. For smooth terms, additional rules apply (see argument
#'   `search_terms`). For example, consider a reference model with formula `y ~
#'   x1 + x2 + x3 + x4` and `search_terms = c("x1 + x2", "x1 + x3", "x1 + x2 +
#'   x4")`. After `y ~ 1`, the candidates are `y ~ x1 + x2` and `y ~ x1 +
#'   x3`. If the search selects `x1 + x3`, the only candidate in the next step
#'   is `y ~ x1 + x3 + x2`. This candidate comes from element `"x1 + x2"`,
#'   because `x1` is already chosen. The only candidate in the step after that
#'   is `y ~ x1 + x3 + x2 + x4` (from element `"x1 + x2 + x4"`). The predictor
#'   ranking is then `x1 + x3`, `x2`, `x4`. If the search selects `x1 + x2`
#'   instead, the candidates in the next step are `y ~ x1 + x2 + x3` and
#'   `y ~ x1 + x2 + x4`, so `x3` is still possible. Thus, a search that
#'   selects either `x1 + x2 + x4` or `x1 + x3` (but not terms of both) is not
#'   possible with one `search_terms` vector. For this, run one search for each
#'   set of terms, for example with `search_terms = c("x1 + x2", "x1 + x2 +
#'   x4")` and with `search_terms = "x1 + x3"`.
#'
#' @return An object of class `vsel`. The elements of this object are not meant
#'   to be accessed directly but instead via helper functions (see the main
#'   vignette and [projpred-package]). Exceptions are elements `loo_ref` and
#'   `psis_eval_diagnostics` of a [cv_varsel()] result (see section "Details"
#'   of [cv_varsel()]).
#'
#' @seealso [cv_varsel()]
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
#' # Now see, for example, `?print.vsel`, `?plot.vsel`, `?suggest_size.vsel`,
#' # and `?ranking` for possible post-processing functions.
#'
#' @export
varsel <- function(object, ...) {
  UseMethod("varsel")
}

#' @rdname varsel
#' @export
varsel.default <- function(object, ...) {
  refmodel <- with_error_call(get_refmodel(object, ...),
                              from = c("get_refmodel", "init_refmodel"))
  return(do.call("varsel", c(list(quote(refmodel)),
                             dots_after_refmodel(list(...)))))
}

#' @rdname varsel
#' @export
varsel.vsel <- function(object, ...) {
  arg_nms_internal <- c("method", "ndraws", "nclusters", "nterms_max",
                        "search_control", "penalty", "search_terms",
                        "search_screen")
  arg_nms_internal_used <- intersect(arg_nms_internal, ...names())
  n_arg_nms_internal_used <- length(arg_nms_internal_used)
  if (n_arg_nms_internal_used > 0) {
    rlang::abort(paste0(
      "Argument", if (n_arg_nms_internal_used > 1) "s" else "", " ",
      paste(paste0("`", arg_nms_internal_used, "`"), collapse = ", "), " ",
      "cannot be specified in this case because varsel.vsel() specifies ",
      if (n_arg_nms_internal_used > 1) "them" else "it", " ", "internally."
    ))
  }
  return(varsel(
    object = get_refmodel(object),
    method = object[["args_search"]][["method"]],
    ndraws = object[["args_search"]][["ndraws"]],
    nclusters = object[["args_search"]][["nclusters"]],
    nterms_max = object[["args_search"]][["nterms_max"]],
    search_control = object[["args_search"]][["search_control"]],
    penalty = object[["args_search"]][["penalty"]],
    search_terms = object[["args_search"]][["search_terms"]],
    search_screen = object[["args_search"]][["search_screen"]],
    search_out = list(search_path = object[["search_path"]]),
    ...
  ))
}

#' @rdname varsel
#' @export
varsel.refmodel <- function(
    object,
    d_test = NULL,
    method = "forward",
    ndraws = NULL,
    nclusters = 20,
    ndraws_pred = 400,
    nclusters_pred = NULL,
    refit_prj = !inherits(object, "datafit"),
    nterms_max = NULL,
    verbose = getOption("projpred.verbose", as.integer(interactive())),
    search_control = NULL,
    penalty = NULL,
    search_terms = NULL,
    search_screen = NULL,
    search_out = NULL,
    seed = NA,
    ...
) {
  # A new record of the fallbacks of the monotonic projection (see
  # mo_smooth_fallback()):
  mo_fallback_message(start = TRUE)
  stop_defunct_args("varsel()", args_search_control(), ...)
  warn_old_options()
  warn_unused_dots("varsel()", names(formals(varsel.refmodel)), ...,
                   strict = FALSE)
  check_args_vsel(ndraws = ndraws, nclusters = nclusters,
                  ndraws_pred = ndraws_pred, nclusters_pred = nclusters_pred,
                  refit_prj = refit_prj, nterms_max = nterms_max,
                  verbose = verbose, search_terms = search_terms,
                  search_control = search_control, penalty = penalty)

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

  # (after set.seed(): `d_test` can be an expression that uses the PRNG)
  check_d_test(d_test, refmodel = object)

  refmodel <- object
  # (more than one predicted dpar, see `R/dpars.R`)
  check_multi_dpar_search(refmodel, method = method, d_test = d_test)

  # Parse arguments:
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

  # Pre-process `d_test`:
  if (is.null(d_test)) {
    d_test <- list(type = "train", data = NULL, offset = refmodel$offset,
                   weights = refmodel$wobs, y = refmodel$y,
                   y_oscale = refmodel$y_oscale)
  } else {
    d_test$type <- "test_hold-out"
    if (!refmodel$family$for_latent) {
      d_test$y_oscale <- d_test$y
    }
    d_test <- d_test[nms_d_test()]
    invisible(lapply(setNames(nm = setdiff(nms_d_test(), c("y", "y_oscale"))),
                     function(d_nm) na.fail(d_test[[d_nm]])))
    hasNA_y_test <- is.na(d_test[["y"]])
    if (any(hasNA_y_test)) {
      stopifnot(all(hasNA_y_test))
    }
    hasNA_y_oscale_test <- is.na(d_test[["y_oscale"]])
    if (any(hasNA_y_oscale_test)) {
      stopifnot(all(hasNA_y_oscale_test))
    }
    if (length(d_test[["weights"]]) != nrow(d_test[["data"]])) {
      rlang::abort(paste0(
        "Element `d_test$weights` needs to have length equal to the number ",
        "of test observations."
      ))
    }
    if (length(d_test[["offset"]]) != nrow(d_test[["data"]])) {
      rlang::abort(paste0(
        "Element `d_test$offset` needs to have length equal to the number ",
        "of test observations."
      ))
    }
    if (refmodel$family$for_augdat) {
      d_test$y <- as.factor(d_test$y)
      if (!all(levels(d_test$y) %in% refmodel$family$cats)) {
        rlang::abort(paste0(
          "The levels of the response variable (after coercing it to a ",
          "`factor`) have to be a subset of `family$cats`. Either modify ",
          "`d_test$y` accordingly or see the documentation for ",
          "extend_family()'s argument `augdat_y_unqs` to solve this."
        ))
      }
      # Re-assign the original levels because some levels might be missing:
      d_test$y <- factor(d_test$y, levels = refmodel$family$cats)
    } else if (refmodel$family$for_latent) {
      if (is.null(refmodel$family$cats) &&
          (is.factor(d_test$y_oscale) || is.character(d_test$y_oscale) ||
           is.logical(d_test$y_oscale))) {
        rlang::abort(paste0(
          "If the original (i.e., non-latent) response is `factor`-like, ",
          "`family$cats` must not be `NULL`. See the documentation for ",
          "extend_family()'s argument `latent_y_unqs` to solve this."
        ))
      }
      if (!is.null(refmodel$family$cats)) {
        d_test$y_oscale <- as.factor(d_test$y_oscale)
        if (!all(levels(d_test$y_oscale) %in% refmodel$family$cats)) {
          rlang::abort(paste0(
            "The levels of the response variable (after coercing it to a ",
            "`factor`) have to be a subset of `family$cats`. Either modify ",
            "`d_test$y_oscale` accordingly or see the documentation for ",
            "extend_family()'s argument `latent_y_unqs` to solve this."
          ))
        }
        # Re-assign the original levels because some levels might be missing:
        d_test$y_oscale <- factor(d_test$y_oscale,
                                  levels = refmodel$family$cats)
      }
    }
  }
  y_wobs_test <- setNames(
    as.data.frame(d_test[nms_y_wobs_test(wobs_nm = "weights")]),
    nms_y_wobs_test()
  )
  nobs_test <- nrow(y_wobs_test)

  # Run the search:
  if (!is.null(search_out)) {
    search_path <- search_out[["search_path"]]
  } else {
    search_path <- with_error_call(.select(
      refmodel = refmodel, ndraws = ndraws, nclusters = nclusters,
      method = method, nterms_max = nterms_max, penalty = penalty,
      verbose = verbose, search_control = search_control,
      search_terms = search_terms,
      search_terms_was_null = search_terms_was_null,
      search_screen = search_screen, skip_full = full_ref,
      ndraws_kl = ndraws_pred, ...
    ))
  }
  full_ref <- full_ref &&
    ranking_is_full(search_path$predictor_ranking, nterms_all)

  # "Run" the performance evaluation for the submodels along the predictor
  # ranking (in fact, we only prepare the performance evaluation by computing
  # precursor quantities, but for users, this difference is not perceivable):
  perf_eval_out <- with_error_call(perf_eval(
    search_path = search_path, refmodel = refmodel, refit_prj = refit_prj,
    ndraws = ndraws_pred, nclusters = nclusters_pred, indices_test = NULL,
    newdata_test = d_test$data, offset_test = d_test$offset,
    wobs_test = d_test$weights, y_test = d_test$y,
    y_oscale_test = d_test$y_oscale, verbose = verbose, full_ref = full_ref,
    ...
  ))

  # Predictive performance of the reference model:
  if (inherits(refmodel, "datafit")) {
    # In this case, there is no actual reference model, so we don't know how to
    # predict for actual new data.
    ref <- list(mu = rep(NA, nobs_test), lppd = rep(NA, nobs_test))
    if (refmodel$family$for_latent) {
      # In general, we could use `ref$oscale <- ref` here, but the case where
      # refmodel$family$latent_ilink() returns a 3-dimensional array (S x N x C)
      # needs special care.
      if (!is.null(refmodel$family$cats)) {
        mu_oscale <- structure(rep(NA,
                                   nobs_test * length(refmodel$family$cats)),
                               ndiscrete = length(refmodel$family$cats),
                               class = "augvec")
      } else {
        mu_oscale <- ref$mu
      }
      ref$oscale <- list(mu = mu_oscale, lppd = ref$lppd)
    }
  } else {
    # With more than one predicted dpar (only for the training data, see
    # check_multi_dpar_search()), the latent predictions of all of them:
    mu_dpars_test <- NULL
    if (d_test$type == "train") {
      if (formula_contains_group_terms(refmodel$formula) &&
          getOption("projpred.mlvl_pred_new", FALSE)) {
        # Need to use `mlvl_allrandom = TRUE` (`refmodel$mu_offs` is based on
        # `mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)`).
        # Each call draws new group-level effects, so all dpars come from one
        # call:
        eta_test <- refmodel$ref_predfun(
          refmodel$fit, excl_offs = FALSE,
          dpar = if (n_dpars(refmodel) > 1L) "all" else "mu"
        )
        if (is.list(eta_test)) {
          mu_dpars_test <- eta_test
          eta_test <- eta_test[["mu"]]
        }
        mu_test <- refmodel$family$linkinv(eta_test)
      } else {
        mu_test <- refmodel$mu_offs
        eta_test <- ref_eta_offs(refmodel)
        if (n_dpars(refmodel) > 1L) {
          mu_dpars_test <- lapply(dpar_preds_all(refmodel), "[[", "mu_offs")
        }
      }
      if (!is.null(mu_dpars_test)) {
        mu_dpars_test[["mu"]] <- mu_test
      }
    } else {
      newdata_for_ref <- d_test$data
      if (inherits(refmodel$fit, "stanreg") &&
          length(refmodel$fit$offset) > 0) {
        if ("projpred_internal_offs_stanreg" %in% names(newdata_for_ref)) {
          rlang::abort(paste0(
            "Need to write to column `projpred_internal_offs_stanreg` of ",
            "`d_test$data`, but that column already exists. Please rename ",
            "this column in `d_test$data` and try again."
          ))
        }
        newdata_for_ref$projpred_internal_offs_stanreg <- d_test$offset
      }
      eta_test <- refmodel$ref_predfun(refmodel$fit, newdata = newdata_for_ref,
                                       excl_offs = FALSE)
      mu_test <- refmodel$family$linkinv(eta_test)
    }
    ref <- weighted_summary_means(
      y_wobs_test = y_wobs_test,
      data_aux_test = d_test$data %||% refmodel$fetch_data(),
      family = refmodel$family, wdraws = refmodel$wdraws_ref, mu = mu_test,
      dis = refmodel$dis, cl_ref = seq_along(refmodel$wdraws_ref),
      # The linear predictor gives the exact log-likelihood where the inverse
      # link clamps `mu_test` (as in loo_varsel()):
      eta = eta_test, mu_dpars = mu_dpars_test
    )
  }
  sub <- perf_eval_out[["sub_summaries"]]
  if (full_ref) {
    # The submodel with all search terms gives the results of the reference
    # model (see full_size_ref_ok()):
    sub[length(sub)] <- list(ref)
  }

  # The object to be returned:
  vs <- nlist(refmodel,
              nobs_train = refmodel$nobs,
              search_path,
              predictor_ranking = search_path$predictor_ranking,
              predictor_ranking_cv = NULL,
              ce = perf_eval_out[["ce"]],
              type_test = d_test$type,
              y_wobs_test,
              nobs_test,
              summaries = nlist(sub, ref),
              summaries_fast = NULL,
              summaries_fulldata_path = NULL,
              loo_ref = NULL,
              psis_eval_diagnostics = NULL,
              nterms_all,
              nterms_max,
              full_ref,
              method,
              cv_method = NULL,
              nloo = NULL,
              loo_inds = NULL,
              K = NULL,
              validate_search = NULL,
              loo_perturb_alpha = NULL,
              ### Not set to `NULL` because in K-fold CV (relevant when using
              ### cv_varsel.vsel() based on this `vsel` object), `cvfits = NULL`
              ### would mean to use `cvfun`; instead, the default should be
              ### element `cvfits` from `refmodel`, so:
              cvfits = refmodel$cvfits,
              ###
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
              clust_used_search = search_path$p_sel$clust_used,
              clust_used_eval = perf_eval_out[["clust_used"]],
              nprjdraws_search = search_path$p_sel$nprjdraws,
              nprjdraws_eval = perf_eval_out[["nprjdraws"]],
              refit_prj,
              projpred_version = utils::packageVersion("projpred"))
  class(vs) <- "vsel"
  # The additive submodels with unconstrained projections of mo() terms (see
  # mo_smooth_fallback()):
  mo_fallback_message()

  return(vs)
}

# Workhorse function for the search
#
# @param reweighting_args If the projected draws (i.e., those obtained from
#   clustering or thinning) should be re-weighted (usually according to PSIS
#   weights), then this needs to be a `list` with elements `wdraws_ref` and
#   `cl_ref`. For these two elements, see the (internal) documentation of
#   weighted_summary_means().
# @param verbose_txt_add Passed to `...` of verb_out(), so character string(s)
#   to be included in the verbose message indicating the start of the search.
# For all other arguments, see the documentation of varsel().
#
# @return A list with elements `predictor_ranking` (the predictor ranking
#   resulting from the search, see `?ranking` for a formal definition),
#   `outdmins` (the submodel fits along the predictor ranking, with the number
#   of fits per model size being equal to the number of projected draws), and
#   `p_sel` (the output from get_refdist() for the search).
# @param skip_full A single logical value. `TRUE` means that the forward search
#   does not project onto the submodel with all search terms (its element of
#   `outdmins` is `NULL`). The caller sets this if `nterms_max` is the size of
#   that submodel and the submodel gets the results of the reference model (see
#   full_size_ref_ok()).
# @param ndraws_kl For more than one predicted dpar, the number of reference
#   model draws for the KL criterion of the search (the callers pass
#   `ndraws_pred`, see latent_kl_ce()), or `NULL` for all draws.
.select <- function(refmodel, ndraws, nclusters, reweighting_args = NULL,
                    method, nterms_max, penalty, verbose,
                    verbose_line_length = 5, verbose_txt_add = "",
                    search_control, return_outdmins = TRUE,
                    search_screen = NULL, skip_full = FALSE,
                    ndraws_kl = NULL, ..., call = rlang::caller_env()) {
  if (is.null(reweighting_args)) {
    if (!is.null(refmodel$draws_shift)) {
      # The shifted draws of perturb_refmodel(), which checked that they are
      # finite:
      refmodel <- perturb_draws(refmodel, refmodel$draws_shift)
      stopifnot(!is.null(refmodel))
      refmodel$draws_shift <- NULL
    }
    p_sel <- get_refdist(refmodel, ndraws = ndraws, nclusters = nclusters,
                         ndraws_kl = ndraws_kl)
  } else {
    # Reweight the clusters (or thinned draws) according to the PSIS weights.
    # With `draws_shift` (see perturb_refmodel()), get_p_clust() shifts the
    # draws. (The perturbation is off for more than one predicted dpar, see
    # loo_varsel().)
    stopifnot(n_dpars(refmodel) == 1L || is.null(refmodel$draws_shift))
    p_sel <- get_p_clust(
      family = refmodel$family, eta = refmodel$eta, mu = refmodel$mu,
      mu_offs = refmodel$mu_offs, dis = refmodel$dis,
      wdraws = reweighting_args$wdraws_ref, cl = reweighting_args$cl_ref,
      clust_used_forced = clust_info(
        ndraws = ndraws,
        nclusters = nclusters,
        S = length(refmodel$wdraws_ref)
      )[["clust_used"]],
      draws_shift = refmodel$draws_shift
    )
    # (the draws of the other dpars with the same weights, see `R/dpars.R`)
    p_sel <- p_ref_add_dpars(mo_add_cache(p_sel, refmodel), refmodel,
                             ndraws_kl = ndraws_kl)
  }

  verb_out(rep("-", verbose_line_length), "\nRunning ", method, " search ",
           verbose_txt_add, "with ",
           txt_clust_draws(p_sel[["clust_used"]], p_sel[["nprjdraws"]]),
           " ...", verbose = verbose)
  if (method == "L1") {
    search_path <- search_L1(
      p_ref = p_sel, refmodel = refmodel, nterms_max = nterms_max,
      penalty = penalty, search_control = search_control, call = call
    )
  } else if (method == "forward") {
    search_path <- search_forward(
      p_ref = p_sel, refmodel = refmodel, nterms_max = nterms_max,
      verbose = verbose, search_control = search_control,
      return_outdmins = return_outdmins, search_screen = search_screen,
      skip_full = skip_full, ...
    )
  }
  verb_out(rep("-", verbose_line_length), verbose = verbose)

  search_path$p_sel <- p_sel
  return(search_path)
}

# Stops if an argument that varsel() and cv_varsel() share has an invalid type
# or value. (parse_args_varsel() checks `method` and the combinations of the
# arguments.)
check_args_vsel <- function(ndraws, nclusters, ndraws_pred, nclusters_pred,
                            refit_prj, nterms_max, verbose, search_terms,
                            search_control, penalty,
                            call = rlang::caller_env()) {
  for (arg_nm in c("ndraws", "nclusters", "ndraws_pred", "nclusters_pred")) {
    rlang::check_number_whole(get(arg_nm), min = 1, allow_infinite = TRUE,
                              allow_null = TRUE, arg = arg_nm, call = call)
  }
  rlang::check_bool(refit_prj, call = call)
  rlang::check_number_whole(nterms_max, min = 0, allow_infinite = TRUE,
                            allow_null = TRUE, call = call)
  check_verbose(verbose, call = call)
  if (!is.null(search_terms) && !is.character(search_terms)) {
    rlang::stop_input_type(search_terms, "a character vector",
                           allow_null = TRUE, call = call)
  }
  if (anyNA(search_terms)) {
    rlang::abort("`search_terms` must not contain `NA`.", call = call)
  }
  if (!is.null(search_control) && !is.list(search_control)) {
    rlang::stop_input_type(search_control, "a list", allow_null = TRUE,
                           call = call)
  }
  if (!is.null(penalty) && !is.numeric(penalty)) {
    rlang::stop_input_type(penalty, "a numeric vector", allow_null = TRUE,
                           call = call)
  }
  if (anyNA(penalty) || any(penalty < 0)) {
    rlang::abort("`penalty` must not contain `NA` or negative values.",
                 call = call)
  }
  return(invisible(NULL))
}

# Stops if `d_test` of varsel() is not `NULL` or a list with the elements of
# section "Argument `d_test`" of the documentation of varsel().
check_d_test <- function(d_test, refmodel, call = rlang::caller_env()) {
  if (is.null(d_test)) {
    return(invisible(NULL))
  }
  if (!is.list(d_test) || is.data.frame(d_test)) {
    rlang::stop_input_type(d_test, "a list", allow_null = TRUE, call = call)
  }
  nms_req <- c("data", "offset", "weights", "y",
               if (refmodel$family$for_latent) "y_oscale")
  nms_miss <- setdiff(nms_req, names(d_test))
  if (length(nms_miss) > 0) {
    rlang::abort(paste0(
      "`d_test` lacks the element(s) ",
      paste0("`", nms_miss, "`", collapse = ", "), ". See section ",
      "\"Argument `d_test`\" of `?varsel`."
    ), call = call)
  }
  if (!is.data.frame(d_test$data)) {
    rlang::stop_input_type(d_test$data, "a data frame", arg = "d_test$data",
                           call = call)
  }
  return(invisible(NULL))
}

# Auxiliary function for parsing the arguments of varsel()
#
# The arguments specified by the user (or the function calling this function)
# are treated as they are, but if some are not given, then this function fills
# them in with the default values. The purpose of this function is to avoid
# repeating the same code both in varsel() and cv_varsel().
parse_args_varsel <- function(refmodel, method, refit_prj, nterms_max,
                              nclusters, search_terms, verbose,
                              search_screen = NULL, ndraws = NULL,
                              call = rlang::caller_env()) {
  search_terms_was_null <- is.null(search_terms)
  if (search_terms_was_null) {
    search_terms <- split_formula(refmodel$formula,
                                  data = refmodel$fetch_data())
  } else if (inherits(search_terms, "forced_search_terms")) {
    # force_search_terms() without `optional_terms`
    search_terms <- expand_forced_search_terms(
      search_terms,
      split_formula(refmodel$formula, data = refmodel$fetch_data()),
      call = call
    )
  }
  search_terms <- union("1", search_terms)
  has_group_features <- formula_contains_group_terms(refmodel$formula)
  has_additive_features <- formula_contains_additive_terms(refmodel$formula)

  rlang::check_string(method, call = call)
  if (identical(method, "l1")) {
    method <- toupper(method)
  }
  method <- rlang::arg_match(method, c("forward", "L1"), error_call = call)
  if (method == "L1") {
    if (has_group_features || has_additive_features) {
      rlang::abort(paste0(
        "L1 search is only supported for reference models without ",
        "multilevel and without additive (\"smoothing\") terms."
      ), call = call)
    }
    if (!search_terms_was_null) {
      warning("Argument `search_terms` only takes effect if ",
              "`method = \"forward\"`.")
    }
    if (refmodel$family$for_augdat) {
      rlang::abort(paste0(
        "Currently, the augmented-data projection may not be combined ",
        "with an L1 search."
      ), call = call)
    }
  }
  # User search terms can combine a smooth term with a `by` variable and a
  # group-level term that the reference model formula does not have together
  # (see check_smooth_by_data()). The submodels consist of search terms only.
  # (Before drop_unreachable_linear(), which also parses the terms.)
  if (method == "forward" && !search_terms_was_null) {
    trms_s <- setdiff(search_terms, "1")
    if (length(trms_s)) {
      trms_s <- extract_terms_response(
        as.formula(paste("~", paste(trms_s, collapse = " + "))),
        call = call
      )
      check_smooth_by_data(trms_s$additive_terms, data = NULL,
                           grp_terms = trms_s$group_terms, call = call)
    }
  }
  if (method == "forward" && !search_terms_was_null) {
    search_terms <- drop_unreachable_linear(search_terms)
  }
  # Unsupported cases of monotonic projections of mo() terms, before the
  # search starts:
  check_mo_monotone(refmodel, terms_ = search_terms, method = method,
                    call = call)

  rlang::check_number_whole(search_screen, min = 1,
                            max = as.double(.Machine$integer.max),
                            allow_null = TRUE, call = call)
  if (!is.null(search_screen)) {
    search_screen <- as.integer(search_screen)
    if (method != "forward") {
      message("Argument `search_screen` only takes effect if ",
              "`method = \"forward\"`.")
    }
  }

  stopifnot(!is.null(refit_prj))
  if (refit_prj && inherits(refmodel, "datafit")) {
    warning("For an `object` of class `datafit`, `refit_prj` is automatically ",
            "set to `FALSE`.")
    refit_prj <- FALSE
  }

  # A `datafit` has a single draw, so `ndraws` does not matter there:
  if (!is.null(ndraws) && !inherits(refmodel, "datafit")) {
    if (method == "L1") {
      warning("Argument `ndraws` is ignored because the L1 search always ",
              "uses a single cluster.", call. = FALSE)
    } else if (!is.null(nclusters)) {
      warning("Argument `ndraws` is ignored because argument `nclusters` is ",
              "not `NULL` (here: ", nclusters, "). To use `ndraws` draws in ",
              "the search, set `nclusters = NULL`.", call. = FALSE)
    }
  }

  if (method == "L1") {
    nclusters <- 1
  }

  if (!has_group_features &&
      getOption("projpred.warn_instable_projections", TRUE) &&
      method == "L1" &&
      refmodel$family$family %in% c("poisson", "negbinomial")) {
    fam_nm <- if (refmodel$family$family == "poisson") {
      "Poisson"
    } else {
      "negative binomial"
    }
    warning(
      "For non-multilevel ", fam_nm, " models, an L1 search based on the ",
      "traditional projection may be instable. The latent projection may be a ",
      "remedy. See section \"Troubleshooting\" of the main vignette for more ",
      "information."
    )
  }

  # The size of the largest submodel of the search (the submodel with all search
  # terms):
  nterms_all <- nterms_search_all(search_terms)
  if (is.null(nterms_max)) {
    nterms_max <- 19
    if (nterms_max < nterms_all &&
        getOption("projpred.mssg_cut_search", TRUE)) {
      message("Cutting off the search at size ", nterms_max, ". Use argument ",
              "`nterms_max` to customize this.")
    }
  }
  nterms_max <- min(nterms_all, nterms_max)

  # Whether the submodel with all search terms gets the results of the
  # reference model instead of a projection (see full_size_ref_ok()):
  full_ref <- nterms_max == nterms_all &&
    full_size_ref_ok(refmodel, search_terms = search_terms,
                     search_terms_was_null = search_terms_was_null)

  # The warning applies if the submodel with all search terms is reached, is
  # projected and has group-level terms:
  if (nterms_max == nterms_all && !full_ref &&
      formula_contains_group_terms(make_formula(search_terms)) &&
      mlvl_uses_lmer(search_terms, refmodel) &&
      getOption("projpred.warn_instable_projections", TRUE) &&
      (refmodel$family$family == "gaussian" || refmodel$family$for_latent)) {
    warning(
      warn_instable_full_text(), " If you experience these problems and may ",
      "refrain from the projection onto the full model, set `nterms_max` to ",
      "the size of the submodel with all search terms minus 1 (here: ",
      nterms_all - 1L, "; possibly accounting for submodel sizes skipped by ",
      "custom `search_terms`)."
    )
  }

  verbose <- as.integer(verbose)

  return(nlist(method, refit_prj, nterms_max, nclusters, search_terms,
               search_terms_was_null, nterms_all, verbose,
               search_screen, full_ref))
}

# Whether the submodel with all of the search terms `search_terms` gets the
# results of the reference model instead of a projection (global option
# `projpred.full_size_ref`, default `TRUE`). If this submodel has all terms of
# the reference model, its projection reproduces each projected reference draw
# (in the limit of a converged fit), so the reference model gives the results
# that this projection should give. The family and the link of the submodels
# are those of the reference model. This function cannot check whether a custom
# `ref_predfun` comes from `refmodel$formula`. A `datafit` has no reference
# predictions. With global option `projpred.mlvl_proj_ref_new`, the projection
# target has new group-level effects, which a submodel cannot reproduce.
full_size_ref_ok <- function(refmodel, search_terms, search_terms_was_null) {
  if (!isTRUE(getOption("projpred.full_size_ref", TRUE)) ||
      inherits(refmodel, "datafit")) {
    return(FALSE)
  }
  if (getOption("projpred.mlvl_proj_ref_new", FALSE) &&
      formula_contains_group_terms(refmodel$formula)) {
    return(FALSE)
  }
  if (search_terms_was_null) {
    return(TRUE)
  }
  terms_ref <- split_formula(refmodel$formula, data = refmodel$fetch_data())
  dmms <- refmodel$dbl_bar_dummies
  return(setequal(flat_term_labels(search_terms, dummies = dmms),
                  flat_term_labels(terms_ref, dummies = dmms)))
}

# Whether the predictor ranking `ranking` gives the submodel with all search
# terms (of size `nterms_all`, see nterms_search_all()).
ranking_is_full <- function(ranking, nterms_all) {
  return(count_terms_chosen(c("1", ranking)) - 1L == nterms_all)
}

# For a CV fold with `full_ref = TRUE` (see perf_eval()): checks that the
# ranking of the fold ends with the submodel with all of the search terms
# `search_terms`. The forward and the L1 search always reach it if
# `nterms_max` is its size.
check_fold_full <- function(full_ref, ranking, search_terms) {
  if (full_ref &&
      !ranking_is_full(ranking, nterms_search_all(search_terms))) {
    stop("The predictor ranking of a CV fold does not reach the submodel ",
         "with all search terms. Please notify the package maintainer.")
  }
  return(invisible(NULL))
}

# The cross-entropy `ce` of the projected reference draws `p_ref` with
# themselves, as init_submodl() computes it for a submodel fit. It is the `ce` of
# the submodel with all terms of the reference model (see full_size_ref_ok()).
ce_ref_self <- function(p_ref, refmodel) {
  if (n_dpars(refmodel) > 1L) {
    # (the KL criterion, see `R/dpars.R`)
    return(latent_kl_ce_self(p_ref, refmodel))
  }
  p_ref$mu <- p_ref$mu_offs
  ce <- refmodel$family$ce(p_ref, nlist(weights = refmodel$wobs),
                           list(mu = p_ref$mu_offs, dis = p_ref$dis))
  return(weighted.mean(ce, p_ref$wdraws_prj))
}

# The text of the warning about the projection onto the full Gaussian (or
# latent) multilevel model, used by varsel(), cv_varsel() and project(). If the
# submodel has all terms of the reference model, it can reproduce the reference
# model prediction of each projected draw or cluster. Then the residual SD of
# the lme4 fit goes to 0, and the fit has no finite optimum. For one
# group-level intercept term and q < n - p, the projected group-level SD goes
# to the root mean square of the centered group-level effects of that
# prediction times sqrt(q / (n - p)) (REML).
warn_instable_full_text <- function() {
  paste0(
    "In case of the Gaussian family (also in case of the latent projection) ",
    "and multilevel terms, the projection onto the full model can be ",
    "instable and even lead to an error, see GitHub issue #323. If the ",
    "submodel has all terms of the reference model, the projected ",
    "group-level standard deviation (SD) is also too small by a factor. For ",
    "one group-level intercept term with q levels (and no other group-level ",
    "or smooth terms), n observations, p population-level coefficients and ",
    "q < n - p, this factor is about sqrt(q / (n - p))."
  )
}
