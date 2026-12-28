#' Projection predictive feature selection
#'
#' @useDynLib projpred
#' @importFrom Rcpp sourceCpp
#'
#' @import stats
#' @import ggplot2
#' @importFrom rstantools posterior_linpred
#' @importFrom loo kfold
#' @importFrom methods as
#' @importFrom posterior as_draws as_draws_matrix
#'
#' @description
#'
#' The \R package \pkg{projpred} performs the projection predictive variable (or
#' "feature") selection for various regression models. We recommend to read the
#' `README` file (available with enhanced formatting
#' [online](https://mc-stan.org/projpred/)) and the main vignette (`topic =
#' "projpred"`, but also available
#' [online](https://mc-stan.org/projpred/articles/projpred.html)) before
#' continuing here.
#'
#' @details
#'
#' # Terminology
#'
#' Throughout the whole package documentation, we use the term "submodel" for
#' all kinds of candidate models onto which the reference model is projected.
#' For custom reference models, the candidate models don't need to be actual
#' *sub*models of the reference model, but in any case (even for custom
#' reference models), the candidate models are always actual *sub*models of the
#' full [`formula`] used by the search procedure. In this regard, it is correct
#' to speak of *sub*models, even in case of a custom reference model.
#'
#' The following model type abbreviations will be used at multiple places
#' throughout the documentation: GLM (generalized linear model), GLMM
#' (generalized linear multilevel---or "mixed"---model), GAM (generalized
#' additive model), and GAMM (generalized additive multilevel---or
#' "mixed"---model). Note that the term "generalized" includes the Gaussian
#' family as well.
#'
#' # Draw-wise divergence minimizers
#'
#' For the projection of the reference model onto a submodel, \pkg{projpred}
#' currently relies on the following functions as draw-wise divergence
#' minimizers (in other words, these are the workhorse functions employed by
#' \pkg{projpred}'s internal default `div_minimizer` functions, see
#' [init_refmodel()]):
#' * Submodel without multilevel or additive terms:
#'     + For the traditional (or latent) projection (or the augmented-data
#'     projection in case of the [binomial()] or [brms::bernoulli()] family): An
#'     internal C++ function which basically serves the same purpose as [lm()]
#'     for the [gaussian()] family and [glm()] for all other families. For the
#'     negative binomial family, \pkg{projpred} alternates the fit of this
#'     function (with the shape fixed) with a Newton search for the shape. The
#'     returned object
#'     inherits from class `subfit`. Possible tuning parameters
#'     for this internal C++ function are: `regul` (amount of ridge
#'     regularization; default: `1e-4`), `thresh_conv` (convergence threshold;
#'     default: `1e-7`, but not used in case of the Gaussian family with
#'     identity link), `qa_updates_max` (maximum number of quadratic
#'     approximation updates; default: `100`, but fixed to `1` in case of the
#'     Gaussian family with identity link), `ls_iter_max` (maximum number of
#'     line search iterations; default: `30`, but fixed to `1` in case of the
#'     Gaussian family with identity link), `normalize` (single logical value
#'     indicating whether to scale the predictors internally with the returned
#'     regression coefficient estimates being back-adjusted appropriately;
#'     default: `TRUE`), `beta0_init` (single numeric value giving the starting
#'     value for the intercept at centered predictors; default: `0`, but for
#'     the negative binomial family the link function of the weighted mean
#'     response, minus the weighted mean offset), and
#'     `beta_init` (numeric vector giving the starting values for the regression
#'     coefficients; default: vector of `0`s).
#'     + For the augmented-data projection: [MASS::polr()] (the returned object
#'     inherits from class `polr`) for the [brms::cumulative()] family or
#'     [rstanarm::stan_polr()] fits, [nnet::multinom()] (the returned object
#'     inherits from class `multinom`) for the [brms::categorical()] family.
#' * Submodel with multilevel but no additive terms:
#'     + For the traditional (or latent) projection (or the augmented-data
#'     projection in case of the [binomial()] or [brms::bernoulli()] family):
#'     [lme4::lmer()] (the returned object inherits from class `lmerMod`) for
#'     the [gaussian()] family, [lme4::glmer()] (the returned object inherits
#'     from class `glmerMod`) for all other families. Exception: for the
#'     [gaussian()] family with the identity link (also in the latent
#'     projection), if all group-level terms are random intercepts
#'     `(1 | <group>)`, \pkg{projpred} fits all projected draws at once by
#'     penalized least squares (the returned objects inherit from class
#'     `projpred_mlvl`). One penalty for each grouping variable serves all
#'     draws; it minimizes the restricted maximum likelihood (REML) criterion
#'     summed over the draws. With one draw and without the ridge of argument
#'     `regul`, the fit is that of [lme4::lmer()]. The group-level standard
#'     deviation of a draw (for new group levels and for
#'     [as.matrix.projection()]) is the root mean square of its group-level
#'     effects plus their mean conditional variance. In the monotonic
#'     projection of `mo()` terms (see section "Monotonic terms" in
#'     [init_refmodel()]), a draw whose solution is not monotonic is solved
#'     again with the sign constraint, at the same penalties. If this solution
#'     fails, each draw gets the constrained fit of [lme4::lmer()].
#'     \pkg{projpred} uses the fits described next (at one relative covariance
#'     factor, or draw-wise fits of [lme4::lmer()]) instead if the submodel has
#'     offsets or no intercept, a grouping that is not a variable name (for
#'     example `(1 | a:b)`), missing values, a rank-deficient model matrix,
#'     more than 500 group levels in total, a grouping variable with a level
#'     for each observation or no degrees of freedom for the residual
#'     variance, if `...` contains arguments of [lme4::lmer()], if `regul` is
#'     below `1e-6`, or if global option `projpred.mlvl_fixed_basis` is
#'     `FALSE` (or global option `projpred.PQL` is `TRUE` or global option
#'     `projpred.gaussian_not_as_generalized` is `FALSE`).
#'     For the other submodels of the [gaussian()] family with the identity
#'     link (also in the latent projection), for example with group-level
#'     slopes `(x | <group>)` (correlated or not), \pkg{projpred} finds one
#'     relative covariance factor (parameter `theta` of \pkg{lme4}) for all
#'     projected draws: it minimizes the REML criterion of [lme4::lmer()]
#'     summed over the draws. Each draw gets the fit of [lme4::lmer()] at
#'     this factor (the returned objects inherit from class `lmerMod`). The
#'     covariance matrix of the group-level effects of a term in a draw (for
#'     new group levels and for [as.matrix.projection()]) is the mean of the
#'     outer products of the effects of the group levels plus their mean
#'     conditional covariance matrix, as the SD of the fits above. (The
#'     covariance matrix of [lme4::VarCorr()] has no stable value if the
#'     submodel nearly reproduces the projected draws.) \pkg{projpred} fits
#'     each draw with [lme4::lmer()] instead if the submodel has offsets,
#'     missing values, more than 3000 group-level coefficients or the
#'     monotonic projection of `mo()` terms, if `...` contains arguments of
#'     [lme4::lmer()], if \pkg{lme4} stops for the design of the submodel
#'     (for example for a grouping variable with a level for each
#'     observation), if the shared fit fails, or if global option
#'     `projpred.mlvl_fixed_basis` is `FALSE` (or global option `projpred.PQL`
#'     is `TRUE` or global option `projpred.gaussian_not_as_generalized` is
#'     `FALSE`). The sums over the projected draws (here, in the fits on a
#'     fixed basis above and in the fits of additive submodels below) weight
#'     each draw by its weight (for clustered draws, the cluster weight).
#'     Exception also for
#'     the
#'     [binomial()] family with the logit link and the [poisson()] family with
#'     the log link, if all group-level terms are random intercepts
#'     `(1 | <group>)`, \pkg{projpred} uses its own fit (the returned object
#'     inherits from class `projpred_mlvl`). This fit minimizes the Laplace
#'     approximation of [lme4::glmer()] (with `nAGQ = 1`), without rounding
#'     non-integer responses. \pkg{projpred} uses [lme4::glmer()] instead if
#'     the fit does not converge, if the submodel formula has an offset term,
#'     if the submodel has a rank-deficient model matrix or more than 500
#'     group levels in total, if
#'     `...` contains arguments of
#'     [lme4::glmer()] (for example `control` or `nAGQ`), or if global option
#'     `projpred.mlvl_laplace` is `FALSE`. After a fit that does not converge,
#'     the [lme4::glmer()] fit is returned as class `projpred_mlvl`, too.
#'     [as_glmerMod()] converts an object of class `projpred_mlvl` to class
#'     `glmerMod`. For [lme4::glmer()],
#'     \pkg{projpred} uses `control = lme4::glmerControl(optimizer = "bobyqa")`,
#'     so both optimization stages use BOBYQA. A `control` argument in `...`
#'     replaces this default in the first fit. After some \pkg{lme4} errors,
#'     \pkg{projpred} refits with its own settings and ignores this `control`.
#'     \pkg{lme4} versions before 2.1-1 evaluate the objective of
#'     [lme4::glmer()] for the [binomial()] and the [poisson()] family with
#'     rounding: they round non-integer binomial responses and weights, and
#'     the objective is infinite for non-integer Poisson responses (then the
#'     group-level standard deviations stay at their start values). With
#'     these \pkg{lme4} versions, \pkg{projpred} passes a copy of these
#'     families with another name (ending in `_projpred`) and an `aic`
#'     function without rounding. The submodel fits then have this family
#'     name, so for example [lme4::simulate.merMod()] does not work for them.
#'     + For the augmented-data projection: [ordinal::clmm()] (the returned
#'     object inherits from class `clmm`) for the [brms::cumulative()] family,
#'     [mclogit::mblogit()] (the returned object inherits from class `mmblogit`)
#'     for the [brms::categorical()] family. Exception: for the
#'     [brms::cumulative()] family, if the only group-level term is a random
#'     intercept `(1 | <group>)`, \pkg{projpred} uses its own fit (the returned
#'     object inherits from classes `projpred_mlvl_cumul` and `projpred_mlvl`).
#'     This fit minimizes the Laplace approximation that [ordinal::clmm()]
#'     uses, for the links of [brms::cumulative()] (`logit`, `probit`,
#'     `probit_approx`, `cloglog`, `cauchit`). \pkg{projpred} uses
#'     [ordinal::clmm()] instead if the fit does not converge, if the submodel
#'     formula has an offset term, if the submodel has a rank-deficient model
#'     matrix, if `...` contains
#'     arguments of [ordinal::clmm()] or of its optimizers (for example
#'     `method` or `control`), or if global option `projpred.mlvl_laplace` is
#'     `FALSE`. After a fit that does not converge, the [ordinal::clmm()] fit
#'     is returned as class `projpred_mlvl_cumul`, too. For [ordinal::clmm()]
#'     with a single group-level term `(1 | <group>)`, \pkg{projpred} uses
#'     `method = "ucminf"` and `grad = "forward"` (see
#'     [ordinal::clmm.control()]). If this fit fails or does not converge,
#'     \pkg{projpred} refits with the default settings of [ordinal::clmm()]. An
#'     argument `method` or `control` in `...` replaces this default. For the
#'     `cloglog` and `loglog` links, \pkg{projpred} always uses
#'     `useMatrix = TRUE` (see [ordinal::clmm.control()]) and does not use
#'     `ucminf()`. The code of [ordinal::clmm()] for a single group-level term
#'     uses the other of these two links. For the [brms::categorical()] family,
#'     \pkg{projpred} only supports `catCov = "free"` (see
#'     [mclogit::mblogit()]).
#' * Submodel without multilevel but additive terms, with the [gaussian()]
#' family and the identity link (also in the latent projection), without
#' offsets or arguments for [mgcv::gam()] in `...`:
#' \pkg{projpred}'s own penalized least-squares fit on a fixed basis (see
#' global option `projpred.smooth_fixed_basis` in [internal-global-options]),
#' for all projected draws at once (class `subfit_smooth`; argument `regul`
#' as for the GLM submodels). A `regul` below `1e-6` or a missing value in
#' the projected responses gives fits of [mgcv::gam()] instead.
#' * Other submodels without multilevel but additive terms: [mgcv::gam()] (the
#' returned object inherits from class `gam`). \pkg{projpred} uses the
#' default `method` of [mgcv::gam()]. For the [poisson()] family, the
#' responses of the traditional projection are not integers. Then
#' [mgcv::gam()] with `method = "REML"` or `method = "ML"` stops with an
#' error. Such a `method` can come from `...` or (\pkg{mgcv} >= 1.9-5) from
#' global option `mgcv.gam.method`.
#' * Submodel with multilevel and additive terms: [gamm4::gamm4()] (within
#' \pkg{projpred}, the returned object inherits from class `gamm4`). For the
#' [binomial()] and the [poisson()] family, \pkg{projpred} passes the same
#' family as to [lme4::glmer()] (see above). Exception: for the [gaussian()]
#' family with the identity link (also in the latent projection), if all
#' group-level terms are random intercepts `(1 | <group>)` and each smooth
#' term has one penalty matrix (for example `s()` with one penalty matrix;
#' not `t2()` or `bs = "fs"`),
#' \pkg{projpred} fits all projected draws at once by penalized least squares
#' on the smooth bases of [mgcv::smoothCon()] (for the data of the fit, without
#' the observations with weight 0) and the indicators of the group levels (the
#' returned objects inherit from class `projpred_gamm_fixed`). One penalty for
#' each smooth (for a factor `by` variable, for each level) and each grouping
#' variable serves all draws; it minimizes
#' the REML criterion summed over the draws. With one draw and without the
#' ridge of argument `regul`, the fit is the REML fit of [gamm4::gamm4()].
#' For the other submodels of this family and link (for example with
#' group-level slopes, `t2()` terms, factor smooths (`bs = "fs"`), no
#' intercept or more than 500 group levels in total, or if `regul` is below
#' `1e-6` or the optimization of the penalties fails), \pkg{projpred} finds
#' one relative covariance factor for all draws, as for the submodels without
#' additive terms above, and each draw gets the fit of [gamm4::gamm4()] at
#' this factor (the returned objects inherit from class `gamm4`; the
#' covariance matrices of the group-level effects are those above).
#' \pkg{projpred} fits each draw with [gamm4::gamm4()] instead if the
#' submodel has offsets, missing values, a rank-deficient
#' unpenalized part (the parametric terms and the null spaces of the smooth
#' terms) or more than 3000 group-level coefficients (including the random
#' columns of the smooth terms), if `...` contains arguments of
#' [gamm4::gamm4()] or [lme4::lmer()], if \pkg{gamm4} or \pkg{lme4} stops for
#' the design of the submodel, if the shared fit fails, or if global option
#' `projpred.mlvl_fixed_basis` or
#' `projpred.smooth_fixed_basis` is `FALSE` (or global option `projpred.PQL`
#' is `TRUE` or global option `projpred.gaussian_not_as_generalized` is
#' `FALSE`).
#' * Offsets: the submodels are fitted with the offsets of the reference model
#' to its predicted means with offsets (for the augmented-data projection, to
#' its predicted probabilities with offsets). This minimizes the
#' Kullback-Leibler divergence from the reference model. For the
#' [gaussian()] family with the identity link and for the latent projection,
#' the fit without offsets gives the same coefficients, so \pkg{projpred} omits
#' the offsets there. All offsets must be finite.
#'
#' # Verbosity, messages, warnings, errors
#'
#' Global option `projpred.verbose` may be used for specifying the value passed
#' to argument `verbose` of [project()], [varsel()], and [cv_varsel()].
#'
#' By default, \pkg{projpred} catches messages and warnings from the draw-wise
#' divergence minimizers and throws their unique collection after performing all
#' draw-wise divergence minimizations (i.e., draw-wise projections). This can be
#' deactivated by setting global option `projpred.warn_proj_drawwise` to
#' `FALSE`.
#'
#' Furthermore, by default, \pkg{projpred} checks the convergence of the
#' draw-wise divergence minimizers and throws a warning if any seem to have not
#' converged. This warning is thrown after the warning message from global
#' option `projpred.warn_proj_drawwise` (see above) and can be deactivated by
#' setting global option `projpred.check_convergence` to `FALSE`.
#'
#' # Parallelization
#'
#' \pkg{projpred} can run two kinds of computations in parallel: the fold-wise
#' computations of [cv_varsel()] (the *CV* parallelization, activated via
#' argument `parallel` of [cv_varsel()], which in turn can be controlled via
#' global option `projpred.parallel_cv`) and the projections of the single
#' draws (or clusters) of the reference model onto a submodel (the
#' *projection* parallelization, see below).
#'
#' Both use the parallel workers of the current plan of the \pkg{future}
#' package, e.g., `future::plan(future.mirai::mirai_multisession, workers = 4)`
#' from the \pkg{future.mirai} package or
#' `future::plan(future::multisession, workers = 4)`. In our experiments with
#' 8 workers, the first parallel call with the workers of \pkg{future.mirai}
#' was faster than with those of `future::multisession`, and the workers of
#' \pkg{future.mirai} returned big results faster (see the projection
#' parallelization below). So we recommend the workers of \pkg{future.mirai}.
#' With the sequential plan of \pkg{future} (the default), a parallel run is
#' not possible, so \pkg{projpred} then runs sequentially and
#' throws a warning. The workers must be able to load the same
#' \pkg{projpred} installation as the main R session; \pkg{projpred} checks
#' this. (If the main R session uses \pkg{projpred} via
#' `pkgload::load_all()` or `devtools::load_all()`, the workers need to load
#' the same source directory in the same way.) The parallelization is not
#' tested on Windows.
#'
#' The projection parallelization is controlled by global option
#' `projpred.parallel_proj_trigger`: the number of projected draws below which
#' the projections of the draws are not run in parallel (even if parallel
#' workers are set up). Such a "trigger" threshold exists because of the
#' computational overhead of a parallelization. By default, the projection
#' parallelization is turned off, which can also be achieved by supplying
#' `Inf` (or `NULL`) to option `projpred.parallel_proj_trigger`. The
#' projection parallelization is mainly useful for submodels with multilevel
#' or additive terms: for most other submodels, \pkg{projpred} fits all
#' projected draws in a single call, which does not run in parallel. It is
#' useful for [varsel()], [project()], and [cv_varsel()] without fold-wise
#' computations; with the CV parallelization, the workers do not run the
#' projections of their folds in parallel. Note that the fitted submodel
#' objects of multilevel and additive submodels are quite big,
#' which---when running in parallel---may lead to excessive memory usage
#' which in turn may crash the R session (on Unix systems, setting an
#' appropriate memory limit via `unix::rlimit_as()` may avoid crashing the
#' whole machine). The workers also need time to return these objects to the
#' main R session: in our experiments with 16 workers of
#' `future::multisession`, this took longer than a sequential run, whereas
#' 16 workers of \pkg{future.mirai} gave a clear speedup. So for the
#' projection parallelization, we recommend the workers of
#' \pkg{future.mirai}.
#'
#' In the fold-wise computations of [cv_varsel()], each CV fold has its own
#' random number stream (L'Ecuyer-CMRG), which \pkg{projpred} derives from the
#' random number generator of the main R session, with and without the CV
#' parallelization. So for a given seed, the results depend neither on
#' argument `parallel`, nor on the number of workers, nor on the plan of the
#' \pkg{future} package.
#'
#' A function goes to a parallel worker with its enclosing environments up
#' to, but not including, the global environment. So if a function of a
#' custom reference model is defined in a script and uses other objects of
#' the global environment, the workers need these objects.
#' If the \pkg{globals} package is installed, \pkg{projpred} finds them from
#' the code of such functions and sends them to the workers. This cannot find
#' objects whose names the code creates at run time (e.g., with [get()]).
#' Global option `projpred.export_to_workers` may be set to a character vector
#' of names of such objects, to export them from the global environment to
#' the parallel workers as well. Setting that option to `FALSE` turns off any
#' export of objects of the global environment.
#'
#' During parallelization (either of the projection or the CV), progression
#' updates can be received via the \pkg{progressr} package, e.g., by calling
#' `progressr::handlers(global = TRUE)` before running the projection or the
#' CV in parallel. The \pkg{projpred} package also offers the global option
#' `projpred.use_progressr` for controlling whether to use the \pkg{progressr}
#' package (`TRUE` or `FALSE`), but since that global option defaults to
#' `requireNamespace("progressr", quietly = TRUE) && interactive()`, it usually
#' does not need to be set by the user. Messages and warnings from the workers
#' are shown in the main R session.
#'
#' # Monotonic terms
#'
#' Global option `projpred.mo_monotone` (`NA`, `TRUE`, or `FALSE`; default
#' `NA`) controls whether the projected effects of monotonic terms `mo()` are
#' monotonic. With the default, they are monotonic; an additive submodel
#' without a constrained fit on a fixed basis gets an unconstrained projection
#' and a message. See section "Monotonic terms" in [init_refmodel()] and
#' [mo_effects()].
#'
#' # Multilevel models: "Integrating out" group-level effects
#'
#' In case of multilevel models, \pkg{projpred} offers two global options for
#' "integrating out" group-level effects: `projpred.mlvl_pred_new` and
#' `projpred.mlvl_proj_ref_new`. When setting `projpred.mlvl_pred_new` to `TRUE`
#' (default is `FALSE`), then at
#' *prediction* time, \pkg{projpred} will treat group levels existing in the
#' training data as *new* group levels, implying that their group-level effects
#' are drawn randomly from a (multivariate) Gaussian distribution. This concerns
#' both, the reference model and the (i.e., any) submodel. Furthermore, setting
#' `projpred.mlvl_pred_new` to `TRUE` causes [as.matrix.projection()] and
#' [as_draws_matrix.projection()] to omit the projected group-level effects (for
#' the group levels from the original dataset). When setting
#' `projpred.mlvl_proj_ref_new` to `TRUE` (default is `FALSE`), then at
#' *projection* time, the reference model's fitted values (that the submodels
#' fit to) will be computed by treating the group levels from the original
#' dataset as *new* group levels, implying that their group-level effects will
#' be drawn randomly from a (multivariate) Gaussian distribution (as long as the
#' reference model is a multilevel model, which---for custom reference
#' models---does not need to be the case). This also affects the latent response
#' values for a latent projection correspondingly. Setting
#' `projpred.mlvl_pred_new` to `TRUE` makes sense, e.g., when the prediction
#' task is such that any group level will be treated as a new one. Typically,
#' setting `projpred.mlvl_proj_ref_new` to `TRUE` only makes sense when
#' `projpred.mlvl_pred_new` is already set to `TRUE`. In that case, the default
#' of `FALSE` for `projpred.mlvl_proj_ref_new` ensures that at projection time,
#' the submodels fit to the best possible fitted values from the reference
#' model, and setting `projpred.mlvl_proj_ref_new` to `TRUE` would make sense if
#' the group-level effects should be integrated out completely.
#'
#' # Submodel with all terms of the reference model
#'
#' If the submodel has all terms of the reference model, the projection
#' is replaced with the reference model results: Its
#' predictive performance is that of the reference model, and its value `ce`
#' is the cross-entropy of the projected reference draws with themselves. In
#' [summary.vsel()], a line below the table names this size, and in
#' [plot.vsel()], it is an open circle. For this size of a [varsel()] or
#' [cv_varsel()] output, [project()] returns thinned draws of the reference
#' model, not a projection, and gives a warning. [proj_linpred()],
#' [proj_predict()] and [proj_epred()] then give the predictions of these
#' draws. [as.matrix.projection()], [as_draws_matrix.projection()] and
#' [mo_effects()] stop for this output: use the parameter draws of the
#' reference model fit. [project()] with argument `predictor_terms` always
#' projects.
#'
#' This does not apply to a reference model of class `datafit`, to custom
#' `search_terms` that do not give all terms of the reference model, and with
#' global option `projpred.mlvl_proj_ref_new` set to `TRUE` (for a multilevel
#' reference model). For a custom reference model (see [init_refmodel()]),
#' \pkg{projpred} cannot check whether the reference model predictions come
#' from the terms of the reference model formula. In that case, or to get the
#' projection onto the submodel with all search terms, set global option
#' `projpred.full_size_ref` to `FALSE` (default `TRUE`) before [varsel()] or
#' [cv_varsel()]. The `vsel` object keeps the setting.
#'
#' # Lost signal in the latent projection
#'
#' In the latent projection, the response-scale results of a submodel take
#' into account the latent signal of the reference model that the submodel
#' does not predict, as Gaussian noise on the latent scale (see argument
#' `latent_lost` of [extend_family()]). Global option `projpred.latent_lost`
#' sets the default of that argument (`"draws"`, `"mean"` or `"none"`; default
#' `"draws"`). The reference model object keeps the setting. Global option
#' `projpred.latent_lost_nodes` (default `10`) sets the number of nodes of the
#' Gauss-Hermite quadrature.
#'
#' # Memory usage
#'
#' By setting the global option `projpred.run_gc` to `TRUE`, \pkg{projpred} will
#' call [gc()] at some places (e.g., after each size that the forward search
#' passes through) to free up some memory. These [gc()] calls are not always
#' necessary to reduce the peak memory usage, but they add runtime (hence the
#' default of `FALSE` for that global option).
#'
#' During a call of [varsel()], [cv_varsel()] or [project()], \pkg{projpred}
#' caches the submodel formulas and model matrices per set of predictor terms
#' (for submodels without multilevel or additive terms). Global option
#' `projpred.proj_cache_mb` (default `512`) limits the size of this cache, in
#' units of 2^20 bytes as estimated by [utils::object.size()]. The cache holds
#' at most about twice this limit. The limit applies to each \R process, so
#' forked parallel workers can each have a cache of this size. Setting global
#' option `projpred.proj_cache` to `FALSE` switches the cache off. The cache
#' changes only the runtime, not the results.
#'
#' # Global options
#'
#' This table lists the global options for users. Set them with [options()], for
#' example `options(projpred.verbose = 0)`. The other sections of this page and
#' the help pages of the functions in the table describe each option. For the
#' internal options, see [internal-global-options].
#'
#' | Global option | Default | Controls |
#' | :-- | :-- | :-- |
#' | `projpred.verbose` | `as.integer(interactive())` | argument `verbose` of the main functions |
#' | `projpred.digits` | `2` | argument `digits` of the `print()` methods |
#' | `projpred.plot_vsel_<argument>` | see [plot.vsel()] | this argument of [plot.vsel()] |
#' | `projpred.plot_cv_proportions_text_angle` | `NULL` | argument `text_angle` of [plot.cv_proportions()] |
#' | `projpred.warn_proj_drawwise` | `TRUE` | messages and warnings of the draw-wise projections |
#' | `projpred.check_convergence` | `TRUE` | convergence check of the draw-wise projections |
#' | `projpred.warn_psis` | `TRUE` | PSIS warnings of [cv_varsel()] |
#' | `projpred.warn_L1_interactions` | `TRUE` | warning for interactions in an L1 search |
#' | `projpred.parallel_cv` | `FALSE` | argument `parallel` of [cv_varsel()] |
#' | `projpred.parallel_proj_trigger` | `Inf` | number of draws that starts parallel projections |
#' | `projpred.export_to_workers` | `character()` | global objects that the parallel workers receive |
#' | `projpred.use_progressr` | see "Parallelization" | progress updates with \pkg{progressr} |
#' | `projpred.mo_monotone` | `NA` | monotonic projections of `mo()` terms |
#' | `projpred.mlvl_pred_new` | `FALSE` | new group levels at prediction time |
#' | `projpred.mlvl_proj_ref_new` | `FALSE` | new group levels at projection time |
#' | `projpred.mlvl_fixed_basis` | `TRUE` | fast fits of Gaussian multilevel submodels |
#' | `projpred.mlvl_laplace` | `TRUE` | \pkg{projpred}'s Laplace fits of multilevel submodels |
#' | `projpred.full_size_ref` | `TRUE` | reference model results at the full size |
#' | `projpred.latent_lost` | `"draws"` | argument `latent_lost` of [extend_family()] |
#' | `projpred.latent_lost_nodes` | `10` | quadrature nodes for the lost signal |
#' | `projpred.proj_cache` | `TRUE` | cache of submodel formulas and model matrices |
#' | `projpred.proj_cache_mb` | `512` | size limit of this cache (in 2^20 bytes) |
#' | `projpred.run_gc` | `FALSE` | calls of [gc()] that free memory |
#'
#' In `projpred.plot_vsel_<argument>`, `<argument>` is one of `point_size`,
#' `bar_thickness`, `ranking_nterms_max`, `ranking_abbreviate`,
#' `ranking_abbreviate_args`, `ranking_repel`, `ranking_repel_args`,
#' `ranking_colored`, `show_cv_proportions`, `text_angle`, `size_position`,
#' `show_fulldata_path` and `show_subtitle`.
#'
#' # Other notes
#'
#' Global option `projpred.digits` controls arguments `digits` of
#' [print.vselsummary()] and [print.vsel()].
#'
#' There are several global options to control arguments of [plot.vsel()] and
#' [plot.cv_proportions()] globally, see section "Usage" of the help pages of
#' these two functions.
#'
#' Global option `projpred.warn_L1_interactions` may be set to `FALSE` to
#' deactivate a warning that an L1 search selected an interaction term before
#' all involved lower-order interaction terms (including main-effect terms) were
#' selected (in which case the predictor ranking is automatically modified by
#' \pkg{projpred} so that the lower-order interaction terms come before this
#' interaction term).
#'
#' Most examples are not executed when called via [example()]. To execute them,
#' their code has to be copied and pasted manually to the console.
#'
#' # Functions
#'
#' \describe{
#'   \item{[init_refmodel()], [get_refmodel()]}{For setting up an object
#'   containing information about the reference model, the submodels, and how
#'   the projection should be carried out. Explicit calls to [init_refmodel()]
#'   and [get_refmodel()] are only rarely needed.}
#'   \item{[varsel()], [cv_varsel()]}{For running the *search* part and the
#'   *evaluation* part for a projection predictive variable selection, possibly
#'   with cross-validation (CV).}
#'   \item{[summary.vsel()], [print.vsel()], [plot.vsel()],
#'   [suggest_size.vsel()], [ranking()], [cv_proportions()],
#'   [plot.cv_proportions()], [performances()]}{For post-processing the results
#'   from [varsel()] and [cv_varsel()].}
#'   \item{[project()]}{For projecting the reference model onto submodel(s).
#'   Typically, this follows the variable selection, but it can also be applied
#'   directly (without a variable selection).}
#'   \item{[as.matrix.projection()] and [as_draws_matrix.projection()]}{For
#'   extracting projected parameter draws.}
#'   \item{[proj_linpred()], [proj_predict()]}{For making predictions from a
#'   submodel (after projecting the reference model onto it).}
#' }
#'
"_PACKAGE"

#' Internal global options
#'
#' The following global options are for internal use:
#' * `projpred.mssg_ndraws`, `projpred.mssg_cut_search`, `projpred.mssg_time`,
#' `projpred.mssg_smooth_linear`, `projpred.warn_wobs_ppd`,
#' `projpred.warn_allrandom_dis`, `projpred.warn_instable_projections`,
#' `projpred.warn_cvrefbuilder_NULL`, `projpred.warn_kfold_refits`: A single
#' logical value indicating whether to throw certain messages or warnings
#' (depending on the midfix `mssg` or `warn`, respectively). For the exact
#' meaning of these global options, see their occurrences in the codebase. With
#' the exception of `projpred.warn_allrandom_dis`, these global options are
#' currently used in the unit tests to deactivate these messages and warnings.
#' * `projpred.additional_checks`: A single logical value indicating whether to
#' run some additional checks that are not necessary to be run when users call
#' the corresponding \pkg{projpred} functions. Currently, these checks are
#' activated during the unit tests.
#' * `projpred.glm_fitter`: A character string naming the function to be used as
#' the submodel fitter for non-multilevel, non-additive projections. Allowed
#' values are `"fit_glm_ridge_callback"` (the default) and
#' `"fit_glm_callback"`. For a reference model with offsets, \pkg{projpred}
#' accepts only `"fit_glm_ridge_callback"` (except for the Gaussian family with
#' the identity link, the latent projection and a custom `div_minimizer` in
#' [init_refmodel()]).
#' * `projpred.gaussian_not_as_generalized`: A single logical value indicating
#' whether to treat the [gaussian()] family not as a family for a *generalized
#' linear* model (i.e., for which [glm()] would typically be used as a model
#' fitting function outside of \pkg{projpred}), but as the family for an
#' explicit *linear* model (i.e., for which [lm()] would typically be used as a
#' model fitting function outside of \pkg{projpred}). This also holds for models
#' with multilevel terms (because \pkg{lme4} offers both [lme4::glmer()] and
#' [lme4::lmer()]).
#' * `projpred.PQL`: A single logical value indicating whether to use
#' [MASS::glmmPQL()] as the submodel fitter for multilevel (non-additive)
#' projections. For a reference model with offsets, \pkg{projpred} accepts only
#' `FALSE` (with the same exceptions as for `projpred.glm_fitter`).
#' * `projpred.search_gauss_crossprod`: A single logical value indicating
#' whether to compute the forward search and the evaluation in the LOO CV with
#' validated search for Gaussian submodels with the identity link (including
#' the latent projection) from cross-products of the model matrix (default
#' `TRUE`). With `FALSE`, \pkg{projpred} projects onto each candidate submodel
#' draw by draw. The cross-products are used only with a positive `regul`.
#' * `projpred.smooth_fixed_basis`: A single logical value indicating
#' whether \pkg{projpred} uses a fixed basis for the smooth terms of Gaussian
#' submodels with the identity link (including the latent projection) without
#' multilevel terms (default `TRUE`). The basis of each smooth term comes from
#' [mgcv::smoothCon()] for the data of the reference model, and the same basis
#' serves all these submodels and all folds of a LOO CV (except a fold whose
#' left-out observation has the only row of a level of a factor `by`
#' variable: there, the basis has no smooth for this level). The GAMM
#' submodels build their basis without the observations with weight 0. In LOO
#' CV with
#' `validate_search = TRUE`, the basis therefore also uses the predictor values
#' of the left-out observation (as the reference model fit that PSIS-LOO uses),
#' but not its response. The forward search
#' ranks the smooth terms by least-squares fits on this basis (from the
#' cross-products of option `projpred.search_gauss_crossprod`). The submodel
#' fits (in the performance evaluation and in [project()]) are penalized
#' least-squares fits on this basis, with the penalties of
#' [mgcv::smoothCon()] and one smoothing parameter for each penalty and all
#' projected draws, chosen by the generalized cross-validation (GCV) score
#' summed over the draws (in submodels without group-level terms; the GAMM
#' submodels use the REML criterion, see section "Draw-wise divergence
#' minimizers" of [projpred-package]). A smooth term with a factor
#' `by` variable has one smooth (with its own smoothing parameters) for each
#' level of the factor. With `FALSE`, \pkg{projpred} fits each candidate
#' submodel and each projected draw with [mgcv::gam()]. `FALSE` also turns off
#' the fits on a fixed basis of the submodels with smooth terms and random
#' intercepts and the fits at one relative covariance factor of the other
#' submodels with smooth and multilevel terms (see section "Draw-wise
#' divergence minimizers" of [projpred-package]); then
#' \pkg{projpred} fits each draw with [gamm4::gamm4()].
#' * `projpred.categ_mlvl_mblogit`: A single logical value indicating whether to
#' fit the multilevel submodels of the augmented-data projection for the
#' [brms::categorical()] family with [mclogit::mblogit()] (`TRUE`) or with
#' \pkg{projpred}'s own implementation of the PQL algorithm of
#' [mclogit::mblogit()] (`FALSE`, the default).
#' * `projpred.nb_gsum`: A character string, `"quadrature"` (the default) or
#' `"exact"`. It selects how \pkg{projpred} computes the aggregated predictive
#' probability mass function of the reference model for the projection of the
#' shape of the negative binomial family. `"quadrature"` sums the probabilities
#' exactly for y < 100 and uses a quadrature for larger y. `"exact"` sums the
#' probabilities of all y up to an upper tail probability of 1e-17.
#' * `projpred.glm_native`, `projpred.augdat_native`, `projpred.lmer_shared`,
#' `projpred.gam_shared`: A single logical value indicating whether to use a
#' faster implementation of the submodel fits (default `TRUE`). With `FALSE`,
#' \pkg{projpred} uses the slower implementation, for example to compare the
#' results of both implementations:
#'     + `projpred.glm_native`: With `FALSE`, \pkg{projpred} computes the
#'     pseudo-observations of its GLM fits in R code, not in compiled code.
#'     + `projpred.augdat_native`: With `FALSE`, in the augmented-data
#'     projection, \pkg{projpred} fits each draw with [MASS::polr()] or
#'     [nnet::multinom()], not all draws in one call of its compiled code.
#'     + `projpred.lmer_shared`, `projpred.gam_shared`: With `FALSE`, for
#'     each draw, [lme4::lmer()] or [mgcv::gam()] sets up the submodel again,
#'     instead of one setup for all draws.
#' * `projpred.parallel_chunks_per_worker`: The number of tasks per parallel
#' worker into which \pkg{projpred} splits a parallel computation (default `1`).
#'
#' @name internal-global-options
#' @keywords internal
NULL
