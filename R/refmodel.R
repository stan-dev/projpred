# Common documentation ----------------------------------------------------

#' Reference model and more general information
#'
#' @description
#'
#' Function [get_refmodel()] is a generic function whose methods usually call
#' [init_refmodel()] which is the underlying workhorse (and may also be used
#' directly without a call to [get_refmodel()]).
#'
#' Both, [get_refmodel()] and [init_refmodel()], create an object containing
#' information needed for the projection predictive variable selection, namely
#' about the reference model, the submodels, and how the projection should be
#' carried out. For the sake of simplicity, the documentation may refer to the
#' resulting object also as "reference model" or "reference model object", even
#' though it also contains information about the submodels and the projection.
#'
#' A "typical" reference model object is created by [get_refmodel.stanreg()] and
#' [brms::get_refmodel.brmsfit()], either implicitly by a call to a top-level
#' function such as [project()], [varsel()], and [cv_varsel()] or explicitly by
#' a call to [get_refmodel()]. All non-"typical" reference model objects will be
#' called "custom" reference model objects.
#'
#' Some arguments are for \eqn{K}-fold cross-validation (\eqn{K}-fold CV) only;
#' see [cv_varsel()] for the use of \eqn{K}-fold CV in \pkg{projpred}.
#'
#' @name refmodel-init-get
#'
#' @inheritParams extend_family
#' @param object For [init_refmodel()], an object that the functions from
#'   arguments `extract_model_data` and `ref_predfun` can be applied to, with a
#'   `NULL` object being treated specially (see section "Value" below). For
#'   [get_refmodel.default()], an object that function [family()] can be applied
#'   to in order to retrieve the family (if argument `family` is `NULL`),
#'   additionally to the properties required for [init_refmodel()]. For
#'   non-default methods of [get_refmodel()], an object of the corresponding
#'   class.
#' @param data A `data.frame` containing the data to use for the projection
#'   predictive variable selection. The `contrasts` attributes of the factor
#'   columns (see [contrasts()]) set the contrasts of these predictors in the
#'   submodels; for other factors, the submodels use `options("contrasts")`.
#'   The `stanreg` method of [get_refmodel()] takes the contrasts from the
#'   \pkg{rstanarm} fit (except for [rstanarm::stan_gamm4()], which does not
#'   store them), and \pkg{brms} sets these attributes. For custom reference
#'   models, the columns of
#'   `data` do not necessarily have to coincide with those of the dataset used
#'   for fitting the reference model, but keep in mind that a row-subset of
#'   `data` is used for argument `newdata` of `ref_predfun` during \eqn{K}-fold
#'   CV.
#' @param formula The full formula to use for the search procedure. For custom
#'   reference models, this does not necessarily coincide with the reference
#'   model's formula. For general information about formulas in \R, see
#'   [`formula`]. For information about possible right-hand side (i.e.,
#'   predictor) terms in `formula` here, see the main vignette and section
#'   "Formula terms" below. For multilevel formulas, see also package \pkg{lme4}
#'   (in particular, functions [lme4::lmer()] and [lme4::glmer()]). For additive
#'   formulas, see also packages \pkg{mgcv} (in particular, function
#'   [mgcv::gam()]) and \pkg{gamm4} (in particular, function [gamm4::gamm4()]).
#' @param ref_predfun Prediction function for the linear predictor of the
#'   reference model, including offsets (if existing). See also section
#'   "Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`" below. If
#'   `object` is `NULL`, `ref_predfun` is ignored and an internal default is
#'   used instead.
#' @param proj_predfun Prediction function for the linear predictor of a
#'   submodel onto which the reference model is projected. See also section
#'   "Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`" below.
#' @param div_minimizer A function for minimizing the Kullback-Leibler (KL)
#'   divergence from the reference model to a submodel (i.e., for performing the
#'   projection of the reference model onto a submodel). The output of
#'   `div_minimizer` is used, e.g., by `proj_predfun`'s argument `fits`. See
#'   also section "Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`"
#'   below.
#' @param extract_model_data A function for fetching some variables (response,
#'   observation weights, offsets) from the original dataset (supplied to
#'   argument `data`) or from a new dataset. May be `NULL` for using an internal
#'   default that essentially corresponds to [y_wobs_offs()]. For a 2-column
#'   binomial response (successes and failures), this internal default uses the
#'   sums of the two columns (the numbers of trials) as observation weights.
#'   Then a `newdata` in prediction functions must contain the variables of the
#'   response columns, or the call must supply `weightsnew`. The latent
#'   projection uses observation weights of 1 instead and gets the numbers of
#'   trials from the response columns (see argument `latent_oscale_vars` of
#'   [extend_family()]); a `newdata` on response scale then needs the variables
#'   of the response columns. See also section "Argument
#'   `extract_model_data`" below.
#' @param family An object of class `family` representing the observation model
#'   (i.e., the distributional family for the response) of the *submodels*.
#'   (However, the link and the inverse-link function of this `family` are also
#'   used for quantities like predictions and fitted values related to the
#'   *reference model*.) May be `NULL` for [get_refmodel.default()] in which
#'   case the family is retrieved from `object`. For custom reference models,
#'   `family` does not have to coincide with the family of the reference model
#'   (if the reference model possesses a formal `family` at all). In typical
#'   reference models, however, these families do coincide. Furthermore, the
#'   latent projection is an exception where `family` is not the family of the
#'   submodels (in that case, the family of the submodels is the [gaussian()]
#'   family).
#' @param cvfits For \eqn{K}-fold CV only. A `list` containing the \eqn{K}
#'   reference model refits from which reference model objects are created. This
#'   `list` needs to have an attribute called `folds`, consisting of an integer
#'   vector giving the fold indices (one fold index per observation). Only one
#'   of `cvfits` and `cvfun` needs to be provided (for \eqn{K}-fold CV). Note
#'   that `cvfits` takes precedence over `cvfun`, i.e., if both are provided,
#'   `cvfits` is used.
#' @param cvfun For \eqn{K}-fold CV only. A function that, given a fold indices
#'   vector, fits the reference model separately for each fold and returns the
#'   \eqn{K} model fits as a `list`. If `object` is `NULL`, `cvfun` may be
#'   `NULL` for using an internal default. Only one of `cvfits` and `cvfun`
#'   needs to be provided (for \eqn{K}-fold CV). Note that `cvfits` takes
#'   precedence over `cvfun`, i.e., if both are provided, `cvfits` is used.
#'   For [get_refmodel.stanreg()], `cvfun = NULL` uses an internal default
#'   based on [rstanarm::kfold.stanreg()].
#' @param cvrefbuilder For \eqn{K}-fold CV only. A function that, given a
#'   reference model fit for fold \eqn{k \in \{1, ..., K\}}{k = 1, ..., K},
#'   returns an object of the same type as [init_refmodel()] does. The reference
#'   model fit for fold \eqn{k} is the \eqn{k}-th element of the return value of
#'   `cvfun` or the \eqn{k}-th element of the `list` supplied to `cvfits`
#'   (either here in [init_refmodel()] or in [cv_varsel.refmodel()]), extended
#'   by elements `omitted` (containing the indices of the left-out observations
#'   in that fold) and `projpred_k` (containing the integer \eqn{k}) if that
#'   \eqn{k}-th element is a `list` itself (otherwise, `omitted` and
#'   `projpred_k` are appended as attributes). Argument `cvrefbuilder` may be
#'   `NULL` for using an internal default: [get_refmodel()] if `object` is not
#'   `NULL` and a function calling [init_refmodel()] appropriately (with the
#'   assumption `dis = 0`) if `object` is `NULL`. For [get_refmodel.stanreg()],
#'   `cvrefbuilder = NULL` uses an internal default that calls [get_refmodel()]
#'   on the fold-wise fit with the arguments `latent`, `dis`, and `...` of the
#'   original call and with `called_from_cvrefbuilder = TRUE`.
#'   Method [brms::get_refmodel.brmsfit()] (\pkg{brms} 2.24.0 or later) has
#'   this argument, too. Its default also passes `resp` and a fold-wise
#'   `brms_seed` (see [extend_family()]). A custom `cvrefbuilder` is needed, for example, if the
#'   reference model uses custom functions that depend on the posterior draws
#'   (see [extend_family()]).
#' @param called_from_cvrefbuilder A single logical value indicating whether
#'   [init_refmodel()] is called from a `cvrefbuilder` function (`TRUE`) or not
#'   (`FALSE`). Currently, `TRUE` only causes some warnings to be suppressed
#'   (warnings which don't need to be thrown for each of the \eqn{K} reference
#'   model objects because it is sufficient to throw them for the original
#'   reference model object only). This argument is mainly for internal use, but
#'   may also be helpful for users with a custom `cvrefbuilder` function.
#' @param dpars For the latent projection only. A character vector with the
#'   names of the predicted distributional parameters (for example `c("mu",
#'   "zi")` for a zero-inflated model with predictors for the zero-inflation
#'   probability), or `NULL` (the same as `"mu"`). The first element must be
#'   `"mu"`. With more than one element, `ref_predfun` must return a named list
#'   with one matrix of latent predictors for each element of `dpars` (see
#'   section "Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`"
#'   below), and the submodels have the same predictor terms for each
#'   distributional parameter. Only `mu` can have offsets, and argument `dis`
#'   belongs to `mu`. The response-scale functions of [extend_family()] get the
#'   latent predictors of all distributional parameters, and the search of
#'   [varsel()] needs argument `latent_kl_oscale` of [extend_family()] (see
#'   section "More than one predicted distributional parameter" in
#'   [extend_family()]). With a lost signal (see argument `latent_lost` of
#'   [extend_family()]), `dpars` can have at most two elements. Currently,
#'   [as.matrix.projection()], [as_draws_matrix.projection()], [mo_effects()],
#'   [predict.refmodel()], the L1 search, argument `d_test` of [varsel()],
#'   `resp_oscale = FALSE` of [summary.vsel()], [plot.vsel()] and
#'   [proj_predict()], and [cv_varsel()] with global option
#'   `projpred.mlvl_pred_new = TRUE` do not support more than one element. In
#'   [cv_varsel()] with LOO CV, the perturbation of the PSIS-LOO weights
#'   (argument `loo_perturb_alpha`) is not used with more than one element. For
#'   \eqn{K}-fold CV, the reference model objects of the folds must have the
#'   same `dpars` (see argument `cvrefbuilder`).
#'   [proj_linpred()] with `transform = FALSE` returns one result for each
#'   element (see its section "Value").
#' @param dis A vector of posterior draws for the reference model's dispersion
#'   parameter or---more precisely---the posterior values for the reference
#'   model's parameter-conditional predictive variance (assuming that this
#'   variance is the same for all observations). May be `NULL` if the submodels
#'   have no dispersion parameter or if the submodels do have a dispersion
#'   parameter, but `object` is `NULL` (in which case `0` is used for `dis`).
#'   Note that for the [gaussian()] `family`, `dis` is the standard deviation,
#'   not the variance. For the negative binomial family, `dis` holds the draws
#'   of the shape parameter.
#' @param ... For [get_refmodel.default()] and [get_refmodel.stanreg()]:
#'   arguments passed to [init_refmodel()]. For the [get_refmodel()] generic:
#'   arguments passed to the appropriate method. For [init_refmodel()]:
#'   arguments passed to [extend_family()] (apart from `family`).
#'
#' @details
#'
#' # Formula terms
#'
#' Although bad practice (in general), a reference model lacking an intercept
#' can be used within \pkg{projpred}. However, it will always be projected onto
#' submodels which *include* an intercept. The reason is that even if the true
#' intercept in the reference model is zero, this does not need to hold for the
#' submodels.
#'
#' In multilevel (group-level) terms, function calls on the right-hand side of
#' the `|` character (e.g., `(1 | gr(group_variable))`, which is possible in
#' \pkg{brms}) are currently not allowed in \pkg{projpred}.
#'
#' Group terms with a \pkg{brms} correlation ID, such as `(1 + x |p| g)`, are
#' used without the ID (here `(1 + x | g)`), and a message tells about this.
#' Group terms with `||` (uncorrelated group-level effects), such as
#' `(1 + x || g)`, give submodels with uncorrelated group-level effects for the
#' terms of the left-hand side, and the search can select a group-level slope
#' without the group-level intercept. Several group terms of one grouping
#' factor, each with `||` or with one term on the left-hand side, such as
#' `(1 | g) + (0 + x | g)` or `(1 || g) + (0 + x || g)`, are used as one `||`
#' term (here `(1 + x || g)`). For a \pkg{brms} reference model, a `|` term
#' counts here only if it has one coefficient, so `(1 | g) + (0 + f | g)` with
#' a factor `f` is not used as a `||` term. In the submodels, the coefficients
#' of one term of the left-hand side (for example of a factor) stay
#' correlated, as in \pkg{lme4}. \pkg{brms} models all coefficients of a `||`
#' term as uncorrelated. For a \pkg{brms} reference model, a factor with
#' treatment contrasts in a `||` term therefore gets one uncorrelated
#' group-level effect per coefficient in the submodels. As in \pkg{brms}, the
#' coefficients follow the `||` term as written: without the group-level
#' intercept, a factor has one coefficient per level. Several `||` terms of
#' one grouping factor stay apart if a merge would change these coefficients,
#' for example `(1 || g) + (0 + f || g)`. Predictions for new data stop if the
#' new data
#' have a value of such a factor that the data of the reference model do
#' not have. [init_refmodel()] stops for another term with more than one
#' coefficient (for example an ordered factor, `factor(x)` or an interaction
#' with a factor). [init_refmodel()] also stops for `||` with the
#' [brms::categorical()] family. Other group terms of one grouping factor,
#' such as `(x | g) + (0 + z | g)`, are merged into one term with correlations
#' in the submodels (here `(x + z | g)`), and [init_refmodel()] gives a
#' warning (no warning if all these terms have the same \pkg{brms}
#' correlation ID).
#'
#' For additive models, only [mgcv::s()] and [mgcv::t2()] are currently
#' supported as smooth terms, written without a
#' namespace (`s(x)`, not `mgcv::s(x)`). Apart from the
#' predictors, these can have only the arguments `k` (the basis dimension) and
#' `bs` (the basis type; one of `"tp"`, `"cr"`, and `"ps"`). The value of `k`
#' needs to be a whole number and the value of `bs` a string (not a variable or
#' another expression). In [mgcv::t2()], they can also be given with `c()`, with
#' one value per predictor. In [mgcv::s()], the bases `"cr"` and `"ps"` need a
#' single predictor. For example, for smoothing the effect of a predictor
#' `x`, `s(x)`, `s(x, k = 5)`, `s(x, bs = "cr")`, and `t2(x)` are allowed. For
#' smoothing the joint effect of two predictors `x` and `z`, `s(x, z)`,
#' `t2(x, z)`, and `t2(x, z, k = c(4, 6))` are allowed (and analogously for
#' higher-order joint effects, e.g., of three predictors). A value of `k` below
#' the smallest basis dimension that \pkg{mgcv} uses for the basis gives an
#' error, and so do two smooth terms of the same predictors that differ only in
#' `k` or `bs`. A smooth term can also have the argument `by` with the name of
#' an unordered factor with at least two levels, for example `s(x, by = id)`
#' (one smooth for each level of `id`). The search adds such a term together
#' with the main effect of the factor (here `id + s(x, by = id)`), and the main
#' effect is also a search term of its own. A smooth term with `by` and a
#' smooth term of the same predictors without `by` (for example `s(x)` and
#' `s(x, by = id)`) are not allowed in one formula. A character `by` variable
#' becomes a factor. Numeric and ordered-factor `by` variables are not
#' supported. A `by` variable must not be a grouping factor of a group-level
#' term (for example `s(x, by = g) + (1 | g)`), also not in argument
#' `search_terms` of [varsel()] and [cv_varsel()], because a level that the fit
#' does not know has no prediction; use a factor smooth `s(x, g, bs = "fs")`
#' instead. In
#' [mgcv::s()], `bs = "fs"` gives a factor smooth (a smooth
#' with penalized effects for each level of a factor, as a group-level term),
#' for example `s(x, id, bs = "fs")`. The factor must be the last predictor
#' and an unordered factor (a character variable becomes a factor), and
#' argument `by` is not allowed with it. The search adds a factor smooth after
#' the linear terms of its other predictors, without the main effect of the
#' factor. For a level of the factor that the submodel fit does not know (for
#' example in new data or in a LOO CV fold), the factor smooth contributes 0
#' (the prediction for an average level). The factor must not be a `by`
#' variable or a variable of a population-level term other than its main
#' effect. A group-level term of the same factor (for example `(1 | id)`)
#' overlaps the penalized level effects of the factor smooth. With
#' `s(x, g, bs = "fs") + (1 | g)`, the factor smooth takes the intercepts of
#' the levels, so the projected SD of `(1 | g)` can be 0, and new levels of `g`
#' then get no variation between the groups. Note
#' that all smooth terms need to be included in `formula` (there is no `random`
#' argument as in [rstanarm::stan_gamm4()], for example).
#'
#' # Monotonic terms
#'
#' Monotonic terms `mo(x)` (see [brms::mo()]) are supported for an ordered
#' factor `x` or an integer `x`. In the submodels, \pkg{projpred} codes `mo(x)`
#' by the indicators of \eqn{x \geq l_k}{x >= l_k} for the levels \eqn{l_1,
#' \ldots, l_D}{l_1, ..., l_D} of `x` above the lowest level \eqn{l_0}{l_0}. As
#' in \pkg{brms}, the levels of an integer `x` are all integers from
#' \eqn{\min(x)}{min(x)} to \eqn{\max(x)}{max(x)} in the training data, also
#' those that do not occur in the data (the indicators of such values are equal
#' to those of the next value). Argument `id` of [brms::mo()] has no effect in
#' \pkg{projpred}. New data must not have values of `x` outside the levels of
#' the training data (in \eqn{K}-fold CV, the training data of a fold). An
#' ordered factor `x` must be a factor or a character vector in new data, and an
#' integer `x` must be an integer. Monotonic terms are not supported in
#' group-level terms. A group-level slope of `x` (for example `(x | g)`) is
#' supported: in the default search terms, its population-level part is
#' `mo(x)`. The intercept and the indicators of `mo(x)` span the linear term
#' `x`, so `mo(x)` enters the forward search only after `x` if `x` is a search
#' term (as a smooth term `s(x)` does), and [project()] drops `x` from a
#' submodel with an intercept and `mo(x)` (with a message).
#'
#' If no observation has a value inside the range of an integer `x`, the
#' indicator of this value equals the indicator of the next value. In LOO CV
#' with validated search, this also occurs if only the left-out observation
#' has the value. The GLM submodel fitter and the fits of additive submodels
#' on a fixed basis handle equal indicators.
#' [lme4::lmer()] and [lme4::glmer()] drop one of them with a warning, the
#' fits of [gamm4::gamm4()] (submodels with group-level and smooth terms)
#' stop with an error, and the predictions of [MASS::polr()] fail. To avoid
#' this, use an ordered factor without unused levels.
#'
#' In a monotonic projection (see global option `projpred.mo_monotone` below),
#' the projected effect of each `mo()` term is monotonic: the coefficients of
#' its indicators have the same sign. If the unconstrained projection of a
#' projected draw (or cluster) is monotonic, \pkg{projpred} keeps it.
#' Otherwise, \pkg{projpred} takes the sign from the unconstrained projection
#' of the same draw onto the full model (all predictor terms of `formula`):
#' the sign of the sum of the coefficients of the same term (same name and
#' same coding of its factors).
#' In `mo(x) * z`, for example, the full-model term `mo(x)` is the effect of
#' `x` at `z = 0`. If the full model does not have the term (possible with
#' custom `search_terms`) or if the projection onto the full model fails,
#' \pkg{projpred} takes the sign of the sum of the unconstrained coefficients
#' in the submodel. In an interaction of a `mo()` term with a factor (for
#' example `mo(x):f`), each column of the factor has its own monotonic effect,
#' as in \pkg{brms}. So in `mo(x) * f`, the effect of `x` within a level of `f`
#' other than the first is the sum of two monotonic effects, and this sum is
#' not necessarily monotonic. [mo_effects()] gives the projected effects in the
#' parametrization of \pkg{brms}.
#'
#' Monotonic projections are supported for forward search. They are supported
#' for submodels without group-level and smooth terms (with the default
#' submodel fitter), for multilevel submodels with the [gaussian()] family
#' (also in the latent projection), and for additive submodels with a fit on
#' a fixed basis (the [gaussian()] family with the identity link, also in the
#' latent projection, without group-level terms or with random intercepts
#' only; see section "Draw-wise divergence minimizers" in `?projpred`). The
#' constrained fit of an additive submodel keeps the smoothing parameters of
#' the unconstrained fit. They are not supported for L1 search, the
#' augmented-data projection, custom divergence minimizers, multilevel
#' submodels without smooth terms with another family, terms with more than
#' one `mo()` call, and `mo()` calls inside other calls. An additive submodel
#' without a constrained fit on a fixed basis (for example with a [mgcv::t2()]
#' term and group-level terms, with group-level slopes, or with another
#' family) gets the unconstrained projection. With group-level terms and
#' another family than [gaussian()] (not in the latent projection), [varsel()]
#' and [cv_varsel()] stop, because the search can reach a multilevel submodel
#' without smooth terms; [project()] stops only if it projects such a submodel.
#'
#' Global option `projpred.mo_monotone` has three values:
#' * `NA` (the default, also if the option is not set): monotonic
#'   projections. For an additive submodel without a constrained fit on a
#'   fixed basis, the coefficients of the indicators are not constrained, and
#'   \pkg{projpred} gives one message per call of [varsel()], [cv_varsel()] or
#'   [project()] that names these submodels. For the other unsupported cases,
#'   \pkg{projpred} throws an error before the search or the projection starts.
#' * `TRUE`: monotonic projections. \pkg{projpred} throws an error for all
#'   cases that are not supported, also for an additive submodel without a
#'   constrained fit on a fixed basis (this error comes when the submodel is
#'   projected).
#' * `FALSE`: the coefficients of the indicators are not constrained (so the
#'   projected effect of `x` is not necessarily monotonic), and all these
#'   cases are supported. \pkg{projpred} gives no message.
#'
#' \pkg{projpred} reads the option when it projects. With `refit_prj = FALSE`,
#' the submodel fits of the search are reused, so the value of the option at
#' the time of the search applies. In a parallel run, the workers use the
#' value of the option in the main R session. In a screened forward search
#' (argument `search_screen` of [varsel()] and [cv_varsel()]), the screening
#' criterion ranks the candidates without the monotonicity constraint; the
#' exact projections onto the m best candidates apply it.
#'
#' # Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer`
#'
#' Arguments `ref_predfun`, `proj_predfun`, and `div_minimizer` may be `NULL`
#' for using an internal default (see [projpred-package] for the functions used
#' by the default divergence minimizers). Otherwise, let \eqn{N} denote the
#' number of observations (in case of CV, these may be reduced to each fold),
#' \eqn{S_{\mathrm{ref}}}{S_ref} the number of posterior draws for the reference
#' model's parameters, and \eqn{S_{\mathrm{prj}}}{S_prj} the number of draws for
#' the parameters of a submodel that the reference model has been projected onto
#' (short: the number of projected draws). For the augmented-data projection,
#' let \eqn{C_{\mathrm{cat}}}{C_cat} denote the number of response categories,
#' \eqn{C_{\mathrm{lat}}}{C_lat} the number of latent response categories (which
#' typically equals \eqn{C_{\mathrm{cat}} - 1}{C_cat - 1}), and define
#' \eqn{N_{\mathrm{augcat}} := N \cdot C_{\mathrm{cat}}}{N_augcat := N * C_cat}
#' as well as \eqn{N_{\mathrm{auglat}} := N \cdot C_{\mathrm{lat}}}{N_auglat :=
#' N * C_lat}. Then the functions supplied to these arguments need to have the
#' following prototypes:
#' * `ref_predfun`: `ref_predfun(fit, newdata = NULL)` where:
#'     + `fit` accepts the reference model fit as given in argument `object`
#'     (but possibly refitted to a subset of the observations, as done in
#'     \eqn{K}-fold CV).
#'     + `newdata` accepts either `NULL` (for using the original dataset,
#'     typically stored in `fit`) or data for new observations (at least in the
#'     form of a `data.frame`).
#' * `proj_predfun`: `proj_predfun(fits, newdata)` where:
#'     + `fits` accepts a `list` of length \eqn{S_{\mathrm{prj}}}{S_prj}
#'     containing this number of submodel fits. This `list` is the same as that
#'     returned by [project()] in its output element `outdmin` (which in turn is
#'     the same as the return value of `div_minimizer`, except if [project()]
#'     was used with an `object` of class `vsel` based on an L1 search as well
#'     as with `refit_prj = FALSE`).
#'     + `newdata` accepts data for new observations (at least in the form of a
#'     `data.frame`).
#' * `div_minimizer` does not need to have a specific prototype, but it needs to
#' be able to be called with the following arguments:
#'     + `formula` accepts either a standard [`formula`] with a single response
#'     (if \eqn{S_{\mathrm{prj}} = 1}{S_prj = 1} or in case of the
#'     augmented-data projection) or a [`formula`] with \eqn{S_{\mathrm{prj}} >
#'     1}{S_prj > 1} response variables [cbind()]-ed on the left-hand side in
#'     which case the projection has to be performed for each of the response
#'     variables separately.
#'     + `data` accepts a `data.frame` to be used for the projection. In case of
#'     the traditional or the latent projection, this dataset has \eqn{N} rows.
#'     In case of the augmented-data projection, this dataset has
#'     \eqn{N_{\mathrm{augcat}}}{N_augcat} rows.
#'     + `family` accepts an object of class `family`.
#'     + `weights` accepts either observation weights (at least in the form of a
#'     numeric vector) or `NULL` (for using a vector of ones as weights). In
#'     LOO CV with `validate_search = TRUE`, the left-out observation gets
#'     weight 0. `div_minimizer` must then give the fit without this
#'     observation. The default `div_minimizer` gives this fit without the
#'     response of this observation. For Gaussian additive submodels without
#'     group-level terms, its fixed basis of the smooth terms uses the predictor
#'     values of this observation (see option `projpred.smooth_fixed_basis` in
#'     [internal-global-options]).
#'     + `projpred_var` accepts an \eqn{N \times S_{\mathrm{prj}}}{N x S_prj}
#'     matrix of predictive variances (necessary for \pkg{projpred}'s internal
#'     GLM fitter) in case of the traditional or the latent projection and an
#'     \eqn{N_{\mathrm{augcat}} \times S_{\mathrm{prj}}}{N_augcat x S_prj}
#'     matrix (containing only `NA`s) in case of the augmented-data projection.
#'     + `projpred_ws_aug` accepts an \eqn{N \times S_{\mathrm{prj}}}{N x S_prj}
#'     matrix of expected values for the response in case of the traditional or
#'     the latent projection and an \eqn{N_{\mathrm{augcat}} \times
#'     S_{\mathrm{prj}}}{N_augcat x S_prj} matrix of probabilities for the
#'     response categories in case of the augmented-data projection.
#'     + `...` accepts further arguments specified by the user (or by
#'     \pkg{projpred}).
#'
#' The return value of these functions needs to be:
#' * `ref_predfun`: for the traditional or the latent projection, an \eqn{N
#' \times S_{\mathrm{ref}}}{N x S_ref} matrix; for the augmented-data
#' projection, an \eqn{S_{\mathrm{ref}} \times N \times C_{\mathrm{lat}}}{S_ref
#' x N x C_lat} array (the only exception is the augmented-data projection for
#' the [binomial()] family in which case `ref_predfun` needs to return an \eqn{N
#' \times S_{\mathrm{ref}}}{N x S_ref} matrix just like for the traditional
#' projection because the array is constructed by an internal wrapper function).
#' For the latent projection with more than one element in argument `dpars`, a
#' named `list` with one \eqn{N \times S_{\mathrm{ref}}}{N x S_ref} matrix for
#' each element of `dpars`.
#' * `proj_predfun`: for the traditional or the latent projection, an \eqn{N
#' \times S_{\mathrm{prj}}}{N x S_prj} matrix; for the augmented-data
#' projection, an \eqn{N \times C_{\mathrm{lat}} \times S_{\mathrm{prj}}}{N x
#' C_lat x S_prj} array.
#' * `div_minimizer`: a `list` of length \eqn{S_{\mathrm{prj}}}{S_prj}
#' containing this number of submodel fits.
#'
#' # Argument `extract_model_data`
#'
#' The function supplied to argument `extract_model_data` needs to have the
#' prototype
#' ```{r, eval = FALSE}
#' extract_model_data(object, newdata, wrhs = NULL, orhs = NULL,
#'                    extract_y = TRUE)
#' ```
#' where:
#' * `object` accepts the reference model fit as given in argument `object` (but
#' possibly refitted to a subset of the observations, as done in \eqn{K}-fold
#' CV).
#' * `newdata` accepts data for new observations (at least in the form of a
#' `data.frame`).
#' * `wrhs` accepts at least (i) a right-hand side formula consisting only of
#' the variable in `newdata` containing the observation weights or (ii) `NULL`
#' for using the observation weights corresponding to `newdata` (typically, the
#' observation weights are stored in a column of `newdata`; if the model was
#' fitted without observation weights, a vector of ones should be used).
#' * `orhs` accepts at least (i) a right-hand side formula consisting only of
#' the variable in `newdata` containing the offsets or (ii) `NULL` for using the
#' offsets corresponding to `newdata` (typically, the offsets are stored in a
#' column of `newdata`; if the model was fitted without offsets, a vector of
#' zeros should be used).
#' * `extract_y` accepts a single logical value indicating whether output
#' element `y` (see below) shall be `NULL` (`FALSE`) or not (`TRUE`).
#'
#' The return value of `extract_model_data` needs to be a `list` with elements
#' `y`, `weights`, and `offset`, each being a numeric vector containing the data
#' for the response, the observation weights, and the offsets, respectively. An
#' exception is that `y` may also be `NULL` (depending on argument `extract_y`),
#' a non-numeric vector, or a `factor`.
#'
#' The weights and offsets returned by `extract_model_data` will be assumed to
#' hold for the reference model as well as for the submodels.
#'
#' [init_refmodel()] calls `extract_model_data` once for the training data
#' (argument `object`, `newdata = NULL` replaced by argument `data`, `wrhs =
#' NULL`, `orhs = NULL`, and `extract_y = TRUE`). Later calls with these
#' arguments (for example by the prediction functions without `newdata`,
#' `weightsnew`, and `offsetnew`) get this result and do not call the function
#' again (with `extract_y = FALSE`, output element `y` is then `NULL`). So the
#' result needs to depend only on the arguments.
#'
#' Above, arguments `wrhs` and `orhs` were assumed to have defaults of `NULL`.
#' It should be possible to use defaults other than `NULL`, but we strongly
#' recommend to use `NULL`. If defaults other than `NULL` are used, they need to
#' imply the behaviors described at items "(ii)" (see the descriptions of `wrhs`
#' and `orhs`).
#'
#' # Augmented-data projection
#'
#' If a custom reference model for an augmented-data projection is needed, see
#' also [extend_family()].
#'
#' For the augmented-data projection, the response vector resulting from
#' `extract_model_data` is internally coerced to a `factor` (using
#' [as.factor()]). The levels of this `factor` have to be identical to
#' `family$cats` (*after* applying [extend_family()] internally; see
#' [extend_family()]'s argument `augdat_y_unqs`).
#'
#' Note that response-specific offsets (i.e., one length-\eqn{N} offset vector
#' per response category) are not supported by \pkg{projpred} yet. So far, only
#' offsets which are the same across all response categories are supported. This
#' is why in case of the [brms::categorical()] family, offsets are currently not
#' supported at all.
#'
#' Currently, `object = NULL` (i.e., a `datafit`; see section "Value") is not
#' supported in case of the augmented-data projection.
#'
#' # Latent projection
#'
#' If a custom reference model for a latent projection is needed, see also
#' [extend_family()].
#'
#' For the latent projection, `family$cats` (*after* applying [extend_family()]
#' internally; see [extend_family()]'s argument `latent_y_unqs`) currently must
#' not be `NULL` if the original (i.e., non-latent) response is a `factor`.
#' Conversely, if `family$cats` (*after* applying [extend_family()]) is
#' non-`NULL`, the response vector resulting from `extract_model_data` is
#' internally coerced to a `factor` (using [as.factor()]). The levels of this
#' `factor` have to be identical to that non-`NULL` element `family$cats`.
#'
#' Currently, `object = NULL` (i.e., a `datafit`; see section "Value") is not
#' supported in case of the latent projection.
#'
#' @return An object that can be passed to all the functions that take the
#'   reference model fit as the first argument, such as [varsel()],
#'   [cv_varsel()], [project()], [proj_linpred()], and [proj_predict()].
#'   Usually, the returned object is of class `refmodel`. However, if `object`
#'   is `NULL`, the returned object is of class `datafit` as well as of class
#'   `refmodel` (with `datafit` being first). Objects of class `datafit` are
#'   handled differently at several places throughout this package.
#'
#'   The elements of the returned object are not meant to be accessed directly
#'   but instead via downstream functions (see the functions mentioned above as
#'   well as [predict.refmodel()]).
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
#' # Define the reference model object explicitly:
#' ref <- get_refmodel(fit)
#' print(class(ref)) # gives `"refmodel"`
#' # Now see, for example, `?varsel`, `?cv_varsel`, and `?project` for
#' # possible post-processing functions. Most of the post-processing functions
#' # call get_refmodel() internally at the beginning, so you will rarely need
#' # to call get_refmodel() yourself.
#'
#' # A custom reference model object which may be used in a variable selection
#' # where the candidate predictors are not a subset of those used for the
#' # reference model's predictions:
#' ref_cust <- init_refmodel(
#'   fit,
#'   data = dat_gauss,
#'   formula = y ~ X6 + X7,
#'   family = gaussian(),
#'   cvfun = function(folds) {
#'     kfold(
#'       fit, K = max(folds), save_fits = TRUE, folds = folds, cores = 1
#'     )$fits[, "fit"]
#'   },
#'   dis = as.matrix(fit)[, "sigma"],
#'   cvrefbuilder = function(cvfit) {
#'     init_refmodel(cvfit,
#'                   data = dat_gauss[-cvfit$omitted, , drop = FALSE],
#'                   formula = y ~ X6 + X7,
#'                   family = gaussian(),
#'                   dis = as.matrix(cvfit)[, "sigma"],
#'                   called_from_cvrefbuilder = TRUE)
#'   }
#' )
#' # Now, the post-processing functions mentioned above (for example,
#' # varsel(), cv_varsel(), and project()) may be applied to `ref_cust`.
#'
NULL

# Function definitions ----------------------------------------------------

#' Print information about a reference model object
#'
#' This is the [print()] method for reference model objects (objects of class
#' `refmodel`). This method mainly exists to avoid cluttering the console when
#' printing such objects accidentally.
#'
#' @param x An object of class `refmodel` (returned by [get_refmodel()] or
#'   [init_refmodel()]).
#' @param ... Currently ignored.
#'
#' @return The input object `x` (invisible).
#'
#' @export
print.refmodel <- function(x, ...) {
  cat_cls(x)
  # Print information about `x` (the order of that information is from most
  # strongly tied uniquely to the reference model (top) to most strongly tied
  # uniquely to the submodels (bottom)).
  cat("Class of `fit` (first class only): ", utils::head(class(x$fit), 1), "\n",
      sep = "")
  if (!inherits(x, "datafit")) {
    cat("Number of posterior draws: ", length(x$wdraws_ref), "\n", sep = "")
  }
  cat("Number of observations: ", x$nobs, "\n", sep = "")
  if (x$family$for_augdat) {
    prj_meth <- "augmented-data"
  } else if (x$family$for_latent) {
    prj_meth <- "latent"
  } else {
    prj_meth <- "traditional"
  }
  cat("Projection method: ", prj_meth, "\n", sep = "")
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
  return(invisible(x))
}

#' Predictions or log posterior predictive densities from a reference model
#'
#' This is the [predict()] method for `refmodel` objects (returned by
#' [get_refmodel()] or [init_refmodel()]). It offers three types of output which
#' are all based on the reference model and new (or old) observations: Either
#' the linear predictor on link scale, the linear predictor transformed to
#' response scale, or the log posterior predictive density.
#'
#' @template args-newdata
#' @param object An object of class `refmodel` (returned by [get_refmodel()] or
#'   [init_refmodel()]).
#' @param ynew If not `NULL`, then this needs to be a vector of new (or old)
#'   response values. See also section "Value" below. In case of (i) the
#'   augmented-data projection or (ii) the latent projection with `type =
#'   "response"` and `object$family$cats` being not `NULL`, `ynew` is internally
#'   coerced to a `factor` (using [as.factor()]). The levels of this `factor`
#'   have to be a subset of `object$family$cats` (see [extend_family()]'s
#'   arguments `augdat_y_unqs` and `latent_y_unqs`, respectively).
#' @param type Usually only relevant if `is.null(ynew)`, but for the latent
#'   projection, this also affects the `!is.null(ynew)` case (see below). The
#'   scale on which the predictions are returned, either `"link"` or
#'   `"response"` (see [predict.glm()] but note that [predict.refmodel()] does
#'   not adhere to the typical \R convention of a default prediction on link
#'   scale). For both scales, the predictions are averaged across the posterior
#'   draws. In case of the latent projection, argument `type` is similar in
#'   spirit to argument `resp_oscale` from other functions: If (i)
#'   `is.null(ynew)`, then argument `type` affects the predictions as described
#'   above. In that case, note that `type = "link"` yields the linear predictors
#'   without any modifications that may be due to the original response
#'   distribution (e.g., for a [brms::cumulative()] model, the ordered
#'   thresholds are not taken into account). If (ii) `!is.null(ynew)`, then
#'   argument `type` also affects the scale of the log posterior predictive
#'   densities (`type = "response"` for the original response scale, `type =
#'   "link"` for the latent Gaussian scale).
#' @param ... Currently ignored.
#'
#' @details Argument `weightsnew` is only relevant if `!is.null(ynew)`.
#'
#'   In case of a multilevel reference model, group-level effects for new group
#'   levels are drawn randomly from a (multivariate) Gaussian distribution. When
#'   setting `projpred.mlvl_pred_new` to `TRUE`, all group levels from `newdata`
#'   (even those that already exist in the original dataset) are treated as new
#'   group levels (if `is.null(newdata)`, all group levels from the original
#'   dataset are considered as new group levels in that case).
#'
#' @return In the following, \eqn{N}, \eqn{C_{\mathrm{cat}}}{C_cat}, and
#'   \eqn{C_{\mathrm{lat}}}{C_lat} from help topic [refmodel-init-get] are used.
#'   Furthermore, let \eqn{C} denote either \eqn{C_{\mathrm{cat}}}{C_cat} (if
#'   `type = "response"`) or \eqn{C_{\mathrm{lat}}}{C_lat} (if `type = "link"`).
#'   Then, if `is.null(ynew)`, the returned object contains the reference
#'   model's predictions (with the scale depending on argument `type`) as:
#'   * a length-\eqn{N} vector in case of (i) the traditional projection, (ii)
#'   the latent projection with `type = "link"`, or (iii) the latent projection
#'   with `type = "response"` and `object$family$cats` being `NULL`;
#'   * an \eqn{N \times C}{N x C} matrix in case of (i) the augmented-data
#'   projection or (ii) the latent projection with `type = "response"` and
#'   `object$family$cats` being not `NULL`.
#'
#'   If `!is.null(ynew)`, the returned object is a length-\eqn{N} vector of log
#'   posterior predictive densities evaluated at `ynew`.
#'
#' @export
predict.refmodel <- function(object, newdata = NULL, ynew = NULL,
                             offsetnew = NULL, weightsnew = NULL,
                             type = "response", ...) {
  if (inherits(object, "datafit")) {
    rlang::abort("Cannot make predictions for an `object` of class `datafit`.")
  }
  refmodel <- object
  stop_multi_dpar(refmodel, "predict.refmodel()")
  rlang::check_string(type)
  type <- rlang::arg_match(type, c("response", "link"))
  if (!is.null(newdata)) {
    if (!inherits(newdata, c("matrix", "data.frame"))) {
      rlang::stop_input_type(newdata, c("a data frame", "a matrix"),
                             allow_null = TRUE)
    }
    # (complete.cases() as in na.fail(), which this check replaces)
    if (!all(stats::complete.cases(newdata))) {
      rlang::abort("`newdata` must not contain missing values.")
    }
  }
  nobs_new <- if (is.null(newdata)) refmodel$nobs else nrow(newdata)
  if (!is.null(ynew) && NROW(ynew) != nobs_new) {
    rlang::abort(paste0(
      "`ynew` must have one value per observation (", nobs_new, "), not ",
      NROW(ynew), "."
    ))
  }
  if (!is.null(ynew) && (!is.numeric(ynew) || NCOL(ynew) != 1) &&
      is.null(refmodel$family$cats)) {
    rlang::abort("Argument `ynew` must be a numeric vector.")
  }
  if (!is.null(ynew) && !is.null(refmodel$family$cats) &&
      (!refmodel$family$for_latent || type == "response")) {
    ynew <- as.factor(ynew)
    if (!all(levels(ynew) %in% refmodel$family$cats)) {
      if (refmodel$family$for_augdat) {
        y_unqs_str <- "augdat_y_unqs"
      } else {
        y_unqs_str <- "latent_y_unqs"
      }
      rlang::abort(paste0(
        "The levels of the response variable (after coercing it to a ",
        "`factor`) have to be a subset of `family$cats`. Either modify ",
        "`ynew` accordingly or see the documentation for extend_family()'s ",
        "argument `", y_unqs_str, "` to solve this."
      ))
    }
    # Re-assign the original levels because some levels might be missing:
    ynew <- factor(ynew, levels = refmodel$family$cats)
  } else if (!is.null(ynew) &&
             refmodel$family$for_latent &&
             is.null(refmodel$family$cats) &&
             (is.factor(ynew) || is.character(ynew) || is.logical(ynew))) {
    rlang::abort(paste0(
      "If the original (i.e., non-latent) response is `factor`-like, ",
      "`family$cats` must not be `NULL`. See the documentation for ",
      "extend_family()'s argument `latent_y_unqs` to solve this."
    ))
  }

  w_o <- with_error_call(refmodel$extract_model_data(
    refmodel$fit, newdata = newdata, wrhs = weightsnew, orhs = offsetnew,
    extract_y = FALSE
  ))
  weightsnew <- w_o$weights
  offsetnew <- w_o$offset
  if (!is.null(newdata) && inherits(refmodel$fit, "stanreg") &&
      length(refmodel$fit$offset) > 0) {
    if ("projpred_internal_offs_stanreg" %in% names(newdata)) {
      rlang::abort(paste0(
        "Need to write to column `projpred_internal_offs_stanreg` of ",
        "`newdata`, but that column already exists. Please rename this ",
        "column in `newdata` and try again."
      ))
    }
    newdata$projpred_internal_offs_stanreg <- offsetnew
  }

  ## ref_predfun returns eta = link(mu)
  eta <- refmodel$ref_predfun(refmodel$fit, newdata = newdata,
                              excl_offs = FALSE)
  # (only the response-scale functions need these variables)
  data_oscale <- NULL
  if (refmodel$family$for_latent && type == "response") {
    data_oscale <- latent_oscale_data(refmodel$family,
                                      newdata %||% refmodel$fetch_data())
  }

  if (is.null(ynew)) {
    if (type == "link") {
      pred <- eta
    } else {
      if (refmodel$family$for_latent) {
        pred <- call_oscale(
          refmodel$family$latent_ilink,
          t(eta), cl_ref = seq_along(refmodel$wdraws_ref),
          wdraws_ref = rep(1, length(refmodel$wdraws_ref)),
          data_oscale = data_oscale
        )
        if (length(dim(pred)) < 2) {
          stop("Unexpected structure for the output of `latent_ilink`.")
        }
        pred <- latent_epred_apply(
          refmodel$family, pred, dis = refmodel$dis,
          cl_ref = seq_along(refmodel$wdraws_ref),
          wdraws_ref = rep(1, length(refmodel$wdraws_ref)),
          data_oscale = data_oscale
        )
        if (length(dim(pred)) == 3) {
          pred <- arr2augmat(pred, margin_draws = 1)
        }
        if (all(is.na(pred))) {
          message(
            "`latent_ilink` (or `latent_epred`) returned only `NA`s, so the ",
            "output will also be `NA` as long as `type = \"response\"`."
          )
        }
      } else {
        pred <- refmodel$family$linkinv(eta)
      }
    }
    was_augmat <- inherits(pred, "augmat")
    ## integrate over the draws
    if (type == "link" || !refmodel$family$for_latent || was_augmat) {
      pred <- rowMeans(pred)
    } else {
      pred <- colMeans(pred)
    }
    if (was_augmat) {
      pred <- matrix(pred, nrow = nrow(newdata) %||% refmodel$nobs)
    }
    return(pred)
  } else {
    ## evaluate the log posterior predictive density at the given ynew values
    if (refmodel$family$for_latent && type == "response") {
      mu_oscale <- call_oscale(
        refmodel$family$latent_ilink,
        t(eta), cl_ref = seq_along(refmodel$wdraws_ref),
        wdraws_ref = rep(1, length(refmodel$wdraws_ref)),
        data_oscale = data_oscale
      )
      if (length(dim(mu_oscale)) < 2) {
        stop("Unexpected structure for the output of `latent_ilink`.")
      }
      loglik <- call_oscale(
        refmodel$family$latent_ll_oscale,
        mu_oscale, dis = refmodel$dis, y_oscale = ynew, wobs = weightsnew,
        cens = eval_el2_not_null(attr(refmodel$family$latent_ll_oscale,
                                      "cens_var"),
                                 newdata %||% refmodel$fetch_data()),
        cl_ref = seq_along(refmodel$wdraws_ref),
        wdraws_ref = rep(1, length(refmodel$wdraws_ref)),
        data_oscale = data_oscale
      )
      if (!is.matrix(loglik)) {
        stop("Unexpected structure for the output of `latent_ll_oscale`.")
      }
      if (all(is.na(mu_oscale))) {
        message(
          "`latent_ilink` returned only `NA`s, so the output will also be ",
          "`NA` as long as `type = \"response\"`."
        )
      } else if (all(is.na(loglik))) {
        message(
          "`latent_ll_oscale` returned only `NA`s, so the output will also be ",
          "`NA` as long as `type = \"response\"`."
        )
      }
      S <- nrow(loglik)
      marg_obs <- 2
    } else {
      if (refmodel$family$for_latent) {
        if (all(is.na(refmodel$dis))) {
          message(
            "Cannot calculate LPD values if `type = \"link\"` and ",
            "`<refmodel>$dis` consists of only `NA`s. If it is not possible to ",
            "supply values to argument `dis` of init_refmodel(), consider ",
            "switching to `type = \"response\"` (which might require the ",
            "specification of functions needed by extend_family())."
          )
        }
        if (is.null(newdata)) {
          newdata_lat <- newdata
          if (inherits(refmodel$fit, "stanreg") &&
              length(refmodel$fit$offset) > 0) {
            newdata_lat <- refmodel$fetch_data()
            newdata_lat$projpred_internal_offs_stanreg <- offsetnew
          }
          ynew <- rowMeans(refmodel$ref_predfun(
            fit = refmodel$fit,
            newdata = newdata_lat,
            excl_offs = FALSE,
            mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)
          ))
        }
      }
      loglik <- refmodel$family$ll_fun(
        refmodel$family$linkinv(eta), refmodel$dis, ynew, weightsnew,
        eta = eta
      )
      S <- ncol(loglik)
      marg_obs <- 1
    }
    lpd <- apply(loglik, marg_obs, log_sum_exp) - log(S)
    return(lpd)
  }
}

fetch_data <- function(data, obs = NULL, newdata = NULL) {
  if (is.null(obs)) {
    if (is.null(newdata)) {
      data_out <- data
    } else {
      data_out <- newdata
    }
  } else if (is.null(newdata)) {
    data_out <- data[obs, , drop = FALSE]
  } else {
    data_out <- newdata[obs, , drop = FALSE]
  }
  return(as.data.frame(data_out))
}

# The `proj_predfun` of the augmented-data projection: `predfun` (which gives
# an array) with its output as an augmented-rows matrix. The function is made
# here, so that its environment holds only `predfun` and not the objects of
# init_refmodel() (such as the fit).
augmat_predfun <- function(predfun) {
  force(predfun)
  return(function(fits, newdata) {
    augprd_arr <- predfun(fits, newdata = newdata)
    return(arr2augmat(augprd_arr))
  })
}

# The `latent_ilink` function of an rstanarm::stan_polr() reference model with
# the threshold draws `thres_draws` (S x C_lat) and the link function name
# `link`. The function is made here, so that its environment holds only these
# two objects and not the objects of get_refmodel.stanreg() (such as the fit).
latent_ilink_polr <- function(thres_draws, link) {
  force(thres_draws)
  force(link)
  return(function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    thres_agg <- cl_agg(thres_draws, cl = cl_ref, wdraws = wdraws_ref)
    lpreds_thres <- apply(thres_agg, 2, function(thres_agg_c) {
      # Notes on dimensionalities (with S_agg = `nrow(lpreds)`):
      # * `thres_agg` is S_agg x C_lat (with C_lat = `ncats - 1L` =
      #   `nthres`) and thus `thres_agg_c` is a vector of length S_agg,
      # * `lpreds` is S_agg x N (with N denoting the number of (possibly
      #   new) observations (not necessarily the original number of
      #   observations)).
      thres_agg_c - lpreds
    }, simplify = FALSE)
    # Coerce to an S_agg x N x C_lat array:
    lpreds_thres <- do.call(abind::abind, c(lpreds_thres, rev.along = 0))
    # Transform to response space, yielding an S_agg x N x C_cat array:
    return(augdat_ilink_cumul(lpreds_thres, link = link))
  })
}

refprd <- function(fit, newdata = NULL) {
  # For safety reasons, keep `transform = FALSE` even though this should
  # be the default in all posterior_linpred() methods (but we cannot be
  # sure with regard to user-defined posterior_linpred() methods):
  linpred_out <- posterior_linpred(
    fit, transform = FALSE, newdata = newdata
  )
  if (length(dim(linpred_out)) == 2) {
    linpred_out <- t(linpred_out)
  } else if (length(dim(linpred_out)) != 3) {
    # A 3-dimensional array would be ok for the augmented-data projection
    # (and doesn't need any transposition or permutation of its
    # dimensions). Everything else is unexpected.
    stop("Unexpected structure for posterior_linpred()'s output. Please ",
         "notify the package maintainer.")
  }
  return(linpred_out)
}

#' Extract response values, observation weights, and offsets
#'
#' A helper function for extracting response values, observation weights, and
#' offsets from a dataset. It is designed for use in the `extract_model_data`
#' function of custom reference model objects (see [init_refmodel()]).
#'
#' @param newdata The `data.frame` from which at least the response values
#'   should be extracted.
#' @param wrhs Either a right-hand side formula consisting only of the variable
#'   in `newdata` containing the weights, `NULL` (for using a vector of ones),
#'   or directly the numeric vector of observation weights.
#' @param orhs Either a right-hand side formula consisting only of the variable
#'   in `newdata` containing the offsets, `NULL` (for using a vector of zeros),
#'   or directly the numeric vector of offsets.
#' @param resp_form If this is a formula, then the second element of this
#'   formula (if the formula is a standard formula with both left-hand and
#'   right-hand side, then its second element is the left-hand side; if the
#'   formula is a right-hand side formula, then its second element is the
#'   right-hand side) will be extracted from `newdata` (so `resp_form` may be
#'   either a standard formula or a right-hand side formula, but in the latter
#'   case, the right-hand side should consist only of the response variable). In
#'   all other cases, `NULL` will be returned for element `y` of the output
#'   `list`.
#'
#' @return A `list` with elements `y`, `weights`, and `offset`, each being a
#'   numeric vector containing the data for the response, the observation
#'   weights, and the offsets, respectively. An exception is that `y` may also
#'   be `NULL` (depending on argument `resp_form`), a non-numeric vector, or a
#'   `factor`.
#'
#' @seealso [init_refmodel()]
#'
#' @export
y_wobs_offs <- function(newdata, wrhs = NULL, orhs = NULL, resp_form) {
  if (inherits(wrhs, "formula")) {
    if (is.null(newdata)) {
      rlang::abort("y_wobs_offs() needs non-NULL `newdata` in this case.")
    }
    weights <- eval_rhs(wrhs, newdata)
  } else if (is.null(wrhs)) {
    if (is.null(newdata)) {
      rlang::abort("y_wobs_offs() needs non-NULL `newdata` in this case.")
    }
    weights <- rep(1, nrow(newdata))
  } else {
    weights <- wrhs
  }

  if (inherits(orhs, "formula")) {
    if (is.null(newdata)) {
      rlang::abort("y_wobs_offs() needs non-NULL `newdata` in this case.")
    }
    offset <- eval_rhs(orhs, newdata)
  } else if (is.null(orhs)) {
    if (is.null(newdata)) {
      rlang::abort("y_wobs_offs() needs non-NULL `newdata` in this case.")
    }
    offset <- rep(0, nrow(newdata))
  } else {
    offset <- orhs
  }

  if (inherits(resp_form, "formula")) {
    if (is.null(newdata)) {
      rlang::abort("y_wobs_offs() needs non-NULL `newdata` in this case.")
    }
    y <- eval_el2(resp_form, newdata)
  } else {
    y <- NULL
  }

  return(nlist(y, weights, offset))
}

#' @rdname refmodel-init-get
#' @export
get_refmodel <- function(object, ...) {
  UseMethod("get_refmodel")
}

#' @rdname refmodel-init-get
#' @export
get_refmodel.refmodel <- function(object, ...) {
  # If the object is already of class `refmodel`, then simply return it as is:
  object
}

#' @rdname refmodel-init-get
#' @export
get_refmodel.vsel <- function(object, ...) {
  # The reference model is stored in the `object` of class `vsel`:
  object$refmodel
}

#' @rdname refmodel-init-get
#' @export
get_refmodel.projection <- function(object, ...) {
  # The reference model is stored in the `object` of class `projection`:
  object$refmodel
}

#' @rdname refmodel-init-get
#' @export
get_refmodel.default <- function(object, family = NULL, ...) {
  return(with_error_call(
    init_refmodel(object = object, family = family %||% family(object), ...),
    from = "init_refmodel"
  ))
}

# With argument `random`, rstanarm::stan_gamm4() stores the model frame as the
# `data` element of the fit. For an expression in the formula (for example
# `cbind(y, n - y)`), the model frame has a column for the expression, but no
# column for the variables in the expression. This function returns the names
# of these variables.
gamm4_vars_miss <- function(object) {
  data <- object$data
  trms <- attr(data, "terms")
  if (is.null(object$glmod) || !is.data.frame(data) || is.null(trms)) {
    return(character())
  }
  vars <- as.list(attr(trms, "variables"))[-1]
  vars_expr <- unlist(lapply(Filter(Negate(is.name), vars), all.vars))
  return(setdiff(vars_expr, names(data)))
}

# For t2() terms, mgcv uses one identifiability constraint for the fit and
# another one for the prediction. The coefficients of an rstanarm::stan_gamm4()
# fit are in the basis of `fit$x`, which is
# `predict(fit$jam, type = "lpmatrix") %*% fit$jam$P`, but rstanarm predicts
# without `P`. This function computes `linpred` (draws x observations, from
# posterior_linpred() with offsets `offset`) again with the correct
# population-level part.
gamm4_linpred_fix <- function(fit, linpred, newdata = NULL, offset) {
  if (!inherits(fit, "gamm4") || is.null(fit$jam$P)) {
    return(linpred)
  }
  if (is.null(newdata)) {
    x_jam <- predict(fit$jam, type = "lpmatrix")
  } else {
    x_jam <- predict(fit$jam, newdata = newdata, type = "lpmatrix")
  }
  beta <- as.matrix(fit, pars = colnames(x_jam))
  if (!identical(dim(fit$jam$P), rep(ncol(x_jam), 2L)) ||
      !identical(dim(linpred), c(nrow(beta), nrow(x_jam))) ||
      length(offset) != nrow(x_jam)) {
    stop("Unexpected structure of the rstanarm::stan_gamm4() fit. Please ",
         "notify the package maintainer.")
  }
  linpred_fix <- tcrossprod(beta, x_jam %*% fit$jam$P) +
    rep(offset, each = nrow(beta))
  if (!is.null(fit$glmod)) {
    # Add the group-level part:
    linpred_fix <- linpred_fix + linpred -
      posterior_linpred(fit, newdata = newdata, re.form = NA, offset = offset)
  }
  linpred[] <- as.matrix(linpred_fix)
  return(linpred)
}

#' @rdname refmodel-init-get
#' @export
get_refmodel.stanreg <- function(object, latent = FALSE, dis = NULL,
                                 cvfun = NULL, cvrefbuilder = NULL, ...) {
  if (!requireNamespace("rstanarm", quietly = TRUE)) {
    rlang::abort("Please install the 'rstanarm' package.")
  }
  check_functions_or_null(list(cvfun = cvfun, cvrefbuilder = cvrefbuilder))
  rlang::check_bool(latent)

  # Family ------------------------------------------------------------------

  family <- family(object)
  if (object$stan_function == "stan_polr") {
    # Create a custom family (in particular, to have `family$family`):
    if (family == "logistic") {
      family <- "logit"
    } else if (family == "loglog") {
      rlang::abort(paste0(
        "Currently, the \"", family, "\" link is not supported by ",
        "projpred."
      ))
    }
    family <- structure(list(family = "cumulative_rstanarm",
                             link = family,
                             cats = levels(object$y)),
                        class = "family")
  }

  # Data --------------------------------------------------------------------

  data <- object$data
  if (!is.data.frame(data)) {
    rlang::abort(paste0(
      "The rstanarm fit has no data frame of the data. Fit the model with ",
      "argument `data` of the rstanarm modeling function."
    ))
  }
  # rstanarm stores the contrasts of the fit in `object$contrasts`, not as
  # attributes of the factor columns (init_refmodel() takes them from these
  # attributes). A matrix for other levels (for example, if the fit dropped an
  # unused level) is left out:
  for (nm in intersect(names(object$contrasts), names(data))) {
    ctr <- object$contrasts[[nm]]
    if (is.factor(data[[nm]]) && is.null(attr(data[[nm]], "contrasts")) &&
        (!is.matrix(ctr) || nrow(ctr) == nlevels(data[[nm]]))) {
      contrasts(data[[nm]]) <- ctr
    }
  }

  # Weights (for the observations):
  if (family$family == "binomial" && length(object$weights) > 0) {
    rlang::abort(paste0(
      "In case of the binomial family, projpred cannot handle observation ",
      "weights (apart from the numbers of trials)."
    ))
  }
  # rstanarm::stan_gamm4() doesn't store obs. weights in `object$weights`:
  if (object$stan_function == "stan_gamm4" &&
      "weights" %in% names(as.list(object$call)) &&
      "(weights)" %in% names(data) &&
      length(object$weights) == 0) {
    object$weights <- data[["(weights)"]]
  }
  # The `!all(object$weights == 1)` check is needed for stan_polr() fits:
  if (length(object$weights) > 0 && !all(object$weights == 1)) {
    if ("projpred_internal_wobs_stanreg" %in% names(data)) {
      rlang::abort(paste0(
        "Need to write to column `projpred_internal_wobs_stanreg` of ",
        "`data`, but that column already exists. Please rename this ",
        "column in `data` and try again."
      ))
    }
    data$projpred_internal_wobs_stanreg <- object$weights
    default_wrhs <- ~ projpred_internal_wobs_stanreg
  } else {
    default_wrhs <- NULL
  }

  # Offsets:
  # The `!all(object$offset == 0)` check is needed for stan_polr() fits:
  if (length(object$offset) > 0 && !all(object$offset == 0)) {
    # Element `stan_function` (needed here for handling rstanarm issue #546) is
    # not documented in `?rstanarm::`stanreg-objects``, so check at least its
    # length and type:
    if (length(object$stan_function) != 1 ||
        !is.vector(object$stan_function, mode = "character")) {
      stop("Unexpected value of `object$stan_function`. Please notify the ",
           "package maintainer.")
    }
    if (object$stan_function == "stan_gamm4") {
      rlang::abort(paste0(
        "Because of rstanarm issue #546 (see GitHub), projpred cannot ",
        "allow offsets for additive models (fit with ",
        "rstanarm::stan_gamm4())."
      ))
    }
    if ("projpred_internal_offs_stanreg" %in% names(data)) {
      rlang::abort(paste0(
        "Need to write to column `projpred_internal_offs_stanreg` of ",
        "`data`, but that column already exists. Please rename this ",
        "column in `data` and try again."
      ))
    }
    data$projpred_internal_offs_stanreg <- object$offset
    default_orhs <- ~ projpred_internal_offs_stanreg
  } else {
    default_orhs <- NULL
  }

  # Formula -----------------------------------------------------------------

  if (inherits(object, "gamm4")) {
    formula <- formula.gamm4(object)
    vars_miss <- gamm4_vars_miss(object)
    if (length(vars_miss) > 0) {
      rlang::abort(paste0(
        "The `data` element of this rstanarm::stan_gamm4() fit (with ",
        "argument `random`) lacks the variable(s) ",
        paste0("`", vars_miss, "`", collapse = ", "), " of the model ",
        "formula. This is rstanarm issue #545 ",
        "(https://github.com/stan-dev/rstanarm/issues/545). To work around ",
        "it, set `fit$data` to the data frame that you gave to ",
        "stan_gamm4(), for example with `fit$data <- dat`. Use only the ",
        "rows that the fit used. Then call get_refmodel() again. K-fold CV ",
        "with the default `cvfun` still fails because of the same issue."
      ))
    }
    if (!is.null(object$glmod) && nrow(data) != NROW(object$y)) {
      rlang::abort(paste0(
        "The `data` element of this rstanarm::stan_gamm4() fit has ",
        nrow(data), " rows, but the fit has ", NROW(object$y),
        " rows. Use only the rows that the fit used. The fit leaves out ",
        "rows with missing values and rows outside of `subset`."
      ))
    }
  } else {
    formula <- formula(object)
  }

  if (!inherits(formula, "formula")) {
    rlang::abort(paste0(
      "The formula of the rstanarm fit is not a formula object. Fit the ",
      "model with a formula, not with a character string."
    ))
  }
  # Expand `.` with the columns of the fit data, not with the internal
  # columns for the weights and offsets:
  formula <- expand_formula(formula, object$data)
  response_name <- extract_terms_response(formula)$response
  # The numbers of trials of a 2-column response in the latent projection:
  trials_2col <- NULL
  # Formulas that give the observation weights and the offsets from the columns
  # of `newdata` (see extract_model_data() below):
  wobs_rule <- NULL
  if (!is.null(default_wrhs)) {
    wobs_rule <- stanreg_newdata_rule(
      list(object$call[["weights"]]), data = data, target = object$weights,
      env = environment(formula)
    )
  }
  offs_rule <- NULL
  if (!is.null(default_orhs)) {
    tt <- terms(formula)
    offs_exprs <- as.list(attr(tt, "variables"))[-1][attr(tt, "offset")]
    if (!is.null(object$call[["offset"]])) {
      offs_exprs <- c(offs_exprs, list(object$call[["offset"]]))
    }
    offs_rule <- stanreg_newdata_rule(offs_exprs, data = data,
                                      target = object$offset,
                                      env = environment(formula))
  }
  if (length(response_name) == 2) {
    if (family$family != "binomial") {
      rlang::abort(
        "For non-binomial families, a two-column response is not allowed."
      )
    }
    if (!is.null(default_wrhs)) {
      rlang::abort(paste0(
        "Observation weights other than the numbers of trials are not ",
        "allowed for the binomial family."
      ))
    }
    if (latent) {
      # The latent projection uses observation weights of 1 and gets the
      # numbers of trials from `latent_oscale_vars` (see
      # latent_binom_trials_setup()):
      if ("latent_oscale_vars" %in% ...names()) {
        rlang::abort(paste0(
          "For a 2-column binomial response, the latent projection takes ",
          "the numbers of trials from the response columns. Do not supply ",
          "argument `latent_oscale_vars`."
        ))
      }
      trials_2col <- trials_2col_formula(response_name,
                                         env = environment(formula))
    } else {
      if ("projpred_internal_wobs_stanreg" %in% names(data)) {
        rlang::abort(paste0(
          "Need to write to column `projpred_internal_wobs_stanreg` of ",
          "`data`, but that column already exists. Please rename this ",
          "column in `data` and try again."
        ))
      }
      data$projpred_internal_wobs_stanreg <- eval_rhs(
        as.formula(paste(
          "~", response_name[2], "+", response_name[1]
        )),
        data = data
      )
      default_wrhs <- ~ projpred_internal_wobs_stanreg
      wobs_rule <- stanreg_newdata_rule(
        lapply(response_name, str2lang), data = data,
        target = data$projpred_internal_wobs_stanreg,
        env = environment(formula)
      )
    }
    response_name <- response_name[1]
  } else if (length(response_name) > 2) {
    rlang::abort("The response is not allowed to have more than two columns.")
  }
  resp_form <- as.formula(paste("~", response_name))
  formula <- update(formula, as.formula(paste(response_name, "~ .")))

  # Functions ---------------------------------------------------------------

  extract_model_data <- function(object, newdata, wrhs = NULL, orhs = NULL,
                                 extract_y = TRUE) {
    if (!extract_y) {
      resp_form <- NULL
    }
    if (is.null(newdata)) {
      newdata <- data
      if (is.null(wrhs)) {
        wrhs <- default_wrhs
      }
      if (is.null(orhs)) {
        orhs <- default_orhs
      }
    } else {
      if (!is.null(default_wrhs) && is.null(wrhs)) {
        if ("projpred_internal_wobs_stanreg" %in% names(newdata)) {
          wrhs <- default_wrhs
        } else {
          wrhs <- stanreg_newdata_rule_check(wobs_rule, newdata,
                                             what = "observation weights",
                                             arg = "weightsnew")
        }
      }
      if (!is.null(default_orhs) && is.null(orhs)) {
        if ("projpred_internal_offs_stanreg" %in% names(newdata)) {
          orhs <- default_orhs
        } else {
          orhs <- stanreg_newdata_rule_check(offs_rule, newdata,
                                             what = "offsets",
                                             arg = "offsetnew")
        }
      }
    }
    return(y_wobs_offs(newdata = newdata, wrhs = wrhs, orhs = orhs,
                       resp_form = resp_form))
  }

  ref_predfun <- function(fit, newdata = NULL) {
    # The easiest way to deal with rstanarm issue #541 and rstanarm issue #542,
    # changes between rstanarm versions 2.21.2 and 2.21.3 with respect to these
    # issues, and the fact that offsets may be specified via argument `offset`
    # of the respective model-fitting function (e.g., rstanarm::stan_glm()) is
    # to include offsets explicitly in the call to
    # rstanarm:::posterior_linpred.stanreg().

    # Observation weights are not needed here, so use a vector of ones for
    # `wrhs` to avoid potential conflicts for a non-`NULL` default `wrhs`:
    offs <- extract_model_data(fit, newdata = newdata,
                               wrhs = rep(1, nrow(newdata %||% data)),
                               extract_y = FALSE)$offset
    n_obs <- nrow(newdata %||% data)
    if (length(offs) == 1) {
      offs <- rep(offs, n_obs)
    } else if (length(offs) != n_obs) {
      stop("Unexpected length of element `offset` returned by ",
           "extract_model_data() (see `?init_refmodel`).")
    }
    linpred_out <- posterior_linpred(fit, newdata = newdata, offset = offs)
    stopifnot(length(dim(linpred_out)) == 2)
    linpred_out <- gamm4_linpred_fix(fit, linpred_out, newdata = newdata,
                                     offset = offs)
    aug_data <- fit$stan_function == "stan_polr" && !latent
    if (aug_data) {
      # Since rstanarm::posterior_linpred.stanreg() doesn't offer an argument
      # like `incl_thres` of brms::posterior_linpred.brmsfit(), we need to
      # incorporate the thresholds into the linear predictors by hand:
      linpred_out <- apply(
        as.matrix(fit)[, names(fit$zeta), drop = FALSE],
        2,
        function(x) {
          x - linpred_out
        },
        simplify = FALSE
      )
      linpred_out <- abind::abind(linpred_out, rev.along = 0)
    } else {
      linpred_out <- t(linpred_out)
    }
    return(linpred_out)
  }

  if (is.null(cvfun)) {
    cvfun <- function(folds) {
      # Use `cores = 1` because of rstanarm issue #551. In fact, this issue
      # only affects Windows systems, but since `cores = 1` leads to an *inner*
      # parallelization (i.e., across chains, not across CV folds) with
      # `stan_cores <- getOption("mc.cores", 1)` cores, this should also be
      # suitable for other systems:
      kfold(
        object, K = max(folds), save_fits = TRUE, folds = folds, cores = 1
      )$fits[, "fit"]
    }
  }

  if (is.null(cvrefbuilder)) {
    # Keep the user's `dis` (possibly `NULL`) for the folds. The default set
    # below uses the full-data `sigma`; with `NULL`, each fold takes `sigma`
    # from its own refit.
    dis_user <- dis
    cvrefbuilder <- function(cvfit) {
      get_refmodel(cvfit, latent = latent, dis = dis_user,
                   called_from_cvrefbuilder = TRUE, ...)
    }
  }

  # Miscellaneous -----------------------------------------------------------

  if (is.null(dis) && !latent && has_dispersion(family)) {
    dis <- data.frame(object)[, "sigma"]
  } else if (is.null(dis) && !latent &&
             isTRUE(family$family == "neg_binomial_2")) {
    # rstanarm calls the shape of the negative binomial family
    # `reciprocal_dispersion`:
    dis <- as.matrix(object)[, "reciprocal_dispersion"]
  }

  # Augmented-data projection -----------------------------------------------

  aug_data <- object$stan_function == "stan_polr" && !latent
  if (aug_data) {
    args_augdat <- list(
      augdat_link = augdat_link_cumul,
      augdat_ilink = augdat_ilink_cumul,
      augdat_args_link = list(link = family$link),
      augdat_args_ilink = list(link = family$link)
    )
  } else {
    args_augdat <- list()
  }

  # Latent projection -------------------------------------------------------

  args_latent <- list(latent = latent)
  if (latent) {
    if (object$stan_function == "stan_polr") {
      draws_mat <- as.matrix(object)
      thres_nms <- names(object$zeta)
      thres_draws <- draws_mat[, thres_nms, drop = FALSE]
      args_latent <- c(args_latent, list(
        latent_ilink = latent_ilink_polr(thres_draws, link = family$link)
      ))
      # Free up some memory:
      rm(draws_mat)
    }
    if (!is.null(trials_2col)) {
      args_latent <- c(args_latent, list(latent_oscale_vars = trials_2col))
    }
    # TODO (latent): Add response-scale support for more families: For
    # response-scale support, they all need a specific `latent_ilink` function;
    # some families (those for which the response can be numeric) also require
    # specific `latent_ll_oscale` and `latent_ppd_oscale` functions. The
    # binomial family has response-scale support implemented natively in
    # projpred.
  }

  # Output ------------------------------------------------------------------

  args_basic <- list(
    object = object, data = data, formula = formula, family = family,
    ref_predfun = ref_predfun, extract_model_data = extract_model_data,
    dis = dis, cvfun = cvfun, cvrefbuilder = cvrefbuilder
  )
  return(with_error_call(
    do_call("init_refmodel", args = c(args_basic, args_augdat, args_latent,
                                     list(...))),
    from = "init_refmodel"
  ))
}

#' @rdname refmodel-init-get
#' @export
init_refmodel <- function(object, data, formula, family, ref_predfun = NULL,
                          div_minimizer = NULL, proj_predfun = NULL,
                          extract_model_data = NULL, cvfun = NULL,
                          cvfits = NULL, dis = NULL, cvrefbuilder = NULL,
                          called_from_cvrefbuilder = FALSE, dpars = NULL,
                          ...) {
  # brms calls init_refmodel() through do_call(), so the call of this frame is
  # `.fun()`. Then errors about user input name the innermost get_refmodel()
  # call (or have no call):
  if (identical(rlang::call_name(sys.call()), ".fun")) {
    rlang::local_error_call(get_refmodel_frame())
  }

  check_functions_or_null(list(
    ref_predfun = ref_predfun, div_minimizer = div_minimizer,
    proj_predfun = proj_predfun, extract_model_data = extract_model_data,
    cvfun = cvfun, cvrefbuilder = cvrefbuilder
  ))
  if (!is.null(cvfits) && !is.list(cvfits)) {
    rlang::stop_input_type(cvfits, "a list", allow_null = TRUE)
  }

  # Family ------------------------------------------------------------------

  family <- with_error_call(extend_family(family, ...), from = "extend_family")
  # The names of the predicted distributional parameters (see `R/dpars.R`):
  dpars <- check_dpars(dpars, family)

  if (!called_from_cvrefbuilder) {
    if (family$family == "Student_t") {
      warning("The `Student_t()` family is deprecated, and project(), ",
              "varsel(), and cv_varsel() do not support it. For a ",
              "Student-t reference model, use the latent projection (see ",
              "the latent-projection vignette).")
    } else if (family$family == "Gamma") {
      warning("Support for the `Gamma` family is still experimental.")
    }
  }

  if (family$family == "categorical" && family$link != "logit") {
    rlang::abort(paste0(
      "For the brms::categorical() family, projpred only supports the ",
      "logit link."
    ))
  }

  # Special case: `datafit` -------------------------------------------------

  proper_model <- !is.null(object)
  if (!proper_model && family$for_augdat) {
    rlang::abort(paste0(
      "Currently, the augmented-data projection may not be combined with ",
      "`object = NULL` (i.e., a `datafit`)."
    ))
  } else if (!proper_model && family$for_latent) {
    rlang::abort(paste0(
      "Currently, the latent projection may not be combined with ",
      "`object = NULL` (i.e., a `datafit`)."
    ))
  }

  # Formula -----------------------------------------------------------------

  if (!inherits(formula, "formula")) {
    rlang::stop_input_type(formula, "a formula")
  }
  if (!is.data.frame(data)) {
    rlang::stop_input_type(data, "a data frame")
  }
  # (complete.cases() as in na.fail(), which this check replaces)
  if (!all(stats::complete.cases(data))) {
    rlang::abort("`data` must not contain missing values.")
  }
  # (Before update() below changes the order of the variables.)
  mo_order <- mo_vars_order(formula)
  formula <- mo_formula_env(formula)
  fml_ids <- rm_group_ids(formula, verbose = !called_from_cvrefbuilder)
  formula <- expand_formula(fml_ids$formula, data)
  # For a brms fit: the factors in `||` group terms whose levels get
  # uncorrelated group-level effects in the submodel fits:
  is_brms <- inherits(object, "brmsfit")
  dbl_bar_dummies <- NULL
  if (is_brms) {
    dbl_bar_dummies <- dbl_bar_dummies_brms(formula, data)
  }
  # Uncorrelated group terms of one grouping factor as one `||` term:
  formula <- norm_group_bars(
    formula, fml_ids$grp_fctrs_some_id, dummies = dbl_bar_dummies,
    data = if (is_brms) data else NULL
  )
  if (!as.logical(attr(terms(formula), "intercept"))) {
    # Add an intercept to `formula` so that we always project onto submodels
    # *including* an intercept (see the discussion at #96):
    message("Adding an intercept to `formula` (the full-model formula used ",
            "for the search) so that the projection is always performed onto ",
            "submodels *including* an intercept.")
    formula <- update(formula, . ~ . + 1)
  }
  fml_extractions <- extract_terms_response(formula)
  check_mo_terms(fml_extractions)
  response_name <- fml_extractions$response
  if (length(response_name) == 2) {
    if (family_resp(family) != "binomial") {
      rlang::abort(
        "For non-binomial families, a two-column response is not allowed."
      )
    } else if (family$for_augdat) {
      rlang::abort(paste0(
        "Currently, the augmented-data projection may not be combined with a ",
        "2-column response. ", binom_trials_hint(family, "2col")
      ))
    }
  } else if (length(response_name) > 2) {
    rlang::abort("The response is not allowed to have more than two columns.")
  }
  # 2-column binomial response: the default `extract_model_data` below uses the
  # row sums (the numbers of trials) as observation weights. The latent
  # projection uses observation weights of 1 and gets the numbers of trials
  # from `latent_oscale_vars` instead (see latent_binom_trials_setup()).
  wrhs_2col <- NULL
  if (length(response_name) == 2) {
    if (family$for_latent) {
      family <- latent_binom_trials_2col(family, response_name,
                                         env = environment(formula))
    } else {
      wrhs_2col <- as.formula(
        paste0("~ (", response_name[1], ") + (", response_name[2], ")"),
        env = environment(formula)
      )
    }
  }
  # Remove parentheses from the response:
  response_name <- gsub("[()]", "", response_name)
  if (family$for_latent) {
    response_name <- paste0(".", response_name[1])
  }
  formula <- update(formula, paste(response_name[1], "~ ."))
  add_trms <- fml_extractions$additive_terms
  grp_trms <- fml_extractions$group_terms
  data <- check_smooth_by_data(
    add_trms, data, pop_terms = c(fml_extractions$individual_terms,
                                  fml_extractions$interaction_terms),
    grp_terms = grp_trms
  )
  if (length(add_trms) > 0) {
    if (family$for_augdat) {
      rlang::abort(paste0(
        "Currently, the augmented-data projection may not be combined with ",
        "additive models."
      ))
    }
  }
  if (family$family == "categorical" && any(is_dbl_bar(grp_trms))) {
    rlang::abort(paste0(
      "projpred does not support group terms with `||` (uncorrelated ",
      "group-level effects) for the brms::categorical() family."
    ))
  }
  # Terms of one grouping factor with the same brms ID are one correlated block
  # in brms, so merging them does not add correlations. The other grouping
  # factors with more than one `|` group term here are those whose terms
  # norm_group_bars() could not write as `||` terms (`||` terms stay
  # uncorrelated):
  grp_fctrs_mult <- setdiff(grp_fctrs_multi(grp_trms[!is_dbl_bar(grp_trms)]),
                            fml_ids$grp_fctrs_shared_id)
  if (length(grp_fctrs_mult) > 0 && !called_from_cvrefbuilder) {
    warning("The reference model formula has more than one group term for ",
            "the grouping factor(s) ",
            paste0("`", grp_fctrs_mult, "`", collapse = ", "), ", and at ",
            "least one of these terms has more than one group-level effect, ",
            "or only some of them have the same correlation ID. ",
            "The submodels merge such group terms of a grouping factor into ",
            "one term with correlations (for example, `(x | g) + (0 + z | g)` ",
            "becomes `(x + z | g)`), so they can have correlations that the ",
            "reference model does not have.")
  }
  # The multilevel submodel fitters estimate the group-level SDs by
  # (approximate) maximum marginal likelihood. They assume binomial (or
  # multinomial) noise around the reference predictions, which have no noise.
  # With little information per group, the estimates are then near zero.
  # Gaussian submodels (also those of the latent projection) estimate the
  # residual SD. Poisson submodels get more information per observation for
  # large counts.
  if (proper_model && length(grp_trms) > 0 &&
      getOption("projpred.warn_instable_projections", TRUE) &&
      !called_from_cvrefbuilder &&
      (family$for_augdat || family$family == "binomial")) {
    warning(
      "For multilevel models with a binomial response or with the ",
      "augmented-data projection, the projected group-level standard ",
      "deviations can be near zero. Then the search can rank group-level ",
      "terms too low. Near-zero estimates are likely if the groups have few ",
      "observations or the observations have few trials (one trial in the ",
      "augmented-data projection). The latent projection may be a remedy (not ",
      "for the brms::categorical() family). See section \"Troubleshooting\" ",
      "of the main vignette for more information."
    )
  }
  if (family$family == "categorical" &&
      length(fml_extractions$offset_terms) > 0) {
    rlang::abort(paste0(
      "Currently, offsets are not supported in case of the ",
      "brms::categorical() family."
    ))
  }

  # Functions ---------------------------------------------------------------

  extract_model_data_usr <- extract_model_data
  emd_default <- is.null(extract_model_data_usr)
  if (emd_default) {
    # The internal default for `extract_model_data`:
    extract_model_data_usr <- function(object, newdata, wrhs = NULL,
                                       orhs = NULL, extract_y = TRUE) {
      if (extract_y) {
        resp_fml <- lhs(formula)
        if (family$for_latent) {
          resp_fml <- update(resp_fml,
                             paste(sub("^\\.", "", as.character(resp_fml[[2]])),
                                   "~ ."))
        }
      } else {
        resp_fml <- NULL
      }
      if (is.null(wrhs) && !is.null(wrhs_2col)) {
        # The response variables that are columns of `data` must also be
        # columns of `newdata` (others, such as a constant number of trials,
        # come from the formula environment):
        vars_2col <- intersect(all.vars(wrhs_2col), names(data))
        if (!all(vars_2col %in% names(newdata))) {
          abort_no_call(paste0(
            "For a reference model with a 2-column response, the ",
            "observation weights (numbers of trials) for `newdata` come ",
            "from the response columns. Supply these columns in `newdata` ",
            "or supply argument `weightsnew`."
          ))
        }
        wrhs <- wrhs_2col
      }
      return(y_wobs_offs(newdata = newdata, wrhs = wrhs, orhs = orhs,
                         resp_form = resp_fml))
    }
  }
  # Wrap `extract_model_data_usr`. The result for the training data (the fit of
  # the reference model, `newdata = NULL`, no `wrhs` and no `orhs`) comes from
  # the call in section "Data" below and is used again, without a call of
  # `extract_model_data_usr`: the prediction functions ask for it once per
  # projection, and for a brms fit, each call runs brms::standata(). A call
  # with `extract_y = FALSE` gets it without `y`. (`init_env$object` instead
  # of a copy of `object`: saveRDS() would write the fit twice.)
  init_env <- environment()
  mdat_train <- new.env(parent = emptyenv())
  extract_model_data <- function(object, newdata, ...) {
    dots <- list(...)
    is_train <- is.null(newdata) && is.null(dots$wrhs) && is.null(dots$orhs) &&
      (length(dots) == 0 ||
         (!is.null(names(dots)) && all(nzchar(names(dots))) &&
            all(names(dots) %in% c("wrhs", "orhs", "extract_y")))) &&
      identical(object, init_env$object)
    if (is_train && !is.null(mdat_train$mdat)) {
      mdat <- mdat_train$mdat
      if (isFALSE(dots$extract_y)) {
        mdat["y"] <- list(NULL)
      }
      return(mdat)
    }
    newdata <- newdata %||% data
    mdat <- extract_model_data_usr(object = object, newdata = newdata, ...)
    # A non-`NULL` `wrhs` (`orhs`) comes from argument `weightsnew`
    # (`offsetnew`) of the prediction functions, so the errors name that
    # argument. (The internal calls with `wrhs = rep(1, nrow(newdata))` give
    # weights of the right length, unless a custom `extract_model_data`
    # ignores `wrhs`; the prediction functions then stop earlier, at their own
    # call of `extract_model_data` for the same `newdata`.)
    check_wobs_offs_new(mdat, nobs = nrow(newdata),
                        wobs_given = !is.null(dots[["wrhs"]]),
                        offs_given = !is.null(dots[["orhs"]]))
    check_wobs_aug_lat(family, mdat$weights, call = NULL)
    if (is_train && !isFALSE(dots$extract_y)) {
      mdat_train$mdat <- mdat
    }
    return(mdat)
  }

  if (proper_model) {
    if (is.null(ref_predfun)) {
      ref_predfun <- refprd
    }
    if (family$for_augdat && family$family == "binomial") {
      ref_predfun_mat <- ref_predfun
      # The assignment to a dummy object is just needed to avoid a `NOTE` in `R
      # CMD check`, namely "init_refmodel: multiple local function definitions
      # for 'ref_predfun' with different formal arguments":
      ref_predfun_dummy <- function(fit, newdata = NULL) {
        linpred1 <- ref_predfun_mat(fit = fit, newdata = newdata)
        linpred1 <- t(linpred1)
        return(array(linpred1, dim = c(dim(linpred1), 1L)))
      }
      ref_predfun <- ref_predfun_dummy
    }
    # Since posterior_linpred() is supposed to include any offsets, but in
    # general (i.e., in the default case `excl_offs = TRUE`, see below),
    # projpred currently expects the final ref_predfun() to exclude any offsets
    # (see issue #186), the offsets have to be subtracted (or added, in case of
    # some ordinal families). This is done here by defining the final
    # ref_predfun() as a wrapper function around the user-supplied (or
    # automatically derived) preliminary ref_predfun(). This wrapper function
    # also ensures that in the case `mlvl_allrandom = TRUE`, we draw new
    # group-level effects for *all* group levels (existing and new ones) and
    # performs some preparations for the augmented-data projection:
    # With more than one predicted dpar, argument `dpar` selects the latent
    # predictor of one dpar (only `mu` has offsets), and `dpar = "all"` gives
    # the named list of all of them.
    ref_predfun_usr <- ref_predfun
    ref_predfun <- function(fit, newdata = NULL, excl_offs = TRUE,
                            mlvl_allrandom = getOption("projpred.mlvl_pred_new",
                                                       FALSE),
                            dpar = "mu") {
      if (length(fml_extractions$group_terms) > 0 && mlvl_allrandom) {
        # Need to replace existing group levels by dummy ones to ensure that we
        # draw new group-level effects for *all* group levels (existing and new
        # ones):
        if (is.null(newdata)) newdata <- data
        vnms <- flatten_group_terms(fml_extractions$group_terms)
        vnms <- sub("^.*\\|[[:blank:]]*", "", vnms)
        vnms <- unique(sub("[[:blank:]]*\\)$", "", vnms))
        lvls_list <- lapply(setNames(nm = vnms), function(vnm) {
          if (!vnm %in% names(data)) {
            stop("Could not find column `", vnm, "` in `data`.")
          }
          if (!vnm %in% names(newdata)) {
            stop("Could not find column `", vnm, "` in `newdata`.")
          }
          from_fit <- unique(data[, vnm])
          from_new <- unique(newdata[, vnm])

          # Strictly speaking, this is not necessary (currently), but include it
          # for safety reasons, in case downstream code is changed in the future
          # (or in case the behavior of `factor`s in R is changed in general):
          if (is.factor(from_fit)) {
            from_fit <- as.character(from_fit)
          }
          if (is.factor(from_new)) {
            from_new <- as.character(from_new)
          }

          list(comb = union(from_fit, from_new),
               exist = from_fit,
               new = from_new)
        })
        for (vnm in vnms) {
          ex_lvl <- newdata[[vnm]] %in% lvls_list[[vnm]]$exist
          if (is.numeric(newdata[[vnm]])) {
            stopifnot(is.numeric(data[[vnm]]))
            if (!all(lvls_list[[vnm]]$exist >= 0)) {
              stop("In case of a numeric group variable, projpred requires ",
                   "this to have values >= 0.")
            }
            newdata[[vnm]][ex_lvl] <- max(lvls_list[[vnm]]$comb) + 1L +
              newdata[[vnm]][ex_lvl]
          } else if (is.character(newdata[[vnm]]) ||
                     is.factor(newdata[[vnm]])) {
            timestamp <- gsub("\\.", "", as.character(as.numeric(Sys.time())))
            dummy_lvls_ex <- paste("projpred_DUMMY", timestamp,
                                   newdata[[vnm]][ex_lvl], sep = "_")
            if (is.factor(newdata[[vnm]])) {
              orig_lvls <- levels(newdata[[vnm]])
              orig_ord <- is.ordered(newdata[[vnm]])
              newdata[[vnm]] <- as.character(newdata[[vnm]])
            } else {
              orig_lvls <- NULL
              orig_ord <- NULL
            }
            dummy_lvls <- unique(dummy_lvls_ex)
            if (any(dummy_lvls %in% lvls_list[[vnm]]$comb)) {
              stop("Need to assign dummy levels to existing group levels of ",
                   "variable `", vnm, "`, but encountered a conflict. Please ",
                   "try again or rename the group levels.")
            }
            newdata[[vnm]][ex_lvl] <- dummy_lvls_ex
            if (!is.null(orig_lvls) && !is.null(orig_ord)) {
              newdata[[vnm]] <- factor(newdata[[vnm]],
                                       levels = c(orig_lvls, dummy_lvls),
                                       ordered = orig_ord)
            }
          } else {
            stop("Unknown type of group variable. Please use factor, ",
                 "character, or numeric.")
          }
        }
      }

      linpred_out <- ref_predfun_usr(fit = fit, newdata = newdata)
      linpred_dpars <- NULL
      if (length(dpars) > 1) {
        stopifnot(length(dpar) == 1, dpar %in% c(dpars, "all"))
        linpred_dpars <- check_linpred_dpars(linpred_out, dpars)
        if (!dpar %in% c("mu", "all")) {
          return(linpred_dpars[[dpar]])
        }
        linpred_out <- linpred_dpars[["mu"]]
      }
      if (length(dim(linpred_out)) == 2) {
        n_obs <- nrow(linpred_out)
      } else if (length(dim(linpred_out)) == 3) {
        # For the augmented-data projection, `linpred_out` is expected to be a
        # 3-dimensional array with dimensions S_ref x N x C_lat (see
        # `?init_refmodel` for a definition of these dimensions). Therefore, it
        # is converted to an augmented-rows matrix (see `?`augdat-internals``
        # for a definition):
        n_obs <- dim(linpred_out)[2]
        linpred_out <- arr2augmat(linpred_out, margin_draws = 1)
      } else {
        stop("Unexpected structure for `linpred_out`. Does the return value ",
             "of `ref_predfun` have the correct structure?")
      }
      linpred_out <- unname(linpred_out)

      if (excl_offs) {
        # Observation weights are not needed here, so use the default
        # `wrhs = NULL` (weights of 1 would cause a warning in newer brms
        # versions). The internal default `extract_model_data` gets weights of 1
        # only for a 2-column response, so that it does not need the response
        # columns in `newdata`:
        offs <- extract_model_data(
          fit, newdata = newdata,
          wrhs = if (emd_default && !is.null(wrhs_2col)) {
            rep(1, nrow(newdata %||% data))
          },
          extract_y = FALSE
        )$offset
        stopifnot(length(offs) %in% c(1L, n_obs))
        if (family$family %in% fams_neg_linpred()) {
          linpred_out <- linpred_out + offs
        } else {
          linpred_out <- linpred_out - offs
        }
      }
      if (!is.null(linpred_dpars) && dpar == "all") {
        linpred_dpars[["mu"]] <- linpred_out
        return(linpred_dpars)
      }
      return(linpred_out)
    }
  } else {
    if (!is.null(ref_predfun)) {
      warning("Ignoring argument `ref_predfun` because `object` is `NULL`.")
    }
    ref_predfun <- function(fit, newdata = NULL, excl_offs = TRUE,
                            mlvl_allrandom = getOption("projpred.mlvl_pred_new",
                                                       FALSE)) {
      stopifnot(is.null(fit))
      return(matrix(rep(NA_real_, nrow(newdata %||% data))))
    }
  }

  # The default divergence minimizer has attribute "projpred_default" with its
  # name (see uses_divmin()):
  if (is.null(div_minimizer)) {
    if (!family$for_augdat) {
      div_minimizer <- structure(divmin, projpred_default = "divmin")
    } else {
      div_minimizer <- structure(divmin_augdat,
                                 projpred_default = "divmin_augdat")
    }
  } else if (is.null(attr(div_minimizer, "projpred_default"))) {
    if (identical(div_minimizer, divmin)) {
      div_minimizer <- structure(divmin, projpred_default = "divmin")
    } else if (identical(div_minimizer, divmin_augdat)) {
      div_minimizer <- structure(divmin_augdat,
                                 projpred_default = "divmin_augdat")
    }
  }

  # With the default `proj_predfun` (and no augmented-data projection), the
  # predictions for the training data can use the stored submodel model
  # matrices (see mu_fun() below):
  proj_predfun_is_subprd <- is.null(proj_predfun) && !family$for_augdat
  # (For check_newdata_vars(), see the attribute of `mu_fun` below.)
  proj_predfun_dflt <- is.null(proj_predfun)
  if (is.null(proj_predfun)) {
    if (!family$for_augdat) {
      proj_predfun <- subprd
    } else if (family$family == "binomial") {
      proj_predfun <- subprd_augdat_binom
    } else {
      proj_predfun <- subprd_augdat
    }
  }
  if (family$for_augdat) {
    proj_predfun <- augmat_predfun(proj_predfun)
  }

  mu_fun <- function(fits, obs = NULL, newdata = NULL, offset = NULL,
                     transform = TRUE) {
    pred_sub <- NULL
    if (proj_predfun_is_subprd && is.null(obs) && is.null(newdata)) {
      # Training data: use the model matrices stored in the submodel fits
      # instead of building them again for every projection:
      pred_sub <- subprd_fitted(fits, nobs = nrow(data))
    }
    # The submodel fits store their contrasts. The stored `data` have no
    # `contrasts` attributes (see strip_contrasts() below), so only new data
    # need this step:
    newdata_usr <- newdata
    newdata <- fetch_data(data, obs = obs, newdata = newdata)
    if (!is.null(newdata_usr)) {
      newdata <- strip_contrasts(newdata)
      check_dbl_bar_levels(fits, newdata = newdata, data = data,
                           dummies = dbl_bar_dummies)
    }
    if (is.null(offset)) {
      offset <- rep(0, nrow(newdata))
    } else {
      stopifnot(length(offset) %in% c(1L, nrow(newdata)))
    }
    if (is.null(pred_sub)) {
      # Predict factor levels that only the removed rows with weight 0 had as
      # the reference level (see lost_levels()):
      newdata <- recode_lost_levels(newdata, attr(fits, "projpred_lost_lvls"))
      pred_sub <- proj_predfun(fits, newdata = newdata)
    }
    if (family$family %in% fams_neg_linpred()) {
      pred_sub <- pred_sub - offset
    } else {
      pred_sub <- pred_sub + offset
    }
    if (transform) {
      pred_sub <- family$linkinv(pred_sub)
    }
    return(pred_sub)
  }
  # Whether the submodel predictions use the default `proj_predfun`, which
  # needs the variables of the submodel formula (see check_newdata_vars()):
  attr(mu_fun, "projpred_default_predfun") <- proj_predfun_dflt

  fetch_data_wrapper <- function(obs = NULL) {
    fetch_data(data, obs = obs)
  }

  if (is.null(cvfun)) {
    if (!proper_model) {
      # This is a dummy definition for cvfun(), but the cvrefbuilder() function
      # defined below will lead to standard CV nonetheless (at least for the
      # submodels; for the reference model, we don't have an actual reference
      # model, only a `datafit`):
      cvfun <- function(folds) {
        lapply(seq_len(max(folds)), function(k) list())
      }
    }
  }

  if (is.null(cvrefbuilder)) {
    if (!called_from_cvrefbuilder &&
        getOption("projpred.warn_cvrefbuilder_NULL", TRUE)) {
      warning("`cvrefbuilder` was `NULL`, so using an internal default. ",
              "However, this internal default might not take all arguments of ",
              "get_refmodel() and init_refmodel() appropriately into account, ",
              "so a custom `cvrefbuilder` is recommended.")
    }
    if (proper_model) {
      cvrefbuilder <- function(cvfit) {
        get_refmodel(cvfit, called_from_cvrefbuilder = TRUE)
      }
    } else {
      cvrefbuilder <- function(cvfit) {
        init_refmodel(
          object = NULL,
          data = set_contrasts(
            fetch_data_wrapper(obs = setdiff(seq_len(nrow(data)),
                                             cvfit$omitted)),
            # Assigned below, before this function is called:
            ctrs
          ),
          formula = formula,
          family = family,
          div_minimizer = div_minimizer,
          proj_predfun = proj_predfun,
          extract_model_data = extract_model_data,
          called_from_cvrefbuilder = TRUE
        )
      }
    }
  }

  # Data --------------------------------------------------------------------

  # (The errors of the functions above about user input have no call, see
  # abort_no_call().)
  model_data <- with_error_call(
    extract_model_data(object, newdata = NULL, extract_y = TRUE)
  )
  weights <- model_data$weights
  offset <- model_data$offset
  # The linear predictors with offsets of the latent projection (kept for
  # `eta` below, which is the same matrix if there are no offsets):
  eta_lat_offs <- NULL
  # With more than one predicted dpar, the latent predictors of all dpars:
  eta_dpars <- NULL
  if (family$for_latent) {
    eta_lat_offs <- ref_predfun(
      object, excl_offs = FALSE,
      mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE),
      dpar = if (length(dpars) > 1) "all" else "mu"
    )
    if (length(dpars) > 1) {
      eta_dpars <- eta_lat_offs
      eta_lat_offs <- eta_dpars[["mu"]]
    }
    y <- rowMeans(eta_lat_offs)
    y_oscale <- model_data$y
    if (is.null(family$cats) &&
        (is.factor(y_oscale) || is.character(y_oscale) ||
         is.logical(y_oscale))) {
      rlang::abort(paste0(
        "If the original (i.e., non-latent) response is `factor`-like, ",
        "`family$cats` must not be `NULL`. See the documentation for ",
        "extend_family()'s argument `latent_y_unqs` to solve this."
      ))
      # Alternatively, we could think about `family$cats <- levels(y_oscale)`.
      # But the error message is conceptually more desirable because it avoids
      # the retrospective modification of extend_family() output.
    }
    if (!is.null(family$cats)) {
      y_oscale <- as.factor(y_oscale)
      stopifnot(nlevels(y_oscale) >= 2)
      if (!identical(levels(y_oscale), family$cats)) {
        rlang::abort(paste0(
          "The levels of the response variable (after coercing it to a ",
          "`factor`) have to be identical to `family$cats`. See the ",
          "documentation for extend_family()'s argument `latent_y_unqs` to ",
          "solve this."
        ))
      }
    } else if (family$family_oscale == "binomial") {
      if (!all(is_wholenumber(y_oscale))) {
        # In projpred, the response must contain numbers of successes (not
        # proportions of successes), in contrast to glm() where this is possible
        # for a 1-column response if the multiplication with the weights gives
        # whole numbers:
        rlang::abort(paste0(
          "If the original family is the binomial family, the original ",
          "response values must be numbers of successes (not proportions ",
          "of successes)."
        ))
      } else if (all(y_oscale %in% c(0, 1)) &&
                 length(response_name) == 1 &&
                 !all(weights == 1)) {
        # Assuming that the response contains numbers of successes (not
        # proportions of successes), in contrast to glm():
        warning("Assuming that the original response values are numbers of ",
                "successes (not proportions of successes).")
      }
      if (identical(family$latent_ll_oscale, latent_ll_oscale_binom_nocats)) {
        # The default response-scale log likelihood needs numbers of successes
        # between 0 and the numbers of trials (1 without `latent_oscale_vars`):
        ntrials <- with_error_call(latent_binom_trials(
          latent_oscale_data(family, data), n_obs = length(y_oscale)
        ))
        if (any(y_oscale < 0 | y_oscale > ntrials)) {
          rlang::abort(paste0(
            "For the latent projection with the binomial family, the ",
            "original response values must be numbers of successes between ",
            "0 and the numbers of trials (1 if `latent_oscale_vars` is ",
            "`NULL`; see ?extend_family)."
          ))
        }
      }
    }
  } else {
    y <- model_data$y
    y_oscale <- NULL
  }

  # Add (transformed) response under the (possibly) new name. For a 2-column
  # response, a 1-column `y` holds the first column (the successes), so the
  # second column of `data` must stay as it is:
  if (NCOL(y) == 1) {
    data[, response_name[1]] <- y
  } else {
    data[, response_name] <- y
  }

  target <- get_standard_y(y, weights, family)
  y <- target$y
  weights <- target$weights

  if (family$for_augdat) {
    y <- as.factor(y)
    stopifnot(nlevels(y) >= 2)
    if (!identical(levels(y), family$cats)) {
      rlang::abort(paste0(
        "The levels of the response variable (after coercing it to a ",
        "`factor`) have to be identical to `family$cats`. See the ",
        "documentation for extend_family()'s argument `augdat_y_unqs` to ",
        "solve this."
      ))
    }
  } else if (family$family == "binomial") {
    if (!all(is_wholenumber(y))) {
      # In projpred, the response must contain numbers of successes (not
      # proportions of successes), in contrast to glm() where this is possible
      # for a 1-column response if the multiplication with the weights gives
      # whole numbers:
      rlang::abort(paste0(
        "In case of the binomial family, the response values must be ",
        "numbers of successes (not proportions of successes)."
      ))
    } else if (all(y %in% c(0, 1)) &&
               length(response_name) == 1 &&
               !all(weights == 1)) {
      # Assuming that the response contains numbers of successes (not
      # proportions of successes), in contrast to glm():
      warning("Assuming that the response values are numbers of successes ",
              "(not proportions of successes).")
    }
  }

  # Already performed by extract_model_data(). get_standard_y() changes the
  # observation weights only for a 2-column `y`. The augmented-data projection
  # rejects it above, and the latent `y` has one column (the mean latent
  # predictions), so this is only a guard:
  check_wobs_aug_lat(family, weights)

  # The reference model predictions exclude the offsets (see ref_predfun()
  # above): for an offset of -Inf or Inf (for example zero exposure), they are
  # `NaN`, and so are `mu` and `mu_offs`:
  if (!all(is.finite(offset))) {
    rlang::abort(paste0(
      "Currently, projpred supports offsets only if all offsets are ",
      "finite. Non-finite offsets (for example -Inf for zero exposure) ",
      "give undefined reference model predictions without offsets. ",
      "Remove these observations from the data."
    ))
  }
  if (!proper_model && !all(offset == 0)) {
    # Disallow offsets for `datafit`s because the submodel fitting does not take
    # offsets into account (but `<refmodel>$mu` contains the observed response
    # values which inevitably "include" the offsets):
    rlang::abort("For a `datafit`, offsets are not allowed.")
  }
  # With the sqrt or the identity link, an offset can give means <= 0 at the
  # start of the negative binomial fit:
  if (identical(family$family, "negbinomial") && !all(offset == 0) &&
      !identical(family$link, "log")) {
    rlang::abort(paste0(
      "Currently, projpred supports offsets for the negative binomial ",
      "family only with the log link."
    ))
  }

  # The contrasts of the factor predictors (`contrasts` attributes of the
  # columns of `data`). The stored data have no such attributes, which avoids
  # the warning "contrasts dropped from factor <factor_name>" in predictions.
  # set_contrasts() sets them again where the submodels are fit:
  ctrs <- contrasts_from_data(data, vars = all.vars(formula[[3]]))
  data <- strip_contrasts(data)

  # Needed for rstanarm (and possibly custom) multilevel models with `:` between
  # grouping variables (reason: repair_re() currently requires a corresponding
  # column in the `data.frame`; brms does this correctly):
  if (length(grp_trms) > 0) {
    for (nm_IA in grep(":", grp_trms, value = TRUE)) {
      nm_IA <- sub(".*\\|[[:blank:]]*", "", nm_IA)
      if (!nm_IA %in% names(data)) {
        data[[nm_IA]] <- do.call(paste,
                                 c(unname(data[strsplit(nm_IA, ":")[[1]]]),
                                   list(sep = ":")))
      }
    }
  }

  # mu ----------------------------------------------------------------------

  # Note: For the augmented-data projection, in particular for nominal and
  # ordinal families with more than 2 categories, the final matrix `mu` is an
  # augmented-rows matrix containing the probabilities for each of the response
  # categories (at each observation and each posterior draw).
  if (proper_model) {
    if (!is.null(eta_lat_offs) && all(offset == 0) &&
        !getOption("projpred.mlvl_proj_ref_new", FALSE)) {
      # Without offsets, the linear predictors without offsets are those with
      # offsets, so do not call ref_predfun() again. (With global option
      # `projpred.mlvl_proj_ref_new`, each call draws new group-level
      # effects, so the calls differ.)
      eta <- eta_lat_offs
    } else {
      eta <- ref_predfun(
        object, mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)
      )
    }
    rm(eta_lat_offs)
    mu <- family$linkinv(eta)
  } else {
    if (family$family != "binomial") {
      mu <- y
    } else {
      mu <- y / weights
    }
    mu <- matrix(mu)
    eta <- family$linkfun(mu)
  }

  # Same as `mu`, but taking offsets into account:
  if (!all(offset == 0)) {
    if (family$family %in% fams_neg_linpred()) {
      eta_offs <- eta - offset
    } else {
      eta_offs <- eta + offset
    }
    mu_offs <- family$linkinv(eta_offs)
    rm(eta_offs)
  } else {
    mu_offs <- mu
  }

  # Miscellaneous -----------------------------------------------------------

  # A `datafit` has the observed response as its predictive distribution. For
  # the negative binomial family, this is not a distribution with a shape:
  if (!proper_model && identical(family$family, "negbinomial")) {
    rlang::abort(paste0(
      "Currently, projpred does not support a `datafit` with the negative ",
      "binomial family."
    ))
  }
  ndraws <- ncol(mu)
  warn_allrandom_dis <- getOption("projpred.warn_allrandom_dis", TRUE)
  if (is.null(dis)) {
    if (family$for_latent && proper_model) {
      if (!is.null(family$link_oscale)) {
        if (family$link_oscale %in% c("probit", "probit_approx")) {
          dis <- rep(1, ndraws)
          warn_allrandom_dis <- FALSE
        } else if (family$link_oscale %in% c("logit", "logistic")) {
          dis <- rep(1.6, ndraws)
          warn_allrandom_dis <- FALSE
        } else {
          dis <- rep(NA, ndraws)
        }
      } else {
        dis <- rep(NA, ndraws)
      }
    } else if (!has_dispersion(family)) {
      dis <- rep(NA, ndraws)
    } else {
      if (proper_model) {
        if (identical(family$family, "negbinomial")) {
          rlang::abort(paste0(
            "Please supply argument `dis`. For the negative binomial ",
            "family, `dis` holds the draws of the shape parameter (for ",
            "example, `as.data.frame(<brmsfit>)$shape`)."
          ))
        }
        rlang::abort("Please supply argument `dis`.")
      } else {
        dis <- 0
      }
    }
  } else {
    if (!is.numeric(dis) && !all(is.na(dis))) {
      rlang::stop_input_type(dis, "a numeric vector", allow_null = TRUE)
    }
    if (length(dis) != ndraws) {
      rlang::abort(paste0(
        "`dis` must have one value per draw of the reference model (",
        ndraws, "), not ", length(dis), "."
      ))
    }
    if (!proper_model) {
      warning(
        "A non-`NULL` argument `dis` was supplied for a `datafit`. The ",
        "(internal) default `dis` for `datafit`s is zero (see equations (19) ",
        "and (20) of Piironen et al., 2020, DOI: 10.1214/20-EJS1711). A ",
        "non-zero value should only be used if you know what you are doing."
      )
    }
  }
  if (getOption("projpred.mlvl_pred_new", FALSE) && warn_allrandom_dis &&
      !all(is.na(dis))) {
    warning("Option `projpred.mlvl_pred_new` has been set to `TRUE`, but the ",
            "reference model includes non-trivial dispersion parameter ",
            "values. Since option `projpred.mlvl_pred_new` also affects the ",
            "projected dispersion parameter values, you need to ensure ",
            "yourself that the reference model's dispersion parameter values ",
            "are the correct ones in the sense that they should typically ",
            "result from integrating out group-level effects. In case of the ",
            "latent projection, a remedy is to switch to response-scale ",
            "analyses as they do not make use of the latent projected ",
            "dispersion parameter values.")
  }

  # Equal weights for the posterior draws by default:
  wdraws_ref <- rep(1 / ndraws, ndraws)

  # Output ------------------------------------------------------------------

  refmodel <- nlist(
    fit = object, formula, div_minimizer, family, eta, mu, mu_offs, dis, y,
    fetch_data = fetch_data_wrapper, wobs = weights, wdraws_ref, offset, cvfun,
    cvfits, extract_model_data, ref_predfun, mu_fun, cvrefbuilder,
    y_oscale = y_oscale %||% y, nobs = nrow(data), contrasts = ctrs,
    mo_order, dbl_bar_dummies
  )
  if (length(dpars) > 1) {
    # The latent predictors of the predicted dpars other than `mu` (see
    # `R/dpars.R` and dpar_preds_all()):
    refmodel$dpars <- dpars
    refmodel$dpar_preds <- lapply(eta_dpars[dpars[-1]], function(eta_d) {
      list(eta = eta_d)
    })
  }
  if (proper_model) {
    class(refmodel) <- "refmodel"
  } else {
    class(refmodel) <- c("datafit", "refmodel")
  }
  if (family$for_latent) {
    # The value of global option `projpred.mlvl_proj_ref_new` for `mu_offs`.
    # loo_ref_parts() reuses `mu_offs` only if this value is `FALSE`: with
    # `TRUE`, each ref_predfun() call draws new group-level effects.
    attr(refmodel, "projpred_mlvl_proj_ref_new") <-
      getOption("projpred.mlvl_proj_ref_new", FALSE)
  }

  return(refmodel)
}

# A right-hand side formula that gives the sum of the expressions in `exprs`,
# for the observation weights or the offsets of an rstanarm fit in `newdata`.
# `NULL` if an element of `exprs` is not a symbol or a call with a variable (for
# example, a numeric vector in the fit call), if a variable is not a column of
# the fit data `data`, or if the formula does not give the stored values
# `target` in `data`. The formula must also give the values of `target` for
# `data` without its first row, for the first and the last row alone, and for
# the rows between the first and the last row (if there are any). This gives
# `NULL` for most expressions that depend on all rows (for example
# `w / mean(w)` or `w / max(w)`, also with the maximum in the first and the
# last row).
stanreg_newdata_rule <- function(exprs, data, target, env) {
  usable <- vapply(exprs, function(expr) {
    (is.symbol(expr) || is.call(expr)) && length(all.vars(expr)) > 0
  }, logical(1))
  if (length(exprs) == 0 || !all(usable) || nrow(data) < 2 ||
      length(target) != nrow(data)) {
    return(NULL)
  }
  rule <- eval(call("~", Reduce(function(a, b) call("+", a, b), exprs)))
  environment(rule) <- env
  if (!all(all.vars(rule) %in% names(data))) {
    return(NULL)
  }
  target <- unname(as.numeric(target))
  gives_target <- function(rows) {
    vals <- tryCatch(
      suppressWarnings(eval_rhs(rule, data[rows, , drop = FALSE])),
      error = function(e) NULL
    )
    is.numeric(vals) && length(vals) == length(rows) &&
      isTRUE(all.equal(unname(as.numeric(vals)), target[rows]))
  }
  n_obs <- nrow(data)
  rows_int <- seq_len(n_obs)[-c(1L, n_obs)]
  if (!gives_target(seq_len(n_obs)) || !gives_target(seq_len(n_obs)[-1L]) ||
      !gives_target(1L) || !gives_target(n_obs) ||
      (length(rows_int) > 0 && !gives_target(rows_int))) {
    return(NULL)
  }
  return(rule)
}

# Returns `rule` (see stanreg_newdata_rule()) if `newdata` has all its
# variables, otherwise an error. `what` names the values, `arg` the argument of
# the prediction functions that supplies them.
stanreg_newdata_rule_check <- function(rule, newdata, what, arg) {
  if (is.null(rule)) {
    abort_no_call(paste0(
      "The original model was fitted with ", what, ", and projpred cannot ",
      "compute them from the columns of `newdata` for this model. Use ",
      "argument `", arg, "` to supply the ", what, " for `newdata`."
    ))
  }
  vars_miss <- setdiff(all.vars(rule), names(newdata))
  if (length(vars_miss) > 0) {
    abort_no_call(paste0(
      "`newdata` lacks the variable(s) ",
      paste0("`", vars_miss, "`", collapse = ", "), " that give the ", what,
      " of the original model. Add them to `newdata` or use argument `", arg,
      "`."
    ))
  }
  return(rule)
}

# The response family on the original scale (for the latent projection, the
# family of the extended object is gaussian()).
family_resp <- function(family) {
  if (isTRUE(family$for_latent)) family$family_oscale else family$family
}

# Workarounds for a binomial model with more than one trial per observation,
# which the augmented-data projection does not support. For the binomial
# family, projpred uses the observation weights as the numbers of trials. The
# latent projection needs observation weights of 1 and takes the numbers of
# trials from a 2-column response or from `latent_oscale_vars`. `what` is
# "weights" (trials as observation weights) or "2col" (a 2-column response).
# The 2-column message does not name the traditional projection: with the
# default `extract_model_data`, init_refmodel() reads only the first column
# there and uses weights of 1.
binom_trials_hint <- function(family, what) {
  deagg <- paste("de-aggregate the data into Bernoulli trials (one row per",
                 "trial, with a 0/1 response).")
  if (what == "weights" && isTRUE(family$for_latent)) {
    paste("For the binomial family, projpred uses the observation weights as",
          "the numbers of trials. The latent projection needs observation",
          "weights of 1 and takes the numbers of trials from a 2-column",
          "response (`cbind(successes, failures)`) or from argument",
          "`latent_oscale_vars` (see ?extend_family). The traditional",
          "projection (`latent = FALSE`) supports the numbers of trials as",
          "observation weights.")
  } else if (what == "weights") {
    paste("For the binomial family, projpred uses the observation weights as",
          "the numbers of trials. The traditional projection supports more",
          "than one trial per observation. Alternatively,", deagg)
  } else {
    paste("As a workaround,", deagg)
  }
}

# Stops if the output `mdat` of `extract_model_data` does not have one
# observation weight and one offset per observation (`nobs`). With
# `wobs_given = TRUE` (`offs_given = TRUE`), the weights (offsets) come from
# argument `weightsnew` (`offsetnew`) of the prediction functions: then the
# error names that argument, the weights must be numeric, finite and not
# negative, and the offsets numeric and not `NA` (an offset of `-Inf`, from an
# exposure of 0, is permitted).
check_wobs_offs_new <- function(mdat, nobs, wobs_given, offs_given) {
  els <- list(
    weights = list(given = wobs_given, arg = "weightsnew", what = "weight"),
    offset = list(given = offs_given, arg = "offsetnew", what = "offset")
  )
  for (el_nm in names(els)) {
    el <- els[[el_nm]]
    val <- mdat[[el_nm]]
    if (length(val) != nobs) {
      if (el$given) {
        abort_no_call(paste0(
          "`", el$arg, "` must give one ", el$what, " per observation (",
          nobs, "), not ", length(val), "."
        ))
      }
      abort_no_call(paste0(
        "The function supplied to argument `extract_model_data` of ",
        "init_refmodel() needs to return an element `", el_nm, "` with ",
        "length equal to the number of observations."
      ))
    }
    if (!el$given) {
      next
    }
    if (el_nm == "weights" &&
        (!is.numeric(val) || !all(is.finite(val)) || any(val < 0))) {
      abort_no_call(paste0(
        "`weightsnew` must give numeric, finite weights that are not ",
        "negative."
      ))
    }
    if (el_nm == "offset" && (!is.numeric(val) || anyNA(val))) {
      abort_no_call("`offsetnew` must give numeric offsets without `NA`.")
    }
  }
  return(invisible(NULL))
}

# Stop if the augmented-data or the latent projection gets observation weights
# other than 1. For the binomial family, the message names the workarounds.
check_wobs_aug_lat <- function(family, weights, call = rlang::caller_env()) {
  if (!family$for_augdat && !family$for_latent) return(invisible(TRUE))
  if (all(weights == 1)) return(invisible(TRUE))
  prj_type <- if (family$for_augdat) "augmented-data" else "latent"
  msg <- paste0("Currently, the ", prj_type, " projection may not be ",
                "combined with observation weights (other than 1).")
  if (identical(family_resp(family), "binomial")) {
    msg <- paste(msg, binom_trials_hint(family, "weights"))
  } else if (isTRUE(family_resp(family) %in% fams_trials_brms())) {
    msg <- paste0(
      msg, " For the brms family `", family_resp(family), "()`, these ",
      "weights are probably the numbers of trials. The latent projection ",
      "needs observation weights of 1 and response-scale functions that use ",
      "the numbers of trials. Supply them via init_refmodel() (an ",
      "`extract_model_data` function that returns weights of 1, and ",
      "`latent_ilink`, `latent_ll_oscale` and `latent_ppd_oscale`), or use a ",
      "version of the fitting package that gives them."
    )
  }
  rlang::abort(msg, call = call)
}
