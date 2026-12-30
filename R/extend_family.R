# Family-specific helper functions
#
# `extend_family(family)` returns a `family` object augmented with auxiliary
# functions that are needed for computing KL-divergence, log likelihood,
# dispersion projection, etc.
#
# Missing: Quasi-families are not implemented. If dis_gamma is the correct shape
# parameter for projected Gamma regression, everything should be OK for gamma.

#' Extend a family
#'
#' This function adds some internally required elements to an object of class
#' `family` (see, e.g., [family()]). It is called internally by
#' [init_refmodel()], so you will rarely need to call it yourself.
#'
#' @param family An object of class `family`.
#' @param latent A single logical value indicating whether to use the latent
#'   projection (`TRUE`) or not (`FALSE`). Note that setting `latent = TRUE`
#'   causes all arguments starting with `augdat_` to be ignored. The latent
#'   projection does not support the [brms::categorical()] family; use the
#'   augmented-data projection for it.
#' @param latent_y_unqs Only relevant for a latent projection where the original
#'   response space has finite support (i.e., the original response values may
#'   be regarded as categories), in which case this needs to be the character
#'   vector of unique response values (which will be assigned to `family$cats`
#'   internally) or may be left at `NULL` (so that \pkg{projpred} will try to
#'   infer it from `family$cats`). See also section "Latent projection" below.
#' @param latent_ilink Only relevant for the latent projection, in which case
#'   this needs to be the inverse-link function. If the original response family
#'   was the [binomial()] (also [brms::bernoulli()]) or the [poisson()] family,
#'   then `latent_ilink` can be `NULL`, in which case an internal default will
#'   be used. Can also be `NULL` in all other cases, but then an internal
#'   default based on `family$linkinv` will be used which might not work for all
#'   families. See also section "Latent projection" below.
#' @param latent_ll_oscale Only relevant for the latent projection, in which
#'   case this needs to be the function computing response-scale (not
#'   latent-scale) log-likelihood values. If `!is.null(family$cats)` (after
#'   taking `latent_y_unqs` into account) or if the original response family was
#'   the [binomial()] (also [brms::bernoulli()]) or the [poisson()] family, then
#'   `latent_ll_oscale` can be `NULL`, in which case an internal default will be
#'   used. Can also be `NULL` in all other cases, but then downstream functions
#'   will have limited functionality (a message thrown by [extend_family()] will
#'   state what exactly won't be available). See also section "Latent
#'   projection" below.
#' @param latent_ppd_oscale Only relevant for the latent projection, in which
#'   case this needs to be the function sampling response values given latent
#'   predictors that have been transformed to response scale using
#'   `latent_ilink`. If `!is.null(family$cats)` (after taking `latent_y_unqs`
#'   into account) or if the original response family was the [binomial()] (also
#'   [brms::bernoulli()]) or the [poisson()] family, then `latent_ppd_oscale`
#'   can be `NULL`, in which case an internal default will be used. Can also be
#'   `NULL` in all other cases, but then downstream functions will have limited
#'   functionality (a message thrown by [extend_family()] will state what
#'   exactly won't be available). See also section "Latent projection" below.
#'   Note that although this function has the abbreviation "PPD" in its name
#'   (which stands for "posterior predictive distribution"), \pkg{projpred}
#'   currently only uses it in [proj_predict()], i.e., for sampling from what
#'   would better be termed posterior-projection predictive distribution (PPPD).
#' @param latent_epred Only relevant for the latent projection. Must be `NULL`
#'   if `family$cats` is not `NULL` (after taking `latent_y_unqs` into
#'   account). If not `NULL`, this needs to be the function computing the
#'   response-scale expected values from the output of `latent_ilink`. It is
#'   needed if the output of `latent_ilink` is not the expected value, for
#'   example the `meanlog` parameter of a log-normal distribution. If `NULL`
#'   (the default), the output of `latent_ilink` is used as the expected value.
#'   See also section "Latent projection" below.
#' @param latent_oscale_vars Only relevant for the latent projection. `NULL`
#'   (the default) or a right-hand side formula (for example `~ ntrials`) of
#'   variables that the response-scale functions need for each observation,
#'   for example the numbers of trials of a beta-binomial model. For the
#'   [binomial()] family with the internal default response-scale functions,
#'   the formula needs exactly one variable, which gives the numbers of trials.
#'   See also section "Latent projection" below.
#' @param latent_lost Only relevant for the latent projection. How the
#'   response-scale results of a submodel take into account the latent signal of
#'   the reference model that the submodel does not predict (the lost signal).
#'   With `"draws"`, the response-scale functions integrate over a Gaussian
#'   noise term on the latent scale whose variance is the weighted mean squared
#'   lost signal of each projected draw (or cluster), plus the variance of the
#'   latent reference model predictions within the cluster. With `"mean"`, the
#'   variance comes from the posterior means of the latent predictions of the
#'   reference model and the submodel (one value for all projected draws). With
#'   `"none"`, the response-scale results do not take the lost signal into
#'   account. If `NULL` (the default), `"none"` is used for an original
#'   [gaussian()], log-normal or Student-t (\pkg{brms} family `student`) family
#'   with the identity link (their projected dispersion parameter holds the lost
#'   signal), and `getOption("projpred.latent_lost", "draws")` otherwise. See
#'   also section "Latent projection" below.
#' @param latent_kl_oscale Only relevant for the latent projection with more
#'   than one predicted distributional parameter (argument `dpars` of
#'   [init_refmodel()]), in which case [varsel()] and [cv_varsel()] need it.
#'   `NULL` (the default) or the function computing the response-scale
#'   Kullback-Leibler (KL) divergence from the reference model to a submodel.
#'   The search uses it as the criterion that compares the submodels.
#'   [latent_kl_count()] gives this function for zero-inflated and hurdle count
#'   models. See section "More than one predicted distributional parameter"
#'   below.
#' @param augdat_y_unqs Only relevant for augmented-data projection, in which
#'   case this needs to be the character vector of unique response values (which
#'   will be assigned to `family$cats` internally) or may be left at `NULL` if
#'   `family$cats` is already non-`NULL`. See also section "Augmented-data
#'   projection" below.
#' @param augdat_link Only relevant for augmented-data projection, in which case
#'   this needs to be the link function. Use `NULL` for the traditional
#'   projection. See also section "Augmented-data projection" below.
#' @param augdat_ilink Only relevant for augmented-data projection, in which
#'   case this needs to be the inverse-link function. Use `NULL` for the
#'   traditional projection. See also section "Augmented-data projection" below.
#' @param augdat_args_link Only relevant for augmented-data projection, in which
#'   case this may be a named `list` of arguments to pass to the function
#'   supplied to `augdat_link`.
#' @param augdat_args_ilink Only relevant for augmented-data projection, in
#'   which case this may be a named `list` of arguments to pass to the function
#'   supplied to `augdat_ilink`.
#' @param ... Ignored (exists only to swallow up further arguments which might
#'   be passed to this function).
#'
#' @details
#'
#' In the following, \eqn{N}, \eqn{C_{\mathrm{cat}}}{C_cat},
#' \eqn{C_{\mathrm{lat}}}{C_lat}, \eqn{S_{\mathrm{ref}}}{S_ref}, and
#' \eqn{S_{\mathrm{prj}}}{S_prj} from help topic [refmodel-init-get] are used.
#' Note that \eqn{N} does not necessarily denote the number of original
#' observations; it can also refer to new observations. Furthermore, let \eqn{S}
#' denote either \eqn{S_{\mathrm{ref}}}{S_ref} or \eqn{S_{\mathrm{prj}}}{S_prj},
#' whichever is appropriate in the context where it is used.
#'
#' # Augmented-data projection
#'
#' As their first input, the functions supplied to arguments `augdat_link` and
#' `augdat_ilink` have to accept:
#' * For `augdat_link`: an \eqn{S \times N \times C_{\mathrm{cat}}}{S x N x
#' C_cat} array containing the probabilities for the response categories. The
#' order of the response categories is the same as in `family$cats` (see
#' argument `augdat_y_unqs`).
#' * For `augdat_ilink`: an \eqn{S \times N \times C_{\mathrm{lat}}}{S x N x
#' C_lat} array containing the linear predictors.
#'
#' The return value of these functions needs to be:
#' * For `augdat_link`: an \eqn{S \times N \times C_{\mathrm{lat}}}{S x N x
#' C_lat} array containing the linear predictors.
#' * For `augdat_ilink`: an \eqn{S \times N \times C_{\mathrm{cat}}}{S x N x
#' C_cat} array containing the probabilities for the response categories. The
#' order of the response categories has to be the same as in `family$cats` (see
#' argument `augdat_y_unqs`).
#'
#' For the augmented-data projection, the response vector resulting from
#' `extract_model_data` (see [init_refmodel()]) is coerced to a `factor` (using
#' [as.factor()]) at multiple places throughout this package. Inside of
#' [init_refmodel()], the levels of this `factor` have to be identical to
#' `family$cats` (*after* applying [extend_family()] inside of
#' [init_refmodel()]). Everywhere else, these levels have to be a subset of
#' `<refmodel>$family$cats` (where `<refmodel>` is an object resulting from
#' [init_refmodel()]). See argument `augdat_y_unqs` for how to control
#' `family$cats`.
#'
#' For ordinal \pkg{brms} families, be aware that the submodels (onto which the
#' reference model is projected) currently have the following restrictions:
#' * The discrimination parameter `disc` is not supported (i.e., it is a
#' constant with value 1).
#' * The thresholds are `"flexible"` (see [brms::brmsfamily()]).
#' * The thresholds do not vary across the levels of a `factor`-like variable
#' (see argument `gr` of [brms::resp_thres()]).
#' * The `"probit_approx"` link is replaced by `"probit"`.
#'
#' For the [brms::categorical()] family, be aware that:
#' * For multilevel submodels, the group-level effects are allowed to be
#' correlated between different response categories.
#' * For multilevel submodels, \pkg{mclogit} versions < 0.9.4 may throw the
#' error \code{'a' (<number> x 1) must be square}. Updating \pkg{mclogit} to a
#' version >= 0.9.4 should fix this.
#'
#' # Latent projection
#'
#' The function supplied to argument `latent_ilink` needs to have the prototype
#' ```{r, eval = FALSE}
#' latent_ilink(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref)))
#' ```
#' where:
#' * `lpreds` accepts an \eqn{S \times N}{S x N} matrix containing the linear
#' predictors.
#' * `cl_ref` accepts a numeric vector of length \eqn{S_{\mathrm{ref}}}{S_ref},
#' containing \pkg{projpred}'s internal cluster indices for these draws.
#' * `wdraws_ref` accepts a numeric vector of length
#' \eqn{S_{\mathrm{ref}}}{S_ref}, containing weights for these draws. These
#' weights should be treated as not being normalized (i.e., they don't
#' necessarily sum to `1`).
#'
#' The return value of `latent_ilink` needs to contain the linear predictors
#' transformed to the original response space, with the following structure:
#' * If `is.null(family$cats)` (after taking `latent_y_unqs` into account): an
#' \eqn{S \times N}{S x N} matrix.
#' * If `!is.null(family$cats)` (after taking `latent_y_unqs` into account): an
#' \eqn{S \times N \times C_{\mathrm{cat}}}{S x N x C_cat} array. In that case,
#' `latent_ilink` needs to return *probabilities* (for the response categories
#' given in `family$cats`, after taking `latent_y_unqs` into account).
#'
#' The function supplied to argument `latent_ll_oscale` needs to have the
#' prototype
#' ```{r, eval = FALSE}
#' latent_ll_oscale(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)),
#'                  cens, cl_ref, wdraws_ref = rep(1, length(cl_ref)))
#' ```
#' where:
#' * `ilpreds` accepts the return value from `latent_ilink`.
#' * `dis` accepts a vector of length \eqn{S} containing dispersion parameter
#' draws.
#' * `y_oscale` accepts a vector of length \eqn{N} containing response values on
#' the original response scale.
#' * `wobs` accepts a numeric vector of length \eqn{N} containing observation
#' weights.
#' * `cens` accepts a vector containing censoring indicators for the
#' observations for which to calculate the response-scale log-likelihood values
#' (i.e., for the observations from the second dimension of `ilpreds`). When
#' calling `latent_ll_oscale`, \pkg{projpred} always specifies argument `cens`
#' (with value `NULL` if attribute `cens_var` of `latent_ll_oscale` does not
#' exist or is `NULL`), so a default value of `cens` can be defined, but will
#' not be used.
#' * `cl_ref` accepts the same input as argument `cl_ref` of `latent_ilink`.
#' * `wdraws_ref` accepts the same input as argument `wdraws_ref` of
#' `latent_ilink`.
#'
#' In case of censoring (in the response values, i.e., survival or time-to-event
#' analysis), the latent projection (with response-scale analyses) can be used
#' by setting an attribute `cens_var` of the `latent_ll_oscale` function to a
#' right-hand side formula with the name of the variable containing the
#' censoring indicators (e.g., `0` = uncensored, `1` = censored) on its
#' right-hand side. This variable named in the `cens_var` attribute is then
#' retrieved (internally, whenever calling the `latent_ll_oscale` function) from
#' the original dataset (possibly subsetted to the observations corresponding to
#' the second dimension of `ilpreds`), `newdata`, or element `data` from
#' [varsel()]'s argument `d_test`, whichever is applicable. The content of the
#' retrieved variable is passed to argument `cens` of the `latent_ll_oscale`
#' function. Note that only the performance statistics `"elpd"`, `"mlpd"`, and
#' `"gmpd"` take censoring into account (on response scale).
#'
#' The return value of `latent_ll_oscale` needs to be an \eqn{S \times N}{S x N}
#' matrix containing the response-scale (not latent-scale) log-likelihood values
#' for the \eqn{N} observations from its inputs.
#'
#' The function supplied to argument `latent_ppd_oscale` needs to have the
#' prototype
#' ```{r, eval = FALSE}
#' latent_ppd_oscale(ilpreds_resamp, dis_resamp,
#'                   wobs = rep(1, ncol(ilpreds_resamp)), cl_ref,
#'                   wdraws_ref = rep(1, length(cl_ref)), idxs_prjdraws)
#' ```
#' where:
#' * `ilpreds_resamp` accepts the return value from `latent_ilink`, but possibly
#' with resampled (clustered) draws (see argument `nresample_clusters` of
#' [proj_predict()]).
#' * `dis_resamp` accepts a vector of length `dim(ilpreds_resamp)[1]` containing
#' dispersion parameter draws, possibly resampled (in the same way as the draws
#' in `ilpreds_resamp`, see also argument `idxs_prjdraws`).
#' * `wobs` accepts a numeric vector of length \eqn{N} containing observation
#' weights.
#' * `cl_ref` accepts the same input as argument `cl_ref` of `latent_ilink`.
#' * `wdraws_ref` accepts the same input as argument `wdraws_ref` of
#' `latent_ilink`.
#' * `idxs_prjdraws` accepts a numeric vector of length `dim(ilpreds_resamp)[1]`
#' containing the resampled indices of the projected draws (i.e., these indices
#' are values from the set \eqn{\{1, ..., \texttt{dim(ilpreds)[1]}\}}{{1, ...,
#' dim(ilpreds)[1]}} where `ilpreds` denotes the return value of
#' `latent_ilink`).
#'
#' The return value of `latent_ppd_oscale` needs to be a
#' \eqn{\texttt{dim(ilpreds\_resamp)[1]} \times N}{dim(ilpreds_resamp)[1] x N}
#' matrix containing the response-scale (not latent-scale) draws from the
#' posterior(-projection) predictive distributions for the \eqn{N} observations
#' from its inputs.
#'
#' The function supplied to argument `latent_epred` needs to have the prototype
#' ```{r, eval = FALSE}
#' latent_epred(ilpreds, dis, cl_ref, wdraws_ref = rep(1, length(cl_ref)))
#' ```
#' where the arguments accept the same input as the arguments of the same name
#' of `latent_ll_oscale`. For a submodel, `dis` contains the projected draws of
#' the dispersion parameter; for the reference model, it is `<refmodel>$dis`
#' (see argument `dis` of [init_refmodel()]). If `<refmodel>$dis` consists of
#' only `NA`s, a `latent_epred` function that uses `dis` gives `NA`s for the
#' reference model and the submodels. The return value of `latent_epred` needs
#' to be an
#' \eqn{S \times N}{S x N} matrix containing the response-scale expected
#' values. \pkg{projpred} uses them for the response-scale predictions of
#' [proj_linpred()] (with `transform = TRUE`), [proj_epred()], and
#' [predict.refmodel()] (with `type = "response"`), and for the
#' response-scale performance statistics `"mse"`, `"rmse"`, and `"R2"`. The
#' functions `latent_ll_oscale` and `latent_ppd_oscale` still get the output of
#' `latent_ilink`.
#'
#' If `latent_oscale_vars` is not `NULL`, \pkg{projpred} evaluates its terms in
#' the data of the observations of each call: the original dataset (possibly
#' subsetted to the observations of the call), `newdata`, or element `data` from
#' [varsel()]'s argument `d_test`, whichever is applicable. It passes the values
#' as a `data.frame` with one row per observation (in the order of the second
#' dimension of `lpreds` or `ilpreds`) and one column per variable (named by
#' [deparse1()] of the variable, for example `ntrials` or `I(n1 + n2)`) to
#' argument `data_oscale` of `latent_ilink`, `latent_ll_oscale`,
#' `latent_ppd_oscale`, and `latent_epred`, but only to the functions that have
#' an argument `data_oscale` or `...`. With it, these functions can use values
#' that differ between the observations, for example the numbers of trials of a
#' beta-binomial model (the latent projection itself needs observation weights
#' of 1, see [init_refmodel()]).
#'
#' For the [binomial()] family (and [brms::bernoulli()]), the internal default
#' response-scale functions assume one trial per observation if
#' `latent_oscale_vars` is `NULL`. For more than one trial, set
#' `latent_oscale_vars` to a formula with one variable that holds the numbers of
#' trials (for example `~ ntrials`), and use observation weights of 1. The
#' response values are then the numbers of successes. The default
#' `latent_ilink` gives the probabilities of success, and the default
#' `latent_epred` gives the expected numbers of successes. The latent Gaussian
#' submodels do not use the numbers of trials. Log-likelihood values (and thus
#' LOO CV) are per observation, not per trial. The performance statistics
#' `"acc"`, `"pctcorr"`, and `"auc"` are then not available on response
#' scale. For a 2-column response (`cbind(successes, failures)`),
#' [init_refmodel()] and [get_refmodel.stanreg()] set `latent_oscale_vars` to
#' the sum of the two columns.
#'
#' For a submodel with a lost signal (see argument `latent_lost`),
#' \pkg{projpred} integrates the response-scale results over the lost signal
#' with Gauss-Hermite quadrature (adaptive for `latent_ll_oscale`). It calls
#' these functions with `lpreds` shifted to the nodes; the expected values are
#' the mean over the nodes, and `latent_ppd_oscale` gets a random node for each
#' draw and observation. The lost signal is the same for all trials (or copies)
#' of one observation, so `latent_ll_oscale` gets the observation weights inside
#' the integral.
#'
#' `latent_ilink` and `latent_ll_oscale` can get several nodes in one call, side
#' by side as columns, and only some of the observations, also more than once.
#' `y_oscale`, `wobs`, `cens` and `data_oscale` then hold the corresponding
#' elements (rows for a matrix `cens` and for `data_oscale`). Each column of the
#' output must therefore depend only on the same column of `lpreds` or `ilpreds`
#' and on the corresponding elements of these arguments. Functions that use only
#' their arguments in this way need no change. If `latent_ll_oscale` uses
#' argument `dis` as the SD of the latent Gaussian distribution, set
#' `latent_lost = "none"`, because the projected `dis` already holds the lost
#' signal.
#'
#' If the bodies of these functions involve parameter draws from the
#' reference model which have not been projected (e.g., for `latent_ilink`, the
#' thresholds in an ordinal model), [cl_agg()] is provided as a helper function
#' for aggregating these reference model draws in the same way as the draws have
#' been aggregated for the first argument of these functions (e.g., `lpreds` in
#' case of `latent_ilink`).
#'
#' In fact, the weights passed to argument `wdraws_ref` are nonconstant only in
#' case of [cv_varsel()] with `cv_method = "LOO"` and `validate_search = TRUE`.
#' In that case, the weights passed to this argument are the PSIS-LOO CV weights
#' for one observation. Note that although argument `wdraws_ref` has the suffix
#' `_ref`, `wdraws_ref` does not necessarily obtain weights for the *initial*
#' reference model's posterior draws: In case of [cv_varsel()] with `cv_method =
#' "kfold"`, these weights may refer to one of the \eqn{K} reference model
#' refits (but in that case, they are constant anyway).
#'
#' In [cv_varsel()] with `cv_method = "kfold"`, the reference model objects of
#' the \eqn{K} folds are created by the `cvrefbuilder` function (see
#' [init_refmodel()]). The default `cvrefbuilder` functions of
#' [get_refmodel.stanreg()] and [brms::get_refmodel.brmsfit()] pass
#' user-supplied functions `latent_ilink`, `latent_ll_oscale`,
#' `latent_ppd_oscale`, and `latent_epred` (and a user-supplied argument `dis`,
#' see [init_refmodel()]) unchanged to the fold-wise reference model objects. If
#' these functions take reference model draws from their enclosing environment
#' (e.g., draws of a shape parameter), or if `dis` contains such draws, then the
#' folds use the draws from the full-data fit. To use the draws from the
#' fold-wise refits, define the functions (and compute `dis`) inside a function
#' that takes the fitted model object as its argument and calls
#' [get_refmodel()]. Then define a function that calls this outer function with
#' the fold-wise refit. Pass this function as argument `cvrefbuilder` of
#' [get_refmodel.stanreg()] or of [brms::get_refmodel.brmsfit()] (\pkg{brms}
#' 2.24.0 or later). The default `cvrefbuilder` of
#' [brms::get_refmodel.brmsfit()] also passes argument `resp`. If argument
#' `brms_seed` is not `NULL`, it also passes `brms_seed = brms_seed +
#' cvfit$projpred_k`, where `cvfit` is the fold-wise fit. If you use `resp` or
#' `brms_seed`, set them in the custom `cvrefbuilder`, too.
#' The latent-projection vignette shows examples for both packages.
#'
#' If `family$cats` is not `NULL` (after taking `latent_y_unqs` into account),
#' then the response vector resulting from `extract_model_data` (see
#' [init_refmodel()]) is coerced to a `factor` (using [as.factor()]) at multiple
#' places throughout this package. Inside of [init_refmodel()], the levels of
#' this `factor` have to be identical to `family$cats` (*after* applying
#' [extend_family()] inside of [init_refmodel()]). Everywhere else, these levels
#' have to be a subset of `<refmodel>$family$cats` (where `<refmodel>` is an
#' object resulting from [init_refmodel()]).
#'
#' # More than one predicted distributional parameter
#'
#' With more than one predicted distributional parameter (argument `dpars` of
#' [init_refmodel()], for example `c("mu", "zi")`), the response-scale
#' functions get the latent predictors of all of them:
#' * `latent_ilink` gets as `lpreds` a named `list` with one \eqn{S \times
#' N}{S x N} matrix of latent predictors for each element of `dpars` (the
#' matrix of `mu` includes the offsets). It must return the \eqn{S \times
#' N}{S x N} matrix of the response-scale expected values, so `latent_epred`
#' is not used.
#' * `latent_ll_oscale` gets as `ilpreds` the same `list` of latent predictors
#' (not the output of `latent_ilink`).
#' * `latent_ppd_oscale` gets as `ilpreds_resamp` the `list` of the latent
#' predictors of the resampled projected draws (not the output of
#' `latent_ilink`).
#' * `latent_kl_oscale` has the prototype
#' ```{r, eval = FALSE}
#' latent_kl_oscale(lpreds_ref, lpreds_sub, cl_ref, wdraws_ref, data_oscale)
#' ```
#' where `lpreds_ref` is the named `list` of the \eqn{S_{\mathrm{ref}} \times
#' N}{S_ref x N} matrices of the latent predictors of the reference model
#' draws, `lpreds_sub` the named `list` of the \eqn{S_{\mathrm{prj}} \times
#' N}{S_prj x N} matrices of the latent predictors of the submodel (both with
#' the offsets in the matrix of `mu`), and `cl_ref`, `wdraws_ref` and
#' `data_oscale` are as for the other functions (argument `data_oscale` is
#' optional). It must return an \eqn{S_{\mathrm{prj}} \times N}{S_prj x N}
#' matrix. Element \eqn{(j, i)} is the weighted mean (weights `wdraws_ref`) of
#' the KL divergence from the predictive distribution of reference model draw
#' \eqn{s} to that of projected draw (or cluster) \eqn{j} of the submodel at
#' observation \eqn{i}, over the draws \eqn{s} with `cl_ref[s] == j` (draws with
#' `cl_ref[s]` `NA` are not used). The response-scale parameters that have no
#' latent predictor (for example a shape parameter) come from each reference
#' model draw \eqn{s}, in the reference model and in the submodel.
#' \pkg{projpred} uses about `ndraws_pred` reference model draws for this
#' criterion in the search and the evaluation of [varsel()] and [cv_varsel()],
#' and about `ndraws` in [project()] (with `refit_prj = FALSE`, the draws of
#' the search; with `ndraws = NULL`, all draws). In [project()], the submodel
#' with all terms of the reference model is not a projection, and its
#' criterion uses its own draws. The draws are in proportion to the size of
#' each cluster, at least one per cluster (so there can be a few more):
#' systematically thinned draws, or with unequal draw weights (PSIS-LOO CV),
#' draws selected by systematic resampling on the weights (then `wdraws_ref`
#' of a draw is proportional to how often it is selected). The other draws
#' have `cl_ref` `NA`.
#'
#' The lost signal (see argument `latent_lost`) of each distributional
#' parameter has its own SD. \pkg{projpred} integrates over the lost signals as
#' independent Gaussian noise terms with a product of Gauss-Hermite quadratures
#' (adaptive for `latent_ll_oscale`). The independence is an approximation,
#' because the lost signals come from the same draws. With a lost signal, at
#' most two distributional parameters can be predicted. If the likelihood
#' gives a posterior of the two lost signals that is far from Gaussian (for
#' example with a dispersion parameter that has a latent predictor), more
#' nodes (global option `projpred.latent_lost_nodes`) give more accurate
#' results. `latent_kl_oscale` does not take the lost signals into account.
#'
#' @return The `family` object extended in the way needed by \pkg{projpred}.
#'
#' @export
extend_family <- function(family,
                          latent = FALSE,
                          latent_y_unqs = NULL,
                          latent_ilink = NULL,
                          latent_ll_oscale = NULL,
                          latent_ppd_oscale = NULL,
                          latent_epred = NULL,
                          latent_oscale_vars = NULL,
                          latent_lost = NULL,
                          latent_kl_oscale = NULL,
                          augdat_y_unqs = NULL,
                          augdat_link = NULL,
                          augdat_ilink = NULL,
                          augdat_args_link = list(),
                          augdat_args_ilink = list(),
                          ...) {
  if (!is.list(family) || !rlang::is_string(family$family)) {
    rlang::stop_input_type(
      family, "a family object (for example from `gaussian()`)"
    )
  }
  if (has_family_extras(family)) {
    # If the family was already extended using this function, then return as-is:
    return(family)
  }
  # The functions of the extended family keep the environment of this call.
  # An argument that is not evaluated keeps the environment of the caller
  # (which can hold the reference model fit, for example), so evaluate the
  # named arguments now and remove `...` (which is ignored):
  invisible(mget(setdiff(names(formals(sys.function())), "..."),
                 envir = environment()))
  rm(list = "...", envir = environment())
  rlang::check_bool(latent)
  check_functions_or_null(list(
    latent_ilink = latent_ilink, latent_ll_oscale = latent_ll_oscale,
    latent_ppd_oscale = latent_ppd_oscale, latent_epred = latent_epred,
    latent_kl_oscale = latent_kl_oscale, augdat_link = augdat_link,
    augdat_ilink = augdat_ilink
  ))
  for (arg_nm in c("augdat_args_link", "augdat_args_ilink")) {
    if (!is.null(get(arg_nm)) && !is.list(get(arg_nm))) {
      rlang::stop_input_type(get(arg_nm), "a list", allow_null = TRUE,
                             arg = arg_nm)
    }
  }
  # Unsupported brms families:
  # * families with `trials()` other than binomial(), in the traditional
  #   projection. projpred cannot use more than one trial per observation for
  #   them, and with one trial they reduce to the Bernoulli family. The latent
  #   projection does not use the trials; only the response-scale functions
  #   (`latent_ilink`, `latent_ll_oscale`, `latent_ppd_oscale`) need them;
  # * families with one linear predictor per non-reference response category,
  #   other than categorical().
  # Check them before `latent = TRUE` replaces the family with gaussian():
  fams_trials <- fams_trials_brms()
  fams_multi <- c("multinomial", "dirichlet", "dirichlet2",
                  "dirichlet_multinomial", "logistic_normal")
  if (isTRUE(family$family %in% fams_multi) ||
      (!latent && isTRUE(family$family %in% fams_trials))) {
    rlang::abort(paste0(
      "Currently, projpred does not support the brms family `",
      family$family, "()`",
      if (family$family %in% fams_trials) {
        paste0(" in the traditional projection. Use `latent = TRUE` ",
               "(with observation weights of 1) instead")
      },
      "."
    ))
  }
  # The latent projection needs one linear predictor per observation, but
  # brms::categorical() has one per non-reference response category:
  if (latent && isTRUE(family$family == "categorical")) {
    rlang::abort(paste0(
      "Currently, projpred does not support the latent projection for the ",
      "brms family `categorical()`, which has one linear predictor per ",
      "non-reference response category. Use `latent = FALSE` (the ",
      "augmented-data projection) instead."
    ))
  }
  if (!is.null(latent_oscale_vars)) {
    if (!latent) {
      rlang::abort(paste0(
        "Argument `latent_oscale_vars` can only be used for the latent ",
        "projection."
      ))
    }
    if (!inherits(latent_oscale_vars, "formula") ||
        length(latent_oscale_vars) != 2 ||
        "." %in% all.vars(latent_oscale_vars) ||
        length(attr(stats::terms(latent_oscale_vars), "variables")) < 2) {
      rlang::abort(paste0(
        "Argument `latent_oscale_vars` needs to be `NULL` or a right-hand ",
        "side formula with at least one variable and without `.` (for ",
        "example `~ ntrials`)."
      ))
    }
  }
  if (latent) {
    family_oscale_tmp <- family$family
    # The brms family bernoulli() is the binomial family with one trial:
    if (identical(family_oscale_tmp, "bernoulli")) {
      family_oscale_tmp <- "binomial"
    }
    link_oscale_tmp <- family$link
    linkinv_oscale_tmp <- family$linkinv
    cats_oscale_tmp <- family$cats
    family <- gaussian()
    family$family_oscale <- family_oscale_tmp
    family$link_oscale <- link_oscale_tmp
  }
  aug_data <- !is.null(augdat_link) && !is.null(augdat_ilink) && !latent
  if (!aug_data) {
    family <- nb_canonical_name(family)
    extend_family_specific <- paste0("extend_family_", tolower(family$family))
    if (!exists(extend_family_specific, mode = "function")) {
      # This point is reached only without the latent projection (which
      # replaces the family with gaussian() above) and without the
      # augmented-data projection.
      fam_nm <- family$family
      augdat_txt <- paste("the augmented-data projection (arguments",
                          "`augdat_link` and `augdat_ilink`)")
      if (identical(fam_nm, "categorical")) {
        msg <- paste0("Family 'categorical' is supported only by ",
                      augdat_txt, ".")
      } else if (isTRUE(fam_nm %in% c("cumulative", "cumulative_rstanarm"))) {
        msg <- paste0("Family '", fam_nm, "' is supported only by the ",
                      "latent projection (`latent = TRUE`) and ", augdat_txt,
                      ".")
      } else if (isTRUE(fam_nm %in% fams_linkinv_mean())) {
        msg <- paste0("Family '", fam_nm, "' is supported only by the ",
                      "latent projection. Use `latent = TRUE`.")
      } else {
        msg <- paste0("Family '", fam_nm, "' is not supported by the ",
                      "traditional projection. The latent projection ",
                      "(`latent = TRUE`) can work; see the vignette \"Latent ",
                      "projection predictive feature selection\".")
      }
      rlang::abort(wrap_msg(msg, first_offset = nchar("! ")))
    }
    extend_family_specific <- get(extend_family_specific, mode = "function")
    family <- extend_family_specific(family)

    # If `family$cats` weren't `NULL`, then downstream code in projpred would
    # have to be adapted:
    stopifnot(is.null(family$cats))

    if (latent) {
      if (!is.null(latent_y_unqs)) {
        family$cats <- latent_y_unqs
      } else {
        family$cats <- cats_oscale_tmp
      }
      if (is.null(latent_ilink)) {
        if (family$family_oscale == "binomial") {
          latent_ilink <- function(lpreds, cl_ref,
                                   wdraws_ref = rep(1, length(cl_ref))) {
            ilpreds <- ilinkfun_raw(lpreds, link_nm = family$link_oscale)
            if (!is.null(family$cats)) {
              ilpreds <- abind::abind(1 - ilpreds, ilpreds, rev.along = 0)
            }
            return(ilpreds)
          }
          # (Marks the default for latent_binom_trials_setup().)
          attr(latent_ilink, "projpred_default") <- TRUE
        } else if (family$family_oscale %in% fams_trials) {
          # `family$linkinv` gives the success probability, not the expected
          # value, which depends on the numbers of trials:
          latent_ilink <- function(lpreds, cl_ref,
                                   wdraws_ref = rep(1, length(cl_ref))) {
            lpreds[] <- NA_real_
            return(lpreds)
          }
          message("`latent_ilink` was `NULL`, and for the brms family `",
                  family$family_oscale, "()`, the expected values of the ",
                  "response depend on the numbers of trials. Thus, ",
                  "`latent_ilink` is a function returning only `NA`s, and ",
                  "the response-scale results are `NA`. For response-scale ",
                  "results, supply `latent_ilink`, `latent_ll_oscale` and ",
                  "`latent_ppd_oscale` functions that use the numbers of ",
                  "trials.")
        } else {
          if (!family$family_oscale %in% fams_linkinv_mean()) {
            message(wrap_msg(
              "Defining `latent_ilink` as a function which calls ",
              "`family$linkinv`, but there is no guarantee that this will ",
              "work for all families. If relying on `family$linkinv` is not ",
              "appropriate or if this raises an error in downstream ",
              "functions, supply a custom `latent_ilink` function (which is ",
              "also allowed to return only `NA`s if response-scale ",
              "post-processing is not needed)."
            ))
          }
          latent_ilink <- function(lpreds, cl_ref,
                                   wdraws_ref = rep(1, length(cl_ref))) {
            return(linkinv_oscale_tmp(lpreds))
          }
        }
      }
      if (is.null(latent_ll_oscale)) {
        if (!is.null(family$cats)) {
          latent_ll_oscale <- latent_ll_oscale_cats
        } else if (family$family_oscale == "binomial") {
          latent_ll_oscale <- latent_ll_oscale_binom_nocats
        } else if (family$family_oscale == "poisson") {
          latent_ll_oscale <- latent_ll_oscale_poiss
        } else {
          latent_ll_oscale <- latent_ll_oscale_NA
          message(wrap_msg(
            "`latent_ll_oscale` was `NULL` and a suitable internal default ",
            "could not be found (other than a function returning only ",
            "`NA`s). Thus, cv_varsel() with `cv_method = \"LOO\"` won't be ",
            "usable. Furthermore, some features of predict.refmodel(), ",
            "summary.vsel(), print.vsel(), plot.vsel(), suggest_size.vsel(), ",
            "and proj_linpred() won't work on response scale (only on latent ",
            "scale)."
          ))
        }
      }
      # Check for argument `dis` because it was added in v2.9.0 and hence after
      # the introduction of the latent projection from v2.4.0:
      if (!any(c("dis", "...") %in% methods::formalArgs(latent_ll_oscale))) {
        rlang::abort(
          "Please add argument `dis` to the `latent_ll_oscale` function."
        )
      }
      # Check for argument `cens` because it was added after v2.9.1 and hence
      # after the introduction of the latent projection from v2.4.0:
      if (!any(c("cens", "...") %in% methods::formalArgs(latent_ll_oscale))) {
        rlang::abort(
          "Please add argument `cens` to the `latent_ll_oscale` function."
        )
      }
      if (is.null(latent_ppd_oscale)) {
        if (!is.null(family$cats)) {
          latent_ppd_oscale <- latent_ppd_oscale_cats
        } else if (family$family_oscale == "binomial") {
          latent_ppd_oscale <- latent_ppd_oscale_binom_nocats
        } else if (family$family_oscale == "poisson") {
          latent_ppd_oscale <- latent_ppd_oscale_poiss
        } else {
          latent_ppd_oscale <- latent_ppd_oscale_NA
          message(wrap_msg(
            "`latent_ppd_oscale` was `NULL` and a suitable internal default ",
            "could not be found (other than a function returning only ",
            "`NA`s). Thus, proj_predict() won't work on response scale (only ",
            "on latent scale)."
          ))
        }
      }
      # Check for argument `dis_resamp` because it was added in v2.9.0 and hence
      # after the introduction of the latent projection from v2.4.0:
      if (!any(c("dis_resamp", "...") %in%
               methods::formalArgs(latent_ppd_oscale))) {
        rlang::abort(paste0(
          "Please add argument `dis_resamp` to the `latent_ppd_oscale` ",
          "function."
        ))
      }
      if (!is.null(latent_epred)) {
        if (!is.null(family$cats)) {
          rlang::abort(paste0(
            "Argument `latent_epred` cannot be used if `family$cats` is ",
            "not `NULL`."
          ))
        }
        args_epred <- c("dis", "cl_ref", "wdraws_ref")
        args_missing <- setdiff(args_epred,
                                methods::formalArgs(latent_epred))
        if (!"..." %in% methods::formalArgs(latent_epred) &&
            length(args_missing) > 0) {
          rlang::abort(paste0(
            "Please add argument(s) ",
            paste0("`", args_missing, "`", collapse = ", "),
            " to the `latent_epred` function."
          ))
        }
      }
      if (!is.null(latent_oscale_vars)) {
        # Without a function that uses them, the variables would be ignored:
        if (!has_data_oscale_fun(list(latent_ilink, latent_ll_oscale,
                                      latent_ppd_oscale, latent_epred))) {
          rlang::abort(paste0(
            "Argument `latent_oscale_vars` needs a response-scale function ",
            "with an argument `data_oscale` or `...` (see section \"Latent ",
            "projection\" of ?extend_family)."
          ))
        }
      }
      if (is.null(latent_lost)) {
        # For these families, the response-scale functions use the projected
        # `dis` as the SD of the latent Gaussian distribution, and the
        # projected `dis` already holds the lost signal:
        dis_sd <- identical(family$link_oscale, "identity") &&
          isTRUE(family$family_oscale %in%
                   c("gaussian", "lognormal", "student"))
        latent_lost <- if (dis_sd) {
          "none"
        } else {
          getOption("projpred.latent_lost", "draws")
        }
      }
      if (!(is.character(latent_lost) && length(latent_lost) == 1 &&
            latent_lost %in% c("draws", "mean", "none"))) {
        rlang::abort(paste0(
          "Argument `latent_lost` (or option `projpred.latent_lost`) must ",
          "be `\"draws\"`, `\"mean\"` or `\"none\"`."
        ))
      }
      family$latent_ilink <- latent_ilink
      family$latent_ll_oscale <- latent_ll_oscale
      family$latent_ppd_oscale <- latent_ppd_oscale
      family$latent_epred <- latent_epred
      family$latent_oscale_vars <- latent_oscale_vars
      family$latent_lost <- latent_lost
      if (!is.null(latent_kl_oscale)) {
        args_kl <- c("lpreds_ref", "lpreds_sub", "cl_ref", "wdraws_ref")
        args_missing <- setdiff(args_kl,
                                methods::formalArgs(latent_kl_oscale))
        if (!"..." %in% methods::formalArgs(latent_kl_oscale) &&
            length(args_missing) > 0) {
          rlang::abort(paste0(
            "Please add argument(s) ",
            paste0("`", args_missing, "`", collapse = ", "),
            " to the `latent_kl_oscale` function."
          ))
        }
        family$latent_kl_oscale <- latent_kl_oscale
      }
    }
    family$for_latent <- latent
    family$for_augdat <- FALSE
    # The binomial family with the numbers of trials in `latent_oscale_vars`:
    family <- latent_binom_trials_setup(family)
  } else {
    if (!is.null(augdat_y_unqs)) {
      family$cats <- augdat_y_unqs
    } else if (is.null(family$cats)) {
      rlang::abort(paste0(
        "Please supply argument `augdat_y_unqs` or ensure that ",
        "`family$cats` is not `NULL`."
      ))
    }

    # Checks for special 'brms' features (currently only necessary for argument
    # `refcat` of the brms::categorical() family):
    if (!(is.null(family$refcat) ||
          identical(family$refcat, utils::head(family$cats, 1)))) {
      rlang::abort(
        "Currently, the first category must be the reference category."
      )
    }

    family$linkfun <- function(mu) {
      mu_arr <- augmat2arr(mu, margin_draws = 1)
      eta_arr <- do.call(augdat_link, c(list(mu_arr), augdat_args_link))
      return(arr2augmat(eta_arr, margin_draws = 1))
    }
    family$linkinv <- function(eta) {
      eta_arr <- augmat2arr(eta, margin_draws = 1)
      mu_arr <- do.call(augdat_ilink, c(list(eta_arr), augdat_args_ilink))
      return(arr2augmat(mu_arr, margin_draws = 1))
    }
    family$ce_ptwise <- function(mu_ref, mu_sub, w_obs = 1) {
      mu_ref_arr <- augmat2arr(mu_ref)
      mu_sub_arr <- augmat2arr(mu_sub)
      stopifnot(identical(dim(mu_ref_arr), dim(mu_sub_arr)))
      n_obs <- dim(mu_ref_arr)[1]
      n_prjdraws <- dim(mu_ref_arr)[3]
      if (length(w_obs) == 0) {
        w_obs <- rep(1, n_obs)
      } else if (length(w_obs) == 1) {
        w_obs <- rep(w_obs, n_obs)
      } else if (length(w_obs) != n_obs) {
        abort_no_call(
          "Argument `w_obs` needs to be of length 0, 1, or `n_obs`."
        )
      }
      # Assign some nonzero value to have a finite log() value (the specific
      # value doesn't matter for `mu_ref_arr` because of the multiplication with
      # zero):
      mu_ref_arr[mu_ref_arr == 0] <- .Machine$double.eps
      # Assign some nonzero value to have a finite log() value (for
      # `mu_sub_arr`, the specific value matters, in contrast to `mu_ref_arr`):
      mu_sub_arr[mu_sub_arr == 0] <- .Machine$double.eps
      # Sum over the response categories (the second dimension) for each
      # observation and draw: rowSums() of the observations x draws x
      # categories array:
      ce_unw <- -rowSums(aperm(mu_ref_arr * log(mu_sub_arr), c(1, 3, 2)),
                         dims = 2)
      # In analogy to `extend_family(binomial())$ce()`,
      # `extend_family(poisson())$ce()`, and `extend_family(gaussian())$ce()`,
      # multiply by the observation weight:
      return(matrix(w_obs * ce_unw, nrow = n_obs, ncol = n_prjdraws))
    }
    family$ce <- function(pref, data, psub) {
      ce_sums <- colSums(
        family$ce_ptwise(mu_ref = pref$mu,
                         mu_sub = psub$mu,
                         w_obs = data$weights)
      )
      return(ce_sums / sum(data$weights))
    }
    family$dis_fun <- function(pref, psub, wobs = 1) {
      return(rep(NA, ncol(pref$mu)))
    }
    family$predvar <- function(mu, dis, wdraws = 1) {
      return(rep(NA, NROW(mu)))
    }
    fam_nm_augdat <- family$family
    link_nm_augdat <- family$link
    family$ll_fun <- function(mu, dis = NULL, y, weights = 1, eta = NULL) {
      mu_arr <- augmat2arr(mu)
      ll <- ll_cats(mu_arr, y = y, wobs = weights)
      if (!is.null(eta)) {
        ll <- ll_eta_augdat(ll, mu_arr = mu_arr, eta = eta, y = y,
                            wobs = weights, fam_nm = fam_nm_augdat,
                            link_nm = link_nm_augdat)
      }
      return(ll)
    }
    family$ppd <- function(mu, dis, weights = 1) {
      mu_arr <- augmat2arr(augvec2augmat(mu))
      return(ppd_cats(mu_arr, wobs = weights, return_vec = TRUE))
    }
    family$for_latent <- FALSE
    family$for_augdat <- TRUE
  }
  family$is_extended <- TRUE
  return(family)
}

# The log-likelihood from the linear predictor `eta` (an N x S matrix with the
# dimensions of `mu`, offsets included). binomial()$linkinv() gives 2.2e-16 and
# 1 - 2.2e-16 for |eta| > 30, and log(1 - mu) loses digits for smaller positive
# `eta` too (1 - mu has a relative rounding error of about 1.1e-16 * exp(eta)),
# so the binomial (logit) function computes all entries from `eta`; it uses
# `mu` only for the entries where `eta` is `NA`, and for the dimnames.
# poisson()$linkinv() gives at least 2.2e-16 (eta < -36), and log(mu) is
# accurate above that, so the Poisson (log) function computes only the clamped
# entries of `ll` again. `y` and `weights` are recycled along the columns of
# `eta`, as in dbinom() and dpois(). The product with a zero count or a zero
# weight is 0, also for an infinite `eta`.
ll_eta_binom_logit <- function(mu, eta, y, weights) {
  ll_check_eta_dim(eta, mu)
  y <- as.vector(y)
  weights <- as.vector(weights)
  # dbinom(y, weights, 0.5, log = TRUE) - weights * log(0.5) is the log binomial
  # coefficient (computed once per observation if `y` and `weights` have length
  # N), with the handling of invalid `y` of dbinom() (-Inf and a warning for a
  # non-integer `y`; lchoose() would give a finite value):
  ll <- (dbinom(y, weights, 0.5, log = TRUE) - weights * log(0.5)) +
    ll_xlogp(y, plogis(eta, log.p = TRUE)) +
    ll_xlogp(weights - y, plogis(-eta, log.p = TRUE))
  if (anyNA(eta)) {
    na_idx <- is.na(eta)
    ll[na_idx] <- dbinom(y, weights, mu, log = TRUE)[na_idx]
  }
  dimnames(ll) <- dimnames(mu)
  return(ll)
}
ll_clamped_poiss_log <- function(ll, eta, y, weights) {
  ll_check_eta_dim(eta, ll)
  idx <- which(exp(eta) < .Machine$double.eps)
  if (length(idx) == 0) {
    return(ll)
  }
  y <- matrix(y, nrow = nrow(ll), ncol = ncol(ll))[idx]
  w <- matrix(weights, nrow = nrow(ll), ncol = ncol(ll))[idx]
  e <- eta[idx]
  # dpois(y, 1, log = TRUE) + 1 is -lgamma(y + 1), with the handling of invalid
  # `y` of dpois():
  ll[idx] <- ll_xlogp(w, dpois(y, 1, log = TRUE) + 1 + ll_xlogp(y, e) - exp(e))
  return(ll)
}
# `x` is `mu` or `ll` (a vector counts as a one-column matrix):
ll_check_eta_dim <- function(eta, x) {
  if (!is.matrix(eta) || !identical(dim(eta), dim(as.matrix(x)))) {
    stop("Unexpected dimensions of `eta`. Please notify the package ",
         "maintainer.")
  }
  return(invisible(TRUE))
}
# k * logp, with 0 where `k` is 0 (`k` is recycled to the length of the
# product):
ll_xlogp <- function(k, logp) {
  out <- k * logp
  out[rep(k == 0, length.out = length(out))] <- 0
  out
}

extend_family_binomial <- function(family) {
  # Helper function for calculating the log PMF of the binomial distribution,
  # but (i) modified to be non-zero at `x` not contained in the support and (ii)
  # "reduced" in the sense of lacking the (additive) part
  # `log(choose(size, size * x))`:
  dbinom_log_reduced <- function(x, size, prob) {
    size * (x * log(prob) + (1 - x) * log(1 - prob))
  }

  ce_binom <- function(pref, data, psub) {
    ce_sums <- -colSums(
      dbinom_log_reduced(x = pref$mu, size = data$weights, prob = psub$mu)
    )
    return(ce_sums / sum(data$weights))
  }
  dis_na <- function(pref, psub, wobs = 1) {
    rep(NA, ncol(pref$mu))
  }
  predvar_na <- function(mu, dis, wdraws = 1) {
    rep(NA, NROW(mu))
  }
  ll_binom <- function(mu, dis, y, weights = 1, eta = NULL) {
    y <- as.matrix(y)
    if (!is.null(eta) && family$link == "logit") {
      return(ll_eta_binom_logit(mu = mu, eta = eta, y = y, weights = weights))
    }
    dbinom(y, weights, mu, log = TRUE)
  }
  dev_binom <- function(mu, y, weights = 1, dis = NULL) {
    if (NCOL(y) < NCOL(mu)) {
      y <- matrix(y, nrow = length(y), ncol = NCOL(mu))
    }
    -2 * dbinom_log_reduced(x = y, size = weights, prob = mu)
  }
  ppd_binom <- function(mu, dis, weights = 1) {
    rbinom(length(mu), weights, mu)
  }
  initialize_binom <- expression({
    if (NCOL(y) == 1) {
      if (is.factor(y)) {
        y <- y != levels(y)[1L]
      }
      n <- rep.int(1, nobs)
      y[weights == 0] <- 0
      if (any(y < 0 | y > 1)) {
        stop("y values must be 0 <= y <= 1")
      }
      mustart <- (weights * y + 0.5) / (weights + 1)
      m <- weights * y
      if ("binomial" == "binomial" && any(abs(m - round(m)) >
                                          0.001)) {
        ### Deactivated because in general, this will be the case in 'projpred':
        # warning(gettextf("non-integer #successes in a %s glm!",
        #                  "binomial"), domain = NA)
        ###
      }
    }
    else if (NCOL(y) == 2) {
      if ("binomial" == "binomial" && any(abs(y - round(y)) >
                                          0.001)) {
        warning(gettextf("non-integer counts in a %s glm!",
                         "binomial"), domain = NA)
      }
      n <- (y1 <- y[, 1L]) + y[, 2L]
      y <- y1 / n
      if (any(n0 <- n == 0)) {
        y[n0] <- 0
      }
      weights <- weights * n
      mustart <- (n * y + 0.5) / (n + 1)
    } else {
      stop(gettextf(paste("for the '%s' family, y must be a vector of 0 and",
                          "1's\nor a 2 column matrix where col 1 is no.",
                          "successes and col 2 is no. failures"),
                    "binomial"), domain = NA)
    }
  })

  family$initialize <- initialize_binom
  family$ce <- ce_binom
  family$dis_fun <- dis_na
  family$predvar <- predvar_na
  family <- add_predvar_mix(family, predvar_mix_na, uses_moments = FALSE)
  family$ll_fun <- ll_binom
  family$deviance <- dev_binom
  family$ppd <- ppd_binom

  return(family)
}

extend_family_poisson <- function(family) {
  # Helper function for calculating the log PMF of the Poisson distribution,
  # but (i) modified to be non-zero at `x` not contained in the support and (ii)
  # "reduced" in the sense of lacking the (additive) part
  # `- wobs * log(factorial(x))`:
  dpois_log_reduced <- function(x, lamb, wobs) {
    wobs * (x * log(lamb) - lamb)
  }

  ce_poiss <- function(pref, data, psub) {
    ce_sums <- -colSums(
      dpois_log_reduced(x = pref$mu, lamb = psub$mu, wobs = data$weights)
    )
    return(ce_sums / sum(data$weights))
  }
  dis_na <- function(pref, psub, wobs = 1) {
    rep(NA, ncol(pref$mu))
  }
  predvar_na <- function(mu, dis, wdraws = 1) {
    rep(NA, NROW(mu))
  }
  ll_poiss <- function(mu, dis, y, weights = 1, eta = NULL) {
    y <- as.matrix(y)
    ll <- weights * dpois(y, mu, log = TRUE)
    if (!is.null(eta) && family$link == "log") {
      ll <- ll_clamped_poiss_log(ll, eta = eta, y = y, weights = weights)
    }
    ll
  }
  dev_poiss <- function(mu, y, weights = 1, dis = NULL) {
    if (NCOL(y) < NCOL(mu)) {
      y <- matrix(y, nrow = length(y), ncol = NCOL(mu))
    }
    -2 * dpois_log_reduced(x = y, lamb = mu, wobs = weights)
  }
  ppd_poiss <- function(mu, dis, weights = 1) {
    weights <- parse_wobs_ppd(weights, n_obs = length(mu))
    rpois(length(mu), mu)
  }

  family$ce <- ce_poiss
  family$dis_fun <- dis_na
  family$predvar <- predvar_na
  family <- add_predvar_mix(family, predvar_mix_na, uses_moments = FALSE)
  family$ll_fun <- ll_poiss
  family$deviance <- dev_poiss
  family$ppd <- ppd_poiss

  return(family)
}

# For each observation (row of `mu`), the weighted variance of `mu` across the
# draws (columns of `mu`), with weights `wdraws` (the caller normalizes them to
# sum to 1). Vectorized form of
# `sum(wdraws * (mu[i, ] - weighted.mean(mu[i, ], wdraws))^2)`.
rowvar_wdraws <- function(mu, wdraws) {
  mu_mean <- drop(mu %*% wdraws) / sum(wdraws)
  return(drop(((mu - mu_mean)^2) %*% wdraws))
}

# Predictive variances of several clusters at once, from their parts.
# `family$predvar_mix(dis2, mu_var, nobs)` gives the observations x clusters
# matrix of `family$predvar()` of all clusters, from the weighted means `dis2`
# of the squared dispersion parameter draws in each cluster and the weighted
# variances `mu_var` of `mu` across the draws of each cluster (an observations
# x clusters matrix, or `0` if each cluster has one draw and all values of `mu`
# are finite).
# Attribute "predvar" of `family$predvar_mix` is the `family$predvar` that it
# belongs to (see add_predvar_mix()). Attribute "uses_moments" is `FALSE` if
# `family$predvar_mix` uses only `length(dis2)`, not the values of `dis2` and
# `mu_var`. Then get_p_clust() does not compute these values and can give `NA`
# in them.

# Adds `predvar_mix` to `family`, for the current `family$predvar`.
add_predvar_mix <- function(family, predvar_mix, uses_moments = TRUE) {
  family$predvar_mix <- structure(predvar_mix, predvar = family$predvar,
                                  uses_moments = uses_moments)
  return(family)
}

# `predvar_mix` of the families whose predvar() gives `NA`.
predvar_mix_na <- function(dis2, mu_var, nobs) {
  matrix(NA, nrow = nobs, ncol = length(dis2))
}

# The predictive variances `dis_part[j] + mu_var[, j]` (the sum in the same
# order as in predvar_gauss() and predvar_student_t()).
predvar_mix_add <- function(dis_part, mu_var, nobs) {
  out <- matrix(dis_part, nrow = nobs, ncol = length(dis_part), byrow = TRUE)
  if (!identical(mu_var, 0)) {
    out <- out + mu_var
  }
  out
}

extend_family_gaussian <- function(family) {
  # ce_gauss() does not give the actual cross-entropy (not even the one which
  # would result from dropping terms which would cancel out when calculating the
  # KL divergence) but a reasonable surrogate. This additional approximation was
  # already made back when this used to be the KL divergence, not the
  # cross-entropy.
  ce_gauss <- function(pref, data, psub) {
    ce_sums <- colSums(data$weights * (-2 * pref$mu * psub$mu + psub$mu^2))
    return(ce_sums / sum(data$weights))
  }
  dis_gauss <- function(pref, psub, wobs = 1) {
    sqrt(colSums(wobs / sum(wobs) * (pref$var + (pref$mu - psub$mu)^2)))
  }
  predvar_gauss <- function(mu, dis, wdraws = 1) {
    wdraws <- wdraws / sum(wdraws)
    mu_var <- rowvar_wdraws(mu, wdraws)
    as.vector(sum(wdraws * dis^2) + mu_var)
  }
  # predvar_gauss() of several clusters at once (see add_predvar_mix()):
  predvar_mix_gauss <- function(dis2, mu_var, nobs) {
    predvar_mix_add(dis2, mu_var, nobs)
  }
  ll_gauss <- function(mu, dis, y, weights = 1, eta = NULL) {
    y <- as.matrix(y)
    dis <- matrix(rep(dis, each = length(y)), ncol = NCOL(mu))
    weights * dnorm(y, mu, dis, log = TRUE)
  }
  dev_gauss <- function(mu, y, weights = 1, dis = NULL) {
    if (is.null(dis)) {
      dis <- 1
    } else {
      dis <- matrix(rep(dis, each = length(y)), ncol = NCOL(mu))
    }
    if (NCOL(y) < NCOL(mu)) {
      y <- matrix(y, nrow = length(y), ncol = NCOL(mu))
    }
    -2 * weights * (-0.5 / dis^2 * (y - mu)^2 - log(dis))
  }
  ppd_gauss <- function(mu, dis, weights = 1) {
    weights <- parse_wobs_ppd(weights, n_obs = length(mu))
    rnorm(length(mu), mu, dis)
  }

  family$ce <- ce_gauss
  family$dis_fun <- dis_gauss
  family$predvar <- predvar_gauss
  family <- add_predvar_mix(family, predvar_mix_gauss)
  family$ll_fun <- ll_gauss
  family$deviance <- dev_gauss
  family$ppd <- ppd_gauss

  return(family)
}

extend_family_gamma <- function(family) {
  ce_gamma <- function(pref, data, psub) {
    stop("Cross-entropy for the Gamma() family not implemented yet.")
    ### TODO (Gamma()): This commented code stems from a time when this was
    ### still the actual KL divergence and not the (possibly reduced)
    ### cross-entropy ("possibly reduced" means: possibly reduced to only those
    ### terms which would not cancel out when calculating the KL divergence):
    ## mean(data$weights*(
    ##   p_sub$dis*(log(pref$dis)-log(p_sub$dis)+log(psub$mu)-log(pref$mu)) +
    ##     digamma(pref$dis)*(pref$dis - p_sub$dis) - lgamma(pref$dis) +
    ##     lgamma(p_sub$dis) + pref$mu*p_sub$dis/p_sub$mu - pref$dis))
    ###
  }
  dis_gamma <- function(pref, psub, wobs = 1) {
    ## TODO (Gamma()), IMPLEMENT THIS
    stop("Projection of dispersion parameter not yet implemented for family",
         " Gamma.")
    ## mean(wobs*((pref$mu - p_sub$mu)/
    ##                      family$mu.eta(family$linkfun(p_sub$mu))^2))
  }
  predvar_gamma <- function(mu, dis, wdraws = 1) {
    stop("Family Gamma not implemented yet.")
  }
  ll_gamma <- function(mu, dis, y, weights = 1, eta = NULL) {
    y <- as.matrix(y)
    dis <- matrix(rep(dis, each = length(y)), ncol = NCOL(mu))
    weights * dgamma(y, dis, dis / matrix(mu), log = TRUE)
  }
  dev_gamma <- function(mu, dis, y, weights = 1) {
    stop("Loss function not implemented for Gamma-family yet.")
    ## dis <- matrix(rep(dis, each=length(y)), ncol=NCOL(mu))
    ## weights*dgamma(y, dis, dis/matrix(mu), log= TRUE)
  }
  ppd_gamma <- function(mu, dis, weights = 1) {
    weights <- parse_wobs_ppd(weights, n_obs = length(mu))
    rgamma(length(mu), dis, dis / mu)
  }

  family$ce <- ce_gamma
  family$dis_fun <- dis_gamma
  family$predvar <- predvar_gamma
  family$ll_fun <- ll_gamma
  family$deviance <- dev_gamma
  family$ppd <- ppd_gamma

  return(family)
}

extend_family_student_t <- function(family) {
  ce_student_t <- function(pref, data, psub) {
    stop("Cross-entropy for the Student_t() family not implemented yet.")
    ### TODO (Student_t()): This commented code stems from a time when this was
    ### still the actual KL divergence and not the (possibly reduced)
    ### cross-entropy ("possibly reduced" means: possibly reduced to only those
    ### terms which would not cancel out when calculating the KL divergence):
    # log(psub$dis)
    ##- 0.5*log(pref$var) # FIX THIS, NOT CORRECT
    ###
  }
  dis_student_t <- function(pref, psub, wobs = 1) {
    s2 <- colSums(psub$w / sum(wobs) *
                    (pref$var + (pref$mu - psub$mu)^2)) # CHECK THIS
    sqrt(s2)
    ## stop('Projection of dispersion not yet implemented for student-t')
  }
  predvar_student_t <- function(mu, dis, wdraws = 1) {
    wdraws <- wdraws / sum(wdraws)
    mu_var <- rowvar_wdraws(mu, wdraws)
    as.vector(family$nu / (family$nu - 2) * sum(wdraws * dis^2) + mu_var)
  }
  # predvar_student_t() of several clusters at once (see add_predvar_mix()):
  predvar_mix_student_t <- function(dis2, mu_var, nobs) {
    predvar_mix_add(family$nu / (family$nu - 2) * dis2, mu_var, nobs)
  }
  ll_student_t <- function(mu, dis, y, weights = 1, eta = NULL) {
    y <- as.matrix(y)
    dis <- matrix(rep(dis, each = length(y)), ncol = NCOL(mu))
    weights * (dt((y - mu) / dis, family$nu, log = TRUE) - log(dis))
  }
  dev_student_t <- function(mu, y, weights = 1, dis = NULL) {
    if (is.null(dis)) {
      dis <- 1
    } else {
      dis <- matrix(rep(dis, each = length(y)), ncol = NCOL(mu))
    }
    if (NCOL(y) < NCOL(mu)) {
      y <- matrix(y, nrow = length(y), ncol = NCOL(mu))
    }
    (-2 * weights * (-0.5 * (family$nu + 1)
                     * log(1 + 1 / family$nu * ((y - mu) / dis)^2) - log(dis)))
  }
  ppd_student_t <- function(mu, dis, weights = 1) {
    weights <- parse_wobs_ppd(weights, n_obs = length(mu))
    rt(length(mu), family$nu) * dis + mu
  }

  family$ce <- ce_student_t
  family$dis_fun <- dis_student_t
  family$predvar <- predvar_student_t
  family <- add_predvar_mix(family, predvar_mix_student_t)
  family$ll_fun <- ll_student_t
  family$deviance <- dev_student_t
  family$ppd <- ppd_student_t

  return(family)
}

has_dispersion <- function(family) {
  # a function for checking whether the family has a dispersion parameter
  family$family %in% c("gaussian", "Student_t", "Gamma", "negbinomial")
}

# A function for checking whether a `family` object has the required extra
# functions, that is, whether it has already been extended (typically by a call
# to extend_family()):
has_family_extras <- function(family) {
  return(isTRUE(family$is_extended))
}

# Names of the original response families (rstanarm, brms and stats) whose
# `linkinv` gives the mean of the response, so that the latent projection's
# internal default for `latent_ilink` is correct for them without a message:
fams_linkinv_mean <- function() {
  return(c("poisson", "neg_binomial_2", "negbinomial", "negbinomial2",
           "geometric", "Gamma", "gamma", "inverse.gaussian", "Beta",
           "weibull", "exponential", "frechet", "skew_normal", "exgaussian",
           "student"))
}

# Names of the brms families with `trials()` other than binomial(). projpred
# supports them only in the latent projection (see extend_family()):
fams_trials_brms <- function() {
  return(c("beta_binomial", "zero_inflated_binomial",
           "zero_inflated_beta_binomial"))
}
