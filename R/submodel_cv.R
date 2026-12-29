#' Cross-validation results of a submodel
#'
#' `submodel_cv()` gives the cross-validation (CV) results of one submodel
#' from the output of [cv_varsel()] with `validate_search = TRUE`, as an object
#' of the \pkg{loo} package. The elpd includes the selection of the predictor
#' terms (the search is validated). It does not include the choice of the
#' submodel size.
#'
#' @param object An object of class `vsel` (returned by [varsel()] or
#'   [cv_varsel()]).
#' @param prj `NULL` or an object of class `projection` (returned by
#'   [project()]) for the submodel. It gives the predictor terms of the
#'   submodel and the in-sample lpd for `p_loo` (or `p_kfold`): the log of the
#'   weighted mean of the likelihood from [proj_linpred()] over the projected
#'   draws (all, or those of `draw_ids`; for the latent projection on the
#'   response scale). `prj` must have the observations and the projection
#'   approach (latent, augmented-data or traditional) of `object`. Without
#'   `prj`, `p_loo` (or `p_kfold`) is `NA`.
#' @param nterms If `prj` is `NULL`: the submodel size (the submodel has the
#'   first `nterms` terms of the predictor ranking). If `NULL`,
#'   [suggest_size()] gives it, as in [project()].
#' @param mcse `NULL` or a numeric vector with a Monte Carlo standard error
#'   (MCSE) of the elpd for each observation, for example from a PSIS-LOO CV
#'   of the submodel without validated search. Only subsampled LOO CV uses it.
#'   If `NULL`, the MCSE column is `NA`.
#' @param draw_ids `NULL` or a vector of distinct indices of the projected
#'   draws of `prj`. The in-sample lpd from `prj` then uses only these draws,
#'   with their weights (element `wdraws_prj` of `prj`) normalized to sum 1.
#'   If `NULL`, it uses all projected draws. Only possible with `prj`.
#' @param ... Currently ignored.
#'
#' @details The result depends on the CV of `object`:
#'   * LOO CV with all observations: criterion `"loo"`, an object of class
#'   `c("projpred_loo", "loo")`. Its Pareto k values are those of the PSIS-LOO
#'   weights of the reference model (element `loo_ref` of `object`).
#'   * LOO CV with `nloo` below the number of observations: criterion
#'   `"loo_subsample"`, an object of class `c("projpred_loo_ss", "psis_loo_ss",
#'   "psis_loo", "importance_sampling_loo", "loo")`. The fast PSIS-LOO CV of
#'   `cv_varsel()` along the full-data search path is the approximation of the
#'   difference estimator. As in the \pkg{loo} package, the estimates have
#'   the SE and the subsampling SE in two columns; [summary.vsel()] gives the
#'   square root of the sum of their squares.
#'   * K-fold CV: criterion `"kfold"`, an object of class `c("projpred_loo",
#'   "kfold", "loo")` with the attributes `K` and `folds` (from the attribute
#'   `folds` of argument `cvfits` of `cv_varsel()`, if it was given).
#'
#'   For the latent projection, the elpd is on the response scale. `p_loo` (or
#'   `p_kfold`) is the in-sample lpd minus the validated elpd.
#'
#'   For a submodel with group-level terms, `submodel_cv()` gives no validated
#'   elpd if the global option `projpred.mlvl_pred_new` is `TRUE`. The
#'   `vsel` object does not store the value of this option, so [cv_varsel()]
#'   must run with the same value, and `submodel_cv()` cannot check this.
#'
#'   For LOO CV, the result also has the search overfit: the elpd without
#'   validated search minus the validated elpd, with its SE (attribute
#'   `search_overfit`). The elpd without validated search comes from the
#'   LOO CV along the full-data predictor ranking in the folds of the validated
#'   search (source `"folds"`, argument `fulldata_path` of [cv_varsel()]) or
#'   from the fast PSIS-LOO CV along the full-data search path (source
#'   `"psis"`), whichever is first usable (attribute `search_overfit_source`).
#'   With `"folds"`, both elpd values come from the same folds, and the search
#'   overfit is zero where all folds select the same terms. With `"psis"`, the
#'   search overfit also has the difference between two projections; its value
#'   for `nterms = 0` shows this difference. If neither source is usable, the
#'   result has no search overfit.
#'
#' @return A `list` with the elements:
#'   * `criterion`: `"loo"`, `"loo_subsample"` or `"kfold"`, or `NA` if
#'   `object` has no usable validated elpd for the submodel.
#'   * `cv`: the object of the \pkg{loo} package (see section Details), or
#'   `NULL`.
#'   * `reason`: `NULL`, or a character string that says why `object` has no
#'   usable validated elpd for the submodel (for example the output of
#'   [varsel()], or a submodel whose terms are not the first terms of the
#'   predictor ranking).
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
#' # K-fold CV with validated search (with L1 search and small values for `K`
#' # and `nclusters_pred`, but only for the sake of speed in this example;
#' # this is not recommended in general):
#' cvvs <- cv_varsel(fit, cv_method = "kfold", K = 2, method = "L1",
#'                   nclusters_pred = 20, seed = 5555)
#' res <- submodel_cv(cvvs, nterms = 2)
#' print(res$cv)
#'
#' @export
submodel_cv <- function(object, prj = NULL, nterms = NULL, mcse = NULL,
                        draw_ids = NULL, ...) {
  warn_unused_dots("submodel_cv()", names(formals(submodel_cv)), ...)
  if (!inherits(object, "vsel")) {
    rlang::stop_input_type(object, "an object of class `vsel`")
  }
  rlang::check_number_whole(nterms, min = 0, allow_null = TRUE)
  if (!is.null(prj)) {
    if (!inherits(prj, "projection")) {
      rlang::stop_input_type(prj, "an object of class `projection`",
                             allow_null = TRUE)
    }
    if (!isTRUE(prj[["refmodel"]][["nobs"]] == object[["nobs_train"]])) {
      rlang::abort(paste(
        "`prj` and `object` must have the same observations (the same",
        "reference model)."
      ))
    }
    # The lpd and the elpd of `p_loo` must come from one projection approach:
    fam_prj <- prj[["refmodel"]][["family"]]
    fam_obj <- object[["refmodel"]][["family"]]
    if (!identical(isTRUE(fam_prj$for_latent), isTRUE(fam_obj$for_latent)) ||
        !identical(isTRUE(fam_prj$for_augdat), isTRUE(fam_obj$for_augdat))) {
      rlang::abort(paste(
        "`prj` and `object` must use the same projection approach (latent,",
        "augmented-data or traditional)."
      ))
    }
    prd_trms <- predictor_terms(prj)
    if (!is.null(nterms) && !identical(as.integer(nterms), length(prd_trms))) {
      rlang::abort("`nterms` must be `NULL` or the size of `prj`.")
    }
  } else {
    nterms <- vsel_nterms(object, nterms, single = TRUE)
    prd_trms <- object[["predictor_ranking"]][seq_len(nterms)]
  }
  nterms <- length(prd_trms)
  n <- object[["nobs_train"]]
  if (!is.null(mcse) && (!is.numeric(mcse) || length(mcse) != n)) {
    rlang::abort(
      "`mcse` must be a numeric vector with one value per observation."
    )
  }
  if (!is.null(draw_ids)) {
    if (is.null(prj)) {
      rlang::abort("`draw_ids` requires `prj`.")
    }
    ndraws_all <- length(prj[["wdraws_prj"]])
    if (!is.numeric(draw_ids) || length(draw_ids) == 0 || anyNA(draw_ids) ||
        any(draw_ids != round(draw_ids)) || any(draw_ids < 1) ||
        any(draw_ids > ndraws_all) || anyDuplicated(draw_ids) > 0) {
      rlang::abort(paste0(
        "`draw_ids` must be distinct indices of the projected draws of ",
        "`prj` (from 1 to ", ndraws_all, ")."
      ))
    }
  }
  no_cv <- function(reason) {
    return(list(criterion = NA_character_, cv = NULL, reason = reason))
  }
  info <- submodel_cv_info(object, prd_trms)
  if (is.character(info)) {
    return(no_cv(info))
  }
  idx <- info$idx
  # For the latent projection, the elpd on the response scale:
  latent <- isTRUE(object$refmodel$family$for_latent)
  sub_lppd <- function(summ) {
    if (latent) summ$oscale$lppd else summ$lppd
  }
  elpd_all <- sub_lppd(object$summaries$sub[[nterms + 1]])
  if (latent && !is.null(elpd_all) && all(is.na(elpd_all))) {
    return(no_cv(paste0(
      "projpred has no response-scale log likelihood of the latent ",
      "projection for family '",
      object$refmodel$family$family_oscale %||% object$refmodel$family$family,
      "'"
    )))
  }
  if (length(elpd_all) != n || anyNA(elpd_all[idx])) {
    return(no_cv(paste0(
      "the projpred results do not have the validated elpd values of the ",
      length(idx), " observations"
    )))
  }
  elpd <- elpd_all[idx]
  ndraws_prj <- NA_integer_
  if (is.null(prj)) {
    lpd <- rep(NA_real_, n)
  } else {
    # (as proj_linpred() with `integrated = TRUE`, but only for the draws
    # `draw_ids`)
    draw_ids <- draw_ids %||% seq_along(prj[["wdraws_prj"]])
    ll <- proj_linpred(prj, transform = TRUE, integrated = FALSE,
                       allow_nonconst_wdraws_prj = TRUE)$lpd
    if (length(dim(ll)) != 2 ||
        any(dim(ll) != c(length(prj[["wdraws_prj"]]), n))) {
      stop("Internal error: the lpd of `prj` does not have one value per ",
           "projected draw and observation. Please notify the package ",
           "maintainer.")
    }
    w <- prj[["wdraws_prj"]][draw_ids]
    lpd <- unname(apply(ll[draw_ids, , drop = FALSE], 2,
                        log_weighted_mean_exp, w / sum(w)))
    ndraws_prj <- length(draw_ids)
  }
  lpd <- lpd[idx]
  cv <- switch(
    info$criterion,
    kfold = submodel_cv_kfold(object, nterms, elpd = elpd, lpd = lpd,
                              ndraws_prj = ndraws_prj),
    loo_subsample = submodel_cv_ss(
      object, nterms, idx = idx, elpd = elpd, lpd = lpd,
      ndraws_prj = ndraws_prj,
      approx = sub_lppd(object$summaries_fast$sub[[nterms + 1]]),
      mcse = if (is.null(mcse)) rep(NA_real_, length(idx)) else mcse[idx],
      sub_lppd = sub_lppd
    ),
    loo = submodel_cv_loo(object, nterms, idx = idx, elpd = elpd, lpd = lpd,
                          ndraws_prj = ndraws_prj, sub_lppd = sub_lppd)
  )
  if (is.character(cv)) {
    return(no_cv(cv))
  }
  return(list(criterion = info$criterion, cv = cv, reason = NULL))
}

# The criterion and the observations of the validated elpd of the submodel
# with the predictor terms `prd_trms` (a list with elements `criterion`
# (`"loo"`, `"loo_subsample"` or `"kfold"`) and `idx`), or the reason (a
# character string) if the `vsel` object `object` has no validated results for
# the submodel.
submodel_cv_info <- function(object, prd_trms) {
  nterms <- length(prd_trms)
  if (is.null(object[["cv_method"]])) {
    return("varsel() results")
  }
  if (!isTRUE(object[["validate_search"]])) {
    return("no validated search results")
  }
  if (!setequal(prd_trms, object[["predictor_ranking"]][seq_len(nterms)])) {
    return(
      "the predictor terms are not the first terms of the predictor ranking"
    )
  }
  # With this option, the predictions of the validated elpd treat the group
  # levels as new; `object` does not store the option of the cv_varsel() run:
  if (any(grepl("|", prd_trms, fixed = TRUE)) &&
      isTRUE(getOption("projpred.mlvl_pred_new", FALSE))) {
    return("option projpred.mlvl_pred_new = TRUE with group-level terms")
  }
  if (nterms + 1 > length(object$summaries$sub)) {
    return("no cross-validation results for this submodel size")
  }
  if (nterms %in% full_ref_size(object)) {
    # For this size, the results are those of the reference model, not those
    # of a projection:
    return(paste(
      "the cross-validation results of the submodel with all terms are",
      "those of the reference model"
    ))
  }
  n <- object[["nobs_train"]]
  if (identical(object[["cv_method"]], "kfold")) {
    return(list(criterion = "kfold", idx = seq_len(n)))
  }
  if (!is.null(object[["nloo"]]) && object[["nloo"]] < n) {
    return(list(criterion = "loo_subsample", idx = sort(object[["loo_inds"]])))
  }
  return(list(criterion = "loo", idx = seq_len(n)))
}

# The estimates (sum and SE) of the columns of the pointwise matrix
# `pointwise`, without the MCSE column.
submodel_cv_estimates <- function(pointwise) {
  cols <- grep("^mcse_", colnames(pointwise), invert = TRUE, value = TRUE)
  return(t(apply(pointwise[, cols, drop = FALSE], 2, function(v) {
    c(Estimate = sum(v), SE = sqrt(length(v) * stats::var(v)))
  })))
}

# Sets the attributes of the CV object `x` of submodel_cv(). `ndraws` is the
# number of draws of the importance weights (the first element of attribute
# `dims`) and `ndraws_prj` the number of projected draws of the in-sample lpd.
submodel_cv_attrs <- function(x, ndraws, ndraws_prj, object, nterms) {
  attr(x, "dims") <- c(ndraws, nrow(x$pointwise))
  attr(x, "ndraws_prj") <- ndraws_prj
  attr(x, "cv_method") <- object[["cv_method"]]
  attr(x, "nterms") <- nterms
  return(x)
}

# The K-fold CV object of submodel_cv(). The folds come from argument `cvfits`
# of cv_varsel() if it was given.
submodel_cv_kfold <- function(object, nterms, elpd, lpd, ndraws_prj) {
  pointwise <- cbind(
    elpd_kfold = elpd, mcse_elpd_kfold = NA_real_, p_kfold = lpd - elpd,
    kfoldic = -2 * elpd
  )
  out <- list(estimates = submodel_cv_estimates(pointwise),
              pointwise = pointwise)
  class(out) <- c("projpred_loo", "kfold", "loo")
  attr(out, "K") <- object[["K"]]
  attr(out, "folds") <- attr(object[["cvfits"]], "folds")
  return(submodel_cv_attrs(out, ndraws_prj, ndraws_prj, object, nterms))
}

# The LOO CV object (all observations) of submodel_cv(), with the Pareto k
# values of the PSIS-LOO weights of the reference model.
submodel_cv_loo <- function(object, nterms, idx, elpd, lpd, ndraws_prj,
                            sub_lppd) {
  n <- length(idx)
  pointwise <- cbind(
    elpd_loo = elpd, mcse_elpd_loo = NA_real_, p_loo = lpd - elpd,
    looic = -2 * elpd
  )
  out <- list(estimates = submodel_cv_estimates(pointwise),
              pointwise = pointwise)
  loo_ref <- object[["loo_ref"]]
  ndraws <- ndraws_prj
  if (!is.null(loo_ref)) {
    out$diagnostics <- list(pareto_k = loo::pareto_k_values(loo_ref)[idx])
    ndraws <- attr(loo_ref, "dims")[1]
  }
  class(out) <- c("projpred_loo", "loo")
  out <- submodel_cv_attrs(out, ndraws, ndraws_prj, object, nterms)
  nv <- overfit_elpd_nv(object, nterms, idx, sub_lppd, n)
  if (!is.null(nv)) {
    attr(out, "search_overfit") <- search_overfit(nv$elpd, elpd, idx)
    attr(out, "search_overfit_source") <- nv$source
  }
  return(out)
}

# The subsampled LOO CV object of submodel_cv() (the difference estimator of
# Magnusson et al., 2020, with the fast PSIS-LOO CV `approx` of all
# observations as the approximation), or the reason (a character string) if it
# cannot be computed.
submodel_cv_ss <- function(object, nterms, idx, elpd, lpd, ndraws_prj, approx,
                           mcse, sub_lppd) {
  n <- object[["nobs_train"]]
  if (length(approx) != n || anyNA(approx)) {
    return("no fast LOO results for all observations of the subsampled LOO")
  }
  loo_ref <- object[["loo_ref"]]
  if (is.null(loo_ref)) {
    return("no Pareto k values for the subsampled LOO")
  }
  pareto_k <- loo::pareto_k_values(loo_ref)[idx]
  pointwise <- cbind(
    elpd_loo = elpd, mcse_elpd_loo = mcse, p_loo = lpd - elpd,
    looic = -2 * elpd, influence_pareto_k = pareto_k, idx = idx,
    m_i = 1, elpd_loo_approx = approx[idx]
  )
  est_elpd <- .srs_diff_est_w(y_approx = approx, y = elpd, y_idx = idx)
  est_p <- .srs_est(y = lpd - elpd, N = n)
  # (rounding can make a variance slightly negative)
  est_row <- function(est) {
    return(c(est$y_hat, sqrt(max(est$hat_v_y, 0)), sqrt(max(est$v_y_hat, 0))))
  }
  elpd_row <- est_row(est_elpd)
  estimates <- rbind(elpd_loo = elpd_row, p_loo = est_row(est_p),
                     looic = c(-2, 2, 2) * elpd_row)
  colnames(estimates) <- c("Estimate", "SE", "subsampling SE")
  out <- list(
    estimates = estimates,
    pointwise = pointwise,
    # The effective sample sizes of the reference model weights are not
    # available:
    diagnostics = list(pareto_k = as.vector(pareto_k))
  )
  out["psis_object"] <- list(NULL)
  out$loo_subsampling <- list(
    elpd_loo_approx = approx, loo_approximation = "psis",
    loo_approximation_draws = NULL, estimator = "diff_srs",
    data_dim = as.integer(c(n, NA)), ndraws = NA_integer_
  )
  # The elements of older loo objects, as loo::loo_subsample() sets them:
  out$elpd_loo <- estimates["elpd_loo", "Estimate"]
  out$p_loo <- estimates["p_loo", "Estimate"]
  out$looic <- estimates["looic", "Estimate"]
  out$se_elpd_loo <- estimates["elpd_loo", "SE"]
  out$se_p_loo <- estimates["p_loo", "SE"]
  out$se_looic <- estimates["looic", "SE"]
  class(out) <- c("projpred_loo_ss", "psis_loo_ss", "psis_loo",
                  "importance_sampling_loo", "loo")
  out <- submodel_cv_attrs(out, attr(loo_ref, "dims")[1], ndraws_prj, object,
                           nterms)
  # (the fast PSIS-LOO CV has no `NA`, so a source is usable)
  nv <- overfit_elpd_nv(object, nterms, idx, sub_lppd, n)
  attr(out, "search_overfit") <- search_overfit(nv$elpd, elpd, idx)
  attr(out, "search_overfit_source") <- nv$source
  return(out)
}

# Simple random sampling estimate of the sum of `y` (a sample of size
# `length(y)` without replacement from `N` values), as loo:::srs_est().
.srs_est <- function(y, N) {
  m <- length(y)
  return(list(m = m, y_hat = N * mean(y),
              v_y_hat = N^2 * (1 - m / N) * stats::var(y) / m,
              hat_v_y = N * stats::var(y)))
}

# The search overfit: the elpd without validated search minus the validated
# elpd, with its SE (for a subsample, the difference estimator with its
# subsampling SE). For a subsample, the approximation of the pointwise
# difference is 0: with the source "folds", both elpd values have the same
# fast LOO approximation, and with the source "psis", the elpd without
# validated search is the approximation. `elpd_nv` is the pointwise elpd
# without validated search (at least for the observations `idx`) and `elpd`
# the validated pointwise elpd of the observations `idx`. The output is a
# named vector with elements `Estimate`, `SE` and, for a subsample,
# `subsampling SE`.
search_overfit <- function(elpd_nv, elpd, idx) {
  n <- length(elpd_nv)
  d <- elpd_nv[idx] - elpd
  if (length(idx) == n) {
    return(c(Estimate = sum(d), SE = sqrt(n) * stats::sd(d)))
  }
  est <- .srs_diff_est_w(y_approx = rep(0, n), y = d, y_idx = idx)
  # (rounding can make a variance slightly negative)
  return(c(Estimate = est$y_hat, SE = sqrt(max(est$hat_v_y, 0)),
           "subsampling SE" = sqrt(max(est$v_y_hat, 0))))
}

# The pointwise elpd without validated search for the search overfit, from the
# first usable one of these sources of the `vsel` object `object`: "folds"
# (element `summaries_fulldata_path`) and "psis" (element `summaries_fast`).
# The output is a list with elements `elpd` (all observations; for "folds"
# with a subsample, `NA` outside the validated observations `idx`) and
# `source`, or `NULL` if no source is usable.
overfit_elpd_nv <- function(object, nterms, idx, sub_lppd, n) {
  fd <- object$summaries_fulldata_path$sub[[nterms + 1]]
  if (!is.null(fd)) {
    elpd_fd <- sub_lppd(fd)
    if (length(elpd_fd) == n && !anyNA(elpd_fd[idx])) {
      return(list(elpd = elpd_fd, source = "folds"))
    }
    message("The LOO-CV results of projpred along the full-data predictor ",
            "ranking do not fit the validated elpd, so the search overfit ",
            "does not use them.")
  }
  fast <- object$summaries_fast$sub[[nterms + 1]]
  if (!is.null(fast)) {
    elpd_fast <- sub_lppd(fast)
    if (length(elpd_fast) == n && !anyNA(elpd_fast)) {
      return(list(elpd = elpd_fast, source = "psis"))
    }
  }
  return(NULL)
}

# The first lines of print() of the CV objects of submodel_cv() (the same for
# LOO CV, subsampled LOO CV and K-fold CV). `cv` names the CV method, `obs`
# gives the text about the observations, `sfx` is the suffix of `p_loo` or
# `p_kfold`, and `digits` gives the digits of the search overfit.
print_submodel_cv_header <- function(x, cv, obs, sfx, digits = 1) {
  lpd_txt <- if (all(is.na(x$pointwise[, paste0("p_", sfx)]))) {
    paste0("p_", sfx, " is NA (no in-sample lpd).\n")
  } else {
    paste0("The lpd in p_", sfx, " uses the ", attr(x, "ndraws_prj"),
           " projected draws.\n")
  }
  # (lines of at most 80 characters for digits = 1 and usual estimates)
  cat(paste0(
    "\nelpd from projpred (", cv, " with validated search, submodel size ",
    attr(x, "nterms"), ").\n",
    obs, ".\n", lpd_txt,
    "The elpd includes the selection of the predictor terms.\n"
  ))
  overfit <- attr(x, "search_overfit")
  if (!is.null(overfit)) {
    fmt <- function(v) format(round(v, digits), nsmall = digits)
    ss_se <- overfit["subsampling SE"]
    nv_txt <- switch(attr(x, "search_overfit_source"),
                     folds = "fold-wise projections",
                     psis = "one projection")
    cat(paste0(
      "Search overfit = elpd without validated search minus validated elpd.\n",
      "Search overfit (", nv_txt, "): ",
      fmt(overfit[["Estimate"]]), " (SE ", fmt(overfit[["SE"]]),
      if (!is.na(ss_se)) paste0(", subsampling SE ", fmt(ss_se)),
      ").\n"
    ))
  }
  return(invisible(x))
}

#' @noRd
#' @export
print.projpred_loo <- function(x, digits = 1, ...) {
  is_kfold <- inherits(x, "kfold")
  cv <- if (is_kfold) paste0(attr(x, "K"), "-fold CV") else "LOO-CV"
  sfx <- if (is_kfold) "kfold" else "loo"
  print_submodel_cv_header(
    x, cv = cv, obs = paste(nrow(x$pointwise), "observations"), sfx = sfx,
    digits = digits
  )
  cat("\n")
  print(round(x$estimates, digits))
  pareto_k <- x$diagnostics$pareto_k
  if (length(pareto_k)) {
    S <- attr(x, "dims")[1]
    k_threshold <- .ps_khat_threshold(S)
    n_high <- sum(pareto_k > k_threshold, na.rm = TRUE)
    if (n_high > 0) {
      cat(paste0(
        "\n", n_high, " Pareto k values of the reference ",
        "PSIS-LOO weights (", S, " draws) are > ", round(k_threshold, 2),
        ".\n"
      ))
    }
  }
  return(invisible(x))
}

# The header of print_submodel_cv_header(), then the output of print() of the
# loo package for a subsampled LOO CV object.
#' @noRd
#' @export
print.projpred_loo_ss <- function(x, digits = 1, ...) {
  obs <- paste(nrow(x$pointwise), "of",
               length(x$loo_subsampling$elpd_loo_approx),
               "observations in the subsample")
  print_submodel_cv_header(x, cv = "LOO-CV", obs = obs, sfx = "loo",
                           digits = digits)
  cat(paste0(
    "The Pareto k values are from the reference PSIS-LOO weights (",
    attr(x, "dims")[1], " draws).\n"
  ))
  return(NextMethod())
}
