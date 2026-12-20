# Reference models with more than one predicted distributional parameter
# (dpar), for the latent projection. Each dpar has its own latent predictor,
# and the submodel has the same predictor terms for each dpar. The first dpar
# is `mu`; the elements `eta`, `mu`, `mu_offs` and `dis` of the reference model
# belong to it. For more than one dpar, the reference model has the elements
# `dpars` (the names) and `dpar_preds` (for each dpar a list with `eta`, `mu`,
# `mu_offs` and `dis`), the output of get_refdist() has the element `dpars`
# (the clustered or thinned draws of the dpars other than `mu`), and a submodel
# (see init_submodl()) has the element `dpar_submodls` (the submodels of the
# dpars other than `mu`).

# Checks argument `dpars` of init_refmodel() and returns the names of the
# predicted dpars (`"mu"` for `NULL`).
check_dpars <- function(dpars, family, call = rlang::caller_env()) {
  if (is.null(dpars)) {
    return("mu")
  }
  if (!is.character(dpars) || length(dpars) == 0 || anyNA(dpars) ||
      any(dpars == "") || anyDuplicated(dpars) > 0) {
    rlang::abort(paste0(
      "Argument `dpars` must be a character vector of unique names (or ",
      "`NULL`)."
    ), call = call)
  }
  if (dpars[1] != "mu") {
    rlang::abort("The first element of argument `dpars` must be \"mu\".",
                 call = call)
  }
  if (length(dpars) > 1 && !isTRUE(family$for_latent)) {
    rlang::abort(paste0(
      "More than one predicted distributional parameter (argument `dpars`) ",
      "is supported only for the latent projection."
    ), call = call)
  }
  return(dpars)
}

# The number of predicted dpars of reference model `refmodel`:
n_dpars <- function(refmodel) {
  return(length(refmodel$dpars %||% "mu"))
}

# Checks the output `linpred` of a user-supplied `ref_predfun` for the dpars
# `dpars` (more than one): a list with one N x S matrix per dpar, all of the
# same dimensions. Returns the matrices of `dpars`, in this order, without
# dimnames.
check_linpred_dpars <- function(linpred, dpars) {
  if (!is.list(linpred) || is.null(names(linpred)) ||
      !all(dpars %in% names(linpred))) {
    stop("With more than one element in argument `dpars`, the function ",
         "`ref_predfun` must return a named list with one matrix for each ",
         "element of `dpars`.")
  }
  linpred <- lapply(linpred[dpars], function(lp) {
    if (!is.matrix(lp)) {
      stop("With more than one element in argument `dpars`, each element of ",
           "the output of `ref_predfun` must be a matrix.")
    }
    return(unname(lp))
  })
  dims <- vapply(linpred, dim, integer(2))
  if (any(dims != dims[, 1])) {
    stop("The matrices that `ref_predfun` returns for the elements of ",
         "argument `dpars` must have the same dimensions.")
  }
  return(linpred)
}

# The latent predictors of all dpars of `refmodel`, stacked by rows, for the
# clustering of the draws (`refmodel$eta` for one dpar):
eta_cluster <- function(refmodel) {
  if (n_dpars(refmodel) == 1L) {
    return(refmodel$eta)
  }
  return(do.call(rbind, lapply(refmodel$dpar_preds, "[[", "eta")))
}

# A copy of reference model `refmodel` for the dpar `dpar` alone: its elements
# `eta`, `mu`, `mu_offs` and `dis` are those of `dpar`, and `ref_predfun` gives
# the latent predictor of `dpar`. Only `mu` has offsets, so for another dpar,
# the offsets (also those of extract_model_data()) are 0.
refmodel_dpar <- function(refmodel, dpar) {
  refm <- refmodel
  refm$dpars <- NULL
  refm$dpar_preds <- NULL
  if (dpar == "mu") {
    return(refm)
  }
  dp <- refmodel$dpar_preds[[dpar]]
  refm[c("eta", "mu", "mu_offs", "dis")] <- dp[c("eta", "mu", "mu_offs", "dis")]
  refm$y <- rowMeans(dp$eta)
  refm$offset <- rep(0, length(refmodel$offset))
  ref_predfun_all <- refmodel$ref_predfun
  refm$ref_predfun <- function(fit, newdata = NULL, excl_offs = TRUE,
                               mlvl_allrandom = getOption(
                                 "projpred.mlvl_pred_new", FALSE
                               )) {
    ref_predfun_all(fit, newdata = newdata, excl_offs = excl_offs,
                    mlvl_allrandom = mlvl_allrandom, dpar = dpar)
  }
  extract_model_data_all <- refmodel$extract_model_data
  refm$extract_model_data <- function(...) {
    out <- extract_model_data_all(...)
    if (!is.null(out$offset)) {
      out$offset <- out$offset * 0
    }
    return(out)
  }
  return(refm)
}

# Adds element `dpars` to `p_ref` (output of get_refdist() or get_p_clust()
# for the `mu` dpar of `refmodel`): for each dpar other than `mu`, the elements
# of the get_p_clust() output with the same clusters (or thinned draws) and
# draw weights `wdraws`.
p_ref_add_dpars <- function(p_ref, refmodel, wdraws = p_ref$wdraws_orig) {
  if (n_dpars(refmodel) == 1L) {
    return(p_ref)
  }
  p_ref$dpars <- lapply(refmodel$dpar_preds[refmodel$dpars[-1]], function(dp) {
    p_d <- get_p_clust(
      family = refmodel$family, eta = dp$eta, mu = dp$mu,
      mu_offs = dp$mu_offs, dis = dp$dis, wobs = refmodel$wobs,
      wdraws = wdraws, cl = p_ref$cl, clust_used_forced = p_ref$clust_used
    )
    p_d <- p_d[c("mu", "mu_offs", "var", "dis", "cl_eta_var")]
    return(mo_add_cache(p_d, refmodel))
  })
  return(p_ref)
}

# The `p_ref` of the dpar `dpar` alone (see p_ref_add_dpars()):
p_ref_dpar <- function(p_ref, dpar) {
  p_d <- p_ref
  p_d$dpars <- NULL
  if (dpar != "mu") {
    p_d[c("mu", "mu_offs", "var", "dis", "cl_eta_var", "mo_cache")] <- list(
      NULL
    )
    p_d[names(p_ref$dpars[[dpar]])] <- p_ref$dpars[[dpar]]
  }
  return(p_d)
}

# The projection of proj_to_submodl() for a reference model with more than one
# predicted dpar: one latent projection for each dpar onto the same predictor
# terms. Returns the submodel of `mu` with element `dpar_submodls`.
proj_to_submodl_dpars <- function(predictor_terms, p_ref, refmodel,
                                  search_control = NULL, verbose, ...) {
  if (is.null(p_ref$dpars)) {
    stop("Internal error: the reference distribution has no draws for the ",
         "distributional parameters. Please notify the package maintainer.")
  }
  submodls <- lapply(setNames(nm = refmodel$dpars), function(dpar) {
    proj_to_submodl(predictor_terms, p_ref = p_ref_dpar(p_ref, dpar),
                    refmodel = refmodel_dpar(refmodel, dpar),
                    search_control = search_control, verbose = verbose, ...)
  })
  submodl <- submodls[["mu"]]
  submodl$dpar_submodls <- submodls[-1]
  return(submodl)
}

# The `projection` object `proj` for the dpar `dpar` alone: the submodel
# elements and the reference model of `dpar`.
proj_dpar <- function(proj, dpar) {
  if (dpar != "mu") {
    sub <- unclass(proj$dpar_submodls[[dpar]])
    proj[names(sub)] <- sub
  }
  proj$dpar_submodls <- NULL
  proj$refmodel <- refmodel_dpar(proj$refmodel, dpar)
  return(proj)
}

# Stops in `what` (a function name in backticks or with parentheses) for a
# reference model with more than one predicted dpar:
stop_multi_dpar <- function(refmodel, what, call = rlang::caller_env()) {
  if (n_dpars(refmodel) > 1L) {
    rlang::abort(paste0(
      what, " does not support reference models with more than one ",
      "predicted distributional parameter yet."
    ), call = call)
  }
  return(invisible(NULL))
}
