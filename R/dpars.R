# Reference models with more than one predicted distributional parameter
# (dpar), for the latent projection. Each dpar has its own latent predictor,
# and the submodel has the same predictor terms for each dpar. The first dpar
# is `mu`; the elements `eta`, `mu`, `mu_offs` and `dis` of the reference model
# belong to it. For more than one dpar, the reference model has the elements
# `dpars` (the names) and `dpar_preds` (for each dpar other than `mu` a list
# with its latent predictor `eta`; see dpar_preds_all() for the full list),
# the output of get_refdist() has the element `dpars`
# (the clustered or thinned draws of the dpars other than `mu`), and a submodel
# (see init_submodl()) has the element `dpar_submodls` (the submodels of the
# dpars other than `mu`).

# Checks argument `dpars` of init_refmodel() and returns the names of the
# predicted dpars (`"mu"` for `NULL`).
check_dpars <- function(dpars, family, call = rlang::caller_env()) {
  if (is.null(dpars)) {
    return("mu")
  }
  if (!is.character(dpars)) {
    rlang::stop_input_type(dpars, "a character vector", allow_null = TRUE,
                           call = call)
  }
  if (length(dpars) == 0 || anyNA(dpars) || any(dpars == "") ||
      anyDuplicated(dpars) > 0) {
    rlang::abort(paste0(
      "`dpars` must be a non-empty vector of unique names that are not `NA` ",
      "or empty."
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
  if (length(dpars) > 2 && latent_lost_mode(family) != "none") {
    # (see lost_ll_integrate_dpars())
    rlang::abort(paste0(
      "With a lost signal (argument `latent_lost` of extend_family()), at ",
      "most two distributional parameters can be predicted (argument ",
      "`dpars`)."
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
  return(do.call(rbind, lapply(dpar_preds_all(refmodel), "[[", "eta")))
}

# The latent predictors of all predicted dpars of `refmodel`: for each dpar a
# list with `eta`, `mu`, `mu_offs` and `dis`. The entry of `mu` comes from the
# elements of `refmodel`. Element `dpar_preds` holds only `eta` of the other
# dpars, so that a saved reference model does not hold the same matrix more
# than once: they have no offsets and no `dis`, and the latent projection has
# the identity link.
dpar_preds_all <- function(refmodel) {
  ndraws <- NCOL(refmodel$mu)
  return(c(list(mu = refmodel[c("eta", "mu", "mu_offs", "dis")]),
           lapply(refmodel$dpar_preds, function(dp) {
             mu_d <- refmodel$family$linkinv(dp$eta)
             list(eta = dp$eta, mu = mu_d, mu_offs = mu_d,
                  dis = rep(NA, ndraws))
           })))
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
  dp <- dpar_preds_all(refmodel)[[dpar]]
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
      out$offset <- rep(0, length(out$offset))
    }
    return(out)
  }
  return(refm)
}

# Adds element `dpars` to `p_ref` (output of get_refdist() or get_p_clust()
# for the `mu` dpar of `refmodel`): for each dpar other than `mu`, the elements
# of the get_p_clust() output with the same clusters (or thinned draws) and
# draw weights `wdraws`. Element `ndraws_kl` is the number of reference model
# draws for the KL criterion, and element `kl_draws` holds these draws and
# their weights (see thin_cl() and latent_kl_ce()).
p_ref_add_dpars <- function(p_ref, refmodel, wdraws = p_ref$wdraws_orig,
                            ndraws_kl = NULL) {
  if (n_dpars(refmodel) == 1L) {
    return(p_ref)
  }
  p_ref$ndraws_kl <- ndraws_kl
  p_ref$kl_draws <- thin_cl(p_ref$cl, w = wdraws, ndraws = ndraws_kl)
  dpar_preds <- dpar_preds_all(refmodel)[refmodel$dpars[-1]]
  p_ref$dpars <- lapply(dpar_preds, function(dp) {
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
  return(submodl_dpars_combine(submodls, p_ref = p_ref, refmodel = refmodel))
}

# init_submodl() for a reference model with more than one predicted dpar: the
# fits of the other dpars are in attribute `projpred_dpar_outdmins` of
# `outdmin` (see submodl_dpars_combine()).
init_submodl_dpars <- function(outdmin, p_ref, refmodel, predictor_terms,
                               wobs) {
  outdmins <- c(list(mu = outdmin), attr(outdmin, "projpred_dpar_outdmins"))
  attr(outdmins[["mu"]], "projpred_dpar_outdmins") <- NULL
  if (!identical(names(outdmins), refmodel$dpars)) {
    stop("Internal error: the submodel fits do not match the distributional ",
         "parameters. Please notify the package maintainer.")
  }
  submodls <- lapply(setNames(nm = refmodel$dpars), function(dpar) {
    init_submodl(outdmins[[dpar]], p_ref = p_ref_dpar(p_ref, dpar),
                 refmodel = refmodel_dpar(refmodel, dpar),
                 predictor_terms = predictor_terms, wobs = wobs)
  })
  return(submodl_dpars_combine(submodls, p_ref = p_ref, refmodel = refmodel))
}

# The submodel of a reference model with more than one predicted dpar from the
# submodels `submodls` of the single dpars (a named list): the submodel of
# `mu` with element `dpar_submodls` (the others) and the KL criterion `ce`
# (see latent_kl_ce()). Attribute `projpred_dpar_outdmins` of its `outdmin`
# holds the fits of the other dpars, so that a search path (which keeps only
# `outdmin`) keeps them.
submodl_dpars_combine <- function(submodls, p_ref, refmodel) {
  submodl <- submodls[["mu"]]
  submodl$dpar_submodls <- submodls[-1]
  lpreds_sub <- lapply(setNames(nm = refmodel$dpars), function(dpar) {
    t(refmodel$mu_fun(submodls[[dpar]]$outdmin,
                      offset = if (dpar == "mu") refmodel$offset))
  })
  submodl$ce <- latent_kl_ce(lpreds_sub, p_ref = p_ref, refmodel = refmodel)
  attr(submodl$outdmin, "projpred_dpar_outdmins") <- lapply(
    submodls[-1], "[[", "outdmin"
  )
  return(submodl)
}

# The criterion `ce` of a submodel of a reference model with more than one
# predicted dpar: the response-scale KL divergence of `family$latent_kl_oscale`
# from the reference model to the submodel with the latent predictors
# `lpreds_sub` (a named list of S_prj x N matrices, offsets included), as the
# mean over the observations (weights `wobs`) and the weighted mean over the
# projected draws (or clusters) of `p_ref`. `NA` without
# `family$latent_kl_oscale`.
latent_kl_ce <- function(lpreds_sub, p_ref, refmodel) {
  family <- refmodel$family
  if (is.null(family$latent_kl_oscale)) {
    return(NA_real_)
  }
  lpreds_ref <- lapply(dpar_preds_all(refmodel), function(dp) t(dp$mu_offs))
  kl_draws <- p_ref$kl_draws %||%
    thin_cl(p_ref$cl, w = p_ref$wdraws_orig, ndraws = p_ref$ndraws_kl)
  kl <- call_oscale(
    family$latent_kl_oscale, lpreds_ref = lpreds_ref, lpreds_sub = lpreds_sub,
    cl_ref = kl_draws$cl, wdraws_ref = kl_draws$w,
    data_oscale = latent_oscale_data(family, refmodel$fetch_data(),
                                     call = NULL)
  )
  if (!is.matrix(kl) || !identical(dim(kl), dim(lpreds_sub[[1]]))) {
    stop("Unexpected structure for the output of `latent_kl_oscale`.")
  }
  wobs <- refmodel$wobs
  ce_draws <- drop(unclass(kl) %*% wobs) / sum(wobs)
  return(weighted.mean(ce_draws, p_ref$wdraws_prj))
}

# The cluster indices `cl` (one per reference model draw, `NA` for draws in no
# cluster) and the draw weights `w` for the KL criterion, with at most about
# `ndraws` draws in clusters (`ndraws = NULL` keeps all draws). Each cluster
# keeps a number of draws in proportion to its size, at least one. With equal
# weights in the cluster, these are systematically thinned draws. Otherwise,
# systematic resampling (without random numbers) on the cumulative weights
# selects them. Each kept draw gets the weight of the cluster divided by the
# number of selections, times the number of times it is selected (once for a
# thinned draw), so the kept weights of a cluster sum to its weight. A cluster
# with total weight 0 (for example with PSIS-LOO weights that underflow to 0)
# gets equal weights, as in get_p_clust(). The other draws get `NA` and weight
# 0. latent_kl_ce() uses it, so that the cost of the KL criterion grows with
# `ndraws` (`ndraws_pred` of varsel() and cv_varsel(), `ndraws` of project())
# and not with the number of reference model draws.
thin_cl <- function(cl, w, ndraws = NULL) {
  used <- which(!is.na(cl))
  if (length(w) != length(cl) || !all(is.finite(w[used]) & w[used] >= 0)) {
    stop("Internal error: the draw weights for the KL criterion must be ",
         "finite and nonnegative, one per draw. Please notify the package ",
         "maintainer.")
  }
  thin <- !is.null(ndraws) && length(used) > ndraws
  frac <- if (thin) ndraws / length(used) else 1
  cl_out <- rep(NA_integer_, length(cl))
  w_out <- rep(0, length(cl))
  for (ind in split(used, cl[used])) {
    w_c <- w[ind]
    if (!(sum(w_c) > 0)) {
      w_c <- rep(1, length(ind))
    }
    pos <- seq_along(ind)
    w_keep <- w_c
    if (thin) {
      nkeep <- max(1L, round(length(ind) * frac))
      # (Exact equality: constant draw weights, as in varsel() and K-fold CV,
      # give thinned draws. Weights that differ only by rounding go to the
      # resampling, which is also correct.)
      if (all(w_c == w_c[1])) {
        pos <- unique(round(seq(1, length(ind), length.out = nkeep)))
        w_keep <- rep(sum(w_c) / length(pos), length(pos))
      } else {
        u <- (seq_len(nkeep) - 0.5) / nkeep
        sel <- findInterval(u, cumsum(w_c) / sum(w_c), left.open = TRUE) + 1L
        n_sel <- tabulate(pmin(sel, length(ind)), nbins = length(ind))
        pos <- which(n_sel > 0)
        w_keep <- n_sel[pos] * sum(w_c) / nkeep
      }
    }
    cl_out[ind[pos]] <- cl[ind[pos]]
    w_out[ind[pos]] <- w_keep
  }
  return(list(cl = cl_out, w = w_out))
}

# The KL criterion (see latent_kl_ce()) of the cluster centers (or thinned
# draws) of `p_ref` as the submodel: the `ce` of the submodel with all terms of
# the reference model (see ce_ref_self()).
latent_kl_ce_self <- function(p_ref, refmodel) {
  lpreds_sub <- c(
    list(mu = t(unclass(p_ref$mu_offs))),
    lapply(p_ref$dpars, function(p_d) t(unclass(p_d$mu_offs)))
  )
  return(latent_kl_ce(lpreds_sub[refmodel$dpars], p_ref = p_ref,
                      refmodel = refmodel))
}

# For more than one predicted dpar: the named list of the latent predictions
# of all dpars of the submodel `submodl`, with `mu` (the predictions of the
# `mu` dpar, offsets included) and those of the other dpars from
# `refmodel$mu_fun()` for `obs` and `newdata` (without offsets). `NULL` for
# one predicted dpar.
submodl_mu_dpars <- function(submodl, refmodel, mu, obs = NULL,
                             newdata = NULL) {
  if (n_dpars(refmodel) == 1L) {
    return(NULL)
  }
  return(c(list(mu = mu), lapply(submodl$dpar_submodls, function(sub_d) {
    refmodel$mu_fun(sub_d$outdmin, obs = obs, newdata = newdata)
  })))
}

# The SDs of the lost signal of the submodel `submodl`: for more than one
# predicted dpar, a named list with one vector per dpar.
submodl_lost_sd <- function(submodl, refmodel) {
  if (n_dpars(refmodel) == 1L) {
    return(submodl$lost_sd)
  }
  return(c(list(mu = submodl$lost_sd),
           lapply(submodl$dpar_submodls, "[[", "lost_sd")))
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

# as.matrix.projection() for more than one predicted dpar: the columns of
# `mu`, then those of each other dpar, with the names of dpar_colnames().
# Smooth terms of the other dpars are not supported (the basis of the
# reference model fit, see smooth_to_ref_basis(), is that of `mu`).
#
# `nm_scheme_arg` is argument `nm_scheme` of as.matrix.projection() as given
# (for the calls of the single dpars), `nm_scheme` the resolved scheme.
as_matrix_dpars <- function(x, nm_scheme_arg, nm_scheme,
                            allow_nonconst_wdraws_prj,
                            call = rlang::caller_env()) {
  smooth_cls <- c("gam", "gamm4", "subfit_smooth", "projpred_gamm_fixed")
  projs <- lapply(setNames(nm = x$refmodel$dpars), proj_dpar, proj = x)
  for (dpar in setdiff(names(projs), "mu")) {
    if (any(vapply(projs[[dpar]]$outdmin, inherits, logical(1),
                   what = smooth_cls))) {
      rlang::abort(paste0(
        "as.matrix() and as_draws_matrix() do not support smooth terms for ",
        "the distributional parameters other than `mu`."
      ), call = call)
    }
  }
  mats <- lapply(names(projs), function(dpar) {
    m <- as.matrix(projs[[dpar]], nm_scheme = nm_scheme_arg,
                   allow_nonconst_wdraws_prj = allow_nonconst_wdraws_prj)
    if (dpar != "mu") {
      colnames(m) <- dpar_colnames(colnames(m), dpar = dpar,
                                   nm_scheme = nm_scheme)
    }
    return(m)
  })
  out <- do.call(cbind, mats)
  attr(out, "wdraws_prj") <- attr(mats[[1]], "wdraws_prj")
  return(out)
}

# The column names `nms` of as.matrix.projection() for the dpar `dpar`: with
# `nm_scheme = "rstanarm"`, the prefix `<dpar>_`; with `nm_scheme = "brms"`,
# the names of brms for a dpar (`b_<dpar>_<coef>`, `sd_<group>__<dpar>_<coef>`,
# `cor_<group>__<dpar>_<coef1>__<dpar>_<coef2>`, `r_<group>__<dpar>[...]`,
# and `<dpar>_` after the prefix of the other population-level columns). The
# rules for `bs_`, `sds_`, `s_`, `bsp_` and `simo_` are for later support of
# smooth and mo() columns; as.matrix() gives none of them for these dpars now.
# The first `__` ends the group name, because brms does not allow `__` in
# variable names.
dpar_colnames <- function(nms, dpar, nm_scheme) {
  if (nm_scheme == "rstanarm") {
    return(paste0(dpar, "_", nms))
  }
  rules <- list(
    c("^(b|bs|sds|bsp|simo|s)_", paste0("\\1_", dpar, "_")),
    c("^sd_(.+?)__", paste0("sd_\\1__", dpar, "_")),
    c("^cor_(.+?)__(.+?)__", paste0("cor_\\1__", dpar, "_\\2__", dpar, "_")),
    c("^r_([^[]+)\\[", paste0("r_\\1__", dpar, "["))
  )
  out <- nms
  done <- rep(FALSE, length(nms))
  for (rl in rules) {
    hit <- !done & grepl(rl[1], nms, perl = TRUE)
    out[hit] <- sub(rl[1], rl[2], nms[hit], perl = TRUE)
    done <- done | hit
  }
  if (!all(done)) {
    stop("Internal error: unknown column names for the distributional ",
         "parameter `", dpar, "`: ", paste(nms[!done], collapse = ", "),
         ". Please notify the package maintainer.")
  }
  return(out)
}

# Checks the arguments of varsel() and cv_varsel() (`loo = TRUE` for LOO CV)
# for a reference model with more than one predicted dpar: the search needs
# `family$latent_kl_oscale` (see latent_kl_ce()), and the L1 search and a test
# dataset `d_test` are not supported. The LOO results for the reference model
# with new group-level effects (global option `projpred.mlvl_pred_new`) use the
# `mu` dpar only, so this case is not supported either.
check_multi_dpar_search <- function(refmodel, method, d_test = NULL,
                                    loo = FALSE, call = rlang::caller_env()) {
  if (n_dpars(refmodel) == 1L) {
    return(invisible(NULL))
  }
  if (is.null(refmodel$family$latent_kl_oscale)) {
    rlang::abort(paste0(
      "For a reference model with more than one predicted distributional ",
      "parameter, the search needs argument `latent_kl_oscale` of ",
      "extend_family()."
    ), call = call)
  }
  if (isTRUE(tolower(method) == "l1")) {
    rlang::abort(paste0(
      "The L1 search does not support reference models with more than one ",
      "predicted distributional parameter. Use `method = \"forward\"`."
    ), call = call)
  }
  if (!is.null(d_test)) {
    rlang::abort(paste0(
      "Argument `d_test` does not support reference models with more than ",
      "one predicted distributional parameter yet."
    ), call = call)
  }
  if (loo && formula_contains_group_terms(refmodel$formula) &&
      getOption("projpred.mlvl_pred_new", FALSE)) {
    rlang::abort(paste0(
      "LOO CV with global option `projpred.mlvl_pred_new = TRUE` does not ",
      "support reference models with more than one predicted distributional ",
      "parameter yet."
    ), call = call)
  }
  return(invisible(NULL))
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

#' KL divergence for zero-inflated and hurdle count models
#'
#' `latent_kl_count()` returns a function for argument `latent_kl_oscale` of
#' [extend_family()]. Use it for zero-inflated and hurdle Poisson and negative
#' binomial models with a predicted zero-inflation or hurdle probability (see
#' argument `dpars` of [init_refmodel()]).
#'
#' @param dpar The name of the probability in argument `dpars` of
#'   [init_refmodel()]: `"zi"` for a zero-inflated model or `"hu"` for a hurdle
#'   model.
#' @param shape For the negative binomial models, a numeric vector with the
#'   shape parameter of each reference model draw. For the Poisson models,
#'   `NULL`.
#' @param linkinv,linkinv_dpar The inverse link functions for `mu` (the mean of
#'   the Poisson or negative binomial distribution) and for the probability.
#'   `NULL` means the log link for `mu` and the logit link for the probability.
#'   With these links, the result is also accurate for probabilities close to 0
#'   or 1.
#'
#' @return A function that computes the KL divergence from the reference model
#'   to a submodel with the same shape parameter, as described for argument
#'   `latent_kl_oscale` of [extend_family()].
#'
#' @examples
#' # For a zero-inflated Poisson model (with `dpars = c("mu", "zi")` in
#' # init_refmodel()):
#' fam <- extend_family(poisson(), latent = TRUE,
#'                      latent_kl_oscale = latent_kl_count("zi"))
#'
#' @export
latent_kl_count <- function(dpar, shape = NULL, linkinv = NULL,
                            linkinv_dpar = NULL) {
  dpar <- rlang::arg_match(dpar, values = c("zi", "hu"))
  if (!is.null(shape) && !is.numeric(shape)) {
    rlang::stop_input_type(shape, "a numeric vector", allow_null = TRUE)
  }
  check_functions_or_null(list(linkinv = linkinv, linkinv_dpar = linkinv_dpar))
  return(function(lpreds_ref, lpreds_sub, cl_ref,
                  wdraws_ref = rep(1, length(cl_ref))) {
    if (!is.null(shape) && length(shape) != length(cl_ref)) {
      rlang::abort(paste("Argument `shape` of latent_kl_count() must have one",
                         "element per reference model draw."))
    }
    used <- which(!is.na(cl_ref))
    cl <- cl_ref[used]
    wdraws <- wdraws_ref[used]
    lpreds <- list(
      ref = lapply(lpreds_ref, function(x) x[used, , drop = FALSE]),
      sub = lapply(lpreds_sub, function(x) x[cl, , drop = FALSE])
    )
    parts <- lapply(lpreds, kl_count_parts, dpar = dpar, shape = shape[used],
                    linkinv = linkinv, linkinv_dpar = linkinv_dpar)
    kl <- kl_count(parts$ref, parts$sub, hurdle = dpar == "hu")
    return(unname(rowsum(kl * wdraws, cl) / as.vector(rowsum(wdraws, cl))))
  })
}

# The quantities of a zero-inflated or hurdle count distribution for kl_count(),
# from the named list `lpreds` of the matrices of the latent predictors: the
# mean `mu` of the counts, the logs `lp` and `l1p` of the probability `dpar` and
# of its complement, the log probability `lp0` of a zero count, and the
# coefficient `coef` of the response in the log probability of a count. `shape`
# has one element per row (or is `NULL`). For the other arguments, see
# latent_kl_count().
kl_count_parts <- function(lpreds, dpar, shape, linkinv, linkinv_dpar) {
  if (is.null(linkinv)) {
    mu <- exp(lpreds$mu)
    lmu <- lpreds$mu
  } else {
    mu <- linkinv(lpreds$mu)
    lmu <- log(mu)
  }
  if (is.null(linkinv_dpar)) {
    lp <- plogis(lpreds[[dpar]], log.p = TRUE)
    l1p <- plogis(lpreds[[dpar]], lower.tail = FALSE, log.p = TRUE)
  } else {
    lp <- log(linkinv_dpar(lpreds[[dpar]]))
    l1p <- log1p(-linkinv_dpar(lpreds[[dpar]]))
  }
  if (is.null(shape)) {
    lp0 <- -mu
    coef <- lmu
  } else {
    lp0 <- -shape * log1p(mu / shape)
    # log(mu / (mu + shape)) without cancellation
    coef <- ifelse(mu < shape, lmu - log(shape) - log1p(mu / shape),
                   -log1p(shape / mu))
  }
  return(list(mu = mu, lp = lp, l1p = l1p, lp0 = lp0, coef = coef))
}

# The KL divergence between two zero-inflated or hurdle (`hurdle = TRUE`) count
# distributions with the same shape. `ref` and `sub` are the outputs of
# kl_count_parts() for the first and for the second distribution. The log ratio
# of the probabilities of a count is linear in the count, so the probability of
# zero and the mean are sufficient.
kl_count <- function(ref, sub, hurdle) {
  # p * log(p / q), which is 0 for p = 0:
  plogpq <- function(lp, lq) {
    ifelse(lp == -Inf, 0, exp(lp) * (lp - lq))
  }
  lratio0 <- ref$lp0 - sub$lp0
  coef <- ref$coef - sub$coef
  # The probability of a positive count:
  ppos <- -expm1(ref$lp0)
  if (hurdle) {
    # The mean of the positive counts is 1 in the limit of `mu` 0:
    mu_pos <- ifelse(ppos > 0, ref$mu / ppos, 1)
    zero <- plogpq(ref$lp, sub$lp) + plogpq(ref$l1p, sub$l1p)
    count <- lratio0 + coef * mu_pos - log(ppos) + log(-expm1(sub$lp0))
  } else {
    # The log probability of a zero response:
    lzero <- function(x) {
      l0 <- x$l1p + x$lp0
      pmax(x$lp, l0) + log1p(exp(-abs(x$lp - l0)))
    }
    zero <- plogpq(lzero(ref), lzero(sub))
    count <- ppos * (ref$l1p - sub$l1p + lratio0) + coef * ref$mu
  }
  return(zero + ifelse(ref$l1p == -Inf, 0, exp(ref$l1p) * count))
}
