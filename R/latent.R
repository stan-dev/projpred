#__________________________________________________________________________
# Helper functions for the latent projection
#__________________________________________________________________________

# Internal defaults for `latent_ll_oscale` and `latent_ppd_oscale` --------
# These are the functions which would have to be supplied to extend_family()'s
# arguments `latent_ll_oscale` and `latent_ppd_oscale` in certain situations of
# the latent projection. Note the "*would* have to be supplied": These functions
# are used by default (internally) in the respective situations described below.

# Situation: If `family$cats` (*after* applying extend_family(); see
# extend_family()'s argument `latent_y_unqs`) is not `NULL`.
latent_ll_oscale_cats <- function(ilpreds,
                                  dis = rep(NA, nrow(ilpreds)),
                                  y_oscale,
                                  wobs = rep(1, ncol(ilpreds)),
                                  cens,
                                  cl_ref,
                                  wdraws_ref = rep(1, length(cl_ref))) {
  return(ll_cats(ilpreds, margin_draws = 1, y = y_oscale, wobs = wobs))
}
latent_ppd_oscale_cats <- function(ilpreds_resamp,
                                   dis_resamp = rep(NA, nrow(ilpreds_resamp)),
                                   wobs = rep(1, ncol(ilpreds_resamp)),
                                   cl_ref,
                                   wdraws_ref = rep(1, length(cl_ref)),
                                   idxs_prjdraws) {
  return(ppd_cats(ilpreds_resamp, margin_draws = 1, wobs = wobs))
}

# Situation: For the binomial family if `family$cats` (*after* applying
# extend_family(); see extend_family()'s argument `latent_y_unqs`) is `NULL`.
# The output of `latent_ilink` is the success probability. The numbers of trials
# come from the single column of `data_oscale` (see latent_binom_trials()); one
# trial per observation if `data_oscale` is `NULL`.
latent_ll_oscale_binom_nocats <- function(ilpreds,
                                          dis = rep(NA, nrow(ilpreds)),
                                          y_oscale,
                                          wobs = rep(1, ncol(ilpreds)),
                                          cens,
                                          cl_ref,
                                          wdraws_ref = rep(1, length(cl_ref)),
                                          data_oscale = NULL) {
  # Ensure finite log() values:
  ilpreds[ilpreds %in% c(0)] <- .Machine$double.eps
  ilpreds[ilpreds %in% c(1)] <- 1 - .Machine$double.eps

  ilpreds <- t(ilpreds)
  if (is.null(data_oscale)) {
    # One trial (`y_oscale` can also be a proportion with the numbers of trials
    # in `wobs`):
    ll_unw <- y_oscale * log(ilpreds) + (1 - y_oscale) * log(1 - ilpreds)
  } else {
    # (`ilpreds` is N x S here.)
    ntrials <- latent_binom_trials(data_oscale, n_obs = nrow(ilpreds))
    ll_unw <- lchoose(ntrials, y_oscale) + y_oscale * log(ilpreds) +
      (ntrials - y_oscale) * log(1 - ilpreds)
  }
  return(t(wobs * ll_unw))
}
latent_ppd_oscale_binom_nocats <- function(ilpreds_resamp,
                                           dis_resamp = rep(NA, nrow(ilpreds_resamp)),
                                           wobs = rep(1, ncol(ilpreds_resamp)),
                                           cl_ref,
                                           wdraws_ref = rep(1, length(cl_ref)),
                                           idxs_prjdraws,
                                           data_oscale = NULL) {
  n_obs <- ncol(ilpreds_resamp)
  ntrials <- latent_binom_trials(data_oscale, n_obs = n_obs)
  # The latent projection has observation weights of 1, so `ntrials * wobs` is
  # `ntrials`:
  ntrials <- rep_len(ntrials * wobs, n_obs)
  ilpreds_resamp <- t(ilpreds_resamp)
  ppd <- rbinom(prod(dim(ilpreds_resamp)), size = ntrials,
                prob = ilpreds_resamp)
  ppd <- matrix(ppd, ncol = n_obs, byrow = TRUE)
  return(ppd)
}
# The expected values (numbers of successes) for the default `latent_ilink` of
# the binomial family with `latent_oscale_vars` (see latent_binom_trials_setup()).
latent_epred_binom_trials <- function(ilpreds,
                                      dis = rep(NA, nrow(ilpreds)),
                                      cl_ref,
                                      wdraws_ref = rep(1, length(cl_ref)),
                                      data_oscale = NULL) {
  ntrials <- latent_binom_trials(data_oscale, n_obs = ncol(ilpreds))
  return(ilpreds * rep(ntrials, each = nrow(ilpreds)))
}

# The numbers of trials of the default binomial response-scale functions: the
# single column of `data_oscale` (the variable of `family$latent_oscale_vars`),
# or 1 if `data_oscale` is `NULL`.
latent_binom_trials <- function(data_oscale, n_obs) {
  if (is.null(data_oscale)) {
    return(rep(1, n_obs))
  }
  if (ncol(data_oscale) != 1) {
    abort_no_call(paste0(
      "The default binomial response-scale functions take the numbers of ",
      "trials from exactly one variable of `latent_oscale_vars`."
    ))
  }
  ntrials <- data_oscale[[1]]
  if (!is.numeric(ntrials) || !all(is.finite(ntrials)) || any(ntrials < 0) ||
      !all(is_wholenumber(ntrials))) {
    abort_no_call(paste0(
      "The numbers of trials (the variable of `latent_oscale_vars`) must be ",
      "non-negative whole numbers."
    ))
  }
  return(ntrials)
}

# The formula of the numbers of trials of a 2-column binomial response with the
# column names `response_name` (successes and failures), for
# `latent_oscale_vars`.
trials_2col_formula <- function(response_name, env) {
  return(as.formula(
    paste0("~ I((", response_name[1], ") + (", response_name[2], "))"),
    env = env
  ))
}

# Does one of the response-scale functions in the list `funs` (`NULL` elements
# are ignored) have an argument `data_oscale` or `...`?
has_data_oscale_fun <- function(funs) {
  funs <- Filter(Negate(is.null), funs)
  return(any(vapply(funs, function(fun) {
    any(c("data_oscale", "...") %in% methods::formalArgs(fun))
  }, logical(1))))
}

# For the binomial family with `latent_oscale_vars` and the default
# response-scale functions: the variable of `latent_oscale_vars` gives the
# numbers of trials. Adds the default `latent_epred` (numbers of trials times
# success probability) if `latent_ilink` is the default and `latent_epred` is
# `NULL`. Other families and custom functions are returned unchanged.
latent_binom_trials_setup <- function(family, call = rlang::caller_env()) {
  if (!isTRUE(family$for_latent) ||
      !identical(family$family_oscale, "binomial") ||
      !is.null(family$cats) || is.null(family$latent_oscale_vars)) {
    return(family)
  }
  # The default `latent_ilink` is a closure with attribute "projpred_default".
  # The defaults of the other two functions are the package functions:
  add_epred <- isTRUE(attr(family$latent_ilink, "projpred_default")) &&
    is.null(family$latent_epred)
  uses_trials <- add_epred ||
    identical(family$latent_ll_oscale, latent_ll_oscale_binom_nocats) ||
    identical(family$latent_ppd_oscale, latent_ppd_oscale_binom_nocats)
  n_vars <- length(attr(stats::terms(family$latent_oscale_vars),
                        "variables")) - 1L
  if (uses_trials && n_vars != 1) {
    rlang::abort(paste0(
      "For the binomial family, the default response-scale functions of the ",
      "latent projection take the numbers of trials from ",
      "`latent_oscale_vars`, which then needs exactly one variable (for ",
      "example `~ ntrials`)."
    ), call = call)
  }
  if (add_epred) {
    family$latent_epred <- latent_epred_binom_trials
  }
  return(family)
}

# For the latent projection with a 2-column binomial response (successes and
# failures, names `response_name`): sets `latent_oscale_vars` to the sum of the
# two columns (the numbers of trials) and calls latent_binom_trials_setup().
latent_binom_trials_2col <- function(family, response_name, env,
                                     call = rlang::caller_env()) {
  trials_fml <- trials_2col_formula(response_name, env = env)
  # A family that this function extended before (for example, the family of a
  # reference model object passed to init_refmodel() again) has this formula
  # already:
  vars_usr <- family$latent_oscale_vars
  if (!is.null(vars_usr) &&
      !identical(deparse1(vars_usr), deparse1(trials_fml))) {
    rlang::abort(paste0(
      "For a 2-column binomial response, the latent projection takes the ",
      "numbers of trials from the response columns. Do not supply argument ",
      "`latent_oscale_vars`."
    ), call = call)
  }
  if (!has_data_oscale_fun(list(family$latent_ilink, family$latent_ll_oscale,
                                family$latent_ppd_oscale,
                                family$latent_epred))) {
    rlang::abort(paste0(
      "For a 2-column binomial response, the latent projection passes the ",
      "numbers of trials to the response-scale functions in argument ",
      "`data_oscale`, but none of the supplied functions has an argument ",
      "`data_oscale` or `...` (see section \"Latent projection\" of ",
      "?extend_family)."
    ), call = call)
  }
  family$latent_oscale_vars <- trials_fml
  return(latent_binom_trials_setup(family, call = call))
}

# Situation: For the Poisson family.
latent_ll_oscale_poiss <- function(ilpreds,
                                   dis = rep(NA, nrow(ilpreds)),
                                   y_oscale,
                                   wobs = rep(1, ncol(ilpreds)),
                                   cens,
                                   cl_ref,
                                   wdraws_ref = rep(1, length(cl_ref))) {
  ll_unw <- dpois(y_oscale, lambda = t(ilpreds), log = TRUE)
  return(t(wobs * ll_unw))
}
latent_ppd_oscale_poiss <- function(ilpreds_resamp,
                                    dis_resamp = rep(NA, nrow(ilpreds_resamp)),
                                    wobs = rep(1, ncol(ilpreds_resamp)),
                                    cl_ref,
                                    wdraws_ref = rep(1, length(cl_ref)),
                                    idxs_prjdraws) {
  wobs <- parse_wobs_ppd(wobs, n_obs = ncol(ilpreds_resamp))
  ppd <- rpois(prod(dim(ilpreds_resamp)), lambda = ilpreds_resamp)
  ppd <- matrix(ppd, nrow = nrow(ilpreds_resamp), ncol = ncol(ilpreds_resamp))
  return(ppd)
}

# Situation: For a family for which response-scale log likelihood values cannot
# or should not be calculated.
latent_ll_oscale_NA <- function(ilpreds,
                                dis = rep(NA, nrow(ilpreds)),
                                y_oscale,
                                wobs = rep(1, ncol(ilpreds)),
                                cens,
                                cl_ref,
                                wdraws_ref = rep(1, length(cl_ref))) {
  return(array(dim = dim(ilpreds)[1:2]))
}
latent_ppd_oscale_NA <- function(ilpreds_resamp,
                                 dis_resamp = rep(NA, nrow(ilpreds_resamp)),
                                 wobs = rep(1, ncol(ilpreds_resamp)),
                                 cl_ref,
                                 wdraws_ref = rep(1, length(cl_ref)),
                                 idxs_prjdraws) {
  return(array(dim = dim(ilpreds_resamp)[1:2]))
}

# Per-observation data of the response-scale functions --------------------

# The variables of `family$latent_oscale_vars` (see extend_family()) evaluated
# in `data` (one row per observation of the call), as a `data.frame` with one
# column per variable (for example `ntr` or `I(n1 + n2)`, named by
# deparse1()).
# `NULL` if the family has no `latent_oscale_vars`; then `data` is not
# evaluated.
latent_oscale_data <- function(family, data, call = rlang::caller_env()) {
  vars <- family$latent_oscale_vars
  if (is.null(vars)) {
    return(NULL)
  }
  var_exprs <- as.list(attr(stats::terms(vars), "variables"))[-1]
  lbls <- vapply(var_exprs, deparse1, character(1))
  out <- lapply(seq_along(var_exprs), function(j) {
    lbl <- lbls[j]
    val <- tryCatch(
      eval(var_exprs[[j]], data, environment(vars)),
      error = function(e) {
        rlang::abort(paste0(
          "Could not evaluate the variable `", lbl, "` of ",
          "`latent_oscale_vars` in the data (also `newdata` or ",
          "`d_test$data` need its variables): ", conditionMessage(e)
        ), call = call)
      }
    )
    if (length(val) == 1) {
      val <- rep(val, nrow(data))
    }
    if (length(val) != nrow(data)) {
      rlang::abort(paste0(
        "The variable `", lbl, "` of `latent_oscale_vars` has ",
        length(val), " values for ", nrow(data), " observations."
      ), call = call)
    }
    return(val)
  })
  names(out) <- lbls
  return(as.data.frame(out, optional = TRUE, stringsAsFactors = FALSE))
}

# Calls `fun` (one of the response-scale functions of the latent projection)
# with the arguments in `...`, and with argument `data_oscale` if it is not
# `NULL` and `fun` has an argument `data_oscale` or `...`.
call_oscale <- function(fun, ..., data_oscale = NULL) {
  if (!is.null(data_oscale) &&
      any(c("data_oscale", "...") %in% methods::formalArgs(fun))) {
    return(fun(..., data_oscale = data_oscale))
  }
  return(fun(...))
}

# Expected values ---------------------------------------------------------

# Response-scale expected values of the latent projection: the output of
# `family$latent_epred` if it exists, otherwise `ilpreds` (the output of
# `family$latent_ilink`). An array `ilpreds` (`family$cats` not `NULL`) is
# returned unchanged. `data_oscale` as in call_oscale().
latent_epred_apply <- function(family, ilpreds, dis, cl_ref,
                               wdraws_ref = rep(1, length(cl_ref)),
                               data_oscale = NULL) {
  if (is.null(family$latent_epred) || length(dim(ilpreds)) != 2) {
    return(ilpreds)
  }
  out <- call_oscale(family$latent_epred, ilpreds, dis = dis, cl_ref = cl_ref,
                     wdraws_ref = wdraws_ref, data_oscale = data_oscale)
  if (!is.matrix(out) || !identical(dim(out), dim(ilpreds))) {
    stop("Unexpected structure for the output of `latent_epred`.")
  }
  if (is.null(rownames(out))) {
    rownames(out) <- rownames(ilpreds)
  }
  if (is.null(colnames(out))) {
    colnames(out) <- colnames(ilpreds)
  }
  return(out)
}

# Lost signal -------------------------------------------------------------
# A submodel of the latent projection does not predict all of the latent
# signal of the reference model. The response-scale functions treat this lost
# signal as noise e ~ N(0, lost_sd^2) on the latent scale and integrate over it
# with Gauss-Hermite quadrature (see `latent_lost` in extend_family()).

# The setting `family$latent_lost` ("draws", "mean" or "none"). Families that
# are not for the latent projection, and reference models from projpred
# versions without this setting, give "none".
latent_lost_mode <- function(family) {
  if (!isTRUE(family$for_latent)) {
    return("none")
  }
  return(family$latent_lost %||% "none")
}

# The SD of the lost signal for each projected draw (or cluster), from the
# reference distribution `p_ref` (with `p_ref$mu` taking offsets into account,
# as in init_submodl()) and the latent submodel predictions `mu` (N x S_prj,
# offsets included):
# * "draws": the square root of the weighted mean over the observations of
# `p_ref$cl_eta_var` (the variance of the latent reference predictions within
# the cluster) plus the squared difference of the latent reference and
# submodel predictions. This is the projected latent dispersion
# (`family$dis_fun()`) without the dispersion of the reference model.
# * "mean": the same for the weighted means over the projected draws, without
# the variance within the clusters; one value for all draws.
# * "none": zeros.
latent_lost_sd <- function(family, p_ref, mu, wobs) {
  nprj <- NCOL(mu)
  mode <- latent_lost_mode(family)
  if (mode == "none") {
    return(rep(0, nprj))
  }
  mu <- unclass(mu)
  mu_ref <- unclass(p_ref$mu)
  w <- wobs / sum(wobs)
  if (mode == "mean") {
    wprj <- p_ref$wdraws_prj / sum(p_ref$wdraws_prj)
    r <- drop(mu_ref %*% wprj) - drop(mu %*% wprj)
    return(rep(sqrt(sum(w * r^2)), nprj))
  }
  lost2 <- colSums(w * (mu_ref - mu)^2)
  cl_eta_var <- p_ref$cl_eta_var
  if (is.null(cl_eta_var)) {
    stop("The variances of the latent predictions within the clusters are ",
         "missing. Please notify the package maintainer.")
  }
  if (is.matrix(cl_eta_var)) {
    lost2 <- lost2 + colSums(w * unclass(cl_eta_var))
  }
  return(unname(sqrt(lost2)))
}

# Nodes `x` and weights `w` of the Gauss-Hermite quadrature for N(0, 1) with
# `n` nodes (Golub-Welsch: the eigenvalues of the Jacobi matrix are the nodes;
# the squared first components of the eigenvectors are the weights).
gh_normal <- function(n) {
  if (n == 1L) {
    return(list(x = 0, w = 1))
  }
  i <- seq_len(n - 1L)
  jac <- matrix(0, n, n)
  jac[cbind(i, i + 1L)] <- sqrt(i)
  jac[cbind(i + 1L, i)] <- sqrt(i)
  e <- eigen(jac, symmetric = TRUE)
  return(list(x = e$values, w = e$vectors[1, ]^2))
}

# The quadrature of the lost signal (option `projpred.latent_lost_nodes`), per
# dimension of the integral (`n_dim` lost signals). Without the option: 10
# nodes for one lost signal, 7 nodes per dimension (a 7 x 7 product) for two.
latent_lost_nodes <- function(n_dim = 1L) {
  stopifnot(n_dim %in% 1:2)
  n <- getOption("projpred.latent_lost_nodes", if (n_dim == 1L) 10L else 7L)
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 1 || n != round(n)) {
    stop("Option `projpred.latent_lost_nodes` must be a single positive ",
         "integer.")
  }
  return(gh_normal(as.integer(n)))
}

# Is there a lost signal to integrate over?
has_lost_signal <- function(lost_sd) {
  return(!is.null(lost_sd) && !isTRUE(all(lost_sd == 0)))
}

# log(exp(a) + exp(b)) elementwise, with -Inf for two -Inf values.
log_add_exp <- function(a, b) {
  mx <- pmax(a, b)
  out <- mx + log1p(exp(-abs(a - b)))
  out[is.infinite(mx) & mx < 0] <- -Inf
  return(out)
}

# Response-scale log likelihood values for the latent predictions `lpreds`
# (S x N) with `ilpreds` = `family$latent_ilink(lpreds, ...)` and the SDs
# `lost_sd` (length S) of the lost signal. Without a lost signal, this is the
# output of `family$latent_ll_oscale()`. Otherwise, it is the log of the
# integral of the likelihood at `lpreds + lost_sd * e` over e ~ N(0, 1) (see
# lost_ll_integrate()). `family$latent_ll_oscale()` gets the observation
# weights inside the integral: the lost signal is the same for all trials (or
# copies) of one observation, as in latent_ilink_resamp_lost(). `data_oscale`
# (one row per column of `lpreds`) as in call_oscale().
latent_ll_lost <- function(family, lpreds, ilpreds, lost_sd, dis, y_oscale,
                           wobs, cens, cl_ref,
                           wdraws_ref = rep(1, length(cl_ref)),
                           data_oscale = NULL) {
  if (is.list(lpreds)) {
    # More than one predicted dpar (see `R/latent_dpars.R`):
    return(latent_oscale_lost_dpars(
      family, lpreds = lpreds, ilpreds = ilpreds, lost_sd = lost_sd,
      dis = dis, y_oscale = y_oscale, wobs = wobs, cens = cens,
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, epred = FALSE,
      data_oscale = data_oscale
    )$ll)
  }
  if (!has_lost_signal(lost_sd)) {
    return(call_oscale(
      family$latent_ll_oscale,
      ilpreds, dis = dis, y_oscale = y_oscale, wobs = wobs, cens = cens,
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_oscale
    ))
  }
  return(latent_oscale_lost(
    family, lpreds = lpreds, ilpreds = ilpreds, lost_sd = lost_sd, dis = dis,
    y_oscale = y_oscale, wobs = wobs, cens = cens, cl_ref = cl_ref,
    wdraws_ref = wdraws_ref, epred = FALSE, data_oscale = data_oscale
  )$ll)
}

# The rows `rows` of `data_oscale` (see latent_oscale_data()), or `NULL`.
oscale_rows <- function(data_oscale, rows) {
  if (is.null(data_oscale)) {
    return(NULL)
  }
  return(data_oscale[rows, , drop = FALSE])
}

# The log likelihood values of latent_ll_lost() and (with `epred = TRUE`) the
# expected values of latent_epred_lost() in one pass: the expected values use
# the outputs of `family$latent_ilink` at the nodes of the first pass of
# lost_ll_integrate(). Returns a list with elements `ll` and `epred` (`NULL`
# for `epred = FALSE`). `data_oscale` as in latent_ll_lost().
latent_oscale_lost <- function(family, lpreds, ilpreds, lost_sd, dis, y_oscale,
                               wobs, cens, cl_ref,
                               wdraws_ref = rep(1, length(cl_ref)),
                               epred = TRUE, data_oscale = NULL) {
  if (is.list(lpreds)) {
    # More than one predicted dpar (see `R/latent_dpars.R`):
    return(latent_oscale_lost_dpars(
      family, lpreds = lpreds, ilpreds = ilpreds, lost_sd = lost_sd,
      dis = dis, y_oscale = y_oscale, wobs = wobs, cens = cens,
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, epred = epred,
      data_oscale = data_oscale
    ))
  }
  if (!has_lost_signal(lost_sd)) {
    ll <- call_oscale(
      family$latent_ll_oscale,
      ilpreds, dis = dis, y_oscale = y_oscale, wobs = wobs, cens = cens,
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_oscale
    )
    ep <- if (epred) {
      latent_epred_apply(family, ilpreds, dis = dis, cl_ref = cl_ref,
                         wdraws_ref = wdraws_ref, data_oscale = data_oscale)
    }
    return(list(ll = ll, epred = ep))
  }
  nodes <- latent_lost_nodes()
  ll_at <- function(lp, cols, first = FALSE) {
    # (`cols` can repeat observations, see ll_at_stacked())
    data_cols <- oscale_rows(data_oscale, cols)
    il <- call_oscale(family$latent_ilink, lp, cl_ref = cl_ref,
                      wdraws_ref = wdraws_ref, data_oscale = data_cols)
    out <- call_oscale(
      family$latent_ll_oscale,
      il, dis = dis, y_oscale = y_oscale[cols], wobs = wobs[cols],
      cens = if (is.null(dim(cens))) cens[cols] else cens[cols, , drop = FALSE],
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_cols
    )
    if (epred && first) {
      attr(out, "ilpreds") <- il
    }
    out
  }
  ep <- NULL
  on_first <- function(g, il) {
    if (!epred) {
      return(invisible(NULL))
    }
    # (`il` is the part of node g, for all observations)
    ep_g <- nodes$w[g] * latent_epred_apply(family, il, dis = dis,
                                            cl_ref = cl_ref,
                                            wdraws_ref = wdraws_ref,
                                            data_oscale = data_oscale)
    ep <<- if (is.null(ep)) ep_g else ep + ep_g
    invisible(NULL)
  }
  # (category probabilities are S x N x C arrays)
  ll <- lost_ll_integrate(ll_at, lpreds = lpreds, lost_sd = lost_sd,
                          nodes = nodes, on_first = on_first,
                          max_el = 2e6 / max(1L, length(family$cats)))
  if (!is.matrix(ll)) {
    stop("Unexpected structure for the output of `latent_ll_oscale`.")
  }
  attr(ll, "ilpreds") <- NULL
  if (!is.null(ep)) {
    dimnames(ep) <- dimnames(ilpreds)
  }
  return(list(ll = ll, epred = ep))
}

# Calls `ll_at(lp, cols, first)` for the latent prediction matrices
# `lp_fun(1)`, ..., `lp_fun(n)` (each S x length(cols), for the observations
# `cols`) with few calls: the matrices are stacked along the columns, with at
# most `max_el` elements per call. The response-scale functions work column by
# column (see extend_family()), so this gives the same values as one call per
# matrix, but the fixed cost of a call (for example the aggregation of
# reference model draws in `latent_ilink`) is paid only once per stack. The
# cap `max_el` limits the memory of a call; for category probabilities (S x N
# x C arrays), the caller divides it by C. For each matrix j, `each(j, res_j)`
# gets the S x length(cols) result, with the corresponding part of attribute
# "ilpreds" (if `ll_at()` sets it). Returns `NULL`, or the output of `ll_at()`
# if that is not a matrix.
ll_at_stacked <- function(ll_at, lp_fun, n, cols, each, first = FALSE,
                          max_el = 2e6) {
  m <- length(cols)
  nrows <- NULL
  j <- 1L
  while (j <= n) {
    lp1 <- lp_fun(j)
    nrows <- nrow(lp1)
    per <- max(1L, floor(max_el / (nrows * max(m, 1L))))
    idx <- j:min(n, j + per - 1L)
    lp <- if (length(idx) == 1L) {
      lp1
    } else {
      do.call(cbind, c(list(lp1), lapply(idx[-1], lp_fun)))
    }
    res <- ll_at(lp, rep(cols, times = length(idx)), first = first)
    if (!is.matrix(res)) {
      return(res)
    }
    il <- attr(res, "ilpreds")
    for (k in seq_along(idx)) {
      bc <- (k - 1L) * m + seq_len(m)
      res_k <- res[, bc, drop = FALSE]
      if (!is.null(il)) {
        attr(res_k, "ilpreds") <- if (length(dim(il)) == 3) {
          il[, bc, , drop = FALSE]
        } else {
          il[, bc, drop = FALSE]
        }
      }
      each(idx[k], res_k)
    }
    j <- max(idx) + 1L
  }
  return(NULL)
}

# Log of the integral of exp(ll(lpreds + lost_sd * e)) over e ~ N(0, 1), for
# each element of `lpreds` (S x N; `lost_sd` has length S). `ll_at(lp, cols,
# first)` gives the S x length(cols) log likelihood values at the latent
# predictions `lp` (S x length(cols)) of the observations `cols` (so the
# response-scale functions can get a subset of the observations, and
# observations more than once, see ll_at_stacked()); its argument `first` is
# `TRUE` in the first pass (see `on_first`).
#
# Adaptive Gauss-Hermite quadrature: plain Gauss-Hermite with the `nodes` (on
# the N(0, 1) scale of e) is not accurate if the likelihood of an observation
# is narrow on the scale of `lost_sd` (for example, Poisson observations with
# large counts). So a first pass with the nodes gives the discrete posterior
# mean of e as the start of safeguarded Newton steps (with finite differences)
# to the mode of ll(lpreds + lost_sd * e) - e^2 / 2. The final pass puts the
# nodes at the mode, with the scale from the curvature (at most 1, the prior
# SD). An element keeps the result of the first pass if the first pass gives
# a non-finite value or if its `lost_sd` is 0, and also if the first pass shows
# a wide posterior of e near 0 (variance at least 0.7 and |mean| at most 1);
# then the likelihood is not narrow, and the first pass is accurate. Each
# element stops its Newton steps at its own convergence, so the result of an
# observation does not depend on the other observations in `lpreds`. An NA (or
# NaN) or +Inf at a node of the first pass gives NA or +Inf for the element.
# `on_first(g, il)` (if not `NULL`) is called with attribute "ilpreds" of the
# output of `ll_at()` at each node g of the first pass. `max_el` goes to
# ll_at_stacked().
lost_ll_integrate <- function(ll_at, lpreds, lost_sd, nodes, maxit = 25L,
                              delta = 1e-3, on_first = NULL, max_el = 2e6) {
  S <- nrow(lpreds)
  N <- ncol(lpreds)
  sdm <- matrix(lost_sd, nrow = S, ncol = N)
  x <- nodes$x
  lw <- log(nodes$w)
  # First pass: the log of the Gauss-Hermite sum, and the sums s0, s1, s2 for
  # the discrete posterior moments of e (scaled by exp(-mx)):
  mx <- NULL
  first_node <- function(g, lt) {
    if (!is.null(on_first)) {
      on_first(g, attr(lt, "ilpreds"))
    }
    lt <- unclass(lt) + lw[g]
    attr(lt, "ilpreds") <- NULL
    if (is.null(mx)) {
      na_el <<- inf_el <<- FALSE
      mx <<- lt
      mx[is.na(mx) | mx == Inf] <<- -Inf
      # (not `0 * mx`: that is NaN where `mx` is -Inf)
      s0 <<- s1 <<- s2 <<- array(0, dim(mx))
    }
    if (anyNA(lt) || isTRUE(max(lt) == Inf)) {
      # (NA, NaN and +Inf are set at the end)
      na_el <<- na_el | is.na(lt)
      inf_el <<- inf_el | (!is.na(lt) & lt == Inf)
      lt[is.na(lt) | lt == Inf] <- -Inf
    }
    mx_new <- pmax(mx, lt)
    # (`shift` is 0 where all nodes so far are -Inf; `mx` stays -Inf there)
    shift <- mx_new
    shift[!is.finite(shift)] <- 0
    a <- exp(mx - shift)
    b <- exp(lt - shift)
    s0 <<- s0 * a + b
    s1 <<- s1 * a + b * x[g]
    s2 <<- s2 * a + b * x[g]^2
    mx <<- mx_new
    invisible(NULL)
  }
  na_el <- inf_el <- s0 <- s1 <- s2 <- NULL
  res <- ll_at_stacked(ll_at, function(g) lpreds + sdm * x[g], length(x),
                       cols = seq_len(N), each = first_node, first = TRUE,
                       max_el = max_el)
  if (!is.null(res)) {
    return(res)
  }
  out <- mx + log(s0)
  out[inf_el] <- Inf
  out[na_el] <- NA_real_
  m1 <- s1 / s0
  v1 <- s2 / s0 - m1^2
  need <- is.finite(out) & sdm > 0 & (v1 < 0.7 | abs(m1) > 1)
  need[is.na(need)] <- FALSE
  cols <- which(colSums(need) > 0)
  if (length(cols) == 0) {
    return(out)
  }
  lp <- lpreds[, cols, drop = FALSE]
  sdc <- sdm[, cols, drop = FALSE]
  e <- m1[, cols, drop = FALSE]
  e[!is.finite(e)] <- 0
  # h() at several points `es` (a list of matrices for the columns `jj` of
  # `lp`) in one stacked call:
  h_list <- function(es, jj = seq_along(cols)) {
    out_h <- vector("list", length(es))
    lp_jj <- lp[, jj, drop = FALSE]
    sdc_jj <- sdc[, jj, drop = FALSE]
    res_h <- ll_at_stacked(ll_at, function(k) lp_jj + sdc_jj * es[[k]],
                           length(es), cols = cols[jj],
                           each = function(k, r) {
                             out_h[[k]] <<- unclass(r) - es[[k]]^2 / 2
                           }, max_el = max_el)
    if (!is.null(res_h)) {
      stop("Unexpected structure for the output of `latent_ll_oscale`.")
    }
    out_h
  }
  h0 <- h_list(list(e))[[1]]
  derivs <- function(e, h0, jj) {
    hpm <- h_list(list(e + delta, e - delta), jj)
    d1 <- (hpm[[1]] - hpm[[2]]) / (2 * delta)
    d2 <- (hpm[[1]] - 2 * h0 + hpm[[2]]) / delta^2
    list(d1 = d1, d2 = d2, ok = is.finite(d1) & is.finite(d2))
  }
  # Each element stops at its own convergence, with the curvature of that
  # point. The steps evaluate only the columns with an element that has not
  # stopped, so the result of a column does not depend on the other columns.
  # The elements that keep the first pass count as stopped.
  done <- !need[, cols, drop = FALSE]
  d2 <- array(NA_real_, dim(e))
  ok <- array(FALSE, dim(e))
  for (it in seq_len(maxit)) {
    jj <- which(colSums(!done) > 0)
    if (length(jj) == 0) {
      break
    }
    e_j <- e[, jj, drop = FALSE]
    h0_j <- h0[, jj, drop = FALSE]
    done_j <- done[, jj, drop = FALSE]
    dv <- derivs(e_j, h0_j, jj)
    step <- ifelse(dv$ok & dv$d2 < 0, -dv$d1 / dv$d2, sign(dv$d1))
    step[!dv$ok] <- 0
    step <- pmax(pmin(step, 3), -3)
    conv <- !done_j &
      abs(step) < 0.01 * ifelse(dv$ok & dv$d2 < -1, 1 / sqrt(-dv$d2), 1)
    conv[is.na(conv)] <- FALSE
    d2_j <- d2[, jj, drop = FALSE]
    ok_j <- ok[, jj, drop = FALSE]
    d2_j[conv] <- dv$d2[conv]
    ok_j[conv] <- dv$ok[conv]
    d2[, jj] <- d2_j
    ok[, jj] <- ok_j
    done_j <- done_j | conv
    done[, jj] <- done_j
    if (all(done_j)) {
      next
    }
    step[done_j] <- 0
    e_new <- e_j + step
    h_new <- h_list(list(e_new), jj)[[1]]
    h_new[done_j] <- h0_j[done_j]
    # Halve the steps that decrease the objective:
    for (halving in seq_len(10)) {
      worse <- !(h_new >= h0_j - 1e-12)
      worse[is.na(worse)] <- TRUE
      worse[!is.finite(h0_j) | done_j] <- FALSE
      if (!any(worse)) {
        break
      }
      step[worse] <- step[worse] / 2
      e_new[worse] <- e_j[worse] + step[worse]
      h_new <- h_list(list(e_new), jj)[[1]]
      h_new[done_j] <- h0_j[done_j]
    }
    e[, jj] <- e_new
    h0[, jj] <- h_new
  }
  jj <- which(colSums(!done) > 0)
  if (length(jj) > 0) {
    # the curvature at the last point of the elements that did not converge
    dv <- derivs(e[, jj, drop = FALSE], h0[, jj, drop = FALSE], jj)
    open_j <- !done[, jj, drop = FALSE]
    d2_j <- d2[, jj, drop = FALSE]
    ok_j <- ok[, jj, drop = FALSE]
    d2_j[open_j] <- dv$d2[open_j]
    ok_j[open_j] <- dv$ok[open_j]
    d2[, jj] <- d2_j
    ok[, jj] <- ok_j
  }
  sig <- ifelse(ok & d2 < 0, pmin(1, 1 / sqrt(-d2)), 1)
  ad <- NULL
  res_ad <- ll_at_stacked(
    ll_at, function(g) lp + sdc * (e + sig * x[g]), length(x), cols = cols,
    each = function(g, r) {
      z <- e + sig * x[g]
      lt <- unclass(r) + lw[g] - z^2 / 2 + x[g]^2 / 2
      ad <<- if (is.null(ad)) lt else log_add_exp(ad, lt)
    }, max_el = max_el
  )
  if (!is.null(res_ad)) {
    stop("Unexpected structure for the output of `latent_ll_oscale`.")
  }
  ad <- ad + log(sig)
  sub <- out[, cols, drop = FALSE]
  use_ad <- need[, cols, drop = FALSE] & is.finite(ad)
  sub[use_ad] <- ad[use_ad]
  out[, cols] <- sub
  return(out)
}

# Response-scale expected values (see latent_epred_apply()) for the latent
# predictions `lpreds` with `ilpreds` and `lost_sd` as in latent_ll_lost():
# with a lost signal, the Gauss-Hermite mean of the expected values (for
# `family$cats` not `NULL`, of the category probabilities). `data_oscale` as in
# latent_ll_lost().
latent_epred_lost <- function(family, lpreds, ilpreds, lost_sd, dis, cl_ref,
                              wdraws_ref = rep(1, length(cl_ref)),
                              data_oscale = NULL) {
  if (is.list(lpreds)) {
    # More than one predicted dpar (see `R/latent_dpars.R`):
    return(latent_epred_lost_dpars(
      family, lpreds = lpreds, ilpreds = ilpreds, lost_sd = lost_sd,
      cl_ref = cl_ref, wdraws_ref = wdraws_ref, data_oscale = data_oscale
    ))
  }
  if (!has_lost_signal(lost_sd)) {
    return(latent_epred_apply(family, ilpreds, dis = dis, cl_ref = cl_ref,
                              wdraws_ref = wdraws_ref,
                              data_oscale = data_oscale))
  }
  gh <- latent_lost_nodes()
  out <- NULL
  for (g in seq_along(gh$x)) {
    il_g <- call_oscale(family$latent_ilink, lpreds + lost_sd * gh$x[g],
                        cl_ref = cl_ref, wdraws_ref = wdraws_ref,
                        data_oscale = data_oscale)
    ep_g <- gh$w[g] * latent_epred_apply(family, il_g, dis = dis,
                                         cl_ref = cl_ref,
                                         wdraws_ref = wdraws_ref,
                                         data_oscale = data_oscale)
    out <- if (is.null(out)) ep_g else out + ep_g
  }
  dimnames(out) <- dimnames(ilpreds)
  return(out)
}

# Response-scale `latent_ilink` output for the resampled projected draws
# `draw_inds`, for proj_predict(). With a lost signal, each element (draw and
# observation) comes from a node x_g drawn with probability w_g, so that
# `family$latent_ppd_oscale()` draws from the predictive distribution that
# latent_ll_lost() integrates. The nodes are drawn here because
# `family$latent_ilink` needs all projected draws (see `cl_ref`). `data_oscale`
# as in latent_ll_lost().
latent_ilink_resamp_lost <- function(family, lpreds, ilpreds, lost_sd,
                                     draw_inds, cl_ref,
                                     wdraws_ref = rep(1, length(cl_ref)),
                                     data_oscale = NULL) {
  idx_resamp <- function(il) {
    if (length(dim(il)) == 3) {
      return(il[draw_inds, , , drop = FALSE])
    }
    return(il[draw_inds, , drop = FALSE])
  }
  out <- idx_resamp(ilpreds)
  if (!has_lost_signal(lost_sd)) {
    return(out)
  }
  gh <- latent_lost_nodes()
  nobs <- ncol(lpreds)
  node <- sample.int(length(gh$x), size = length(draw_inds) * nobs,
                     replace = TRUE, prob = gh$w)
  for (g in seq_along(gh$x)) {
    sel <- node == g
    if (!any(sel)) {
      next
    }
    il_g <- idx_resamp(call_oscale(family$latent_ilink,
                                   lpreds + lost_sd * gh$x[g], cl_ref = cl_ref,
                                   wdraws_ref = wdraws_ref,
                                   data_oscale = data_oscale))
    # For an S x N x C array, the selection of the first two dimensions is
    # recycled over the categories:
    out[sel] <- il_g[sel]
  }
  return(out)
}

# Other -------------------------------------------------------------------

#' Weighted averaging within clusters of parameter draws
#'
#' This function aggregates \eqn{S} parameter draws that have been clustered
#' into \eqn{S_{\mathrm{cl}}}{S_cl} clusters by averaging across the draws that
#' belong to the same cluster. This averaging can be done in a weighted fashion.
#'
#' @param draws An \eqn{S \times P}{S x P} matrix of parameter draws, with
#'   \eqn{P} denoting the number of parameters.
#' @param cl A numeric vector of length \eqn{S}, giving the cluster indices for
#'   the draws. The cluster indices need to be values from the set \eqn{\{1,
#'   ..., S_{\mathrm{cl}}\}}{{1, ..., S_cl}}, except for draws that should be
#'   dropped (e.g., by thinning), in which case `NA` needs to be provided at the
#'   positions of `cl` corresponding to these draws.
#' @param wdraws A numeric vector of length \eqn{S}, giving the weights of the
#'   draws. It doesn't matter whether these are normalized (i.e., sum to `1`) or
#'   not because internally, these weights are normalized to sum to `1` within
#'   each cluster. Draws that should be dropped (e.g., by thinning) can (but
#'   must not necessarily) have an `NA` in `wdraws`.
#' @param eps_wdraws A positive numeric value (typically small) which will be
#'   used to improve numerical stability: The weights of the draws within each
#'   cluster are multiplied by `1 - eps_wdraws`. The default of `0` should be
#'   fine for most cases; this argument only exists to help in those cases where
#'   numerical instabilities occur (which must be detected by the user; this
#'   function will not detect numerical instabilities itself).
#'
#' @return An \eqn{S_{\mathrm{cl}} \times P}{S_cl x P} matrix of aggregated
#'   parameter draws.
#'
#' @examples
#' set.seed(323)
#' S <- 100L
#' P <- 3L
#' draws <- matrix(rnorm(S * P), nrow = S, ncol = P)
#' # Clustering example:
#' S_cl <- 10L
#' cl_draws <- sample.int(S_cl, size = S, replace = TRUE)
#' draws_cl <- cl_agg(draws, cl = cl_draws)
#' # Clustering example with nonconstant `wdraws`:
#' w_draws <- rgamma(S, shape = 4)
#' draws_cl <- cl_agg(draws, cl = cl_draws, wdraws = w_draws)
#' # Thinning example (implying constant `wdraws`):
#' S_th <- 50L
#' idxs_thin <- round(seq(1, S, length.out = S_th))
#' th_draws <- rep(NA, S)
#' th_draws[idxs_thin] <- seq_len(S_th)
#' draws_th <- cl_agg(draws, cl = th_draws)
#'
#' @export
cl_agg <- function(draws,
                   cl = seq_len(nrow(draws)),
                   # Note: Most of the time, `wdraws` is not needed in the
                   # context of projpred because cl_agg() is meant to be applied
                   # to parameter draws from the reference model and these are
                   # usually assumed to have the same weight (see
                   # init_refmodel()), except for loo_varsel() where the PSIS
                   # weights are used (however, only the `validate_search =
                   # TRUE` case of loo_varsel() is relevant for argument
                   # `wdraws` of cl_agg()).
                   wdraws = rep(1, nrow(draws)),
                   eps_wdraws = 0) {
  if (!is.matrix(draws) || !(is.numeric(draws) || is.logical(draws))) {
    rlang::stop_input_type(draws, "a numeric matrix")
  }
  cl_obs <- cl[!is.na(cl)]
  if ((!is.numeric(cl) && !all(is.na(cl))) || length(cl) != nrow(draws) ||
      length(cl_obs) == 0 || any(cl_obs < 1) ||
      any(cl_obs != round(cl_obs))) {
    rlang::abort(paste0(
      "`cl` must be a vector of ", nrow(draws), " cluster indices (whole ",
      "numbers larger than or equal to 1, or `NA` for a dropped draw), one ",
      "per draw."
    ))
  }
  if ((!is.numeric(wdraws) && !all(is.na(wdraws))) ||
      length(wdraws) != nrow(draws)) {
    rlang::abort(paste0(
      "`wdraws` must be a numeric vector of ", nrow(draws), " weights, one ",
      "per draw."
    ))
  }
  rlang::check_number_decimal(eps_wdraws, min = 0, max = 1,
                              allow_infinite = FALSE)
  n_cl <- max(cl, na.rm = TRUE)
  # Draw indices of all clusters in one pass, as `which(cl == i_cl)` gives them.
  # match() compares numbers as `==` does. The factor is built from the integer
  # codes, so the indices are not converted to strings.
  cl_ind <- structure(match(cl, seq_len(n_cl)),
                      levels = as.character(seq_len(n_cl)), class = "factor")
  idxs_cl <- unname(split(seq_along(cl), cl_ind))
  if (isTRUE(eps_wdraws == 0) && length(idxs_cl) > 0 && is.matrix(draws) &&
      !is.object(draws) && (is.double(draws) || is.integer(draws) ||
                            is.logical(draws)) &&
      all(lengths(idxs_cl) == 1L)) {
    # One draw per cluster: its normalized weight is exactly 1 (if the weight is
    # finite and not zero), so each row of the result is the draw itself.
    idxs <- unlist(idxs_cl, use.names = FALSE)
    w <- wdraws[idxs]
    if (length(w) == length(idxs) && all(is.finite(w) & w != 0)) {
      cnms <- colnames(draws)
      return(matrix(as.double(draws[idxs, , drop = FALSE]),
                    nrow = length(idxs), ncol = ncol(draws),
                    dimnames = if (!is.null(cnms)) list(NULL, cnms)))
    }
  }
  return(do.call(rbind, lapply(idxs_cl, function(idxs_draws_i) {
    wdraws_i <- wdraws[idxs_draws_i] / sum(wdraws[idxs_draws_i]) *
      (1 - eps_wdraws)
    return(wdraws_i %*% draws[idxs_draws_i, , drop = FALSE])
  })))
}
