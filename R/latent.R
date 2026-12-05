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
latent_ll_oscale_binom_nocats <- function(ilpreds,
                                          dis = rep(NA, nrow(ilpreds)),
                                          y_oscale,
                                          wobs = rep(1, ncol(ilpreds)),
                                          cens,
                                          cl_ref,
                                          wdraws_ref = rep(1, length(cl_ref))) {
  # Ensure finite log() values:
  ilpreds[ilpreds %in% c(0)] <- .Machine$double.eps
  ilpreds[ilpreds %in% c(1)] <- 1 - .Machine$double.eps

  ilpreds <- t(ilpreds)
  ll_unw <- y_oscale * log(ilpreds) + (1 - y_oscale) * log(1 - ilpreds)
  return(t(wobs * ll_unw))
}
latent_ppd_oscale_binom_nocats <- function(ilpreds_resamp,
                                           dis_resamp = rep(NA, nrow(ilpreds_resamp)),
                                           wobs = rep(1, ncol(ilpreds_resamp)),
                                           cl_ref,
                                           wdraws_ref = rep(1, length(cl_ref)),
                                           idxs_prjdraws) {
  ilpreds_resamp <- t(ilpreds_resamp)
  ppd <- rbinom(prod(dim(ilpreds_resamp)), size = wobs, prob = ilpreds_resamp)
  ppd <- matrix(ppd, ncol = length(wobs), byrow = TRUE)
  return(ppd)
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
latent_oscale_data <- function(family, data) {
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
        stop("Could not evaluate the variable `", lbl, "` of ",
             "`latent_oscale_vars` in the data (also `newdata` or ",
             "`d_test$data` need its variables): ", conditionMessage(e),
             call. = FALSE)
      }
    )
    if (length(val) == 1) {
      val <- rep(val, nrow(data))
    }
    if (length(val) != nrow(data)) {
      stop("The variable `", lbl, "` of `latent_oscale_vars` has ",
           length(val), " values for ", nrow(data), " observations.",
           call. = FALSE)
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
