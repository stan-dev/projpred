.onAttach <- function(...) {
  ver <- utils::packageVersion("projpred")
  msg <- paste0("This is projpred version ", ver, ".")
  packageStartupMessage(msg)
}

nms_d_test <- function() {
  c("type", "data", "offset", "weights", "y", "y_oscale")
}

nms_y_wobs_test <- function(wobs_nm = "wobs") {
  c("y", "y_oscale", wobs_nm)
}

.weighted_sd <- function(x, w, na.rm = FALSE) {
  if (length(w) == 1 && length(x) > 1) {
    w <- rep_len(w, length.out = length(x))
  }
  if (na.rm) {
    ind <- !is.na(w) & !is.na(x)
    n <- sum(ind)
  } else {
    n <- length(x)
    ind <- rep(TRUE, n)
  }
  if (n %in% c(0, 1)) {
    return(NA_real_)
  }
  w <- w / sum(w[ind])
  m <- sum(x[ind] * w[ind])
  sqrt(n / (n - 1) * sum(w[ind] * (x[ind] - m)^2))
}

log_weighted_mean_exp <- function(x, w) {
  log_sum_exp(x + log(w))
}

log_sum_exp <- function(x) {
  max_x <- max(x)
  max_x + log(sum(exp(x - max_x)))
}

# Evaluate `expr` and then restore the RNG state (and the RNG kind if `expr`
# changed it).
with_preserved_seed <- function(expr) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit({
    if (!identical(RNGkind(), old_kind)) {
      suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
    }
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  expr
}

# Base seed for the weights of the weight perturbation, drawn from the current
# RNG stream without advancing it.
perturb_base_seed <- function() {
  with_preserved_seed(sample.int(.Machine$integer.max, 1))
}

# Observation weights n * Dirichlet(alpha, ..., alpha). They use their own seed
# and generator, so sequential and parallel runs give the same weights.
perturb_weights <- function(n, alpha, seed) {
  g <- with_preserved_seed({
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    stats::rgamma(n, alpha)
  })
  w <- n * g / sum(g)
  if (!all(is.finite(w))) {
    stop("Argument `loo_perturb_alpha` is too small: the perturbation ",
         "weights are not finite.")
  }
  w
}

# `TRUE` if all values of the numeric array `x` are finite. min() and max() do
# not copy `x`. They return NA, NaN or +-Inf if a value of `x` is not finite:
all_finite <- function(x) {
  length(x) == 0 || (is.finite(min(x)) && is.finite(max(x)))
}

# Reference model for the search of LOO fold i with weight perturbation. It
# multiplies `wobs` by w = n * Dirichlet(alpha, ..., alpha), with w_i set to 0.
# Each draw of the linear predictor of observation k moves by the first-order
# change of its posterior mean under these weights:
#   c_s = sum_{j != i} (w_j - 1) log p(y_j | theta_s),
#   cbar = sum_s omega_s c_s,
#   delta_k = sum_s omega_s (c_s - cbar) eta_ks,
# where omega are the PSIS-LOO weights of fold i (`lw_i`, log scale). The log
# of the dispersion moves in the same way. `ll` is the S x n log-likelihood
# matrix of the reference draws. Returns `NULL` if the shifted linear
# predictors, means (with and without offsets) or dispersions are not finite.
#
# With the identity link (`linkinv` returns its argument) and without offsets
# (Gaussian and latent projection), the shifted `eta`, `mu` and `mu_offs` are
# all `eta + delta`. Then the draws
# are not shifted here: `mu` and `mu_offs` are set to `eta`, and the element
# `draws_shift` holds `delta`. .select() passes it to get_p_clust(), which adds
# it to the cluster means. Code that uses `eta`, `mu` or `mu_offs` of the
# result in another way must add `draws_shift` first.
#
# `eta_range` must be `range(refmodel$eta)`. loo_varsel() computes it once for
# all folds, because the folds change only `wobs` of the reference model.
perturb_refmodel <- function(refmodel, i, ll, lw_i, alpha, seed,
                             eta_range = range(refmodel$eta)) {
  n <- ncol(ll)
  w <- perturb_weights(n, alpha, seed)
  w[i] <- 0
  dw <- w - 1
  dw[i] <- 0
  om <- exp(lw_i - log_sum_exp(lw_i))
  cc <- drop(ll %*% dw)
  cd <- om * (cc - sum(om * cc))
  if (!all(is.finite(cd))) {
    return(NULL)
  }
  shift <- drop(refmodel$eta %*% cd)
  fam <- refmodel$family
  if (identical(fam$link, "identity") && !isTRUE(fam$for_augdat) &&
      all(refmodel$offset == 0)) {
    # Each shifted draw is between min(eta) + min(shift) and max(eta) +
    # max(shift), so it is finite if these two sums are. (The check can also
    # reject finite shifted draws, but only for values near 1e308.) The
    # caller computes `eta_range` once for all folds, because the range of
    # the N x S matrix `eta` takes much of the time of a fold:
    if (length(refmodel$eta) > 0 &&
        !(is.finite(eta_range[1] + min(shift)) &&
          is.finite(eta_range[2] + max(shift)))) {
      return(NULL)
    }
    refmodel$mu <- refmodel$eta
    refmodel$mu_offs <- refmodel$eta
    refmodel$draws_shift <- shift
  } else {
    refmodel <- perturb_draws(refmodel, shift)
    if (is.null(refmodel)) {
      return(NULL)
    }
  }
  if (!any(is.na(refmodel$dis)) && all(refmodel$dis > 0)) {
    ldis <- log(refmodel$dis)
    refmodel$dis <- exp(ldis + sum(ldis * cd))
  }
  if (!any(is.na(refmodel$dis)) && !all(is.finite(refmodel$dis))) {
    return(NULL)
  }
  refmodel$wobs <- refmodel$wobs * w
  refmodel
}

# Adds `shift` (one value per observation) to each draw of the linear predictor
# of `refmodel` and computes `mu` and `mu_offs` again. Returns `NULL` if a
# value is not finite.
perturb_draws <- function(refmodel, shift) {
  refmodel$eta <- refmodel$eta + shift
  # With a bounded inverse link (logit, probit), an infinite `eta` gives a
  # finite `mu`, so check `eta` itself:
  if (!all_finite(refmodel$eta)) {
    return(NULL)
  }
  refmodel$mu <- refmodel$family$linkinv(refmodel$eta)
  if (!all_finite(refmodel$mu)) {
    return(NULL)
  }
  if (!all(refmodel$offset == 0)) {
    refmodel$mu_offs <- refmodel$family$linkinv(ref_eta_offs(refmodel))
    if (!all_finite(refmodel$mu_offs)) {
      return(NULL)
    }
  } else {
    refmodel$mu_offs <- refmodel$mu
  }
  refmodel
}

linkfun_raw <- function(x, link_nm) {
  if (link_nm %in% c("logistic")) {
    link_nm <- "logit"
  } else if (link_nm %in% c("probit_approx")) {
    link_nm <- "probit"
  } else if (link_nm == "cloglog") {
    # The `"cloglog"` link is also supported by binomial(), but the following
    # should be numerically more stable:
    return(log(-log1p(-x)))
  }
  basic_link <- binomial(link = link_nm)$linkfun
  return(basic_link(x))
}

ilinkfun_raw <- function(x, link_nm) {
  if (link_nm %in% c("logistic")) {
    link_nm <- "logit"
  } else if (link_nm %in% c("probit_approx")) {
    link_nm <- "probit"
  }
  basic_ilink <- binomial(link = link_nm)$linkinv
  return(basic_ilink(x))
}

# The linear predictor of the reference model draws with the offsets, which
# gives `refmodel$mu_offs` (as in init_refmodel()). `family$ll_fun()` uses it
# where the inverse link clamps `mu_offs`.
ref_eta_offs <- function(refmodel) {
  if (refmodel$family$family %in% fams_neg_linpred()) {
    return(refmodel$eta - refmodel$offset)
  } else {
    return(refmodel$eta + refmodel$offset)
  }
}

.auc <- function(x) {
  resp <- x[, 1]
  pred <- x[, 2]
  wobs <- x[, 3]

  # Make it explicit that `x` should not be used anymore:
  rm(x)

  ord <- order(pred, decreasing = TRUE, na.last = FALSE)
  n <- length(ord)

  resp <- resp[ord]
  pred <- pred[ord]
  wobs <- wobs[ord]

  w0 <- w1 <- wobs
  stopifnot(all(na.omit(resp) %in% c(0, 1)))
  w0[is.na(resp)] <- NA # ensure that `NA`s in `resp` propagate to the output
  w1[is.na(resp)] <- NA # ensure that `NA`s in `resp` propagate to the output
  w0[resp == 1] <- 0 # for calculating the false positive rate (fpr)
  w1[resp == 0] <- 0 # for calculating the true positive rate (tpr)
  cum_w0 <- cumsum(w0)
  cum_w1 <- cumsum(w1)

  ## ignore tied predicted probabilities, keeping only the rightmost one
  rightmost.prob <- c(diff(pred) != 0, TRUE)
  fpr <- c(0, cum_w0[rightmost.prob]) / cum_w0[n]
  tpr <- c(0, cum_w1[rightmost.prob]) / cum_w1[n]
  delta_fpr <- c(diff(fpr), 0)
  delta_tpr <- c(diff(tpr), 0)

  ## sum the area of the rectangles that fall completely below the ROC curve
  ## plus half the area of the rectangles that are cut in two by the curve
  return(sum(delta_fpr * tpr) + sum(delta_fpr * delta_tpr) / 2)
}

# Bootstrap an arbitrary quantity `fun` that takes the sample `x` as its only
# input. `...` takes the other arguments of the callers (for example of
# summary.vsel()), which `fun` does not use. Example: `bootstrap(x, mean)`.
bootstrap <- function(x, fun = mean, B = 2000, seed = NA, ...) {
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  if (!is.na(seed)) {
    # Set seed, but ensure the old RNG state is restored on exit:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(seed)
  }

  seq_x <- seq_len(NROW(x))
  is_vector <- NCOL(x) == 1
  bsstat <- rep(NA, B)
  for (i in 1:B) {
    bsind <- sample(seq_x, replace = TRUE)
    bsstat[i] <- fun(if (is_vector) x[bsind] else x[bsind, , drop = FALSE])
  }
  return(bsstat)
}

# From `?is.integer` (slightly modified):
is_wholenumber <- function(x) {
  abs(x - round(x)) < .Machine$double.eps^0.5
}

# Stops if the number of observations `n` or the number of folds `k`
# (argument `K` of the caller) is invalid.
validate_num_folds <- function(k, n, call = rlang::caller_env()) {
  rlang::check_number_whole(n, min = 1, call = call)
  rlang::check_number_whole(k, min = 2, arg = "K", call = call)
  if (k > n) {
    rlang::abort(paste0("The number of folds `K` (", k, ") cannot exceed ",
                        "the number of observations `n` (", n, ")."),
                 call = call)
  }
  return(invisible(NULL))
}

validate_vsel_object_stats <- function(object, stats, resp_oscale = TRUE,
                                       custom_stats = list(),
                                       call = rlang::caller_env()) {
  if (!inherits(object, c("vsel"))) {
    rlang::abort(paste0(
      "The object is not a variable selection object. Run variable ",
      "selection first"
    ), call = call)
  }
  if (!object$refmodel$family$for_latent && !resp_oscale) {
    rlang::abort(paste0(
      "`resp_oscale = FALSE` can only be used in case of the latent ",
      "projection."
    ), call = call)
  }
  resp_oscale <- object$refmodel$family$for_latent && resp_oscale

  trad_stats_binom_only <- c("acc", "pctcorr", "auc")
  logscore_stats <- c("elpd", "mlpd", "gmpd")
  augdat_stats <- c(logscore_stats, "acc", "pctcorr")
  resp_oscale_stats_fac <- augdat_stats

  if (is.null(stats)) {
    rlang::abort("`stats` must not be `NULL`.", call = call)
  }
  if (resp_oscale) {
    fam_ch <- object$refmodel$family$family_oscale
  } else {
    fam_ch <- object$refmodel$family$family
  }
  for (stat in stats) {
    if (stat %in% names(custom_stats)) {
      if (object$refmodel$family$for_augdat) {
        rlang::abort(paste0(
          "Currently, the augmented-data projection may not be combined ",
          "with a custom performance statistic."
        ), call = call)
      }
      if (resp_oscale && !is.null(object$refmodel$family$cats)) {
        rlang::abort(paste0(
          "Currently, the latent projection with `resp_oscale = TRUE` and ",
          "a non-`NULL` element `family$cats` may not be combined with a ",
          "custom performance statistic."
        ), call = call)
      }
    } else if (object$refmodel$family$for_augdat) {
      if (!stat %in% augdat_stats) {
        rlang::abort(paste0(
          "Currently, the augmented-data projection may not be combined ",
          "with performance statistic `\"", stat, "\"`."
        ), call = call)
      }
    } else if (resp_oscale && !is.null(object$refmodel$family$cats)) {
      if (!stat %in% resp_oscale_stats_fac) {
        rlang::abort(paste0(
          "Currently, the latent projection with `resp_oscale = TRUE` and ",
          "a non-`NULL` element `family$cats` may not be combined with ",
          "performance statistic `\"", stat, "\"`."
        ), call = call)
      }
    } else {
      # parse_stats() has checked the names of the statistics.
      if (resp_oscale && identical(fam_ch, "cox") &&
          !stat %in% logscore_stats) {
        rlang::abort(paste0(
          "The performance statistic `\"", stat, "\"` is not available ",
          "for the latent projection with `resp_oscale = TRUE` and a ",
          "reference model of family `cox`. Use `\"elpd\"`, `\"mlpd\"`, ",
          "`\"gmpd\"`, or a custom performance statistic."
        ), call = call)
      }
      if (stat %in% trad_stats_binom_only && fam_ch != "binomial") {
        rlang::abort(paste0(
          "In case of (i) the traditional projection or (ii) the latent ",
          "projection with `resp_oscale = TRUE` and a `NULL` element ",
          "`family$cats`, the performance statistic `\"", stat, "\"` is ",
          "available only for the binomial family. This also explains why ",
          "performance statistic `\"", stat, "\"` is not available in case ",
          "of the latent projection with `resp_oscale = FALSE` (because a ",
          "latent Gaussian distribution is used there)."
        ), call = call)
      }
      # With `latent_oscale_vars` (for example the numbers of trials), the
      # response values can be counts, and `mu` can be the expected counts:
      if (resp_oscale && stat %in% trad_stats_binom_only &&
          !is.null(object$refmodel$family$latent_oscale_vars)) {
        rlang::abort(paste0(
          "Currently, the performance statistic `\"", stat, "\"` is not ",
          "available for the latent projection with `resp_oscale = TRUE` ",
          "and the binomial family with `latent_oscale_vars` (for example ",
          "the numbers of trials)."
        ), call = call)
      }
    }
    if (object$refmodel$family$for_latent &&
        !is.null(attr(object$refmodel$family$latent_ll_oscale, "cens_var")) &&
        resp_oscale &&
        !stat %in% logscore_stats) {
      warning("Performance statistic `\"", stat, "\"` does not take ",
              "censoring into account.")
    }
  }
  return(invisible(TRUE))
}

validate_baseline <- function(vsel_obj, baseline, deltas,
                              call = rlang::caller_env()) {
  stopifnot(!is.null(baseline))
  if (!(baseline %in% c("ref", "best"))) {
    rlang::abort(
      "Argument 'baseline' must be either 'ref' or 'best'.",
      call = call
    )
  }
  if (baseline == "ref" && (identical(deltas, "mixed") || isTRUE(deltas)) &&
      inherits(vsel_obj$refmodel, "datafit")) {
    # no reference model (or the results missing for some other reason),
    # so cannot compute differences (or ratios) vs. the reference model
    rlang::abort(paste0(
      "Cannot show differences (ratios for the GMPD) vs. the reference model ",
      "(argument `deltas`) with `baseline = \"ref\"` when there is no ",
      "reference model."
    ), call = call)
  }
  if (baseline == "best" && vsel_obj$cv_method == "LOO" &&
      isTRUE(vsel_obj$nloo < vsel_obj$refmodel$nobs)) {
    rlang::abort(
      "Cannot use `baseline = \"best\"` in case of subsampled LOO-CV.",
      call = call
    )
  }
  return(baseline)
}

# A function for retrieving `y` and the corresponding observation weights
# `weights` in their "standard" forms:
#   * If `NCOL(y) == 2`: `y` is the first column and `weights` the second.
#   * If `NCOL(y) == 1`: `weights` is basically unchanged (unless of length zero
#     in which case it is replaced by a vector of ones). For a binomial family,
#     if `is.factor(y)`, `y` is transformed into a zero-one vector (i.e., with
#     values in the set {0, 1}).
get_standard_y <- function(y, weights, fam, call = rlang::caller_env()) {
  if (NCOL(y) == 1) {
    if (length(weights) > 0) {
      weights <- unname(weights)
    } else {
      weights <- rep(1, length(y))
    }
    if (fam$family == "binomial") {
      if (is.factor(y) && !fam$for_augdat) {
        if (nlevels(y) > 2) {
          rlang::abort(
            "y cannot contain more than two classes if specified as factor.",
            call = call
          )
        }
        y <- as.vector(y, mode = "integer") - 1L # zero-one vector
      }
    } else {
      if (is.factor(y) && !fam$for_augdat && !fam$for_latent) {
        rlang::abort(
          "y cannot be a factor for models other than the binomial model.",
          call = call
        )
      }
    }
  } else if (NCOL(y) == 2) {
    if (fam$family != "binomial") {
      rlang::abort(
        "For non-binomial families, a two-column response is not allowed.",
        call = call
      )
    }
    weights <- unname(y[, 1] + y[, 2])
    y <- unname(y[, 1])
  } else {
    rlang::abort(
      "The response is not allowed to have more than two columns.",
      call = call
    )
  }
  return(nlist(y, weights))
}

# Create the "reference distribution", i.e., reduce the number of posterior
# draws from the reference model by clustering, thinning, or subsampling them
#
# @param refmodel An object of class `refmodel`.
# @param nclusters The desired number of clusters of draws. If
#   `!is.null(nclusters)`, then clustering is used and `ndraws` is ignored.
# @param ndraws The desired number of draws. If `!is.null(nclusters)`, then
#   clustering is used and `ndraws` is ignored.
# @param thinning A single logical value indicating whether in the case where
#   `ndraws` is used, the reference model's draws should be thinned or
#   subsampled (without replacement).
#
# @return Let \eqn{y} denote the response (vector), \eqn{N} the number of
#   observations (for the traditional or the latent projection) or the number of
#   augmented observations (for augmented-data projection), and
#   \eqn{S_{\mathrm{prj}}}{S_prj} the number of projected draws (= either
#   `nclusters` or `ndraws`, depending on which one is used). Then the return
#   value is a list with elements:
#
#   * `mu`: An \eqn{N \times S_{\mathrm{prj}}}{N x S_prj} matrix of expected
#   values for \eqn{y} (probabilities for the response categories in case of the
#   augmented-data projection) for each draw/cluster.
#   * `mu_offs`: Same as `mu`, but taking offsets into account.
#   * `var`: An \eqn{N \times S_{\mathrm{prj}}}{N x S_prj} matrix of predictive
#   variances for \eqn{y} for each draw/cluster which are needed for projecting
#   the dispersion parameter (the predictive variances are NA for those families
#   that do not have a dispersion parameter).
#   * `dis`: A vector of length \eqn{S_{\mathrm{prj}}}{S_prj} containing the
#   reference model's dispersion parameter value for each draw/cluster (NA for
#   those families that do not have a dispersion parameter).
#   * `cl_eta_var`: The weighted variances of `mu_offs` across the draws within
#   each cluster: an \eqn{N \times S_{\mathrm{prj}}}{N x S_prj} matrix, or `0`
#   if each cluster has one draw. `NULL` if they are not needed (only the
#   latent projection with `latent_lost = "draws"` uses them, see
#   latent_lost_sd()).
#   * `wdraws_prj`: A vector of length \eqn{S_{\mathrm{prj}}}{S_prj} containing
#   the weights for the projected draws/clusters.
#   * `const_wdraws_prj`: A single logical value indicating whether all
#   projected draws have the same weight.
#   * `nprjdraws`: A single value: \eqn{S_{\mathrm{prj}}}{S_prj}.
#   * `cl`: Cluster assignment for each posterior draw, that is, a vector that
#   has length equal to the number of posterior draws and each value is an
#   integer between 1 and \eqn{S_{\mathrm{prj}}}{S_prj}.
#   * `wdraws_orig`: A numeric vector of length equal to the number of
#   posterior draws, giving the weights of these draws. These weights should be
#   treated as not being normalized (i.e., they don't necessarily sum to `1`).
#   Currently, this element could be named `wdraws_ref` instead because
#   get_p_clust() is always applied to inputs that are specific to a `refmodel`
#   object (either the initial reference model or a K-fold-specific `refmodel`
#   object) (and get_refdist() is applied to inputs that are specific to a
#   `refmodel` object anyway). However, get_p_clust() intentionally seems to
#   have been kept as general as possible and `wdraws_orig` is more general than
#   `wdraws_ref`.
#   * `clust_used`: A single logical value indicating whether clustering (i.e.,
#   get_p_clust(), with the possibility that its output element `clust_used` is
#   overwritten by its argument `clust_used_forced`) has been used.
get_refdist <- function(refmodel, ndraws = NULL, nclusters = NULL,
                        thinning = TRUE,
                        throw_mssg_ndraws = getOption("projpred.mssg_ndraws",
                                                      TRUE)) {
  # Number of draws in the reference model:
  S <- NCOL(refmodel$mu)

  if (!is.null(nclusters)) {
    # use clustering (ignore ndraws argument)
    nclusters <- min(S, nclusters)
    if (nclusters == S) {
      # number of clusters equal to the number of draws, so return the draws
      return(get_refdist(refmodel, ndraws = nclusters,
                         throw_mssg_ndraws = FALSE))
    } else if (nclusters == 1) {
      # special case, only one cluster
      p_ref <- get_p_clust(family = refmodel$family, eta = refmodel$eta,
                           mu = refmodel$mu, mu_offs = refmodel$mu_offs,
                           dis = refmodel$dis, wobs = refmodel$wobs,
                           cl = rep(1, S))
    } else {
      # several clusters
      p_ref <- get_p_clust(family = refmodel$family, eta = refmodel$eta,
                           mu = refmodel$mu, mu_offs = refmodel$mu_offs,
                           dis = refmodel$dis, wobs = refmodel$wobs,
                           nclusters = nclusters)
    }
  } else {
    if (length(unique(refmodel$wdraws_ref)) != 1) {
      stop("Currently, projpred requires the reference model's posterior ",
           "draws to have constant weights.")
    }
    ndraws <- min(S, ndraws)
    if (ndraws <= 20 && throw_mssg_ndraws) {
      message("The number of draws to project is quite small (<= 20). In such ",
              "cases, it is usually better to use clustering.")
    }
    if (thinning) {
      s_ind <- round(seq(from = 1, to = S, length.out = ndraws))
    } else {
      s_ind <- draws_subsample(S = S, ndraws = ndraws)
    }
    cl <- rep(NA, S)
    cl[s_ind] <- 1:ndraws
    predvar <- do.call(cbind, lapply(s_ind, function(j) {
      refmodel$family$predvar(refmodel$mu_offs[, j, drop = FALSE],
                              refmodel$dis[j], refmodel$wdraws_ref[j])
    }))
    p_ref <- list(
      mu = refmodel$mu[, s_ind, drop = FALSE],
      mu_offs = refmodel$mu_offs[, s_ind, drop = FALSE],
      var = structure(predvar,
                      ndiscrete = attr(refmodel$mu, "ndiscrete"),
                      class = oldClass(refmodel$mu)),
      dis = refmodel$dis[s_ind],
      cl_eta_var = 0,
      wdraws_prj = rep(1 / ndraws, ndraws),
      const_wdraws_prj = TRUE,
      nprjdraws = ndraws,
      cl = cl,
      wdraws_orig = rep(1, S),
      clust_used = FALSE
    )
    if (identical(refmodel$family$family, "negbinomial")) {
      # Cache of nb_pref_gsum():
      p_ref$nb_cache <- new.env(parent = emptyenv())
    }
  }

  return(mo_add_cache(p_ref, refmodel))
}

# Returns the draws (columns) of `eta` as an S x r matrix of coordinates in an
# orthonormal basis of their centered span. These coordinates give the same
# Euclidean distances as `t(eta)`, so kmeans() finds the same clustering (up to
# rounding). The cost of kmeans() then does not grow with the number of
# observations. The draws of a GLM-type reference model span at most as many
# dimensions as the model has coefficients. The basis comes from a
# deterministic subset of the draws, so the state of the random number
# generator does not change. The function uses the basis only if it reproduces
# all draws (relative tolerance `100 * tol`; `tol` is the rank tolerance of
# qr()).
# Otherwise, the function returns `t(eta)`.
eta_for_kmeans <- function(eta, rank_max = floor(min(dim(eta)) / 4),
                           tol = 1e-10) {
  S <- ncol(eta)
  if (rank_max < 2 || anyNA(eta)) {
    return(t(eta))
  }
  eta_c <- eta - rowMeans(eta)
  scale_c <- max(abs(eta_c))
  if (scale_c == 0) {
    return(t(eta))
  }
  k <- min(64L, rank_max)
  repeat {
    idx <- unique(round(seq(1, S, length.out = k)))
    qr_sub <- qr(eta_c[, idx, drop = FALSE], tol = tol)
    if (qr_sub$rank < length(idx)) {
      # The subset has a lower rank than its number of draws, so its span can
      # be the span of all draws (checked next):
      q <- qr.Q(qr_sub)[, seq_len(qr_sub$rank), drop = FALSE]
      coords <- crossprod(q, eta_c)
      if (max(abs(eta_c - q %*% coords)) <= tol * scale_c * 1e2) {
        return(t(coords))
      }
      return(t(eta))
    }
    if (k >= rank_max) {
      return(t(eta))
    }
    k <- min(2L * k, rank_max)
  }
}

# Function for clustering the parameter draws:
get_p_clust <- function(family, eta, mu, mu_offs, dis, nclusters = 10,
                        wobs = rep(1, dim(mu)[1]),
                        wdraws = rep(1, dim(mu)[2]), cl = NULL,
                        clust_used_forced = NULL, as_moments = FALSE,
                        draws_shift = NULL) {
  # `draws_shift` (from perturb_refmodel()): the draws of `eta`, `mu` and
  # `mu_offs` are the given ones plus `draws_shift` (one value per
  # observation). If each cluster has at least one draw and a finite nonzero
  # weight sum (of `wdraws_in`, see below), at least one cluster has several
  # draws, and `family$predvar_mix` is used, then the cluster means move by the
  # shift, and the within-cluster variances do not change. In the other cases,
  # the shifted draws are computed here.
  #
  # With `as_moments = TRUE`, the function returns `NULL` or, for a given `cl`
  # with one draw per cluster, finite weights (`wdraws_in` nonzero) and a
  # `family$predvar_mix`, a list without the observations x clusters matrices
  # `mu`, `mu_offs` and `var`. Instead, the list has `draws_offs` (the input
  # `mu_offs`), the draw `idx` and the factor `ws` of each cluster (cluster
  # center `ws[j] * mu_offs[, idx[j]]`), and `draws_predvar` (the predictive
  # variance of cluster j for all observations). The function also returns
  # the list for non-finite projected draws, where `draws_predvar` can be
  # wrong (see `mu_var` below). perf_eval_gauss() detects them with the
  # weighted sums of squares and then uses the full result.
  # (The names do not start with "mu" or "var", because `$` matches partial
  # names.) With `draws_shift`, the function returns `NULL`: the callers of
  # `as_moments` do not use `draws_shift`.
  if (as_moments && (is.null(cl) || !is.null(draws_shift))) {
    # Without `cl`, do not run kmeans() twice (here and in the call without
    # `as_moments`):
    return(NULL)
  }
  # cluster the draws in the latent space if no clustering provided
  if (is.null(cl)) {
    # Note: A seed is not set here because this function is not exported and has
    # a calling stack at the beginning of which a seed is set.

    if (!is.null(draws_shift)) {
      eta <- eta + draws_shift
    }
    out <- kmeans(eta_for_kmeans(eta), nclusters, iter.max = 50)
    cl <- out$cluster # cluster indices for each draw
  } else if (typeof(cl) == "list") {
    # old clustering solution provided, so fetch the cluster indices
    if (is.null(cl$cluster)) {
      stop("argument cl must be a vector of cluster indices or a clustering ",
           "object returned by k-means.")
    }
    cl <- cl$cluster
  }

  # (Re)compute the cluster centers, because they may be different from the ones
  # returned by kmeans() if the draws have differing weights. `cl` has one
  # element per draw (column of `mu`).
  # Number of clusters (assumes labeling "1, ..., nclusters"):
  nclusters <- max(cl, na.rm = TRUE)
  # Draw indices of each cluster (one pass over `cl`; draws with `cl` `NA` are
  # in no cluster). match() compares numbers, as `cl == j` does:
  cl_ind <- match(cl, seq_len(nclusters))
  ind_by_cl <- split(seq_along(cl),
                     factor(cl_ind, levels = seq_len(nclusters)))
  eps <- 1e-10
  nobs <- dim(mu)[1]
  # Use `family$predvar_mix` only if `family$predvar` is the function that it
  # belongs to (a user can replace `family$predvar`):
  use_mix <- !is.null(family$predvar_mix) &&
    identical(family$predvar, attr(family$predvar_mix, "predvar"))
  # The weighted mean of `dis^2` and the weighted variance of `mu_offs` within
  # the clusters are needed only if `family$predvar_mix` uses them:
  need_var <- use_mix && !isFALSE(attr(family$predvar_mix, "uses_moments"))
  if (as_moments && !all(lengths(ind_by_cl) == 1L)) {
    return(NULL)
  }
  # A cluster whose draws all have weight 0 (for example PSIS-LOO weights that
  # underflow to 0) gets projection weight 0. Its center, dispersion and
  # predictive variance use equal weights of its draws (`wdraws_in`), so that
  # its projection gets finite data:
  wdraws_in <- wdraws
  if (any(wdraws == 0, na.rm = TRUE)) {
    for (ind in ind_by_cl) {
      if (length(ind) > 0L && isTRUE(all(wdraws[ind] == 0))) {
        wdraws_in[ind] <- 1
      }
    }
  }
  wsum_cl <- NULL
  if (!is.null(draws_shift)) {
    ndraws_cl <- lengths(ind_by_cl)
    wsum_cl <- vapply(ind_by_cl, function(ind) sum(wdraws_in[ind]), numeric(1),
                      USE.NAMES = FALSE)
    if (!(use_mix && any(ndraws_cl > 1L) && all(ndraws_cl > 0L) &&
          all(is.finite(wsum_cl) & wsum_cl != 0))) {
      # `eta` is used only by kmeans() above. Without offsets, `mu` and
      # `mu_offs` are one object (identical() then returns at once), and one
      # shifted matrix is sufficient:
      if (identical(mu_offs, mu)) {
        mu <- mu + draws_shift
        mu_offs <- mu
      } else {
        mu <- mu + draws_shift
        mu_offs <- mu_offs + draws_shift
      }
      draws_shift <- NULL
    }
  }
  if (all(lengths(ind_by_cl) == 1L)) {
    # One draw per cluster (thinned draws, or as many clusters as draws). This
    # gives the same results as the cluster loop at the end, for all clusters
    # at once.
    idx <- unlist(ind_by_cl, use.names = FALSE)
    wcluster <- unname(as.numeric(wdraws[idx]))
    stop_if_all_wdraws_zero(wcluster)
    wcluster_in <- unname(as.numeric(wdraws_in[idx]))
    ws <- wcluster_in / wcluster_in * (1 - eps)
    # Usually, all draws are used in their order, and `w / w` is exactly 1
    # (for a finite nonzero weight), so that `ws` is `1 - eps`. Then one
    # product with a scalar gives the centers, without copies of the draws:
    all_draws <- identical(idx, seq_len(ncol(mu)))
    if (as_moments) {
      if (!use_mix || anyNA(ws)) {
        return(NULL)
      }
      return(list(
        moments_only = TRUE, draws_offs = mu_offs, idx = idx, ws = ws,
        draws_predvar = drop(family$predvar_mix(as.numeric(dis[idx])^2, 0,
                                                1L)),
        dis = unname(as.numeric(dis[idx]) * ws),
        wdraws_prj = wcluster / sum(wcluster),
        const_wdraws_prj = length(unique(wcluster / sum(wcluster))) == 1,
        nprjdraws = nclusters,
        cl = cl, wdraws_orig = wdraws,
        clust_used = clust_used_forced %||% TRUE
      ))
    }
    ws_mult <- if (!anyNA(ws)) 1 - eps else rep(ws, each = nobs)
    scale_draws <- function(m) {
      if (!all_draws) {
        m <- unclass(m)[, idx, drop = FALSE]
      }
      out <- m * ws_mult
      attributes(out) <- list(dim = dim(out))
      out
    }
    centers <- scale_draws(mu)
    centers_offs <- scale_draws(mu_offs)
    dis_agg <- unname(as.numeric(dis[idx]) * ws)
    cl_eta_var <- 0
    if (use_mix) {
      # The variance across one draw is 0 (NaN for a non-finite `mu_offs`, as
      # in rowvar_wdraws()):
      mu_var <- 0
      if (need_var) {
        mu_offs_idx <- unclass(mu_offs)
        if (!all_draws) {
          mu_offs_idx <- mu_offs_idx[, idx, drop = FALSE]
        }
        if (length(mu_offs_idx) > 0 && !all(is.finite(range(mu_offs_idx)))) {
          mu_var <- (mu_offs_idx - mu_offs_idx)^2
          attributes(mu_var) <- list(dim = dim(mu_var))
        }
      }
      predvar <- family$predvar_mix(as.numeric(dis[idx])^2, mu_var, nobs)
      cl_eta_var <- mu_var
    }
  } else {
    # Several draws in a cluster: weighted moments of the draws in compiled
    # code. The results differ from the cluster loop only by rounding.
    wcluster_in <- wsum_cl %||%
      vapply(ind_by_cl, function(ind) sum(wdraws_in[ind]), numeric(1),
             USE.NAMES = FALSE)
    wcluster <- vapply(ind_by_cl, function(ind) sum(wdraws[ind]), numeric(1),
                       USE.NAMES = FALSE)
    stop_if_all_wdraws_zero(wcluster)
    wn <- as.numeric(wdraws_in) / wcluster_in[cl_ind]
    wn[is.na(cl_ind)] <- 0
    mom <- clust_moments_c(
      mu, mu_offs, as.numeric(dis)[seq_along(cl)], wn,
      ifelse(is.na(cl_ind), -1L, cl_ind - 1L), nclusters, need_var
    )
    if (!is.null(draws_shift)) {
      # The weights sum to 1 within each cluster, so the means move by the
      # shift, and the variances do not change:
      mom$mu <- mom$mu + draws_shift
      mom$mu_offs <- mom$mu_offs + draws_shift
    }
    centers <- mom$mu * (1 - eps)
    centers_offs <- mom$mu_offs * (1 - eps)
    dis_agg <- mom$dis * (1 - eps)
    cl_eta_var <- if (need_var) mom$var_offs
    if (use_mix) {
      predvar <- family$predvar_mix(mom$dis2, mom$var_offs, nobs)
    }
  }
  # The cluster loop: for the predictive variances without
  # `family$predvar_mix`, and for the clusters with a weight sum (of
  # `wdraws_in`) of Inf or NaN, or without draws (so that NA and NaN propagate
  # as in the loop):
  ind_loop <- which(!is.finite(wcluster_in) | wcluster_in == 0)
  if (!use_mix) {
    predvar <- matrix(nrow = nobs, ncol = nclusters)
    ind_loop <- seq_len(nclusters)
    cl_eta_var <- if (isTRUE(family$for_latent)) {
      matrix(nrow = nobs, ncol = nclusters)
    }
  }
  for (j in ind_loop) {
    ind <- ind_by_cl[[j]]
    # Compute normalized weights within the j-th cluster; `1 - eps` is for
    # numerical stability:
    ws_j <- wdraws_in[ind] / sum(wdraws_in[ind]) * (1 - eps)
    # Predictive variance for the j-th cluster:
    predvar[, j] <- family$predvar(mu_offs[, ind, drop = FALSE], dis[ind],
                                   ws_j)
    if (is.matrix(cl_eta_var)) {
      cl_eta_var[, j] <- rowvar_wdraws(mu_offs[, ind, drop = FALSE], ws_j)
    }
    if (is.finite(wcluster_in[j]) && wcluster_in[j] != 0) {
      next
    }
    # Center of the j-th cluster:
    centers[, j] <- mu[, ind, drop = FALSE] %*% ws_j
    # The same centers, but taking offsets into account:
    centers_offs[, j] <- mu_offs[, ind, drop = FALSE] %*% ws_j
    # Aggregated dispersion parameter for the j-th cluster:
    dis_agg[j] <- crossprod(dis[ind], ws_j)
  }
  predvar <- unname(predvar)
  if (latent_lost_mode(family) != "draws") {
    # (only latent_lost_sd() with "draws" needs these variances)
    cl_eta_var <- NULL
  }
  wcluster <- wcluster / sum(wcluster)
  # Negative binomial: the draws of the clusters with several draws, for the
  # mixture of their NB distributions (see nb_pref_gsum()), and a cache:
  nb_mix <- NULL
  nb_cache <- NULL
  if (identical(family$family, "negbinomial")) {
    nb_cache <- new.env(parent = emptyenv())
    if (any(lengths(ind_by_cl) > 1L)) {
      # Without a class, no copy of the draws is made:
      mu_mix <- mu_offs
      if (is.object(mu_mix)) {
        mu_mix <- unclass(mu_mix)
        attributes(mu_mix) <- list(dim = dim(mu_mix))
      }
      if (!is.null(draws_shift)) {
        mu_mix <- mu_mix + draws_shift
      }
      v_mix <- lapply(ind_by_cl, function(ind) {
        v <- wdraws_in[ind] / sum(wdraws_in[ind])
        if (!all(is.finite(v))) {
          v <- rep(1 / length(ind), length(ind))
        }
        v
      })
      nb_mix <- list(mu = mu_mix, dis = as.numeric(dis),
                     ind = unname(ind_by_cl), v = unname(v_mix))
    }
  }

  # combine the results
  p_ref <- list(
    mu = structure(unname(centers),
                   ndiscrete = attr(mu, "ndiscrete"),
                   class = oldClass(mu)),
    mu_offs = structure(unname(centers_offs),
                        ndiscrete = attr(mu_offs, "ndiscrete"),
                        class = oldClass(mu_offs)),
    var = structure(predvar,
                    ndiscrete = attr(mu, "ndiscrete"),
                    class = oldClass(mu)),
    dis = dis_agg,
    cl_eta_var = cl_eta_var,
    wdraws_prj = wcluster,
    const_wdraws_prj = length(unique(wcluster)) == 1,
    nprjdraws = nclusters,
    cl = cl,
    wdraws_orig = wdraws,
    clust_used = clust_used_forced %||% TRUE
  )
  if (!is.null(nb_cache)) {
    p_ref$nb_mix <- nb_mix
    p_ref$nb_cache <- nb_cache
  }
  return(p_ref)
}

# Stops if all projected draws (or clusters) have weight 0. In PSIS-LOO CV,
# this happens if the PSIS weights of all thinned draws underflow to 0 for the
# left-out observation, for example for a reference model whose chains have not
# converged. With clustering, all draws are in a cluster, so at least one
# cluster has a nonzero weight.
stop_if_all_wdraws_zero <- function(wcluster) {
  if (isTRUE(sum(wcluster) == 0)) {
    stop("All projected draws have weight 0. In PSIS-LOO CV, this occurs if ",
         "the PSIS weights of all projected draws underflow to 0 for the ",
         "left-out observation. Please check the convergence of the ",
         "reference model. Use clustering (`nclusters`, `nclusters_pred`) ",
         "instead of thinning (`ndraws`, `ndraws_pred`), or use ",
         "`cv_method = \"kfold\"`.")
  }
  return(invisible(TRUE))
}

draws_subsample <- function(S, ndraws) {
  # Note: A seed is not set here because this function is not exported and has a
  # calling stack at the beginning of which a seed is set.

  return(sample.int(S, size = ndraws))
}

# If no get_refdist() (or get_p_clust()) output is available to infer elements
# `clust_used` (a single logical value indicating whether the given combination
# of `ndraws` and `nclusters` will lead to clustered projected draws or not) and
# `nprjdraws` (a single numeric value giving the number of (possibly clustered)
# projected draws resulting from the given combination of `ndraws` and
# `nclusters`), the following function can be used as a workaround (argument `S`
# denotes the number of posterior draws in the reference model object):
clust_info <- function(ndraws, nclusters, S) {
  clust_used_out <- !is.null(nclusters) && nclusters < S
  nprjdraws_out <- if (clust_used_out) nclusters else ndraws
  return(list(
    clust_used = clust_used_out,
    nprjdraws = nprjdraws_out
  ))
}

is_proj_list <- function(proj) {
  # Better use a formal class `proj_list`, but for now, use this workaround:
  is.list(proj) && length(proj) && all(sapply(proj, inherits, "projection"))
}

unlist_proj <- function(p) {
  if (length(p) == 1) p[[1]] else p
}

## create a named list using object names
nlist <- function(...) {
  m <- match.call()
  dots <- list(...)
  no_names <- is.null(names(dots))
  has_name <- if (no_names) FALSE else nzchar(names(dots))
  if (all(has_name)) {
    return(dots)
  }
  nms <- as.character(m)[-1]
  if (no_names) {
    names(dots) <- nms
  } else {
    names(dots)[!has_name] <- nms[!has_name]
  }
  dots
}

#' Execute a function call
#'
#' Execute a function call similar to [do.call()], but without deparsing
#' function arguments.
#'
#' @param what Either a function or a non-empty character string naming the
#'   function to be called.
#' @param args A `list` of arguments to the function call. The [`names`]
#'   attribute of `args` gives the argument names.
#' @param pkg Optional name of the package in which to search for the function
#'   if `what` is a character string.
#'
#' @return The result of the (evaluated) function call.
#'
#' @keywords internal
#' @export
do_call <- function(what, args, pkg = NULL) {
  call <- ""
  if (length(args)) {
    if (!is.list(args)) {
      rlang::abort("'args' must be a list.")
    }
    fun_args <- names(args)
    if (is.null(fun_args)) {
      fun_args <- rep("", length(args))
    } else {
      nzc <- nzchar(fun_args)
      fun_args[nzc] <- paste0("`", fun_args[nzc], "` = ")
    }
    names(args) <- paste0(".x", seq_along(args))
    call <- paste0(fun_args, names(args), collapse = ",")
  } else {
    args <- list()
  }
  if (is.function(what)) {
    args$.fun <- what
    what <- ".fun"
  } else {
    what <- paste0("`", as_one_character(what), "`")
    if (!is.null(pkg)) {
      what <- paste0(as_one_character(pkg), "::", what)
    }
  }
  call <- paste0(what, "(", call, ")")
  eval2(call, envir = args, enclos = parent.frame())
}

# like 'eval' but parses characters before evaluation
eval2 <- function(expr, envir = parent.frame(), ...) {
  if (is.character(expr)) {
    expr <- parse(text = expr)
  }
  eval(expr, envir, ...)
}

# coerce `x` to a single character string
as_one_character <- function(x, allow_na = FALSE,
                             call = rlang::caller_env()) {
  s <- substitute(x)
  x <- as.character(x)
  if (length(x) != 1L || anyNA(x) && !allow_na) {
    s <- deparse_combine(s, max_char = 100L)
    rlang::abort(paste0("Cannot coerce '", s,
                        "' to a single character value."), call = call)
  }
  x
}

# Evaluates `expr`, in which projpred calls the exported function(s) `from`
# (names without a namespace, also of S3 methods). An error of rlang::abort()
# whose call is a call of `from` (for example `projpred::get_refmodel()`), or
# an error of abort_no_call(), is given again with the call of the frame
# `call`, so that errors about user input name the function that the user
# called. The new error keeps the classes and the message parts of the old
# one.
with_error_call <- function(expr, from = character(),
                            call = rlang::caller_env()) {
  force(call)
  withCallingHandlers(expr, rlang_error = function(e) {
    relabel <- if (is.call(e$call)) {
      isTRUE(rlang::call_name(e$call) %in% from)
    } else {
      is.null(e$call) && inherits(e, "projpred_no_call")
    }
    if (relabel) {
      rlang::abort(
        e$message,
        class = setdiff(class(e), c("rlang_error", "error", "condition")),
        call = call, body = e$body, footer = e$footer, parent = e$parent
      )
    }
  })
}

# An error about user input in a function that cannot know the function that
# the user called (for example a function of the reference model object or a
# submodel fitter). The error has no call; with_error_call() in the exported
# function gives it the call of that function. with_error_call() relabels only
# errors with the class `projpred_no_call`, so that foreign errors without a
# call (for example from a user-supplied function) keep their form.
abort_no_call <- function(message) {
  rlang::abort(message, class = "projpred_no_call", call = NULL)
}

# The frame of the innermost call of get_refmodel() (also with a namespace, as
# `projpred::get_refmodel()`) on the call stack, or `NULL`.
get_refmodel_frame <- function() {
  calls <- sys.calls()
  for (i in rev(seq_along(calls))) {
    nm <- tryCatch(rlang::call_name(calls[[i]]), error = function(e) NULL)
    if (identical(nm, "get_refmodel")) {
      return(sys.frame(i))
    }
  }
  return(NULL)
}

# Stops if `alpha` (one minus the coverage of the uncertainty intervals) is not
# a single number larger than 0 and smaller than 1. The bounds of
# rlang::check_number_decimal() are closed, so the range has its own check.
check_alpha <- function(alpha, call = rlang::caller_env()) {
  rlang::check_number_decimal(alpha, call = call)
  if (alpha <= 0 || alpha >= 1) {
    rlang::abort(paste0("`alpha` must be a number larger than 0 and smaller ",
                        "than 1, not the number ", format(alpha, digits = 15),
                        "."),
                 call = call)
  }
  return(invisible(NULL))
}

# Stops if `x` is not `NULL` or a single finite number larger than 0 (the
# bounds of rlang::check_number_decimal() are closed).
check_positive_or_null <- function(x, arg = rlang::caller_arg(x),
                                   call = rlang::caller_env()) {
  if (is.null(x) ||
      (is.numeric(x) && length(x) == 1 && is.finite(x) && x > 0)) {
    return(invisible(NULL))
  }
  rlang::stop_input_type(x, "a number larger than 0", allow_null = TRUE,
                         arg = arg, call = call)
}

# Stops if `seed` is not `NA` or a single number that set.seed() accepts (an
# integer after truncation).
check_seed <- function(seed, arg = rlang::caller_arg(seed),
                       call = rlang::caller_env()) {
  int_max <- as.double(.Machine$integer.max)
  rlang::check_number_decimal(seed, min = -int_max, max = int_max,
                              allow_na = TRUE, arg = arg, call = call)
  return(invisible(NULL))
}

# Stops if `verbose` is not `TRUE`, `FALSE` or a single whole number larger
# than or equal to 0.
check_verbose <- function(verbose, arg = rlang::caller_arg(verbose),
                          call = rlang::caller_env()) {
  ok <- rlang::is_bool(verbose) ||
    (is.numeric(verbose) && length(verbose) == 1 && !is.na(verbose) &&
       is.finite(verbose) && verbose >= 0 && verbose == round(verbose))
  if (!ok) {
    rlang::stop_input_type(
      verbose,
      c("`TRUE`", "`FALSE`", "a whole number larger than or equal to 0"),
      arg = arg, call = call
    )
  }
  return(invisible(NULL))
}

# Stops if an argument is not `NULL` or a function. `args` is a named list of
# the argument values.
check_functions_or_null <- function(args, call = rlang::caller_env()) {
  for (arg_nm in names(args)) {
    if (!is.null(args[[arg_nm]]) && !is.function(args[[arg_nm]])) {
      rlang::stop_input_type(args[[arg_nm]], "a function", allow_null = TRUE,
                             arg = arg_nm, call = call)
    }
  }
  return(invisible(NULL))
}

# Stops if `filter_nterms` of the proj_*() functions is not `NULL` or a vector
# of whole numbers larger than or equal to 0.
check_filter_nterms <- function(filter_nterms, call = rlang::caller_env()) {
  if (is.null(filter_nterms)) {
    return(invisible(NULL))
  }
  if (!is.numeric(filter_nterms) || length(filter_nterms) == 0 ||
      anyNA(filter_nterms) || any(filter_nterms < 0) ||
      any(filter_nterms != round(filter_nterms))) {
    rlang::stop_input_type(
      filter_nterms, "a vector of whole numbers larger than or equal to 0",
      allow_null = TRUE, call = call
    )
  }
  return(invisible(NULL))
}

# combine deparse lines into one string
deparse_combine <- function(x, max_char = NULL) {
  out <- paste0(deparse(x), collapse = "")
  if (isTRUE(max_char > 0)) {
    out <- substr(out, 1L, max_char)
  }
  out
}

# `R CMD check` throws a note when using <package>:::<function>() (for accessing
# <function> which is not exported by its <package>). Of course, usage of
# non-exported functions should be avoided, but sometimes there's no way around
# that. Thus, with the following helper operator, it is possible to redefine
# such functions here in projpred:
`%:::%` <- function(pkg, fun) {
  # Note: `utils::getFromNamespace(fun, pkg)` could probably be used, too (but
  # its documentation is unclear about the inheritance from parent
  # environments).
  get(fun, envir = asNamespace(pkg), inherits = FALSE)
}

# Helper function to combine separate `list`s into a single `list`:
rbind2list <- function(x) {
  is_augeval <- any(sapply(x, function(x_i) {
    is.list(x_i) &&
      identical(names(x_i), c("mu", "lppd")) &&
      inherits(x_i$mu, "augvec")
  }))
  if (is_augeval) {
    mu_arr <- abind::abind(
      lapply(x, function(x_i) {
        augmat2arr(augvec2augmat(x_i$mu))
      }),
      along = 1
    )
    return(c(
      list(mu = augmat2augvec(arr2augmat(mu_arr))),
      rbind2list(lapply(x, "[", "lppd"))
    ))
  }
  binded_list <- as.list(do.call(rbind, lapply(x, function(x_i) {
    as.data.frame(x_i[setdiff(names(x_i), "oscale")])
  })))
  is_lateval_oscale <- any(sapply(x, function(x_i) {
    is.list(x_i) &&
      identical(names(x_i), c("mu", "lppd", "oscale"))
  }))
  if (is_lateval_oscale) {
    binded_list$oscale <- rbind2list(lapply(x, "[[", "oscale"))
  }
  return(binded_list)
}

cat_cls <- function(x) {
  cls <- paste0("`", class(x), "`")
  cat("Object of class", if (length(cls) > 1) "es" else "", " ",
      paste(cls, collapse = ", "), "\n\n", sep = "")
}

# Print out text via message() if `verbose = TRUE`:
verb_out <- function(..., verbose = TRUE) {
  if (verbose) {
    message(...)
  }
}

# Helper function intended for use in verbose messages:
txt_clust_draws <- function(clust_used, nprjdraws) {
  out <- paste0(nprjdraws, " ")
  if (clust_used) {
    out <- paste0(out, "cluster")
  } else {
    out <- paste0(out, "draw")
  }
  if (nprjdraws > 1) {
    out <- paste0(out, "s")
  }
  return(out)
}

# Ensure that stderr() is used for throwing an error, even while sink()-ing or
# capture.output()-ing with `type = "message"`:
throw_err <- function(e) {
  sink(type = "message")
  stop(e)
}

# Pastes the arguments in `...` and wraps the result to lines that fit the
# console width (stop(), warning() and message() do not wrap). Each code span
# (text in backticks) stays on one line, so the backticks must be balanced.
# `first_offset` is the number of characters that R prints before the first
# line, for example `nchar("! ")` for rlang::abort().
wrap_msg <- function(..., first_offset = 0L) {
  msg <- paste0(...)
  nbsp <- "\u00a0"
  spans <- gregexpr("`[^`]*`", msg)
  regmatches(msg, spans) <- lapply(regmatches(msg, spans), gsub,
                                   pattern = " ", replacement = nbsp,
                                   fixed = TRUE)
  msg <- strwrap(msg, initial = strrep(" ", first_offset))
  msg[1] <- substring(msg[1], first_offset + 1L)
  return(gsub(nbsp, " ", paste(msg, collapse = "\n"), fixed = TRUE))
}

# A wrapper for capture.output() with `type = "message"`, but throwing error
# messages appropriately (i.e., only messages and warnings are captured).
# Messages and warnings are taken by calling handlers, which run before the
# handlers of the caller and of a future worker, and are written to the message
# stream in the format of `options(warn = 1)`. So the result is the same in the
# main R session and on a parallel worker. Text that is written directly to the
# message stream is captured as well.
# Note: This function should only be used to filter out messages or warnings
# (not to make downstream code dependent on catched messages or warnings), see
# <https://github.com/stan-dev/loo/issues/227#issuecomment-1663499985>.
capt_mssgs_warns <- function(expr) {
  if (getOption("warn") == 0) {
    warn_orig <- options(warn = 1)
    on.exit(options(warn_orig))
  }
  mssgs_warns_capt <- utils::capture.output(
    withCallingHandlers(
      tryCatch(expr, error = throw_err),
      warning = function(w) {
        # With `warn >= 2` (the warning becomes an error) or without a muffle
        # restart, R handles the warning as usual:
        if (getOption("warn") >= 2 || is.null(findRestart("muffleWarning"))) {
          return()
        }
        # With `warn < 0`, R ignores warnings:
        if (getOption("warn") >= 0) {
          cat(format_warn_capt(w), file = stderr(), sep = "\n")
        }
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        if (is.null(findRestart("muffleMessage"))) {
          return()
        }
        cat(conditionMessage(m), file = stderr(), sep = "")
        invokeRestart("muffleMessage")
      }
    ),
    type = "message"
  )
  if (identical(Sys.getenv("RSTUDIO"), "1")) {
    # Some RStudio versions (observed in RStudio 2025.05.0+496) add special
    # characters/symbols, so remove them:
    mssgs_warns_capt <- gsub("\033[GHgh]{1}2?;?", "", mssgs_warns_capt)
  }
  mssgs_warns_capt <- setdiff(mssgs_warns_capt, "")
  return(mssgs_warns_capt)
}

# The text that R writes to the message stream for warning `w` with
# `options(warn = 1)`, as in R's C function vwarningcall_dflt() (without the
# truncation at `warning.length` and without the line of `showWarnCalls`). The
# header is not translated, so that the header patterns of the filters of the
# captured lines match in all languages:
format_warn_capt <- function(w) {
  msg <- conditionMessage(w)
  call <- conditionCall(w)
  if (is.null(call)) {
    return(paste("Warning:", msg))
  }
  dcall <- deparse(call, nlines = 1L)[1L]
  head <- sprintf("Warning in %s :", dcall)
  wd <- nchar(dcall, type = "width", allowNA = TRUE) +
    nchar(msg, type = "width", allowNA = TRUE)
  if (!is.na(wd) && 18 + wd <= 75) {
    return(paste(head, msg))
  }
  return(paste0(head, "\n  ", msg))
}

# Removes the header lines of the captured warnings whose message is on the
# next line (see format_warn_capt()). The call in the header can contain `:`
# (for example `pkg::fun()` or `1:n`). A one-line warning has " : " before its
# message, so it is kept, also if the message ends in " :". A header whose call
# contains " : " (for example in a string) is kept too:
rm_warn_headers <- function(mssgs_warns_capt) {
  return(grep("Warning in (?:(?! : ).)* :$", mssgs_warns_capt, value = TRUE,
              invert = TRUE, perl = TRUE))
}

# Cache of the parts of a projection that depend only on the reference model and
# on the predictor terms of the submodel (see proj_to_submodl()). varsel(),
# cv_varsel() and project() activate it for the duration of their call; nested
# calls share it (counted by `depth`), and the outermost call empties it at its
# exit. Each reference model gets its own store, identified by the environment
# of its `fetch_data()` function. Global option `projpred.proj_cache` (default
# `TRUE`) switches the cache off.
#
# The size of the cache is limited: a forward search with a validated search
# adds an entry for each candidate submodel of each fold, and most of these
# entries are not used again. Each store has two generations of entries
# (`cur` and `old`). When the entries added to all `cur` generations exceed
# global option `projpred.proj_cache_mb` (default 512, in units of 2^20 bytes
# as estimated by utils::object.size(); read at the outermost call), every
# `cur` generation becomes the `old` one and the previous `old` one is dropped.
# A hit in `old` moves the entry to `cur`, so the entries that each fold uses
# (the small submodels, for example) stay in the cache. Thus, the cache holds
# at most about twice the larger of this limit and the largest entry. The limit
# applies to each R process; forked parallel workers have their own copy of the
# cache.
proj_cache <- new.env(parent = emptyenv())
proj_cache$depth <- 0L
proj_cache$anchors <- list()
proj_cache$stores <- list()
proj_cache$bytes <- 0
proj_cache$limit <- 512 * 2^20

proj_cache_enter <- function(call = rlang::caller_env()) {
  if (proj_cache$depth == 0L && getOption("projpred.proj_cache", TRUE)) {
    limit_mb <- getOption("projpred.proj_cache_mb", 512)
    if (!is.numeric(limit_mb) || length(limit_mb) != 1 || is.na(limit_mb) ||
        limit_mb < 0) {
      rlang::abort(paste0(
        "Global option `projpred.proj_cache_mb` has to be a single ",
        "non-negative number."
      ), call = call)
    }
    proj_cache$limit <- limit_mb * 2^20
  }
  proj_cache$depth <- proj_cache$depth + 1L
  return(invisible())
}

proj_cache_exit <- function() {
  proj_cache$depth <- max(proj_cache$depth - 1L, 0L)
  if (proj_cache$depth == 0L) {
    proj_cache$anchors <- list()
    proj_cache$stores <- list()
    proj_cache$bytes <- 0
  }
  return(invisible())
}

# Whether `key` can be the name of an entry. `[[` and assign() make a symbol
# from the key, and a symbol has a limit of 10000 bytes, so long keys are not
# cached:
proj_cache_key_ok <- function(key) {
  nchar(key, type = "bytes") < 10000L
}

# The entry `key` of store `store`, or `NULL` if there is none:
proj_cache_get <- function(store, key) {
  if (!proj_cache_key_ok(key)) {
    return(NULL)
  }
  ent <- store$cur[[key]]
  if (!is.null(ent)) {
    return(ent$value)
  }
  ent <- store$old[[key]]
  if (is.null(ent)) {
    return(NULL)
  }
  rm(list = key, envir = store$old)
  proj_cache_add(store, key, ent)
  return(ent$value)
}

# Stores `value` as entry `key` of store `store`:
proj_cache_put <- function(store, key, value) {
  if (!proj_cache_key_ok(key)) {
    return(invisible())
  }
  proj_cache_add(store, key, list(value = value,
                                  bytes = as.numeric(utils::object.size(value))))
  return(invisible())
}

# Adds the entry `ent` (with elements `value` and `bytes`) to the `cur`
# generation of store `store`, after the change of generations if the limit
# would be exceeded:
proj_cache_add <- function(store, key, ent) {
  if (proj_cache$bytes + ent$bytes > proj_cache$limit) {
    for (st in proj_cache$stores) {
      st$old <- st$cur
      st$cur <- new.env(parent = emptyenv())
    }
    proj_cache$bytes <- 0
  }
  assign(key, ent, envir = store$cur)
  proj_cache$bytes <- proj_cache$bytes + ent$bytes
  return(invisible())
}

# The store of reference model `refmodel`, or `NULL` if the cache is not active.
# A store is an environment with the generations `cur` and `old` (see above):
proj_cache_store <- function(refmodel) {
  if (proj_cache$depth == 0L || !getOption("projpred.proj_cache", TRUE)) {
    return(NULL)
  }
  anchor <- environment(refmodel$fetch_data)
  if (!is.environment(anchor)) {
    return(NULL)
  }
  for (i in seq_along(proj_cache$anchors)) {
    if (identical(proj_cache$anchors[[i]], anchor)) {
      return(proj_cache$stores[[i]])
    }
  }
  store <- new.env(parent = emptyenv())
  store$cur <- new.env(parent = emptyenv())
  store$old <- new.env(parent = emptyenv())
  proj_cache$anchors <- c(proj_cache$anchors, list(anchor))
  proj_cache$stores <- c(proj_cache$stores, list(store))
  return(store)
}

# Like capt_mssgs_warns(), but collects the messages and warnings by condition
# handlers. Faster, but does not capture text that is written directly to the
# message stream, so use it only for fitters that throw R conditions.
capt_conds <- function(expr) {
  capt <- character()
  withCallingHandlers(
    expr,
    warning = function(w) {
      capt <<- c(capt, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      capt <<- c(capt, sub("\n$", "", conditionMessage(m)))
      invokeRestart("muffleMessage")
    }
  )
  capt <- as.character(unlist(strsplit(capt, "\n", fixed = TRUE)))
  return(setdiff(capt, ""))
}

# Parse the argument containing the observation weights (`wobs` or `weights`)
# for the <family_object>$ppd() functions used by proj_predict():
parse_wobs_ppd <- function(wobs, n_obs) {
  if (length(wobs) == 0) {
    wobs <- rep(1, n_obs)
  } else if (length(wobs) == 1) {
    wobs <- rep(wobs, n_obs)
  } else if (length(wobs) != n_obs) {
    stop("Argument `wobs` needs to be of length 0, 1, or the number of ",
         "observations.")
  }
  if (!all(wobs == 1) && getOption("projpred.warn_wobs_ppd", TRUE)) {
    warning("Currently, proj_predict() ignores observation weights not equal ",
            "to `1`.")
  }
  return(wobs)
}

# Constructs all possible permutations of a single interaction term `ia` (given
# as a single character string):
all_ia_perms <- function(ia, is_split = FALSE) {
  if (is_split) {
    ia_split <- ia
  } else {
    ia_split <- strsplit(ia, ":")[[1]]
  }
  ia_perms_split <- matrix(ia_split[perm_idxs(length(ia_split))],
                           ncol = length(ia_split))
  return(unlist(
    apply(ia_perms_split, 1, paste, collapse = ":", simplify = FALSE)
  ))
}

# All permutations of `seq_len(n)` as the rows of a matrix, in lexicographic
# order (a matrix with one row and no columns for `n = 0`).
perm_idxs <- function(n) {
  if (n <= 1L) {
    return(matrix(seq_len(n), nrow = 1L, ncol = n))
  }
  sub_perms <- perm_idxs(n - 1L)
  return(do.call(rbind, lapply(seq_len(n), function(i) {
    cbind(i, matrix(seq_len(n)[-i][sub_perms], ncol = n - 1L),
          deparse.level = 0)
  })))
}

# Reorders the main-effect terms involved in a single interaction term `ia`
# (given as a single character string) such that it matches a corresponding
# interaction term in a character vector `y` (e.g., `a:b` is considered to be
# the same as `b:a`):
reorder_ia <- function(ia, y) {
  ia_perms <- all_ia_perms(ia)
  ia_reordered <- intersect(ia_perms, y)
  if (length(ia_reordered) == 0) {
    ia_reordered <- NA_character_
  } else if (length(ia_reordered) > 1) {
    stop("Unexpected length of `ia_reordered`. Please notify the package ",
         "maintainer.")
  }
  return(ia_reordered)
}

# For each interaction term in a character vector `x`, this function reorders
# the main-effect terms involved in it such that the reordered interaction term
# matches a corresponding interaction term in a character vector `y` (e.g.,
# `a:b` is considered to be the same as `b:a`):
reorder_ias <- function(x, y) {
  ia_idxs <- grep(":", x)
  ia_idxs <- ia_idxs[!x[ia_idxs] %in% y]
  for (ia_idx in ia_idxs) {
    x[ia_idx] <- reorder_ia(x[ia_idx], y)
  }
  return(x)
}

# Retrieves an element (with name given in argument `nm`) that is duplicated
# across the elements of a `list`, typically a `list` of `submodl`s:
element_unq <- function(list_obj, nm) {
  if (getOption("projpred.additional_checks", FALSE)) {
    el_unq <- unique(unlist(lapply(list_obj, "[[", nm)))
    stopifnot(length(el_unq) == 1)
  } else {
    el_unq <- list_obj[[1]][[nm]]
  }
  return(el_unq)
}

# Returns `fun` with a new enclosing environment that holds only the objects
# `nms` of `env` (its parent is `topenv(env)`, here the projpred namespace). A
# parallel backend then serializes these objects together with `fun`, not the
# whole `env`. `nms` must list every free variable of `fun` that is a local
# of `env`; a missing name is looked up in the namespace instead (test
# "the object lists of the loop functions ..." in test_parallel.R).
fun_with_objs <- function(fun, nms, env = parent.frame()) {
  environment(fun) <- list2env(mget(nms, envir = env, inherits = FALSE),
                               parent = topenv(env))
  return(fun)
}

# `refmodel` without `mu_offs` and `eta` if they are identical to `mu`
# (`mu_offs` without offsets, `eta` with the identity link). In memory, these
# are often one matrix, but a serialized reference model holds a copy of each.
# Element `draws_same_as_mu` names the removed elements.
refmodel_drop_dup_draws <- function(refmodel) {
  if (is.null(refmodel$mu)) {
    return(refmodel)
  }
  same <- c(mu_offs = identical(refmodel$mu_offs, refmodel$mu),
            eta = identical(refmodel$eta, refmodel$mu))
  for (nm in names(same)[same]) {
    refmodel[nm] <- list(NULL)
  }
  refmodel["draws_same_as_mu"] <- list(names(same)[same])
  return(refmodel)
}

# `refmodel` with the elements that refmodel_drop_dup_draws() removed. Other
# reference models stay as they are.
refmodel_restore_draws <- function(refmodel) {
  for (nm in refmodel$draws_same_as_mu) {
    refmodel[[nm]] <- refmodel$mu
  }
  refmodel["draws_same_as_mu"] <- NULL
  return(refmodel)
}

# The objects of the init_refmodel() environment that mu_fun() and
# fetch_data() of a reference model use (see refmodel_for_folds()):
refmodel_fun_objs <- c("data", "family", "proj_predfun",
                       "proj_predfun_is_subprd", "dbl_bar_dummies")

# A copy of `refmodel` for the parallel CV folds (one_obs() in loo_varsel();
# one_fold() in kfold_varsel(), for the full-data reference model and for the
# reference models of the folds). The folds use the data, the draws, `family`,
# `div_minimizer`, mu_fun() and fetch_data() of the reference model, but not
# the reference model fit, its fold fits (`cvfits`), and the functions that
# need the fit (ref_predfun(), extract_model_data(), cvfun(), cvrefbuilder();
# kfold_varsel() calls ref_predfun() before the parallel loop). Without the
# copy, the workers get the fit and load the packages that it needs (e.g.,
# brms or rstanarm), which takes seconds and memory. The copy has `NULL` for the fits and
# not_in_folds() for these functions. mu_fun() and fetch_data() of
# init_refmodel() share an environment that also holds the fit, so they get
# an environment with only the objects that they use. Other mu_fun() and
# fetch_data() functions stay as they are. With `formula_env`, the formula of
# the copy gets a small environment (see formula_for_folds(); for the
# reference model of a K-fold fold). The copy has `mu_offs` and `eta` only if
# they differ from `mu` (see refmodel_drop_dup_draws()); the fold functions
# restore them.
refmodel_for_folds <- function(refmodel, formula_env = NULL) {
  # The functions of `family` (e.g., the response-scale functions of the
  # latent projection, or family functions from other packages) and functions
  # of the user (e.g., a custom `proj_predfun`) keep their environments. If
  # these hold the fit (e.g., the `latent_ilink` of brms 2.24.0 for the
  # cumulative family), the workers get it through them. (Without
  # `formula_env`, the environment of the formula also stays as it is.)
  out <- refmodel
  out["fit"] <- list(NULL)
  out["cvfits"] <- list(NULL)
  for (nm in intersect(c("ref_predfun", "extract_model_data", "cvfun",
                         "cvrefbuilder"), names(out))) {
    out[[nm]] <- not_in_folds
  }
  env <- environment(refmodel$mu_fun)
  if (is.environment(env) &&
      identical(environment(refmodel$fetch_data), env) &&
      all(vapply(refmodel_fun_objs, exists, logical(1), envir = env,
                 inherits = FALSE))) {
    env_new <- list2env(mget(refmodel_fun_objs, envir = env, inherits = FALSE),
                        parent = topenv(env))
    # The data can have formula attributes (e.g., "terms" and "formula" for
    # rstanarm::stan_gamm4()) with the environment of the model fitting, which
    # can hold the fit. projpred does not use these attributes, so give them
    # the environment of the reference model formula:
    for (anm in names(attributes(env_new$data))) {
      if (inherits(attr(env_new$data, anm), "formula")) {
        environment(attr(env_new$data, anm)) <- environment(refmodel$formula)
      }
    }
    environment(out$mu_fun) <- env_new
    environment(out$fetch_data) <- env_new
  }
  if (!is.null(formula_env)) {
    out$formula <- formula_for_folds(out$formula,
                                     data_nms = names(out$fetch_data(obs = 1L)),
                                     env_parent = formula_env)
  }
  return(refmodel_drop_dup_draws(out))
}

# The formula of the reference model of a K-fold fold can have the environment
# of the refit call (e.g., of rstanarm::kfold(), if the call of the fit has
# the formula as an expression). That environment can hold the fits, and its
# ancestors can be the namespace of the package of the fit. This function
# returns `formula` with a new environment that holds only the objects that
# the formula uses from the old environment and its ancestors, up to the first
# namespace or the global environment (without the names of the data columns
# `data_nms`, which the data provides). The parent of the new environment is
# `env_parent` (the environment of the full-data formula). So a name that the
# old environment found only in a namespace among its ancestors (e.g., a
# function of the package of the fit that is not exported) is looked up from
# `env_parent` instead. A formula whose environment is a namespace, the
# global, the base or the empty environment, or `env_parent` stays as it is.
formula_for_folds <- function(formula, data_nms, env_parent) {
  is_top <- function(env) {
    isNamespace(env) || identical(env, globalenv()) ||
      identical(env, baseenv()) || identical(env, emptyenv())
  }
  env <- environment(formula)
  if (!is.environment(env) || is_top(env) || identical(env, env_parent)) {
    return(formula)
  }
  nms <- setdiff(all.names(formula, unique = TRUE), data_nms)
  objs <- list()
  while (!is_top(env) && !identical(env, env_parent)) {
    for (nm in setdiff(nms, names(objs))) {
      if (exists(nm, envir = env, inherits = FALSE)) {
        # A function argument without a value gives an error here; the
        # formula cannot use it:
        obj <- tryCatch(list(get(nm, envir = env, inherits = FALSE)),
                        error = function(e) NULL)
        if (!is.null(obj)) {
          objs[nm] <- obj
        }
      }
    }
    env <- parent.env(env)
  }
  environment(formula) <- list2env(objs, parent = env_parent)
  return(formula)
}

not_in_folds <- function(...) {
  stop("This function of the reference model is not available in the ",
       "parallel CV folds.")
}

use_progressr <- function() {
  getOption("projpred.use_progressr",
            requireNamespace("progressr", quietly = TRUE) && interactive())
}

# State of the parallelization within this R session: whether par_backend()
# has warned (`warned`), and the workers that par_check_workers() checked last
# (`key_checked`).
par_state <- new.env(parent = emptyenv())

# The backend of the parallel loops (CV folds, projected draws): "future" if
# the plan of the future package is not sequential, otherwise `NULL` with a
# warning (the caller then runs sequentially). With `warn_once = TRUE`, the
# warning comes only once per R session (for the loops over the projected
# draws, which run many times).
par_backend <- function(warn_once = FALSE) {
  if (par_has_workers()) {
    return("future")
  }
  has_future <- requireNamespace("future", quietly = TRUE)
  if (!warn_once || !isTRUE(par_state$warned)) {
    if (warn_once) {
      par_state$warned <- TRUE
    }
    warning(
      "A parallel run was requested, but there are no parallel workers, so ",
      "running sequentially. ",
      if (!has_future) "Install the future package. ",
      "Set up workers with, e.g., ",
      "`future::plan(future.mirai::mirai_multisession, workers = 4)` or ",
      "`future::plan(future::multisession, workers = 4)` (see section ",
      "\"Parallelization\" in `?projpred`)."
    )
  }
  return(NULL)
}

# Whether the plan of the future package has parallel workers (as
# par_backend(), but without the warning; for loops that can also run in this R
# session without a change of the results):
par_has_workers <- function() {
  requireNamespace("future", quietly = TRUE) &&
    !inherits(future::plan(), "sequential")
}

# Applies `.FUN` to the elements of `.X` on the parallel workers and returns
# the results in a list, as lapply() (but without the names of `.X`). The
# arguments in `...` go to each call of `.FUN`. `.backend` is the value of
# par_backend(): `NULL` if there are no workers.
#
# The elements are split into consecutive chunks (by default one per worker;
# global option `projpred.parallel_chunks_per_worker`), and each chunk is one
# task (see par_chunk()). A task gets `.FUN`, the arguments in `...`, and the
# elements of its chunk, but no other object of the calling functions. `.FUN`
# goes to the workers with its enclosing environment, so keep that environment
# small (see fun_with_objs()).
#
# With `.rng = TRUE`, each element gets its own L'Ecuyer-CMRG stream, made
# here from the RNG of this R session. So the results depend neither on the
# plan of the future package nor on the number of workers or chunks. Without
# a backend (`.backend = NULL`), the elements run as one task in this R
# session, which gives the same results as the workers.
#
# The workers get the global options of projpred (an unset
# `projpred.mo_monotone` as `NA`), except those of the
# parallelization (so the workers run their loops sequentially), the global
# options `contrasts` and `na.action`, which the submodel fits use, and the
# objects of the global environment that the tasks need (see par_globals()).
#
# With `.progress = TRUE`, the tasks signal one progressr update per element
# (if use_progressr()). An error in a task stops the call; the tasks that did
# not finish are canceled.
par_lapply <- function(.X, .FUN, ..., .backend, .rng = FALSE,
                       .progress = FALSE) {
  n <- length(.X)
  if (n == 0L) {
    return(list())
  }
  opts <- options()
  opts <- opts[grepl("^projpred\\.", names(opts)) |
                 names(opts) %in% c("contrasts", "na.action")]
  opts_prll <- c("projpred.parallel_proj_trigger", "projpred.parallel_cv")
  opts[opts_prll] <- list(NULL)
  # If projpred.mo_monotone is not set, send its default `NA` (see
  # mo_monotone_opt()), so that a worker does not use the value of its own R
  # session:
  if (is.null(opts[["projpred.mo_monotone"]])) {
    opts["projpred.mo_monotone"] <- list(NA)
  }
  # (`projpred.par_worker` is internal: only the futures below get it.)
  opts["projpred.par_worker"] <- list(NULL)
  seeds <- if (.rng) par_rng_streams(n)
  task <- list(fun = .FUN, args = list(...), opts = opts)
  if (is.null(.backend)) {
    # This R session has the objects of its global environment:
    return(par_chunk(list(xs = .X, seeds = seeds), task))
  }
  task$globs <- par_globals(list(.FUN, list(...), .X))
  # The workers signal the fallbacks of the monotonic projection for the
  # record of this R session (see mo_smooth_fallback()):
  task$opts["projpred.par_worker"] <- list(TRUE)
  par_check_workers()
  n_chunks <- as.integer(max(1, min(
    n, future::nbrOfWorkers() *
      getOption("projpred.parallel_chunks_per_worker", 1L)
  )))
  chunks <- lapply(parallel::splitIndices(n, n_chunks), function(idxs) {
    list(xs = .X[idxs], seeds = seeds[idxs])
  })
  if (.progress && use_progressr()) {
    task$progress <- progressr::progressor(n)
  }
  done <- FALSE
  futs <- list()
  on.exit(if (!done) future::cancel(futs), add = TRUE)
  # The globals are given by name, so future does not search for them (and
  # the futures do not hold the frames of the calling functions). The workers
  # load projpred when they get par_chunk(). It goes inside `task`: as a
  # global of its own, future does not send it if it finds it on the search
  # path (as with pkgload::load_all()), and then the workers need it there.
  task$run <- par_chunk
  for (chunk in chunks) {
    futs <- c(futs, list(future::future(
      task$run(chunk, task),
      globals = list(chunk = chunk, task = task),
      seed = NULL, envir = baseenv()
    )))
  }
  # future relays the conditions of the workers here. The fallbacks of the
  # monotonic projection (see mo_smooth_fallback()) go into the record of
  # this R session:
  res <- withCallingHandlers(
    future::value(futs),
    projpred_mo_fallback = function(cond) mo_fallback_record(cond$rhs)
  )
  done <- TRUE
  return(do.call(c, unname(res)))
}

# The objects of the global environment that the workers need for the objects
# in the list `objs` (the function, the arguments and the elements of
# par_lapply()). A function goes to a worker with its environment, but a
# function of the global environment (e.g., a function of a custom reference
# model that is defined in a script, also inside local() or another function
# of the script) goes without the objects of the global environment that it
# uses. So for each such function in `objs` (see
# global_closures()), the globals package finds these objects from the code
# of the function (also the objects that these use). This does not find
# objects whose names the code builds at run time (e.g., in get()); global
# option `projpred.export_to_workers` can name such objects. With that option
# set to `FALSE`, the workers get no objects of the global environment.
par_globals <- function(objs) {
  nms <- getOption("projpred.export_to_workers", character())
  if (isFALSE(nms)) {
    return(list())
  }
  if (!is.character(nms)) {
    stop("Global option `projpred.export_to_workers` must be a character ",
         "vector or `FALSE`.")
  }
  genv <- globalenv()
  # (Without the globals package, only the option gives objects.)
  if (requireNamespace("globals", quietly = TRUE)) {
    for (fun in global_closures(objs)) {
      globs <- globals::cleanup(globals::globalsOf(
        fun, envir = environment(fun), recursive = TRUE, mustExist = FALSE
      ))
      where <- attr(globs, "where")
      nms <- c(nms, Filter(function(nm) identical(where[[nm]], genv),
                           names(globs)))
    }
  }
  # The tasks set the RNG state themselves:
  return(mget(setdiff(unique(nms), ".Random.seed"), envir = genv))
}

# The functions that `x` reaches through list elements and through the
# environments of functions (with their parent environments, up to a
# namespace or the global environment) and whose environment is the global
# environment or has it as an ancestor before any namespace. Environments
# that are stored as objects (e.g., R6 objects) are not searched, and active
# bindings are not read. The search reads the objects of the environments of
# functions, so it evaluates function arguments that were not evaluated yet.
global_closures <- function(x) {
  genv <- globalenv()
  seen <- list()
  out <- list()
  is_top <- function(env) {
    isNamespace(env) || identical(env, genv) || identical(env, baseenv()) ||
      identical(env, emptyenv()) || !is.null(attr(env, "name"))
  }
  walk_env <- function(env, depth) {
    if (is_top(env) || any(vapply(seen, identical, logical(1), env))) {
      return(invisible())
    }
    seen[[length(seen) + 1L]] <<- env
    for (nm in setdiff(ls(env, all.names = TRUE), "...")) {
      if (bindingIsActive(nm, env)) {
        next
      }
      # An argument without a value gives an error here:
      obj <- tryCatch(list(get(nm, envir = env, inherits = FALSE)),
                      error = function(e) NULL)
      if (!is.null(obj)) {
        walk(obj[[1]], depth + 1L)
      }
    }
    walk_env(parent.env(env), depth + 1L)
  }
  walk <- function(x, depth) {
    if (depth > 20L || isS4(x)) {
      return(invisible())
    }
    if (is.function(x)) {
      env <- environment(x)
      if (is.null(env)) {
        return(invisible())
      }
      if (identical(topenv(env), genv)) {
        out[[length(out) + 1L]] <<- x
      }
      walk_env(env, depth + 1L)
    } else if (is.list(x)) {
      for (el in x) {
        walk(el, depth + 1L)
      }
    }
    return(invisible())
  }
  walk(x, 0L)
  return(unique(out))
}

# One task of par_lapply(): applies `.task$fun` to the elements `.chunk$xs`,
# with the arguments `.task$args`, the global options `.task$opts`, the
# objects `.task$globs` in the global environment, and the RNG stream
# `.chunk$seeds[[j]]` for element `j` (if there are streams). Afterwards, the
# options, the global environment and the RNG state of the worker are as
# before.
par_chunk <- function(.chunk, .task) {
  opts_old <- options(.task$opts)
  on.exit(options(opts_old))
  genv <- globalenv()
  if (length(.task$globs) > 0) {
    nms <- names(.task$globs)
    nms_new <- setdiff(nms, ls(genv, all.names = TRUE))
    globs_old <- mget(setdiff(nms, nms_new), envir = genv, inherits = FALSE)
    on.exit({
      rm(list = intersect(nms_new, ls(genv, all.names = TRUE)), envir = genv)
      list2env(globs_old, envir = genv)
    }, add = TRUE)
    list2env(.task$globs, envir = genv)
  }
  if (!is.null(.chunk$seeds)) {
    seed_old <- get0(".Random.seed", envir = genv, inherits = FALSE)
    on.exit({
      if (is.null(seed_old)) {
        rm(list = ".Random.seed", envir = genv)
      } else {
        assign(".Random.seed", seed_old, envir = genv)
      }
    }, add = TRUE)
  }
  lapply(seq_along(.chunk$xs), function(j) {
    if (!is.null(.chunk$seeds)) {
      assign(".Random.seed", .chunk$seeds[[j]], envir = genv)
    }
    out <- do_call(.task$fun, c(list(.chunk$xs[[j]]), .task$args))
    if (!is.null(.task$progress)) {
      .task$progress()
    }
    out
  })
}

# `n` consecutive L'Ecuyer-CMRG streams (see parallel::nextRNGStream()). The
# first one starts at a seed drawn from the RNG of this R session:
par_rng_streams <- function(n) {
  seed <- c(10407L, sample.int(.Machine$integer.max, 6L))
  seeds <- vector("list", n)
  for (i in seq_len(n)) {
    seeds[[i]] <- seed
    seed <- parallel::nextRNGStream(seed)
  }
  return(seeds)
}

# lapply() over `seq_len(n)` in this R session, with the RNG streams that
# par_lapply() gives to its elements with `.rng = TRUE` (so a sequential loop
# gives the results of the parallel one). Afterwards, the RNG state is the one
# after the draw for the streams.
seq_lapply_rng <- function(n, fun) {
  if (n == 0L) {
    return(list())
  }
  par_chunk(list(xs = seq_len(n), seeds = par_rng_streams(n)),
            list(fun = fun, args = list()))
}

# Calls `.fun` with the arguments in the list `.args` and in `...` (for
# par_lapply() over a list of argument lists):
call_with_args <- function(.args, .fun, ...) {
  do_call(.fun, c(.args, list(...)))
}

# Stops if a worker of the future plan does not load the projpred of this R
# session (same version, same path). The functions of the tasks have the
# projpred namespace as an ancestor of their environments, so a worker uses
# the functions of the projpred that it loads. By default, this is the installed
# projpred, also if this R session uses pkgload::load_all(). One task does the
# check, on one worker, and only if the workers or the projpred of this R
# session changed since the last check.
par_check_workers <- function() {
  info_fun <- function() {
    tryCatch(
      c(as.character(getNamespaceVersion("projpred")),
        normalizePath(getNamespaceInfo("projpred", "path"), mustWork = FALSE)),
      error = function(e) c(NA_character_, conditionMessage(e))
    )
  }
  info_main <- unname(info_fun())
  key <- list(class(future::plan()), future::nbrOfWorkers(), info_main)
  if (identical(par_state$key_checked, key)) {
    return(invisible(TRUE))
  }
  par_state$key_checked <- NULL
  environment(info_fun) <- baseenv()
  info_wrk <- unname(future::value(future::future(
    info_fun(), globals = list(info_fun = info_fun), seed = NULL,
    envir = baseenv()
  )))
  if (is.na(info_wrk[1])) {
    stop("The parallel workers cannot load projpred: ", info_wrk[2])
  }
  if (!identical(info_wrk, info_main)) {
    stop("The parallel workers load projpred ", info_wrk[1], " from '",
         info_wrk[2], "', but this R session uses projpred ", info_main[1],
         " from '", info_main[2], "'. Set up the workers so that they load ",
         "the same projpred (see section \"Parallelization\" in `?projpred`).")
  }
  par_state$key_checked <- key
  return(invisible(TRUE))
}

# Square root of a variance estimate. A negative `x` that is numerically zero
# gives 0. A clearly negative `x` gives an error. Estimates from subsampled
# LOO-CV can be negative; for them, use `neg_to_zero = TRUE`. Then a clearly
# negative `x` gives 0 and a warning of class `projpred_negvar` (with element
# `stat`).
sqrt_cut0 <- function(x, neg_to_zero = FALSE, stat = NULL) {
  if (!is.na(x) && sign(x) == -1) {
    if (abs(x) < 1e3 * sqrt(.Machine$double.eps)) {
      x <- 0
    } else if (neg_to_zero) {
      warning(structure(
        class = c("projpred_negvar", "warning", "condition"),
        list(message = paste0("The variance estimate for `", stat, "` is ",
                              "negative (", format(x, digits = 3), "). The ",
                              "standard error is set to 0."),
             call = NULL, stat = stat)
      ))
      x <- 0
    } else {
      stop("Negative (and numerically non-zero) value used as input to ",
           "sqrt_cut0().")
    }
  }
  return(sqrt(x))
}

# Warns about each global option that was renamed or replaced in projpred 2.9.0
# and is set. These options have no effect any more.
warn_old_options <- function() {
  opts_new <- c(
    projpred.prll_cv = "global option `projpred.parallel_cv`",
    projpred.warn_prj_drawwise = "global option `projpred.warn_proj_drawwise`",
    projpred.check_conv = "global option `projpred.check_convergence`",
    projpred.prll_prj_trigger =
      "global option `projpred.parallel_proj_trigger`",
    projpred.extra_verbose = "argument `verbose`",
    projpred.verbose_project = "argument `verbose`"
  )
  for (opt in names(opts_new)) {
    if (!is.null(getOption(opt))) {
      warning("Global option `", opt, "` has no effect. Use ", opts_new[[opt]],
              " instead.", call. = FALSE)
    }
  }
  return(invisible(NULL))
}

# Stops if the `...` of function `fun` (a string) contain an argument that was
# removed. `nms` are the names of the arguments in `...`; this function does
# not take `...` itself, because R would match a name in them to its own
# arguments. `args_new` gives the replacement of each removed argument. As R
# did it for the removed argument, a unique prefix matches, too.
stop_defunct_args <- function(fun, args_new, nms,
                              call = rlang::caller_env()) {
  nms <- nms[!is.na(nms) & nzchar(nms)]
  used <- names(args_new)[pmatch(nms, names(args_new), duplicates.ok = TRUE)]
  used <- used[!is.na(used)]
  if (length(used) > 0) {
    rlang::abort(paste0("Argument `", used[1], "` of ", fun, " was removed. ",
                        "Use ", args_new[[used[1]]], " instead."), call = call)
  }
  return(invisible(NULL))
}

# The removed arguments of varsel() and cv_varsel() for the L1 search, with
# their replacements (for stop_defunct_args()).
args_search_control <- function() {
  nms <- c("lambda_min_ratio", "nlambda", "thresh")
  return(setNames(paste0("element `", nms, "` of argument `search_control`"),
                  nms))
}

# The removed arguments of project(), with their replacements (for
# stop_defunct_args()).
args_defunct_project <- function() {
  return(c(solution_terms = "argument `predictor_terms`"))
}

# The contrast matrices of the factor columns `vars` of `data` that have a
# `contrasts` attribute (for example, set by brms or by the user). The matrices
# are evaluated now, so a later change of `options("contrasts")` does not change
# them. Returns `NULL` if no such column has this attribute.
contrasts_from_data <- function(data, vars = names(data)) {
  nms <- intersect(vars, names(data))
  # contrasts() needs at least two levels:
  has_contr <- vapply(nms, function(nm) {
    is.factor(data[[nm]]) && nlevels(data[[nm]]) >= 2 &&
      !is.null(attr(data[[nm]], "contrasts"))
  }, logical(1))
  if (!any(has_contr)) {
    return(NULL)
  }
  return(lapply(setNames(nm = nms[has_contr]), function(nm) {
    ctr <- as.matrix(contrasts(data[[nm]]))
    rownames(ctr) <- levels(data[[nm]])
    ctr
  }))
}

# Removes the `contrasts` attributes of the columns of `data`. Fitters store the
# contrasts that they used and use them for new data, but new data with such an
# attribute give the warning "contrasts dropped from factor <name>".
strip_contrasts <- function(data) {
  if (!is.data.frame(data)) {
    return(data)
  }
  # One pass over the columns as a list: `[[.data.frame` for each column is
  # slow for data with many columns, and the projections call this often:
  has_contr <- !vapply(lapply(data, attr, which = "contrasts"), is.null,
                       logical(1), USE.NAMES = FALSE)
  for (j in which(has_contr)) {
    attr(data[[j]], "contrasts") <- NULL
  }
  return(data)
}

# Sets the contrast matrices `ctrs` (from contrasts_from_data()) as attribute
# `contrasts` of the factor columns of `data`, so that the submodel fitters use
# them. A column with other levels than its matrix, or with a level that no row
# has, keeps the default contrasts (model.frame() with `drop.unused.levels =
# TRUE` would drop the attribute with a warning).
set_contrasts <- function(data, ctrs) {
  if (length(ctrs) == 0 || !is.data.frame(data)) {
    return(data)
  }
  for (nm in intersect(names(ctrs), names(data))) {
    if (is.factor(data[[nm]]) &&
        identical(levels(data[[nm]]), rownames(ctrs[[nm]])) &&
        all(tabulate(data[[nm]], nbins = nlevels(data[[nm]])) > 0)) {
      attr(data[[nm]], "contrasts") <- ctrs[[nm]]
    }
  }
  return(data)
}

# The contrast matrices (see contrasts_from_data()) of the factors in the
# left-hand sides of the group-level terms of `random` (a formula such as
# `~ (1 + f | g)`), as set in `data`. The grouping variables are left out. A
# factor with a level that no row has is left out, because model.frame() with
# `drop.unused.levels = TRUE` drops its `contrasts` attribute.
re_contrasts <- function(data, random) {
  vars <- unlist(lapply(reformulas::findbars(random), function(bar) {
    all.vars(bar[[2]])
  }))
  vars <- Filter(function(nm) {
    x <- data[[nm]]
    !is.factor(x) || all(tabulate(x, nbins = nlevels(x)) > 0)
  }, intersect(unique(vars), names(data)))
  return(contrasts_from_data(data, vars = vars))
}

# Warns about the arguments in `...` that function `fun` (a string such as
# "ranking()") does not use. `fun_args` are the names of the arguments of `fun`.
# With `strict = TRUE`, `fun` ignores all arguments in `...` except those in
# `allowed`. With `strict = FALSE`, only a name close to one of `fun_args` (a
# misspelled argument) gives the warning, because `fun` can pass `...` to other
# functions (for example the submodel fitters). With `passes = FALSE`, the
# warning says that `fun` ignores the argument, not that it passes it on.
warn_unused_dots <- function(fun, fun_args, ..., allowed = character(),
                             strict = TRUE, passes = !strict) {
  n_dots <- ...length()
  if (n_dots == 0) {
    return(invisible(NULL))
  }
  nms <- ...names() %||% rep("", n_dots)
  nms[is.na(nms)] <- ""
  warn_unused_nms(fun, if (strict) c(fun_args, allowed) else fun_args,
                  nms[!nms %in% allowed], strict = strict, passes = passes)
}

# The part of warn_unused_dots() after the names `nms` of the unused arguments
# are known (`""` for an unnamed argument). `fun_args` are the names for the
# hints.
warn_unused_nms <- function(fun, fun_args, nms, strict = TRUE,
                            passes = !strict) {
  hints <- vapply(nms, close_arg, character(1),
                  fun_args = setdiff(fun_args, "..."), USE.NAMES = FALSE)
  if (!strict) {
    nms <- nms[!is.na(hints)]
    hints <- hints[!is.na(hints)]
  }
  if (length(nms) == 0) {
    return(invisible(NULL))
  }
  txt <- ifelse(nzchar(nms), paste0("`", nms, "`"), "an unnamed argument")
  txt <- paste0(txt, ifelse(is.na(hints), "",
                            paste0(" (did you mean `", hints, "`?)")))
  several <- length(nms) > 1
  if (passes) {
    it <- if (several) "them" else "it"
    warning(paste(txt, collapse = ", "), " ",
            if (several) "are not arguments" else "is not an argument",
            " of ", fun, ". ", fun, " passes ", it, " to other functions, ",
            "which can ignore ", it, ".", call. = FALSE)
  } else {
    warning(fun, " ignores ", if (several) "these arguments: ",
            paste(txt, collapse = ", "), ".", call. = FALSE)
  }
  return(invisible(NULL))
}

# The arguments `dots` (a list) of varsel(), cv_varsel() or project() without
# the arguments of the functions that make the reference model from `object`
# (see refmodel_args()), after get_refmodel() has used them. Otherwise they
# reach the internal functions and the submodel fitters: `formula` and `data`
# collide with the arguments of the fitters, and R matches `newdata` of
# brms::get_refmodel.brmsfit() to an argument of perf_eval(). Only exact names
# are removed, not prefixes. An argument of a get_refmodel() method or of
# extend_family() that is also an argument of the next function (`next_args`)
# stays; an argument of init_refmodel() (for example `cvfits`) does not.
dots_after_refmodel <- function(dots, object, next_args = character()) {
  nms <- names(dots) %||% rep("", length(dots))
  args_ref <- c(names(formals(init_refmodel)),
                setdiff(refmodel_args(object), next_args))
  return(dots[!nms %in% setdiff(args_ref, c("object", "..."))])
}

# The check of the names in `...` for proj_linpred() and proj_predict(): for an
# `object` with projections, these ignore `...`; otherwise, they pass `...` to
# project() (see check_dots_nms()). `nms` are the names of the `n_dots`
# arguments in `...` (this function does not take `...` itself, because R
# would match a name in them to its own arguments). Returns the checked names
# (see dots_checked()) and `fun_args`: proj_helper() also passes arguments of
# `fun` in the `...` of project(). `path` is "proj_linpred" or "proj_predict"
# (see internal_dots_funs()).
check_dots_pred <- function(fun, fun_args, object, nms, n_dots, path,
                            call = rlang::caller_env()) {
  if (inherits(object, "projection") || is_proj_list(object)) {
    nms <- nms %||% rep("", n_dots)
    nms[is.na(nms)] <- ""
    warn_unused_nms(fun, fun_args, setdiff(nms, dots_checked()))
    return(c(nms, fun_args))
  }
  stop_defunct_args("project()", args_defunct_project(), nms, call = call)
  stop_internal_dots(fun, nms, path, object, fun_args = fun_args,
                     pass_args = names(formals(project)), call = call)
  nms <- check_dots_nms(fun, nms, fun_args, object,
                        pass_args = names(formals(project)))
  return(c(nms, fun_args))
}

# The names in `...` that the functions on the call stack have checked already
# (see check_dots_nms()). Such a function has these names as the variable
# `projpred_dots_checked` in its frame. The functions that it calls get the
# same `...` (or a part of them) and must not check these names again: they do
# not know all functions that use `...`. A name that is not among them (for
# example in a call that the user wrote in an argument) is checked.
dots_checked <- function() {
  return(unique(unlist(lapply(sys.frames(), function(frame) {
    frame[["projpred_dots_checked"]]
  }))))
}

# The get_refmodel() method that S3 dispatch selects for `object` (also a
# method of another package, for example brms).
get_refmodel_method <- function(object) {
  for (cls in c(class(object), "default")) {
    method <- utils::getS3method("get_refmodel", cls, optional = TRUE)
    if (!is.null(method)) {
      return(method)
    }
  }
  return(get_refmodel.default)
}

# The functions that make the reference model from the fit `object`, in the
# order in which they get `...`: the get_refmodel() method for `object`,
# init_refmodel() and extend_family().
refmodel_funs <- function(object) {
  return(list(get_refmodel_method(object), init_refmodel, extend_family))
}

# The names of the arguments of refmodel_funs().
refmodel_args <- function(object) {
  nms <- unlist(lapply(refmodel_funs(object),
                       function(fun) names(formals(fun))))
  return(setdiff(unique(nms), c("object", "...")))
}

# How R matches the argument names `nms` of a call to the arguments `args` of
# the called function (the names of its formals, in their order). Returns a
# list: `used` (an exact name, or a prefix of one argument that is before `...`
# and that the call does not name exactly), `ambiguous` (a prefix of several
# such arguments, so R stops) and `cands` (these arguments).
match_args <- function(nms, args) {
  n_dots <- match("...", args, nomatch = length(args) + 1L)
  args_part <- setdiff(args[seq_len(n_dots - 1L)], nms)
  is_exact <- nms %in% setdiff(args, "...")
  cands <- lapply(nms, function(nm) args_part[startsWith(args_part, nm)])
  cands[is_exact] <- list(character())
  return(list(used = is_exact | lengths(cands) == 1L,
              ambiguous = lengths(cands) > 1L, cands = cands))
}

# The hint for an argument name that starts with "aug" (for example `augdat`
# or `augmented`).
aug_hint <- function() {
  paste0(
    "The augmented-data projection has no argument that turns it on. ",
    "projpred uses it by default for the ordinal and categorical families ",
    "that support it. For other models, see the `augdat_*` arguments in ",
    "`?extend_family`."
  )
}

# Checks the names `nms` of the arguments in `...` of the exported function
# `fun` (a string such as "varsel()") and warns about each name that has no
# effect. `fun_args` are the names of the arguments of `fun`; R has matched
# them already, so they are only used for the hints. `pass_args` are the names
# of the arguments (with "...") of the function that gets `...` from `fun` and
# matches them next. `object` is the argument `object` of `fun`:
# * A fit: `...` also go to the functions `ref_funs` that make the reference
#   model (the default is refmodel_funs()).
# * An object with a reference model (class `refmodel`, `vsel` or
#   `projection`): the arguments of these functions have no effect and give a
#   warning.
# With `fitters = TRUE`, `...` also go to the divergence minimizer, so the
# names of fitter_args_all() are known. A custom divergence minimizer or GLM
# fitter can use any name; then an unknown name gives a warning only if it is
# close to a known name (a misspelled argument).
# The names are matched as R does it (see match_args()). R stops later for a
# prefix of several argument names, unless the get_refmodel() method sets all
# but one of them itself; a name that starts with "aug" gets a warning that
# explains it. Not detected: a prefix of an argument that a
# get_refmodel() method sets itself in its init_refmodel() call (for example
# `form` for `formula`). Unnamed arguments are not checked.
# Returns the names: the caller assigns them to `projpred_dots_checked`, so
# that the functions that it calls do not check them again (see
# dots_checked()).
check_dots_nms <- function(fun, nms, fun_args, object, pass_args = character(),
                           ref_funs = NULL, fitters = TRUE) {
  nms_all <- unique(nms[!is.na(nms) & nzchar(nms)])
  if (length(nms_all) == 0) {
    return(nms_all)
  }
  nms <- setdiff(nms_all, dots_checked())
  if (length(nms) == 0) {
    return(nms_all)
  }
  hint_args <- setdiff(c(fun_args, pass_args), "...")
  has_ref <- inherits(object, c("refmodel", "vsel", "projection"))
  pass <- match_args(nms, pass_args)
  is_known <- pass$used | pass$ambiguous
  if (has_ref) {
    refmodel <- if (inherits(object, "refmodel")) object else object$refmodel
    ref_args <- refmodel_args(refmodel$fit)
    is_custom <- !uses_divmin(refmodel, c("divmin", "divmin_augdat"))
  } else {
    ref_args <- refmodel_args(object)
    hint_args <- c(hint_args, ref_args)
    for (ref_fun in ref_funs %||% refmodel_funs(object)) {
      ref <- match_args(nms, names(formals(ref_fun)))
      is_aug <- ref$ambiguous & !is_known &
        grepl("^aug", nms, ignore.case = TRUE)
      for (i in which(is_aug)) {
        warning(
          "`", nms[i], "` is not an argument of ", fun, ", but the start of ",
          "these argument names: ",
          paste0("`", ref$cands[[i]], "`", collapse = ", "),
          ". R stops if it cannot match `", nms[i], "` to one of them.",
          if (startsWith("augdat_", tolower(nms[i]))) paste0(" ", aug_hint()),
          call. = FALSE
        )
      }
      is_known <- is_known | ref$used | ref$ambiguous
    }
    is_custom <- any(nchar(nms) >= 3 & startsWith("div_minimizer", nms))
  }
  is_custom <- fitters && (is_custom || !isTRUE(
    getOption("projpred.glm_fitter", "fit_glm_ridge_callback") %in%
      c("fit_glm_ridge_callback", "fit_glm_callback")
  ))
  nms <- nms[!is_known]
  fitter_nms <- if (fitters) fitter_args_all() else character()
  # Arguments of the functions that make the reference model (also a prefix
  # of at least 3 characters), for an `object` that has a reference model:
  nms_ref <- character()
  if (has_ref) {
    is_prefix <- vapply(nms, function(nm) any(startsWith(ref_args, nm)),
                        logical(1), USE.NAMES = FALSE)
    nms_ref <- nms[nms %in% ref_args |
                     (is_prefix & nchar(nms) >= 3 & !nms %in% fitter_nms)]
  }
  if (length(nms_ref) > 0) {
    warning(
      fun, " ignores ", paste0("`", nms_ref, "`", collapse = ", "),
      ", because `object` has a reference model already. Use ",
      if (length(nms_ref) > 1) "them" else "it", " in the call of ",
      "get_refmodel() or init_refmodel() that makes the reference model.",
      call. = FALSE
    )
  }
  nms <- setdiff(nms, c(nms_ref, fitter_nms))
  # A prefix of an argument of the divergence minimizers or of the fitter
  # callbacks: R matches it only in the fits that call these functions with
  # `...`:
  if (fitters && !is_custom) {
    part <- match_args(nms, c(divmin_args_own(), "..."))
    is_part <- part$used | part$ambiguous
    for (i in which(is_part)) {
      cands <- part$cands[[i]]
      warning(
        fun, " can ignore `", nms[i], "`. Use ",
        if (length(cands) > 1) {
          "one of the full argument names "
        } else {
          "the full argument name "
        },
        paste0("`", cands, "`", collapse = ", "), ".", call. = FALSE
      )
    }
    nms <- nms[!is_part]
  }
  # Names that start with "aug":
  nms_aug <- character()
  if (!is_custom) {
    nms_aug <- grep("^aug", nms, ignore.case = TRUE, value = TRUE)
  }
  if (length(nms_aug) > 0) {
    warning(
      fun, " ignores ", if (length(nms_aug) > 1) "these arguments: ",
      paste0("`", nms_aug, "`", collapse = ", "), ". ", aug_hint(),
      call. = FALSE
    )
  }
  # Unknown names:
  warn_unused_nms(fun, hint_args, setdiff(nms, nms_aug), strict = !is_custom,
                  passes = is_custom)
  return(nms_all)
}

# The names of the internal functions that get the `...` of an exported
# function on the way to the divergence minimizer. `path` is "varsel",
# "cv_varsel" or "project"; "proj_linpred" and "proj_predict" are the path of
# project() with the functions of proj_helper(). A function with `...` that is
# added to one of these paths must be added here (a test checks the calls with
# `...` in these functions).
internal_dots_funs <- function(path) {
  funs <- c("perf_eval", "proj_to_submodl")
  if (path %in% c("varsel", "cv_varsel")) {
    # (search_forward() passes `...` through lapply().)
    funs <- c(funs, ".select", "search_forward", "lapply",
              "search_forward_gauss", "search_forward_fast",
              "search_forward_screen", "search_forward_latent",
              "search_forward_latent_cum", "search_forward_latent_mlvl",
              "latent_project_best")
  }
  if (path == "cv_varsel") {
    funs <- c(funs, "loo_varsel", "kfold_varsel", "par_lapply",
              "call_with_args")
  }
  if (path %in% c("proj_linpred", "proj_predict")) {
    # (proj_helper() passes `...` to project() and, through lapply(), to the
    # function for one projection.)
    funs <- c(funs, "proj_helper", "lapply", paste0(path, "_aux"))
  }
  return(funs)
}

# The names of the arguments of internal_dots_funs(), of the closures in these
# functions that get `...` (fetch_submodl() of perf_eval(), one_obs() of
# loo_varsel(), one_fold() of kfold_varsel()), and of divmin() and
# divmin_augdat(). Returns a list: `before` are the arguments before `...`,
# which R also matches by a prefix; `after` are the arguments after `...`,
# which R matches only by the exact name. Left out: the arguments of the
# divergence minimizers that `...` can set (divmin_args_own()), and `formula`,
# `data`, `family` and `weights` (see check_dots_nms()).
internal_dots_args <- function(path) {
  funs <- c(internal_dots_funs(path), "divmin", "divmin_augdat")
  args <- lapply(funs, function(fun) {
    names(formals(get(fun, mode = "function")))
  })
  n_before <- vapply(args, function(nms) {
    match("...", nms, nomatch = length(nms) + 1L) - 1L
  }, integer(1))
  before <- c(unlist(Map(utils::head, args, n_before)), "size_j")
  if (path == "cv_varsel") {
    before <- c(before, "run_index", "lw_i", "rk", "verbose_obs", "fold", "k",
                "verbose_fold")
  }
  no_stop <- c("...", divmin_args_own(), "formula", "data", "family",
               "weights")
  return(list(before = setdiff(unique(before), no_stop),
              after = setdiff(unlist(args), c(before, no_stop))))
}

# Stops if a name of `nms` (the names of the arguments in `...` of the
# exported function `fun`, a string such as "varsel()") matches an argument of
# an internal function on the way to the divergence minimizer (see
# internal_dots_args(); `path` as there). R matches such a name to that
# argument, exactly or as a prefix: the internal function then runs with the
# value, and the divergence minimizer does not get it. A prefix also stops
# where the internal calls set the argument by name, so that R cannot match
# the prefix. `object`, `fun_args` and `pass_args` are as in check_dots_nms():
# the names that the next function matches, and for a fit the arguments of the
# functions that make the reference model (see dots_after_refmodel()), do not
# reach the internal functions. `fun_args` and `pass_args` give the hint for a
# misspelled argument (see close_arg()).
stop_internal_dots <- function(fun, nms, path, object, fun_args = character(),
                               pass_args = character(),
                               call = rlang::caller_env()) {
  nms <- unique(nms[!is.na(nms) & nzchar(nms)])
  if (length(nms) == 0) {
    return(invisible(NULL))
  }
  pass <- match_args(nms, pass_args)
  nms <- nms[!(pass$used | pass$ambiguous)]
  if (!inherits(object, c("refmodel", "vsel", "projection"))) {
    nms <- setdiff(nms, refmodel_args(object))
  }
  args_int <- internal_dots_args(path)
  for (nm in nms) {
    cands <- if (nm %in% unlist(args_int)) {
      nm
    } else {
      args_int$before[startsWith(args_int$before, nm)]
    }
    if (length(cands) > 0) {
      hint <- close_arg(nm, setdiff(c(fun_args, pass_args), "..."))
      rlang::abort(paste0(
        fun, " does not accept `", nm, "` in `...`",
        if (!is.na(hint)) paste0(" (did you mean `", hint, "`?)"),
        ", because the name matches ",
        if (length(cands) > 1) "the arguments " else "the argument ",
        paste0("`", cands, "`", collapse = ", "),
        " of an internal function of projpred."
      ), call = call)
    }
  }
  return(invisible(NULL))
}

# Splits the arguments `dots` (a list) of function `fun` (a string) between the
# functions that `fun` calls. `arg_sets` is a named list with the argument names
# of each of these functions. The names in `dots` are matched to these argument
# names as R does it (exact or unique prefix). Unnamed arguments go to the first
# function, which matches them by position. Warns about the named arguments
# that match no argument name. Returns a list with an element of `dots`
# arguments (with the full names) for each element of `arg_sets`.
split_dots <- function(fun, dots, arg_sets) {
  args_all <- unlist(arg_sets, use.names = FALSE)
  stopifnot(!anyDuplicated(args_all))
  nms <- names(dots) %||% rep("", length(dots))
  is_unnamed <- !nzchar(nms)
  nms_full <- args_all[pmatch(nms, args_all, duplicates.ok = TRUE)]
  is_unused <- is.na(nms_full) & !is_unnamed
  warn_unused_nms(fun, args_all, nms[is_unused])
  dots <- setNames(dots, ifelse(is.na(nms_full), nms, nms_full))
  return(setNames(lapply(seq_along(arg_sets), function(i) {
    dots[(!is.na(nms_full) & nms_full %in% arg_sets[[i]]) |
           (i == 1 & is_unnamed)]
  }), names(arg_sets)))
}

# The argument of `fun_args` that is closest to the (misspelled) argument name
# `nm`, or `NA` if no argument is close. R matches the prefix of an argument
# name already, so this uses the edit distance (without case; a swap of two
# adjacent letters counts as 1). An argument name with fewer than 3 characters
# (such as `K`) is close only if it differs in the case.
close_arg <- function(nm, fun_args) {
  if (!nzchar(nm) || length(fun_args) == 0) {
    return(NA_character_)
  }
  nm <- tolower(nm)
  args_low <- tolower(fun_args)
  dists <- drop(utils::adist(nm, args_low))
  is_swap <- vapply(args_low, function(arg) {
    if (nchar(arg) != nchar(nm)) {
      return(FALSE)
    }
    a <- strsplit(nm, "")[[1]]
    b <- strsplit(arg, "")[[1]]
    d <- which(a != b)
    length(d) == 2 && d[2] == d[1] + 1 && a[d[1]] == b[d[2]] &&
      a[d[2]] == b[d[1]]
  }, logical(1), USE.NAMES = FALSE)
  dists[is_swap] <- 1
  dist_max <- ifelse(nchar(fun_args) < 3L, 0L,
                     pmin(2L, pmax(1L, nchar(fun_args) %/% 5L)))
  is_close <- dists <= dist_max
  if (!any(is_close)) {
    return(NA_character_)
  }
  return(fun_args[is_close][which.min(dists[is_close])])
}
