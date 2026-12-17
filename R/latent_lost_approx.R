#' Approximation of the lost signal of the latent projection
#'
#' For a latent projection with a lost signal (see argument `latent_lost` of
#' [extend_family()]), \pkg{projpred} integrates the response-scale results of
#' each projected draw over the lost signal \eqn{e \sim N(0, d^2)} on the
#' latent scale. `latent_lost_approx()` changes each projected draw so that a
#' response-scale model without the lost signal approximates this integrated
#' predictive distribution. It is meant for packages that convert a projection
#' into a fit of their own model class (for example \pkg{brms}). Its interface
#' can change.
#'
#' @param object An object of class `projection` (returned by [project()]) of
#'   the latent projection.
#' @param type The response-scale model (see section Details): `"binary"`,
#'   `"counts"`, `"ordinal"`, `"weibull"` or `"cox"`.
#' @param draw_ids `NULL` or a vector of distinct indices of the projected
#'   draws of `object`. The result has one element (or row) per element of
#'   `draw_ids`, and `dis_ref`, `thres` and `bhaz$sbhaz` must have one element
#'   (or row) per element of `draw_ids`. If `NULL`, all projected draws.
#' @param trials `NULL` or a numeric vector with the number of trials of each
#'   observation (only for `type = "binary"`). If `NULL`, 1.
#' @param dis_ref `NULL` or a numeric vector with the dispersion parameter of
#'   the reference model for each projected draw (not for `"ordinal"` and
#'   `"cox"`): for `"counts"`, the shape of
#'   the negative binomial distribution (variance \eqn{\mu + \mu^2 / shape});
#'   for `"binary"`, the \eqn{\phi} of the beta-binomial distribution
#'   (correlation \eqn{1 / (1 + \phi)}); for `"weibull"` (required), the
#'   shape.
#' @param thres For `type = "ordinal"` (required): a matrix with one row per
#'   projected draw and one column per threshold. It holds the increasing
#'   thresholds of the reference draws, on the scale of the latent predictor
#'   of `object`, which includes the projected intercept. With the inverse link
#'   \eqn{F}, \eqn{P(y \le k) = F(\theta_k - \eta)}.
#' @param bhaz For `type = "cox"` (required): a list with the elements `sbhaz`
#'   (a matrix with one row per projected draw: the coefficients of the
#'   baseline hazard of the reference draws, which sum to 1), `basis` (a
#'   function of the times `t` and the logical `integrate` that returns the
#'   matrix of the M-spline basis of the baseline hazard at `t`, or of the
#'   integrated basis if `integrate = TRUE`) and `knots` (the lower and the
#'   upper boundary knot of the basis).
#'
#' @details For a projected draw with the SD \eqn{d} of the lost signal, let
#'   \eqn{\eta} be its latent predictor (offsets included, as from
#'   [proj_linpred()] with `transform = FALSE`) and \eqn{u} the latent
#'   predictor without the offsets. With the inverse link \eqn{F} of the
#'   response scale, the types are:
#'   * `"binary"`: a proportion of `trials` with the mean \eqn{F(\eta)}. The
#'   predictor \eqn{u} becomes \eqn{a + b u}. `dis` is the \eqn{\phi} of a
#'   beta-binomial distribution that adds the variance of the means at the
#'   quadrature nodes. Without offsets, the probit link has the exact result
#'   \eqn{a = 0}, \eqn{b = 1 / \sqrt{1 + d^2}}, and the logit link uses the
#'   probit approximation of the logistic function
#'   (\eqn{b = 1 / \sqrt{1 + \pi d^2 / 8}}).
#'   * `"counts"`: a count with the mean \eqn{F(\eta)}. The predictor \eqn{u}
#'   becomes \eqn{a + b u}. `dis` is the shape of a negative binomial
#'   distribution that adds the variance of the means at the quadrature
#'   nodes. The log link has the exact result \eqn{a = d^2 / 2}, \eqn{b = 1}.
#'   * `"ordinal"`: a cumulative model with the thresholds `thres`. Each
#'   threshold \eqn{\theta} becomes \eqn{a + b \theta}, and \eqn{u} becomes
#'   \eqn{b u}. The probit and the logit link without offsets have the
#'   results of `"binary"`.
#'   * `"weibull"`: a Weibull distribution with the shape `dis_ref` and the
#'   mean \eqn{\exp(\eta)} (only the log link). \eqn{a} is a shift of
#'   \eqn{\eta}, and `dis` is the new shape.
#'   * `"cox"`: a Cox model with the hazard \eqn{\exp(\eta)} times the
#'   baseline hazard of `bhaz` (only the log link). The predictor \eqn{u}
#'   becomes \eqn{a + b u}, and `sbhaz` has the new coefficients of the
#'   baseline hazard.
#'
#'   \eqn{a}, \eqn{b}, `dis` and `sbhaz` minimize the Kullback-Leibler
#'   divergence from the integrated distribution to the model on the data of
#'   the reference model. For `"binary"` and `"counts"`, the fit of \eqn{a}
#'   and \eqn{b} uses the Bernoulli and the Poisson loss of the integrated
#'   means, and `dis` matches their variance. The integrals use the
#'   Gauss-Hermite quadrature of option `projpred.latent_lost_nodes` (default
#'   10); `"cox"` uses 5 nodes. The derivative of the inverse link is element
#'   `mu.eta` of the family of the reference model, or that of
#'   [stats::make.link()] for the link, or a central difference. The link
#'   `probit_approx` counts as `probit` (as in the other functions of
#'   \pkg{projpred}).
#'
#' @return A `list` with the elements (one element or row per projected draw
#'   of `draw_ids`):
#'   * `a`, `b`: numeric vectors (see section Details). For `"weibull"`,
#'   \eqn{b = 1}.
#'   * `dis`: the new `dis_ref` for `"binary"`, `"counts"` and `"weibull"`
#'   (for a draw without a lost signal, `dis_ref`, or `1e10` if `dis_ref` is
#'   `NULL`), otherwise `NULL`.
#'   * `sbhaz`: for `"cox"`, the matrix of the new coefficients of the
#'   baseline hazard, otherwise `NULL`.
#'   * `sd`: the SD of the lost signal of each draw (0 for a value that is not
#'   finite).
#'   * `failed`: a logical vector, `TRUE` for draws whose fit failed (with a
#'   warning). For `"binary"`, `"counts"` and `"ordinal"`, these draws have
#'   \eqn{a = 0} and \eqn{b = 1} (for the logit link, \eqn{b} of the probit
#'   approximation). For `"weibull"`, they have the shape that matches the
#'   variance of \eqn{\log(y)} and the shift that keeps
#'   \eqn{E \log(y)}. For `"cox"`, they have \eqn{a = 0}, \eqn{b = 1} and
#'   the `sbhaz` of the reference draw.
#'   * `reason`: `NULL`, or a character string that says why there is no
#'   approximation for draws with a lost signal (then `a`, `b`, `dis` and
#'   `sbhaz` do not change the draws, and `sd` is 0).
#'
#' @export
latent_lost_approx <- function(object, type, draw_ids = NULL, trials = NULL,
                               dis_ref = NULL, thres = NULL, bhaz = NULL) {
  if (!inherits(object, "projection")) {
    rlang::abort("`object` must be of class `projection`.")
  }
  family <- object$refmodel$family
  if (!isTRUE(family$for_latent)) {
    rlang::abort("`object` must be a projection of the latent projection.")
  }
  if (!is.character(type) || length(type) != 1 || is.na(type)) {
    rlang::abort("`type` must be a single string.")
  }
  type <- rlang::arg_match(
    type, c("binary", "counts", "ordinal", "weibull", "cox")
  )
  ndraws_all <- length(object[["wdraws_prj"]])
  draw_ids <- draw_ids %||% seq_len(ndraws_all)
  if (!is.numeric(draw_ids) || length(draw_ids) == 0 || anyNA(draw_ids) ||
      any(draw_ids != round(draw_ids)) || any(draw_ids < 1) ||
      any(draw_ids > ndraws_all) || anyDuplicated(draw_ids) > 0) {
    rlang::abort(paste0(
      "`draw_ids` must be distinct indices of the projected draws of ",
      "`object` (from 1 to ", ndraws_all, ")."
    ))
  }
  nd <- length(draw_ids)
  n <- object$refmodel$nobs
  if (is.null(trials)) {
    trials <- rep(1, n)
  } else if (type != "binary") {
    rlang::abort("`trials` is only possible with `type = \"binary\"`.")
  } else if (!is.numeric(trials) || length(trials) != n ||
             !all(is.finite(trials) & trials >= 0) || sum(trials) == 0) {
    rlang::abort(paste(
      "`trials` must be `NULL` or a vector of nonnegative numbers (not all",
      "0), one per observation."
    ))
  }
  if (!is.null(dis_ref) &&
      (!is.numeric(dis_ref) || length(dis_ref) != nd ||
       !all(is.finite(dis_ref) & dis_ref > 0))) {
    rlang::abort(paste(
      "`dis_ref` must be `NULL` or a vector of positive numbers, one per",
      "projected draw of `draw_ids`."
    ))
  }
  if (!is.null(dis_ref) && type %in% c("ordinal", "cox")) {
    rlang::abort(paste0("`dis_ref` is not possible with `type = \"", type,
                        "\"`."))
  }
  if (type == "weibull" && is.null(dis_ref)) {
    rlang::abort("`type = \"weibull\"` requires `dis_ref` (the shape).")
  }
  if (type == "ordinal" &&
      (!is.matrix(thres) || !is.numeric(thres) || nrow(thres) != nd ||
       ncol(thres) == 0 || !all(is.finite(thres)) ||
       any(thres[, -1] <= thres[, -ncol(thres)]))) {
    rlang::abort(paste(
      "`type = \"ordinal\"` requires `thres`: a matrix of the increasing",
      "thresholds with one row per projected draw of `draw_ids`."
    ))
  }
  if (type == "cox" &&
      (!is.list(bhaz) || !is.matrix(bhaz$sbhaz) ||
       nrow(bhaz$sbhaz) != nd || !is.function(bhaz$basis) ||
       !is.numeric(bhaz$knots) || length(bhaz$knots) != 2 ||
       !isTRUE(bhaz$knots[1] < bhaz$knots[2]) ||
       !all(is.finite(bhaz$sbhaz) & bhaz$sbhaz >= 0) ||
       !identical(ncol(bhaz$basis(bhaz$knots, integrate = TRUE)),
                  ncol(bhaz$sbhaz)))) {
    rlang::abort(paste(
      "`type = \"cox\"` requires `bhaz`: a list with the elements `sbhaz`",
      "(one row per projected draw of `draw_ids`, one column per basis",
      "function), `basis` and `knots`."
    ))
  }
  sd <- as.numeric(object$lost_sd[draw_ids])
  if (length(sd) != nd) {
    # (projections without a lost signal)
    sd <- rep(0, nd)
  }
  sd[!is.finite(sd)] <- 0
  out <- list(a = rep(0, nd), b = rep(1, nd), dis = NULL, sbhaz = NULL,
              sd = sd, failed = rep(FALSE, nd), reason = NULL)
  link <- lost_link(family)
  no_change <- function(out) {
    out$dis <- if (type == "weibull") dis_ref else
      if (type != "ordinal" && type != "cox") dis_ref %||% rep(1e10, nd)
    out$sbhaz <- bhaz$sbhaz
    return(out)
  }
  if (all(sd == 0)) {
    # (no lost signal: the draws do not change)
    return(no_change(out))
  }
  if (type %in% c("weibull", "cox") && !identical(link, "log")) {
    out$sd[] <- 0
    out$reason <- paste0("type \"", type, "\" with link '", link, "'")
    return(no_change(out))
  }
  if (type == "weibull") {
    wb <- lost_weibull(dis_ref, sd, latent_lost_nodes())
    out$a <- wb$a
    out$dis <- wb$shape
    out$failed <- wb$failed
    return(out)
  }
  offs <- object$refmodel$offset
  eta <- t(unclass(proj_mu(object, offset = offs, transform = FALSE)))
  eta <- eta[draw_ids, , drop = FALSE]
  if (type == "cox") {
    cx <- lost_cox(bhaz, eta = eta, offs = offs, sd = sd)
    out[c("a", "b", "sbhaz", "failed")] <- cx[c("a", "b", "sbhaz", "failed")]
    return(out)
  }
  linkinv <- family$linkinv_oscale
  if (!is.function(linkinv)) {
    rlang::abort(paste(
      "The family of the reference model has no response-scale inverse link",
      "(element `linkinv_oscale`): the reference model comes from an older",
      "version of projpred, or its family has no element `linkinv`."
    ))
  }
  res <- lost_glm(type, eta = eta, offs = offs, sd = sd, trials = trials,
                  dis_ref = dis_ref, thres = thres, link = link,
                  linkinv = linkinv, mu_eta = lost_mu_eta(family))
  out[c("a", "b", "dis", "failed")] <- res[c("a", "b", "dis", "failed")]
  return(out)
}

# The response-scale link of the latent family `family` for
# latent_lost_approx(): `probit_approx` counts as `probit` (as in
# init_refmodel() and the augmented-data projection).
lost_link <- function(family) {
  link <- family$link_oscale
  if (identical(link, "probit_approx")) {
    link <- "probit"
  }
  return(link)
}

# The derivative of the response-scale inverse link of the latent `family`:
# `family$mu.eta_oscale`, otherwise `mu.eta` of stats::make.link() for the
# link name, otherwise a central difference of `family$linkinv_oscale` (with
# a step relative to max(1, |eta|)). The derivative enters only the gradient
# and the Fisher information of the fit of (a, b), not its loss.
lost_mu_eta <- function(family) {
  if (is.function(family$mu.eta_oscale)) {
    return(family$mu.eta_oscale)
  }
  ml <- tryCatch(stats::make.link(lost_link(family)),
                 error = function(e) NULL)
  if (!is.null(ml)) {
    return(ml$mu.eta)
  }
  linkinv <- family$linkinv_oscale
  return(function(eta) {
    h <- .Machine$double.eps^(1 / 3) * pmax(1, abs(eta))
    (linkinv(eta + h) - linkinv(eta - h)) / (2 * h)
  })
}

# Gauss-Hermite sum of the values `x` (a list with one element per node) with
# the weights `w`.
gh_sum <- function(x, w) {
  return(Reduce(`+`, lapply(seq_along(x), function(j) w[j] * x[[j]])))
}

# `fun(x)` with the dimensions of `x` (for functions that drop them).
keep_dim <- function(fun, x) {
  out <- fun(x)
  dim(out) <- dim(x)
  return(out)
}

# (a, b), `dis` and `failed` of latent_lost_approx() for the types "binary",
# "counts" and "ordinal". `eta` is the latent predictor (draws x
# observations, offsets included), `offs` the offsets, `sd` the SDs of the
# lost signal, `link` the link name, `linkinv` the inverse link and `mu_eta`
# its derivative. The other arguments are those of latent_lost_approx().
lost_glm <- function(type, eta, offs, sd, trials, dis_ref, thres, link,
                     linkinv, mu_eta) {
  nd <- nrow(eta)
  a <- rep(0, nd)
  b <- rep(1, nd)
  failed <- rep(FALSE, nd)
  binary <- type == "binary"
  ordinal <- type == "ordinal"
  gh <- latent_lost_nodes()
  eps <- 1e-12
  ilink <- function(x) keep_dim(linkinv, x)
  # The closed forms of the probit link (exact) and of the logit link (the
  # probit approximation of the logistic function) scale eta including the
  # offsets, so they hold only without offsets:
  is_logit <- identical(link, "logit")
  scale_closed <- isTRUE(link %in% c("probit", "logit")) && all(offs == 0)
  scale_factor <- function(d) {
    if (is_logit) 1 / sqrt(1 + pi * d^2 / 8) else 1 / sqrt(1 + d^2)
  }
  log_exact <- type == "counts" && identical(link, "log")
  # Without the lost signal, (almost) no overdispersion:
  dis <- if (!ordinal) dis_ref %||% rep(1e10, nd)
  cat_probs <- function(th, et) {
    cdf <- ilink(outer(-et, th, "+"))
    return(cbind(cdf, 1) - cbind(0, cdf))
  }
  # The start of the fit of (a, b): the result of the previous fitted draw.
  start <- c(0, 1)
  for (s in seq_len(nd)) {
    d <- sd[s]
    if (!(d > 0)) {
      next
    }
    e <- eta[s, ]
    u <- e - offs
    nodes <- lapply(gh$x, function(x) e + d * x)
    fit <- TRUE
    th <- NULL
    if (ordinal) {
      th <- thres[s, ]
      if (scale_closed) {
        b[s] <- scale_factor(d)
        next
      }
      pbar <- gh_sum(lapply(nodes, cat_probs, th = th), gh$w)
    } else {
      # (means outside the support, for example from the log link of a binary
      # model, are set to its bounds)
      mu_nodes <- lapply(nodes, function(x) {
        m <- linkinv(x)
        if (binary) pmin(pmax(m, eps), 1 - eps) else pmax(m, eps)
      })
      pbar <- gh_sum(mu_nodes, gh$w)
      if (binary && scale_closed) {
        b[s] <- scale_factor(d)
        fit <- FALSE
      } else if (log_exact) {
        # exp(eta + d^2 / 2) is the mean:
        a[s] <- d^2 / 2
        fit <- FALSE
      }
      dis[s] <- lost_disp(type, mu_nodes = mu_nodes, w = gh$w,
                          dis_ref = dis_ref[s], d = d,
                          log_link = identical(link, "log"),
                          trials = trials)
    }
    if (fit) {
      ab <- lost_fit_ab(type, u = u, offs = offs, wt = trials, pbar = pbar,
                        linkinv = ilink, mu_eta = mu_eta, start = start,
                        thres = th)
      if (is.null(ab)) {
        failed[s] <- TRUE
        ab <- c(0, if (is_logit) scale_factor(d) else 1)
      } else {
        # (a result of the BFGS fallback can be far off, so it does not become
        # the next start)
        start <- if (attr(ab, "method") == "scoring") as.vector(ab) else c(0, 1)
      }
      a[s] <- ab[1]
      b[s] <- ab[2]
    }
  }
  if (any(failed)) {
    warning("The fit of the lost signal of the latent projection failed for ",
            sum(failed), " draw(s). These draws keep the latent predictor of ",
            "the projection (for the logit link, scaled by the probit ",
            "approximation of the logistic function).", call. = FALSE)
  }
  return(nlist(a, b, dis, failed))
}

# (a, b) of one draw that minimize the KL divergence from the Gauss-Hermite
# means `pbar` to the means of the model with the predictor a + b * u + offs
# ("ordinal": the thresholds a + b * thres and the predictor b * u + offs).
# Fisher scoring with step halving needs few iterations. If it fails, BFGS on
# (a, log(b)) minimizes the same loss.
# * `type`: "binary" (Bernoulli loss), "counts" (Poisson loss) or "ordinal"
#   (categorical loss).
# * `u`: the predictor of the draw without offsets; `offs`: the offsets.
# * `wt`: the weights of the observations (the trials for "binary").
# * `pbar`: the integrated means (for "ordinal" the matrix of the integrated
#   category probabilities).
# * `linkinv`, `mu_eta`: the inverse link and its derivative (they keep the
#   dimensions of a matrix).
# * `start`: c(a, b) to start from; `thres`: the thresholds ("ordinal").
# * `maxit`: the maximum number of scoring iterations; the scoring stops when
#   the Newton decrement is below `tol * sum(wt)`.
# The output is c(a, b) with the attributes "method" ("scoring" or "bfgs") and
# "iter" (the scoring iterations), or `NULL` if both fits fail.
lost_fit_ab <- function(type, u, offs, wt, pbar, linkinv, mu_eta, start,
                        thres = NULL, maxit = 50L, tol = 1e-10) {
  wt_sum <- sum(wt)
  # For "binary" and "counts" ("ordinal": one threshold), a constant u
  # identifies only a + b * u, so b = 1. (u = eta - offsets of a submodel with
  # only the intercept is constant up to rounding.)
  u_const <- isTRUE(diff(range(u)) <= 1e-10 * max(1, abs(u)))
  fix_b <- u_const && (type != "ordinal" || length(thres) == 1L)
  if (fix_b) {
    start[2] <- 1
  }
  eval_ab <- function(p, deriv = TRUE) {
    return(lost_loss_ab(p, type, u = u, offs = offs, wt = wt, pbar = pbar,
                        linkinv = linkinv, mu_eta = mu_eta, thres = thres,
                        deriv = deriv))
  }
  p <- start
  cur <- eval_ab(p)
  converged <- FALSE
  it <- 0L
  if (is.finite(cur$loss) && p[2] > 0) {
    while (it < maxit) {
      it <- it + 1L
      if (fix_b) {
        step <- c(cur$grad[1] / cur$info[1, 1], 0)
      } else {
        step <- try(solve(cur$info, cur$grad), silent = TRUE)
      }
      if (inherits(step, "try-error") || !all(is.finite(step))) {
        break
      }
      # The Newton decrement (twice the decrease of a quadratic loss; negative
      # only if rounding makes the information indefinite):
      dec <- sum(step * cur$grad)
      if (!(dec >= 0)) {
        break
      }
      if (dec < tol * wt_sum) {
        converged <- TRUE
        break
      }
      step_size <- 1
      cand <- NULL
      while (step_size > 1e-8) {
        p_cand <- p - step_size * step
        if (p_cand[2] > 0) {
          cand <- eval_ab(p_cand)
          # (the slack allows for rounding near the optimum)
          if (is.finite(cand$loss) &&
              cand$loss <= cur$loss + 1e-13 * (abs(cur$loss) + wt_sum)) {
            break
          }
        }
        cand <- NULL
        step_size <- step_size / 2
      }
      if (is.null(cand)) {
        break
      }
      p <- p_cand
      cur <- cand
    }
  }
  if (converged && all(is.finite(p))) {
    return(structure(p, method = "scoring", iter = it))
  }
  # BFGS on (a, log(b)) from the last valid point of the scoring:
  if (!(is.finite(cur$loss) && p[2] > 0)) {
    p <- c(0, 1)
  }
  fn <- function(lp) eval_ab(c(lp[1], exp(lp[2])), deriv = FALSE)$loss
  gr <- function(lp) {
    g <- eval_ab(c(lp[1], exp(lp[2])))$grad
    return(c(g[1], if (fix_b) 0 else g[2] * exp(lp[2])))
  }
  o <- try(stats::optim(c(p[1], log(p[2])), fn, gr, method = "BFGS",
                        control = list(reltol = 1e-12, maxit = 500)),
           silent = TRUE)
  if (inherits(o, "try-error") || o$convergence != 0 ||
      !all(is.finite(o$par))) {
    return(NULL)
  }
  return(structure(c(o$par[1], exp(o$par[2])), method = "bfgs", iter = it))
}

# The loss of lost_fit_ab(), its gradient and its Fisher information at
# p = c(a, b), with derivatives 0 where the loss clamps the means. The
# arguments are those of lost_fit_ab(); `deriv` asks for the gradient
# (`grad`) and the Fisher information (`info`) in addition to `loss`.
lost_loss_ab <- function(p, type, u, offs, wt, pbar, linkinv, mu_eta,
                         thres = NULL, deriv = TRUE) {
  eps <- 1e-12
  if (type == "ordinal") {
    # z = theta' - eta' with dz/da = 1 and dz/db = theta - u:
    z <- outer(-(p[2] * u + offs), p[1] + p[2] * thres, "+")
    cdf <- linkinv(z)
    pr_raw <- cbind(cdf, 1) - cbind(0, cdf)
    pr <- pmax(pr_raw, eps)
    loss <- -sum(wt * pbar * log(pr))
    if (!deriv) {
      return(list(loss = loss))
    }
    dens <- keep_dim(mu_eta, z)
    dens_b <- dens * outer(-u, thres, "+")
    da <- cbind(dens, 0) - cbind(0, dens)
    db <- cbind(dens_b, 0) - cbind(0, dens_b)
    q <- wt / pr * (pr_raw > eps)
    r <- q * pbar
    grad <- -c(sum(r * da), sum(r * db))
    iab <- sum(q * da * db)
    info <- matrix(c(sum(q * da^2), iab, iab, sum(q * db^2)), 2)
  } else {
    eta <- p[1] + p[2] * u + offs
    m_raw <- linkinv(eta)
    if (type == "binary") {
      m <- pmin(pmax(m_raw, eps), 1 - eps)
      loss <- -sum(wt * (pbar * log(m) + (1 - pbar) * log1p(-m)))
      v <- m * (1 - m)
    } else {
      m <- pmax(m_raw, eps)
      loss <- sum(wt * (m - pbar * log(m)))
      v <- m
    }
    if (!deriv) {
      return(list(loss = loss))
    }
    dens <- mu_eta(eta) * (m == m_raw)
    r <- wt * (m - pbar) / v * dens
    q <- wt * dens^2 / v
    grad <- c(sum(r), sum(r * u))
    iab <- sum(q * u)
    info <- matrix(c(sum(q), iab, iab, sum(q * u^2)), 2)
  }
  return(list(loss = loss, grad = grad, info = info))
}

# The dispersion parameter of one draw that matches the variance V of the
# means at the Gauss-Hermite nodes (the variance that the lost signal adds),
# as a ratio of sums over the observations:
# * "counts": the shape of the negative binomial distribution, with
# 1 / shape = 1 / shape_ref + (1 + 1 / shape_ref) * r and
# r = sum(V) / sum(pbar^2) (exactly exp(d^2) - 1 for the log link; for other
# links an approximation, because the mean of the model is not exactly pbar).
# * "binary": the phi of the beta-binomial distribution, with
# rho = 1 / (1 + phi) = rho_ref + (1 - rho_ref) * r and
# r = sum(V) / sum(pbar * (1 - pbar)). The sums have the weights n * (n - 1)
# with the trials n (if a trial is above 1; 0 for n < 1), because phi changes
# the variance of the counts by this factor.
# `mu_nodes` is the list of the means at the nodes (inside the support), `w`
# the Gauss-Hermite weights, `dis_ref` the parameter of the reference draw
# (`NULL` for none), `d` the SD of the lost signal and `log_link` says if the
# link is the log link.
lost_disp <- function(type, mu_nodes, w, dis_ref, d, log_link, trials) {
  eps <- 1e-12
  pbar <- gh_sum(mu_nodes, w)
  vbar <- gh_sum(lapply(mu_nodes, `^`, 2), w)
  vbar <- pmax(vbar - pbar^2, 0)
  if (type == "counts") {
    inv_ref <- if (is.null(dis_ref)) 0 else 1 / dis_ref
    r <- if (log_link) expm1(d^2) else sum(vbar) / sum(pmax(pbar, eps)^2)
    return(1 / max(inv_ref + (1 + inv_ref) * r, 1e-10))
  }
  rho_ref <- if (is.null(dis_ref)) 0 else 1 / (1 + dis_ref)
  wt <- if (any(trials > 1)) {
    pmax(trials * (trials - 1), 0)
  } else {
    rep(1, length(pbar))
  }
  r <- sum(wt * vbar) / sum(wt * pmax(pbar * (1 - pbar), eps))
  rho <- min(max(rho_ref + (1 - rho_ref) * r, 1e-10), 1 - 1e-10)
  return(1 / rho - 1)
}

# The shift `a` of the log mean and the new `shape` of each draw of a Weibull
# model with the shapes `k` and the SDs `sd` of the lost signal (see
# lost_weibull_kl(); `gh` are the Gauss-Hermite nodes and weights), and
# `failed`. log(y) is log(scale) + G / k with a Gumbel variable G. If the KL
# fit fails, the shape matches the variance of log(y) with the lost signal,
# and the shift keeps E log(y) (with the mean scale * gamma(1 + 1 / k)).
lost_weibull <- function(k, sd, gh) {
  k_new <- pi / sqrt(6 * (pi^2 / (6 * k^2) + sd^2))
  euler <- -digamma(1)
  a <- (lgamma(1 + 1 / k_new) + euler / k_new) -
    (lgamma(1 + 1 / k) + euler / k)
  # (exact values without a lost signal)
  a[sd == 0] <- 0
  k_new[sd == 0] <- k[sd == 0]
  failed <- rep(FALSE, length(k))
  for (s in which(sd > 0)) {
    ak <- lost_weibull_kl(k[s], sd[s], gh)
    if (is.null(ak)) {
      # (keep the values of the moment match)
      failed[s] <- TRUE
      next
    }
    a[s] <- ak[1]
    k_new[s] <- ak[2]
  }
  if (any(failed)) {
    warning("The fit of the lost signal of the latent projection failed for ",
            sum(failed), " draw(s). These draws use the shape that matches ",
            "the variance of log(y).", call. = FALSE)
  }
  return(list(a = a, shape = k_new, failed = failed))
}

# The shift `a` of the log mean and the shape `k` of the Weibull distribution
# that minimize the KL divergence from the mixture over the Gauss-Hermite
# nodes `gh` of Weibull distributions with the log means eta + d * x and the
# shape `k_ref`. The KL divergence needs only E log(y) and E y^k of the
# components: log(lambda) - euler / k_ref and
# lambda^k * gamma(1 + k / k_ref), with the scale
# lambda = exp(eta + d * x) / gamma(1 + 1 / k_ref). The lost signal shifts
# log(y) by the same amount for each observation, so the optimum depends only
# on `k_ref` and `d`, not on eta. For a given k, the optimal shift is
# a = log(T) / k with T = E (y / lambda_0)^k and
# lambda_0 = exp(eta) / gamma(1 + 1 / k), so k needs a one-dimensional
# search. The output is c(a, k), or `NULL` if the optimization fails.
lost_weibull_kl <- function(k_ref, d, gh) {
  euler <- -digamma(1)
  lg_ref <- lgamma(1 + 1 / k_ref)
  # The shift and the KL divergence (up to a constant) for log(k):
  fit_k <- function(lk) {
    k <- exp(lk)
    lg <- lgamma(1 + 1 / k)
    # log(T): log-sum-exp over the nodes of log(y / lambda_0) * k
    z <- k * (d * gh$x - lg_ref + lg) + log(gh$w)
    log_t <- max(z) + log(sum(exp(z - max(z)))) + lgamma(1 + k / k_ref)
    a <- log_t / k
    # E log(y) - log(lambda_new) and -log(lambda_new) without eta:
    e_diff <- -lg_ref - euler / k_ref + lg - a
    return(list(a = a, loss = -(log(k) + lg - a + (k - 1) * e_diff - 1)))
  }
  # (The interval contains the shape that matches the variance of log(y), and
  # an optimum at an edge of the interval counts as a failure.)
  k_mm <- pi / sqrt(6 * (pi^2 / (6 * k_ref^2) + d^2))
  lim <- c(log(k_mm) - 5, log(k_ref) + 1)
  o <- try(stats::optimize(function(lk) fit_k(lk)$loss, lim, tol = 1e-10),
           silent = TRUE)
  if (inherits(o, "try-error") || !is.finite(o$objective) ||
      min(abs(o$minimum - lim)) < 1e-6) {
    return(NULL)
  }
  return(c(fit_k(o$minimum)$a, exp(o$minimum)))
}

# The lost signal of a Cox model with the log link: per draw, the slope `b`
# of the predictor without the offsets, its shift `a` (with the scale of the
# baseline hazard), the coefficients `sbhaz` of the baseline hazard (see
# lost_cox_objective()) and `failed`. `bhaz` is the argument of
# latent_lost_approx(), `eta` the latent predictor (draws x observations,
# offsets included), `offs` the offsets and `sd` the SDs of the lost signal.
lost_cox <- function(bhaz, eta, offs, sd) {
  sbhaz <- bhaz$sbhaz
  nd <- nrow(eta)
  a <- rep(0, nd)
  b <- rep(1, nd)
  failed <- rep(FALSE, nd)
  grid <- lost_cox_grid(bhaz$basis, bhaz$knots, n = 200L)
  # 5 nodes, not the option `projpred.latent_lost_nodes`: more nodes give
  # almost the same fit and take longer.
  gh <- gh_normal(5L)
  # Without offsets, observations with similar predictors share one
  # representative. With offsets, each observation is a group, and the fit
  # needs 200 x N matrices.
  nbin <- if (all(offs == 0)) 100L else 0L
  for (s in which(sd > 0)) {
    obj <- lost_cox_objective(sbhaz[s, ], u = eta[s, ] - offs, offs = offs,
                              d = sd[s], grid = grid, gh = gh, nbin = nbin)
    o <- try(stats::optim(obj$start, obj$loss, obj$grad, method = "BFGS",
                          control = list(reltol = 1e-12, maxit = 500L)),
             silent = TRUE)
    if (inherits(o, "try-error") || o$convergence != 0L ||
        !all(is.finite(o$par))) {
      failed[s] <- TRUE
      next
    }
    # The predictor b * (u - mean_u) + offs + log(sum(beta)):
    beta <- exp(o$par[-1])
    b[s] <- o$par[1]
    a[s] <- log(sum(beta)) - b[s] * obj$mean_u
    sbhaz[s, ] <- beta / sum(beta)
  }
  if (any(failed)) {
    warning("The fit of the lost signal of the latent projection failed for ",
            sum(failed), " draw(s). These draws keep the latent predictor of ",
            "the projection and the baseline hazard of the reference draw.",
            call. = FALSE)
  }
  return(nlist(a, b, sbhaz, failed))
}

# A grid of `n` intervals between the boundary knots `knots` of the baseline
# hazard (shorter near the lower knot), as a list with the values of the basis
# function `basis` (see latent_lost_approx()) at the midpoints of the
# intervals (`M`), of the integrated basis at the midpoints (`I`) and of the
# integrated basis at the limits of the intervals (`I_br`).
lost_cox_grid <- function(basis, knots, n = 200L) {
  br <- knots[1] + (knots[2] - knots[1]) * seq(0, 1, length.out = n + 1L)^2
  t <- (br[-1] + br[-length(br)]) / 2
  return(list(M = basis(t, integrate = FALSE), I = basis(t, integrate = TRUE),
              I_br = basis(br, integrate = TRUE)))
}

# Groups of observations for lost_cox_objective(): one group per distinct
# predictor value of `eta` if there are at most `nbin` of them, otherwise
# `nbin` quantile bins.
lost_cox_groups <- function(eta, nbin) {
  uniq <- unique(eta)
  if (length(uniq) <= nbin) {
    return(match(eta, uniq))
  }
  br <- unique(stats::quantile(eta, seq(0, 1, length.out = nbin + 1L)))
  out <- findInterval(eta, br, rightmost.closed = TRUE, all.inside = TRUE)
  return(match(out, unique(out)))
}

# The loss of the lost signal of one draw of a Cox model and its gradient.
# The model has the hazard exp(b * (u - mean_u) + offs) * M beta. The loss is
# the KL divergence (up to a constant) from the mixture over the lost signal
# (the Cox models with the predictors u + offs + d * x at the Gauss-Hermite
# nodes x of `gh` and the baseline hazard coefficients `sb`) to the model,
# summed over the observations. The mixture gives the probabilities of the
# intervals of `grid` (see lost_cox_grid()) and of the times beyond the upper
# knot; the density of the model is evaluated at the midpoints. `u` is the
# predictor without the offsets `offs`, `d` the SD of the lost signal, and
# `nbin` as in lost_cox_groups() (0: each observation is a group). The output
# is a list with the functions `loss` and `grad` of c(b, log(beta)), the start
# values `start` (the reference draw) and `mean_u`.
lost_cox_objective <- function(sb, u, offs, d, grid, gh, nbin = 0L) {
  if (nbin > 0L) {
    grp <- lost_cox_groups(u + offs, nbin)
  } else {
    grp <- seq_along(u)
  }
  cnt <- as.vector(rowsum(rep(1, length(u)), grp, reorder = FALSE))
  gmean <- function(x) as.vector(rowsum(x, grp, reorder = FALSE)) / cnt
  u <- gmean(u)
  offs <- gmean(offs)
  eta <- u + offs
  mean_u <- sum(cnt * u) / sum(cnt)
  uc <- u - mean_u
  H_br <- drop(grid$I_br %*% sb)
  nbr <- length(H_br)
  I_upper <- grid$I_br[nbr, ]
  # `P` has the probabilities of the intervals (intervals x groups), and
  # `S_upper` has the probabilities beyond the upper knot:
  P <- matrix(0, nbr - 1L, length(eta))
  S_upper <- numeric(length(eta))
  for (g in seq_along(gh$x)) {
    lam <- exp(eta + d * gh$x[g])
    P <- P + gh$w[g] * (exp(-outer(H_br[-nbr], lam)) -
                          exp(-outer(H_br[-1], lam)))
    S_upper <- S_upper + gh$w[g] * exp(-lam * H_br[nbr])
  }
  W <- drop(P %*% cnt)
  mass_u <- sum(colSums(P) * uc * cnt)
  M <- grid$M
  I <- grid$I
  loss <- function(par) {
    nu <- cnt * exp(par[1] * uc + offs)
    beta <- exp(par[-1])
    return(-par[1] * mass_u - sum(W * log(drop(M %*% beta))) +
             sum(drop(I %*% beta) * drop(P %*% nu)) +
             sum(I_upper * beta) * sum(S_upper * nu))
  }
  grad <- function(par) {
    nu <- cnt * exp(par[1] * uc + offs)
    beta <- exp(par[-1])
    g_b <- -mass_u + sum(drop(I %*% beta) * drop(P %*% (nu * uc))) +
      sum(I_upper * beta) * sum(S_upper * nu * uc)
    g_beta <- -drop(crossprod(M, W / drop(M %*% beta))) +
      drop(crossprod(I, drop(P %*% nu))) + I_upper * sum(S_upper * nu)
    return(c(g_b, g_beta * beta))
  }
  start <- c(1, log(pmax(sb, 1e-8)) + mean_u)
  return(nlist(loss, grad, start, mean_u))
}
