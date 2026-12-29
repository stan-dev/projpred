# Gaussian additive multilevel submodels on a fixed basis
# --------------------------------------------------------
#
# For a Gaussian submodel with the identity link (also in the latent
# projection) with smooth terms and group-level terms of the form
# `(1 | <group>)`, divmin() fits all projected draws at once with
# divmin_gamm_fixed() instead of one gamm4::gamm4() fit per draw. The model
# matrix holds the centered columns of the parametric terms, the smooth bases
# of smooth_design() and the indicator columns of the group levels. The fit of
# draw s solves the weighted penalized least-squares problem
#   min_b ||W^(1/2) (y_s - 1 a - X b)||^2 + b' (R + sum_k lambda_k P_k) b,
# where P_k is the penalty matrix of smooth term k or the identity on the
# columns of grouping variable k, and R the ridge `regul * diag(sd^2)` of
# glm_ridge(). One vector `lambda` serves all draws: it minimizes the REML
# criterion summed over the draws (each draw with its weight, see draw_wts();
# the residual variance of each draw is profiled out), as in
# mlvl_fixed_pls(). A smooth term of rank r adds
# r * log(lambda_k) to the log determinant of the penalty, and its null space
# counts as unpenalized. Only smooth terms with one penalty matrix (for
# example s() with one penalty matrix, not t2()) are covered. Each draw gets an object of class
# `projpred_gamm_fixed`.

# Whether divmin_gamm_fixed() applies to the formula `formula` (of one draw)
# and the arguments `dot_args` of divmin().
gamm_fixed_ok <- function(formula, dot_args) {
  fam <- dot_args$family
  offs <- dot_args[["offset"]]
  if (!getOption("projpred.mlvl_fixed_basis", TRUE) ||
      !getOption("projpred.smooth_fixed_basis", TRUE) ||
      getOption("projpred.PQL", FALSE) ||
      !getOption("projpred.gaussian_not_as_generalized", TRUE) ||
      is.null(fam) || !identical(fam$family, "gaussian") ||
      !identical(fam$link, "identity") || isTRUE(fam$for_augdat) ||
      !all(intersect(names(dot_args),
                     c(methods::formalArgs(gamm4::gamm4),
                       methods::formalArgs(lme4::lmer))) %in%
             c(mlvl_fixed_lmer_args, "family")) ||
      !is.data.frame(dot_args$data) ||
      !(is.null(offs) || all(offs == 0)) ||
      !isTRUE((dot_args$regul %||% 1e-4) >= 1e-6) ||
      is.null(mlvl_laplace_grps(formula))) {
    return(FALSE)
  }
  # (mo() terms are covered, also with the monotonicity constraint (see
  # gamm_fixed_pls()). The rows with weight 0 are removed before, so the levels
  # of the mo() terms are those of the other rows.)
  return(TRUE)
}

# The penalized least-squares fits of all draws, or `NULL` if
# divmin_gamm_fixed() does not apply. `formulas` are the formulas of the
# draws (see divmin()) and `dot_args` the other arguments of divmin(), after
# the removal of the rows with weight 0 (a group level that only such rows
# have is a new level in the predictions). `wdraws` are the weights of the
# draws (see draw_wts()). `mo_signs` (argument `projpred_mo_signs` of divmin())
# gives the monotonic projection of mo() terms (see gamm_fixed_pls()).
divmin_gamm_fixed <- function(formulas, dot_args, do_check_conv = TRUE,
                              wdraws = NULL, mo_signs = NULL) {
  if (!gamm_fixed_ok(formulas[[1]], dot_args)) {
    return(NULL)
  }
  data <- dot_args$data
  w <- dot_args$weights %||% rep(1, nrow(data))
  if (length(w) != nrow(data) || !all(is.finite(w)) || any(w <= 0)) {
    return(NULL)
  }
  resp_nms <- vapply(formulas, function(fml) deparse_combine(fml[[2]]),
                     character(1))
  if (!all(resp_nms %in% names(data))) {
    return(NULL)
  }
  y <- as.matrix(data[resp_nms])
  if (!is.numeric(y) || anyNA(y)) {
    return(NULL)
  }
  dsg <- smooth_design(reformulas::nobars(formulas[[1]]), data)
  if (is.null(dsg) ||
      !all(vapply(dsg$des$smooths, function(sm) length(sm$S) == 1L,
                  logical(1)))) {
    return(NULL)
  }
  grps <- mlvl_laplace_grps(formulas[[1]])
  if (!all(grps %in% names(data))) {
    return(NULL)
  }
  fac <- lapply(setNames(nm = grps), function(g) {
    droplevels(as.factor(data[[g]]))
  })
  nlev <- vapply(fac, nlevels, integer(1))
  if (anyNA(unlist(fac)) || any(nlev < 2L) || any(nlev >= nrow(data)) ||
      sum(nlev) > mlvl_laplace_max_levels) {
    return(NULL)
  }
  # The unpenalized part (the intercept, the parametric columns and the null
  # spaces of the smooth terms) must have full rank: otherwise the REML
  # criterion counts dimensions that the data do not identify.
  sm_cols <- unlist(dsg$des$idxs)
  x_unpen <- cbind(dsg$x[, setdiff(seq_len(ncol(dsg$x)), sm_cols),
                         drop = FALSE],
                   do.call(cbind, Map(function(sm, idx) {
                     # The null space as in the ranks below: the
                     # eigenvectors of the smallest eigenvalues:
                     ev <- eigen(sm$S[[1]], symmetric = TRUE)
                     rk <- sm$rank %||% qr(sm$S[[1]])$rank
                     nul <- seq_len(ncol(sm$S[[1]])) > rk
                     dsg$x[, idx, drop = FALSE] %*%
                       ev$vectors[, nul, drop = FALSE]
                   }, dsg$des$smooths, dsg$des$idxs)))
  # qr() compares the part of a column that the earlier columns do not explain
  # with the norm of the column. Without centering, a predictor with a large
  # offset and a small spread (for example a time in seconds) would count as
  # dependent on the intercept. The centering does not change the rank
  # (unweighted means: qr() ignores the weights). A column whose values differ
  # only by rounding passes; gamm_fixed_pls() rejects it by its variance:
  x_unpen[, -1] <- sweep(x_unpen[, -1, drop = FALSE], 2,
                         colMeans(x_unpen[, -1, drop = FALSE]))
  if (qr(x_unpen)$rank < ncol(x_unpen)) {
    return(NULL)
  }
  z <- do.call(cbind, lapply(fac, function(f) {
    zf <- matrix(0, nrow(data), nlevels(f))
    zf[cbind(seq_len(nrow(data)), as.integer(f))] <- 1
    zf
  }))
  p_sm <- ncol(dsg$x) - 1L
  # The penalty matrices and their ranks, in the columns without the
  # intercept:
  p_all <- p_sm + ncol(z)
  pens <- c(
    lapply(seq_along(dsg$des$smooths), function(j) {
      idx <- dsg$des$idxs[[j]] - 1L
      pen <- matrix(0, p_all, p_all)
      pen[idx, idx] <- dsg$des$smooths[[j]]$S[[1]]
      pen
    }),
    lapply(seq_along(fac), function(k) {
      end <- p_sm + sum(nlev[seq_len(k)])
      idx <- end - nlev[k] + seq_len(nlev[k])
      pen <- matrix(0, p_all, p_all)
      diag(pen)[idx] <- 1
      pen
    })
  )
  ranks <- c(
    vapply(dsg$des$smooths, function(sm) {
      sm$rank %||% qr(sm$S[[1]])$rank
    }, numeric(1)),
    as.numeric(nlev)
  )
  # The sign groups of the mo() terms (the parametric columns come first in
  # the model matrix, see smooth_mo_groups()):
  mo_groups <- NULL
  if (!is.null(mo_signs)) {
    mo_groups <- tryCatch(smooth_mo_groups(dsg),
                          error = null_unless_internal)
    if (is.null(mo_groups)) {
      return(NULL)
    }
  }
  fit <- tryCatch(
    gamm_fixed_pls(cbind(dsg$x, z), y, w, pens = pens, ranks = ranks,
                   n_grp_pens = length(fac),
                   regul = dot_args$regul %||% 1e-4,
                   wd = draw_wts(wdraws, ncol(y)), mo_groups = mo_groups,
                   mo_signs = mo_signs),
    error = null_unless_internal
  )
  if (is.null(fit)) {
    return(NULL)
  }
  grp_idxs <- lapply(seq_along(fac), function(k) {
    end <- ncol(dsg$x) + sum(nlev[seq_len(k)])
    end - nlev[k] + seq_len(nlev[k])
  })
  lambda <- setNames(fit$lambda,
                     c(vapply(dsg$des$smooths, `[[`, character(1), "label"),
                       grps))
  outdmin <- lapply(seq_along(formulas), function(s) {
    structure(list(
      formula = formulas[[s]], design = dsg$des,
      coefficients = setNames(fit$coefs[seq_len(ncol(dsg$x)), s],
                              dsg$des$coef_nms),
      sd = setNames(sqrt(fit$tau2[, s]), grps),
      ranef = setNames(lapply(seq_along(fac), function(k) {
        setNames(fit$coefs[grp_idxs[[k]], s], levels(fac[[k]]))
      }), grps),
      convergence = fit$convergence,
      optinfo = list(lambda = lambda, sigma2 = fit$sigma2[s],
                     message = fit$message)
    ), class = "projpred_gamm_fixed")
  })
  check_conv(outdmin, rep(0L, length(outdmin)), do_check = do_check_conv)
  return(outdmin)
}

# The fits of the draws `y` (one column per draw) on the model matrix `x`
# (with the intercept column) with the weights `w`, for the penalty matrices
# `pens` (in the columns of `x` without the intercept) with ranks `ranks`. The
# last `n_grp_pens` penalties belong to grouping variables, and `wd` are the
# weights of the draws (mean 1; see draw_wts()). Returns the
# coefficients `coefs` (with the intercept; one column per draw), the
# variances `tau2` of the group-level effects (as in mlvl_fixed_pls(); one row
# per grouping variable), `lambda`, the residual variances `sigma2`,
# `convergence` (0 or 1) and `message`. Monotonic projection of mo() terms:
# `mo_groups` (sign groups, as columns of `x` without the intercept) and
# `mo_signs` as in mlvl_fixed_pls(); `lambda` comes from the unconstrained
# REML criterion, and the residual variance of a constrained draw from its
# constrained solution (see mlvl_fixed_mo_fix()).
gamm_fixed_pls <- function(x, y, w, pens, ranks, n_grp_pens, regul,
                           wd = rep(1, ncol(y)), mo_groups = NULL,
                           mo_signs = NULL) {
  n <- nrow(x)
  n_s <- ncol(y)
  sum_w <- sum(w)
  x_noi <- x[, -1, drop = FALSE]
  x_means <- colSums(x_noi * w) / sum_w
  y_means <- colSums(y * w) / sum_w
  xc <- sweep(x_noi, 2, x_means)
  yc <- sweep(y, 2, y_means)
  g_mat <- crossprod(xc, xc * w)
  sd2 <- diag(g_mat) / sum_w
  # (Relative to the mean square of each column, so that the scale of the
  # other columns does not matter; the tolerance as in smooth_pls(). This
  # check rejects a column whose values differ only by rounding, which the
  # rank check of divmin_gamm_fixed() accepts.)
  if (any(sd2 <= 1e-20 * colSums(x_noi * (x_noi * w)) / sum_w)) {
    stop("A column of the model matrix has no variance.")
  }
  c_mat <- crossprod(xc * w, yc)
  yy <- colSums(yc^2 * w)
  base <- g_mat
  diag(base) <- diag(base) + regul * sd2
  # The unpenalized dimensions (with the intercept):
  p0 <- 1 + ncol(x_noi) - sum(ranks)
  if (n - p0 < 1) {
    stop("No degrees of freedom for the residual variance.")
  }
  # With A = R'R, c' A^(-1) c = ||z||^2 for z = R'^(-1) c, so the criterion
  # needs only z; the coefficients b = R^(-1) z only for `with_b = TRUE`:
  solve_rho <- function(rho, with_inv = FALSE, with_b = TRUE) {
    a_mat <- base
    for (k in seq_along(pens)) {
      a_mat <- a_mat + exp(rho[k]) * pens[[k]]
    }
    r <- chol(a_mat)
    z <- backsolve(r, c_mat, transpose = TRUE)
    dpen <- pmax(yy - colSums(z^2), 1e-10 * yy, 1e-300)
    list(b = if (with_b) backsolve(r, z), dpen = dpen,
         logdet = 2 * sum(log(diag(r))),
         d_inv = if (with_inv) diag(chol2inv(r)))
  }
  # The REML criterion summed over the draws, divided by the number of draws
  # and the number of observations:
  crit <- function(rho) {
    f <- tryCatch(solve_rho(rho, with_b = FALSE), error = function(e) NULL)
    if (is.null(f)) {
      return(Inf)
    }
    ((n - p0) * sum(wd * log(f$dpen)) + n_s * (f$logdet - sum(ranks * rho))) /
      (n_s * n)
  }
  # Start values: a penalty of the size of the data information of its
  # columns, and 8 units of log(lambda) below and above:
  off <- vapply(pens, function(pen) {
    on_pen <- diag(pen) > 0
    log(mean(diag(g_mat)[on_pen]) / mean(diag(pen)[on_pen]))
  }, numeric(1))
  if (!all(is.finite(off))) {
    stop("A penalty has no diagonal.")
  }
  run <- function(start) {
    tryCatch(stats::nlminb(start, crit, lower = off - 25, upper = off + 25),
             error = function(e) NULL)
  }
  opts <- Filter(Negate(is.null), lapply(c(0, -8, 8), function(shift) {
    run(off + shift)
  }))
  if (!length(opts)) {
    stop("The optimizer of the penalties failed.")
  }
  best <- opts[[which.min(vapply(opts, `[[`, numeric(1), "objective"))]]
  again <- run(best$par)
  if (!is.null(again) && again$objective < best$objective) {
    best <- again
  }
  if (!is.finite(best$objective)) {
    stop("The REML criterion is not finite.")
  }
  f <- solve_rho(best$par, with_inv = TRUE)
  dpen_unc <- f$dpen
  # Convergence as in mlvl_fixed_pls(), except that a smooth term may have its
  # penalty at the upper bound (a smooth term that is linear in the projected
  # draws), as in smooth_pls():
  is_grp <- seq_along(pens) > length(pens) - n_grp_pens
  at_bound <- any(best$par < off - 25 + 1e-6) ||
    any((best$par > off + 25 - 1e-6)[is_grp])
  steps <- unlist(lapply(seq_along(off), function(k) {
    lapply(c(-0.5, 0.5), function(d) {
      rho <- best$par
      rho[k] <- min(max(rho[k] + d, off[k] - 25), off[k] + 25)
      rho
    })
  }), recursive = FALSE)
  lower <- any(vapply(steps, crit, numeric(1)) < best$objective - 0.01 / n)
  if (length(mo_groups) > 0) {
    a_mat <- base
    for (k in seq_along(pens)) {
      a_mat <- a_mat + exp(best$par[k]) * pens[[k]]
    }
    f_mo <- mlvl_fixed_mo_fix(list(b = f$b, dpen = f$dpen, a_mat = a_mat),
                              mo_groups = mo_groups,
                              keys = attr(mo_groups, "keys"),
                              mo_signs = mo_signs, c_mat = c_mat, yy = yy,
                              sd_k = sqrt(sd2))
    f$b <- f_mo$b
    f$dpen <- f_mo$dpen
  }
  sigma2 <- f$dpen / (n - p0)
  grp_pens <- utils::tail(pens, n_grp_pens)
  # The conditional variances at the scale of each draw (see draw_scales()):
  scales <- draw_scales(function(l) {
    f_l <- solve_rho(best$par - 2 * l, with_b = FALSE)
    list(pwrss = f_l$dpen,
         logdet = f_l$logdet - sum(ranks * (best$par - 2 * l)))
  }, df = n - p0, n_s = n_s, add = pmax(f$dpen - dpen_unc, 0))
  d_inv <- do.call(cbind, lapply(draw_scales_cov(function(l) {
    list(solve_rho(best$par - 2 * l, with_inv = TRUE, with_b = FALSE)$d_inv)
  }, scales), `[[`, 1L))
  tau2 <- do.call(rbind, lapply(grp_pens, function(pen) {
    bk <- which(diag(pen) > 0)
    colMeans(f$b[bk, , drop = FALSE]^2) +
      sigma2 * colMeans(d_inv[bk, , drop = FALSE])
  }))
  alpha <- y_means - drop(x_means %*% f$b)
  return(list(
    coefs = rbind(alpha, f$b), tau2 = tau2, lambda = exp(best$par),
    sigma2 = sigma2,
    convergence = if (at_bound || lower) 1L else 0L,
    message = if (at_bound) {
      "a penalty is at a bound"
    } else if (lower) {
      "the REML criterion is not at its minimum"
    } else {
      best$message
    }
  ))
}

# The predictions of the `projpred_gamm_fixed` fits `fits` (one column per
# fit) for `newdata`: the parametric and smooth part with one model matrix for
# all fits, plus the group-level intercepts of the existing levels; for new
# levels (and for all levels with global option `projpred.mlvl_pred_new`),
# intercepts drawn from their Gaussian distribution, as in subprd_mlvl().
subprd_gamm_fixed <- function(fits, newdata) {
  stopifnot(!is.null(newdata))
  des <- fits[[1]]$design
  if (!all(vapply(fits, function(fit) identical(fit$design, des),
                  logical(1)))) {
    stop("Internal error: the fits of one submodel have different designs. ",
         "Please notify the package maintainer.")
  }
  pred_new <- getOption("projpred.mlvl_pred_new", FALSE)
  grps <- names(fits[[1]]$sd)
  for (g in grps) {
    if (!g %in% names(newdata)) {
      stop("Could not find column `", g, "` in `newdata`.")
    }
  }
  lv_grps <- lapply(setNames(nm = grps), function(g) {
    as.character(newdata[[g]])
  })
  lvls_new <- lapply(setNames(nm = grps), function(g) {
    levels(factor(newdata[[g]]))
  })
  coefs <- do.call(cbind, lapply(fits, `[[`, "coefficients"))
  prd <- smooth_design_x(des, newdata) %*% coefs
  for (s in seq_along(fits)) {
    fit <- fits[[s]]
    for (g in grps) {
      lv <- lv_grps[[g]]
      b <- fit$ranef[[g]]
      lv_new <- if (pred_new) lvls_new[[g]] else setdiff(lvls_new[[g]], names(b))
      b_lv <- if (pred_new) rep(0, length(lv)) else unname(b[lv])
      b_lv[is.na(b_lv)] <- 0
      if (length(lv_new)) {
        b_new <- setNames(rnorm(length(lv_new), sd = fit$sd[[g]]), lv_new)
        is_new <- lv %in% lv_new
        b_lv[is_new] <- b_new[lv[is_new]]
      }
      prd[, s] <- prd[, s] + b_lv
    }
  }
  dimnames(prd) <- list(rownames(newdata), NULL)
  return(prd)
}

#' @noRd
#' @export
predict.projpred_gamm_fixed <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    stop("Internal error: predict.projpred_gamm_fixed() needs `newdata`. ",
         "Please notify the package maintainer.")
  }
  return(subprd_gamm_fixed(list(object), newdata))
}

#' @noRd
#' @export
coef.projpred_gamm_fixed <- function(object, ...) {
  return(object$coefficients)
}

#' @noRd
#' @export
formula.projpred_gamm_fixed <- function(x, ...) {
  return(x$formula)
}

#' @noRd
#' @export
get_subparams.projpred_gamm_fixed <- function(x, ...) {
  # The same elements as a `projpred_mlvl` fit (coefficients, SDs and
  # intercepts of the grouping variables):
  return(get_subparams.projpred_mlvl(x, ...))
}
