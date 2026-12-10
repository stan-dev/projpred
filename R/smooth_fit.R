# Additive submodels on a fixed basis
# ------------------------------------
#
# For a Gaussian submodel with the identity link (also in the latent
# projection), smooth terms (s(), t2()) and no group-level terms, divmin() fits
# all projected draws at once with divmin_smooth(). The basis of each smooth
# term comes from mgcv::smoothCon(absorb.cons = TRUE, modCon = 3) for the data
# of the reference model, including rows with weight 0, so the basis is the
# same in all submodels and in all folds of a LOO CV (except a fold whose
# left-out row has the only row of a level of a factor `by` variable: the
# basis of that fold has no smooth for this level). The fit of draw s solves
# the weighted penalized least-squares problem
#   min_b ||W^(1/2) (y_s - 1 a - X b)||^2 + b' (R + sum_k sp_k S_k) b,
# where X holds the centered columns of the parametric terms and the smooth
# bases, S_k the penalty matrices of mgcv::smoothCon(), and R the ridge
# `regul * diag(sd^2)` of glm_ridge(). One vector `sp` serves all draws: it
# minimizes the GCV score summed over the draws (each draw with its weight; see
# draw_wts()), so that one Cholesky factor gives the coefficients of all
# draws. Each draw gets a `subfit_smooth` object.

# The arguments of mgcv::gam() in the `...` of divmin() that divmin_smooth()
# accepts (other arguments of gam(), for example `method`, give the fits of
# gam()). Arguments that gam() does not take (for example `regul`, or the
# arguments of proj_linpred() that reach divmin() through project()) do not
# matter:
smooth_fit_gam_args <- c("data", "family", "weights", "offset")

# Whether divmin_smooth() applies to the arguments `dot_args` of divmin().
smooth_fit_ok <- function(dot_args) {
  fam <- dot_args$family
  offs <- dot_args[["offset"]]
  getOption("projpred.smooth_fixed_basis", TRUE) &&
    !is.null(fam) && identical(fam$family, "gaussian") &&
    identical(fam$link, "identity") && !isTRUE(fam$for_augdat) &&
    all(intersect(names(dot_args), methods::formalArgs(mgcv::gam)) %in%
          smooth_fit_gam_args) &&
    is.data.frame(dot_args$data) &&
    (is.null(offs) || all(offs == 0)) &&
    (is.null(dot_args$weights) ||
       (length(dot_args$weights) == nrow(dot_args$data) &&
          all(is.finite(dot_args$weights)) && all(dot_args$weights >= 0) &&
          any(dot_args$weights > 0)))
}

# The design of the right-hand side of `formula` for `data`: the terms of the
# parametric part (with the factor levels and contrasts of `data`) and the
# smooth objects of mgcv::smoothCon() (without their model matrices). Returns
# `NULL` if a term is not covered (group-level or offset terms, a smooth term
# that mgcv::smoothCon() cannot build as one smooth or, with a factor `by`
# variable, as one smooth for each level).
smooth_design <- function(formula, data) {
  trms <- extract_terms_response(formula)
  if (length(trms$group_terms) > 0 || length(trms$offset_terms) > 0 ||
      !isTRUE(trms$global_intercept) || length(trms$additive_terms) == 0) {
    return(NULL)
  }
  par_trms <- c(trms$individual_terms, trms$interaction_terms)
  # The environment of `formula` gives projpred's mo() (see mo_formula_env()),
  # and the terms of the model frame store the levels of the mo() terms for
  # new data (see makepredictcall.mo_basis()):
  tt <- terms(as.formula(
    paste("~", if (length(par_trms)) paste(par_trms, collapse = " + ") else 1),
    env = environment(formula)
  ))
  mf <- stats::model.frame(tt, data = data, drop.unused.levels = TRUE)
  if (nrow(mf) != nrow(data)) {
    return(NULL)
  }
  x_par <- stats::model.matrix(tt, data = mf)
  # For new data, the terms of the model frame keep the data-dependent bases
  # of the training data (attribute "predvars", for example of scale() or
  # poly()):
  tt_pred <- attr(mf, "terms")
  # One smooth for each term, or (for a factor `by` variable) one smooth for
  # each level of the factor, each with its own penalties. A level without
  # rows would give a smooth with columns of 0, so unused levels are dropped
  # (a new level gives `NA` predictions, see smooth_design_x()). Unused levels
  # of the factor of a factor smooth are dropped, too; a new level gives the
  # contribution 0 there (mgcv::PredictMat()).
  fac_nms <- unlist(lapply(trms$additive_terms, function(lab) {
    c(smooth_by(lab), smooth_fs_factor(lab))
  }))
  for (by in unique(fac_nms)) {
    by <- unquote_names(by)
    if (is.factor(data[[by]])) {
      data[[by]] <- droplevels(data[[by]])
    }
  }
  smooths <- lapply(trms$additive_terms, function(lab) {
    spec <- eval(str2lang(lab), list(s = mgcv::s, t2 = mgcv::t2), baseenv())
    # With `modCon = 3` (as in brms), mgcv::PredictMat() gives the same basis
    # as mgcv::smoothCon() also for t2() terms:
    sm <- tryCatch(mgcv::smoothCon(spec, data = data, absorb.cons = TRUE,
                                   modCon = 3),
                   error = function(e) NULL)
    n_sm <- if (is.null(smooth_by(lab))) 1L else nlevels(data[[spec$by]])
    if (length(sm) != n_sm || !all(vapply(sm, function(sm_j) {
      is.matrix(sm_j$X) && nrow(sm_j$X) == nrow(data) &&
        all(is.finite(sm_j$X))
    }, logical(1)))) {
      return(NULL)
    }
    sm
  })
  if (any(vapply(smooths, is.null, logical(1)))) {
    return(NULL)
  }
  smooths <- unlist(smooths, recursive = FALSE)
  x_sm <- lapply(smooths, `[[`, "X")
  # Positions of the smooth coefficients (after the parametric ones):
  ends <- ncol(x_par) + cumsum(vapply(x_sm, ncol, integer(1)))
  idxs <- Map(function(end, x) end - ncol(x) + seq_len(ncol(x)), ends, x_sm)
  labs <- vapply(smooths, `[[`, character(1), "label")
  coef_nms <- c(colnames(x_par), unlist(Map(function(lab, x) {
    paste0(lab, ".", seq_len(ncol(x)))
  }, labs, x_sm)))
  smooths <- lapply(smooths, function(sm) {
    sm$X <- NULL
    sm
  })
  des <- list(tt = stats::delete.response(tt_pred),
              xlev = .getXlevels(tt, mf),
              contrasts = attr(x_par, "contrasts"), smooths = smooths,
              idxs = idxs, coef_nms = coef_nms)
  x <- cbind(x_par, do.call(cbind, x_sm))
  colnames(x) <- coef_nms
  # (`mf` and `x_par`: for the sign groups of the mo() terms, see
  # smooth_mo_groups().)
  return(list(des = des, x = x, mf = mf, x_par = x_par))
}

# The sign groups of the mo() terms (see mo_groups_x()) of the design `dsg`
# (output of smooth_design()), as columns of its model matrix without the
# intercept column (the parametric columns come first).
smooth_mo_groups <- function(dsg) {
  return(mo_groups_x(dsg$mf, dsg$x_par))
}

# The model matrix (with the intercept column) of the design `des` (see
# smooth_design()) for `newdata`.
smooth_design_x <- function(des, newdata) {
  # A missing value in a predictor gives a row of `NA` (as predict.gam()):
  mf <- stats::model.frame(des$tt, data = newdata, xlev = des$xlev,
                           na.action = stats::na.pass)
  x_par <- stats::model.matrix(des$tt, data = mf,
                               contrasts.arg = des$contrasts)
  if (nrow(x_par) != nrow(newdata)) {
    stop("Internal error: the model matrix of the submodel has other rows ",
         "than the data. Please notify the package maintainer.")
  }
  # The levels of the factor `by` variables (one smooth for each level;
  # several smooth terms can have the same `by` variable):
  by_lvls <- list()
  for (sm in des$smooths) {
    if (!identical(sm$by, "NA") && !is.null(sm$by.level)) {
      by_lvls[[sm$by]] <- unique(c(by_lvls[[sm$by]], sm$by.level))
    }
  }
  x_sm <- Map(function(sm, idx) {
    x_j <- matrix(NA_real_, nrow(newdata), length(idx))
    ok <- stats::complete.cases(newdata[sm$term])
    # A level of the `by` variable that the fit does not know gives `NA` (as
    # predict.gam(), which warns):
    if (!is.null(by_lvls[[sm$by]])) {
      if (is.null(newdata[[sm$by]])) {
        stop("Variable `", sm$by, "` (the `by` variable of a smooth term) ",
             "is not a column of `newdata`.")
      }
      ok <- ok & as.character(newdata[[sm$by]]) %in% by_lvls[[sm$by]]
      # mgcv::PredictMat() needs a factor (a character column, as from
      # predict.gam(), is converted):
      newdata[[sm$by]] <- factor(as.character(newdata[[sm$by]]),
                                 levels = by_lvls[[sm$by]])
    }
    if (any(ok)) {
      x_j[ok, ] <- mgcv::PredictMat(sm, data = newdata[ok, , drop = FALSE])
    }
    x_j
  }, des$smooths, des$idxs)
  # One warning for all levels of the `by` variables that the fit does not
  # know (predict.gam() also warns):
  lvls_new <- lapply(setNames(nm = names(by_lvls)), function(by) {
    lv <- as.character(newdata[[by]])
    setdiff(unique(lv[!is.na(lv)]), by_lvls[[by]])
  })
  lvls_new <- lvls_new[lengths(lvls_new) > 0]
  if (length(lvls_new)) {
    warning("The submodel fit does not know the level(s) ",
            paste(vapply(names(lvls_new), function(by) {
              paste0(paste0("`", lvls_new[[by]], "`", collapse = ", "),
                     " of the `by` variable `", by, "`")
            }, character(1)), collapse = "; "),
            ". The predictions for these observations are `NA`.",
            call. = FALSE)
  }
  x <- cbind(x_par, do.call(cbind, x_sm))
  colnames(x) <- des$coef_nms
  return(x)
}

# The penalized least-squares fits of all draws, or `NULL` if divmin_smooth()
# does not apply. `formulas` are the formulas of the draws (see divmin()),
# `dot_args` the other arguments of divmin() and `wdraws` the weights of the
# draws (see draw_wts()). `mo_signs` (argument `projpred_mo_signs` of divmin())
# gives the monotonic projection of mo() terms (see smooth_pls()).
divmin_smooth <- function(formulas, dot_args, do_check_conv = TRUE,
                          wdraws = NULL, mo_signs = NULL) {
  if (!smooth_fit_ok(dot_args)) {
    return(NULL)
  }
  regul <- dot_args$regul %||% 1e-4
  # A smaller ridge makes the residual sums of squares from the
  # cross-products inaccurate for overlapping smooth terms:
  if (!isTRUE(regul >= 1e-6)) {
    return(NULL)
  }
  data <- dot_args$data
  w <- dot_args$weights %||% rep(1, nrow(data))
  # Factor levels that only rows with weight 0 have (in a LOO CV, the left-out
  # observation): as in the fits of mgcv::gam() (see data_without_weight0()),
  # these rows get a level of the other rows, and the predictions recode the
  # lost levels (see recode_lost_levels()). The rows stay in the data, so that
  # the smooth bases are those of all rows. A recoded row of a factor `by`
  # variable goes into the smooth of its new level. A lost level of a mo()
  # variable becomes a neighboring level (see lost_levels_mo()), so the mo()
  # columns are those of the other rows. A numeric mo() variable that also
  # occurs outside mo() is not recoded; a mo() column that only the rows with
  # weight 0 vary gets the coefficient 0 (see smooth_pls()).
  lost_lvls <- NULL
  if (any(w == 0)) {
    lost_lvls <- lost_levels(data, keep = w != 0, formula = formulas[[1]])
    if (length(lost_lvls)) {
      data <- drop_lost_levels(recode_lost_levels(data, lost_lvls),
                               lost_lvls)
    }
  }
  dsg <- smooth_design(formulas[[1]], data)
  if (is.null(dsg)) {
    return(NULL)
  }
  resp_nms <- vapply(formulas, function(fml) deparse_combine(fml[[2]]),
                     character(1))
  if (!all(resp_nms %in% names(data))) {
    return(NULL)
  }
  y <- as.matrix(data[resp_nms])
  if (anyNA(y)) {
    return(NULL)
  }
  mo_groups <- NULL
  if (!is.null(mo_signs)) {
    # (Cases that mo_sign_groups() does not support keep the other fitters.)
    mo_groups <- tryCatch(smooth_mo_groups(dsg),
                          error = null_unless_internal)
    if (is.null(mo_groups)) {
      return(NULL)
    }
  }
  fit <- smooth_pls(dsg$x, y, w, des = dsg$des, regul = regul,
                    wd = draw_wts(wdraws, ncol(y)), mo_groups = mo_groups,
                    mo_signs = mo_signs)
  if (is.null(fit)) {
    return(NULL)
  }
  outdmin <- lapply(seq_along(formulas), function(s) {
    structure(list(coefficients = fit$coefs[, s], formula = formulas[[s]],
                   design = dsg$des, sp = fit$sp, edf = fit$edf,
                   converged = fit$converged),
              class = "subfit_smooth")
  })
  check_conv(outdmin, rep(0L, length(outdmin)), do_check = do_check_conv)
  attr(outdmin, "projpred_lost_lvls") <- if (length(lost_lvls)) lost_lvls
  return(outdmin)
}

# The penalized least-squares fits (see the top of this file) of the draws
# `y` (one column per draw) on the model matrix `x` (with the intercept
# column) with the observation weights `w` and the weights `wd` of the draws
# (mean 1; see draw_wts()). Returns the coefficients (one
# column per draw), `sp`, the effective degrees of freedom `edf` and
# `converged`, or `NULL` if the system is singular.
# Monotonic projection of mo() terms: `mo_groups` are the sign groups (see
# smooth_mo_groups()) and `mo_signs` the signs from the full model (an S x G
# matrix, see mo_full_signs()). Each draw whose unconstrained solution has a
# sign group with coefficients of both signs is solved again at the same
# smoothing parameters with the signs fixed (see mlvl_fixed_mo_fix()). `sp`
# and `edf` come from the unconstrained solutions. Returns `NULL` if a
# constrained solution fails.
smooth_pls <- function(x, y, w, des, regul, wd = rep(1, ncol(y)),
                       mo_groups = NULL, mo_signs = NULL) {
  sum_w <- sum(w)
  n_pos <- sum(w > 0)
  x_noi <- x[, -1, drop = FALSE]
  x_means <- colSums(x_noi * w) / sum_w
  y_means <- colSums(y * w) / sum_w
  xc <- sweep(x_noi, 2, x_means)
  yc <- sweep(y, 2, y_means)
  g_mat <- crossprod(xc, xc * w)
  # Columns without variance in the rows with a positive weight get the
  # coefficient 0: a numeric predictor or an interaction cell that only a row
  # with weight 0 has (lost_levels() handles only single factors). The
  # variance is relative to the mean square of the column, not to the other
  # columns. This ratio is about 2e-32 (rounding noise) for a constant column
  # and 3.5e-13 for a time in seconds 1.7e9 + N(0, 1000^2). (`x * (x * w)`
  # gives 0, not `Inf * 0`, in a row with weight 0.)
  sd2 <- nrow(x) / (nrow(x) - 1) * diag(g_mat) / sum_w
  keep <- sd2 > 1e-20 * colSums(x_noi * (x_noi * w)) / sum_w
  c_mat <- crossprod(xc[, keep, drop = FALSE] * w, yc)
  yy <- colSums(yc^2 * w)
  g_k <- g_mat[keep, keep, drop = FALSE]
  base <- g_k
  diag(base) <- diag(base) + regul * sd2[keep]
  # The penalty matrices in the coordinates of the kept columns (without the
  # intercept):
  pens <- unlist(lapply(seq_along(des$smooths), function(j) {
    idx <- des$idxs[[j]] - 1L
    lapply(des$smooths[[j]]$S, function(s_k) {
      pen <- matrix(0, ncol(x_noi), ncol(x_noi))
      pen[idx, idx] <- s_k
      pen[keep, keep, drop = FALSE]
    })
  }), recursive = FALSE)
  solve_rho <- function(rho) {
    a_mat <- base
    for (k in seq_along(pens)) {
      a_mat <- a_mat + exp(rho[k]) * pens[[k]]
    }
    r <- tryCatch(chol(a_mat), error = function(e) NULL)
    if (is.null(r)) {
      return(NULL)
    }
    b <- backsolve(r, forwardsolve(t(r), c_mat))
    edf <- 1 + sum(diag(backsolve(r, forwardsolve(t(r), g_k))))
    rss <- yy - 2 * colSums(b * c_mat) + colSums(b * (g_k %*% b))
    list(b = b, edf = edf, rss = rss)
  }
  # The logarithm of the GCV score (better scaled for the optimizer):
  log_gcv <- function(rho) {
    f <- solve_rho(rho)
    if (is.null(f) || !is.finite(f$edf) || n_pos - f$edf < 0.5) {
      return(Inf)
    }
    # Below 1e-10 of the total sum of squares, the residual sum of squares
    # from the cross-products is rounding noise:
    out <- log(n_pos * max(sum(wd * f$rss), 1e-10 * sum(wd * yy), 1e-300)) -
      2 * log(n_pos - f$edf)
    if (is.finite(out)) out else Inf
  }
  # Start values: a penalty of the size of the data information of its
  # columns, and 8 units of log(sp) below and above:
  off <- vapply(pens, function(pen) {
    on_pen <- diag(pen) > 0
    log(mean(diag(g_k)[on_pen]) / mean(diag(pen)[on_pen]))
  }, numeric(1))
  if (!all(is.finite(off))) {
    return(NULL)
  }
  opts <- lapply(c(0, -8, 8), function(shift) {
    tryCatch(stats::nlminb(off + shift, log_gcv, lower = off - 25,
                           upper = off + 25),
             error = function(e) NULL)
  })
  opts <- opts[!vapply(opts, is.null, logical(1))]
  if (!length(opts)) {
    return(NULL)
  }
  best <- opts[[which.min(vapply(opts, `[[`, numeric(1), "objective"))]]
  # nlminb() often stops early ("false convergence") where the score falls
  # slowly along one log smoothing parameter. A compass search (steps of 2 to
  # 0.25 in each log smoothing parameter, within the bounds) continues from
  # there, and nlminb() restarts from its result (for a descent that is not
  # along one parameter); this repeats while nlminb() lowers the score. A step
  # must lower the score by more than 1e-6, the size of its rounding noise
  # near the floor of the residual sum of squares:
  run_nlminb <- function(start) {
    tryCatch(stats::nlminb(start, log_gcv, lower = off - 25,
                           upper = off + 25),
             error = function(e) NULL)
  }
  compass <- function(best) {
    for (step in c(2, 1, 0.5, 0.25)) {
      # At most 50 sweeps per step size (the range of a parameter is 50):
      for (sweep in seq_len(50)) {
        improved <- FALSE
        for (k in seq_along(best$par)) {
          for (d in c(-step, step)) {
            rho <- best$par
            rho[k] <- min(max(rho[k] + d, off[k] - 25), off[k] + 25)
            if (rho[k] == best$par[k]) {
              next
            }
            obj <- log_gcv(rho)
            if (obj < best$objective - 1e-6) {
              best <- list(par = rho, objective = obj)
              improved <- TRUE
              break
            }
          }
        }
        if (!improved) {
          break
        }
      }
    }
    best
  }
  best <- list(par = best$par, objective = best$objective)
  for (round in seq_len(3)) {
    best <- compass(best)
    best_2 <- run_nlminb(best$par)
    if (is.null(best_2) || !(best_2$objective < best$objective - 1e-6)) {
      break
    }
    best <- list(par = best_2$par, objective = best_2$objective)
  }
  f <- solve_rho(best$par)
  if (is.null(f) || !is.finite(best$objective)) {
    return(NULL)
  }
  if (length(mo_groups) > 0) {
    # The sign groups in the kept columns (a dropped column has the
    # coefficient 0):
    grp_k <- lapply(mo_groups, function(g) {
      m <- match(g, which(keep))
      m[!is.na(m)]
    })
    has_cols <- lengths(grp_k) > 0
    if (any(has_cols)) {
      a_mat <- base
      for (k in seq_along(pens)) {
        a_mat <- a_mat + exp(best$par[k]) * pens[[k]]
      }
      f_mo <- tryCatch(
        mlvl_fixed_mo_fix(list(b = f$b, dpen = yy, a_mat = a_mat),
                          mo_groups = grp_k[has_cols],
                          keys = attr(mo_groups, "keys")[has_cols],
                          mo_signs = mo_signs, c_mat = c_mat, yy = yy,
                          sd_k = sqrt(sd2[keep])),
        error = null_unless_internal
      )
      if (is.null(f_mo)) {
        return(NULL)
      }
      f$b <- f_mo$b
    }
  }
  beta <- matrix(0, ncol(x_noi), ncol(y))
  beta[keep, ] <- f$b
  alpha <- y_means - drop(x_means %*% beta)
  coefs <- rbind(alpha, beta)
  dimnames(coefs) <- list(colnames(x), NULL)
  # Convergence: no step of 0.5 in one log smoothing parameter (within the
  # bounds) lowers the GCV score by more than 0.1 %. After the compass search,
  # this check fails only if a sweep limit was reached or a step of 0.25 moved
  # the point; it does not test descents that are not along one parameter.
  # nlminb() reports "false convergence" also if the minimum is at a bound or
  # the score is flat (for example, the submodel with all terms of the
  # reference model has the minimum at a smoothing parameter of 0), so its
  # code is not used:
  steps <- unlist(lapply(seq_along(off), function(k) {
    lapply(c(-0.5, 0.5), function(d) {
      rho <- best$par
      rho[k] <- min(max(rho[k] + d, off[k] - 25), off[k] + 25)
      rho
    })
  }), recursive = FALSE)
  converged <- all(vapply(steps, log_gcv, numeric(1)) >=
                     best$objective - 1e-3)
  return(list(coefs = coefs, sp = exp(best$par), edf = f$edf,
              converged = converged))
}

# The predictions of the `subfit_smooth` fits `fits` for `newdata` (one column
# per fit), with one model matrix for all fits, or `NULL` if the fits do not
# share their design.
subprd_smooth <- function(fits, newdata) {
  des <- fits[[1]]$design
  if (!all(vapply(fits, function(fit) identical(fit$design, des),
                  logical(1)))) {
    return(NULL)
  }
  coefs <- do.call(cbind, lapply(fits, `[[`, "coefficients"))
  return(smooth_design_x(des, newdata) %*% coefs)
}

#' @noRd
#' @export
predict.subfit_smooth <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    stop("Internal error: predict.subfit_smooth() needs `newdata`. Please ",
         "notify the package maintainer.")
  }
  return(smooth_design_x(object$design, newdata) %*% object$coefficients)
}

#' @noRd
#' @export
coef.subfit_smooth <- function(object, ...) {
  return(object$coefficients)
}

#' @noRd
#' @export
formula.subfit_smooth <- function(x, ...) {
  return(x$formula)
}

#' @noRd
#' @export
get_subparams.subfit_smooth <- function(x, ...) {
  return(replace_population_names(coef(x), ...))
}
