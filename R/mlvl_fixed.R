# Gaussian multilevel submodels on a fixed basis
# ----------------------------------------------
#
# For a Gaussian submodel with the identity link (also in the latent
# projection) whose group-level terms are all `(1 | <group>)`, divmin() fits
# all projected draws at once with divmin_mlvl_fixed(). The group-level effects
# of grouping variable k are the coefficients of the indicator columns Z_k of
# its levels, with the penalty lambda_k ||u_k||^2. The fit of draw s solves the
# weighted penalized least-squares problem
#   min_b ||W^(1/2) (y_s - 1 a - X b)||^2 + b' (R + sum_k lambda_k P_k) b,
# where X holds the centered population-level columns and the columns of all
# Z_k, P_k selects the columns of Z_k, and R is the ridge `regul * diag(sd^2)`
# of glm_ridge(). One vector `lambda` serves all draws: it minimizes the REML
# criterion summed over the draws (each draw with its weight, see draw_wts();
# the residual variance of each draw is profiled out), so that one
# Cholesky factor gives the coefficients of all draws. With one draw and
# without the ridge, the fit is that of lme4::lmer() with `REML = TRUE`.
#
# The SD of the group-level effects of term k in draw s (used for new group
# levels and by as.matrix()) is
#   sqrt(mean(u_ks^2) + sigma_s^2 * mean(diag((X'WX + R + P)^(-1))[term k])),
# the root mean square of the effects plus their mean conditional variance.
# This variance uses the penalties P divided by the squared scale of draw s,
# also for sigma_s (see draw_scales()), and u_ks the shared penalties.
# Each draw gets an object of class `projpred_mlvl` (see mlvl_laplace()).
# If the data give a group-level variance near 0, lambda is large and the fit
# ends without a warning (lme4::lmer() reports a singular fit there).

# The arguments of lme4::lmer() in the `...` of divmin() that
# divmin_mlvl_fixed() accepts (other arguments of lmer(), for example
# `control`, give the fits of lmer()). Arguments that lmer() does not take (for
# example `regul`, or the arguments of proj_linpred() that reach divmin()
# through project()) do not matter:
mlvl_fixed_lmer_args <- c("data", "weights", "offset")

# Whether divmin_mlvl_fixed() applies to the formula `formula` (of one draw)
# and the arguments `dot_args` of divmin().
mlvl_fixed_ok <- function(formula, dot_args) {
  fam <- dot_args$family
  offs <- dot_args[["offset"]]
  if (!getOption("projpred.mlvl_fixed_basis", TRUE) ||
      getOption("projpred.PQL", FALSE) ||
      !getOption("projpred.gaussian_not_as_generalized", TRUE) ||
      is.null(fam) || !identical(fam$family, "gaussian") ||
      !identical(fam$link, "identity") || isTRUE(fam$for_augdat) ||
      !all(intersect(names(dot_args), methods::formalArgs(lme4::lmer)) %in%
             mlvl_fixed_lmer_args) ||
      !is.data.frame(dot_args$data) ||
      !(is.null(offs) || all(offs == 0)) ||
      !isTRUE((dot_args$regul %||% 1e-4) >= 1e-6) ||
      is.null(mlvl_laplace_grps(formula))) {
    return(FALSE)
  }
  return(TRUE)
}

# Whether the projection onto the Gaussian multilevel submodel with the
# predictor terms `predictor_terms` uses draw-wise fits of lme4::lmer() or
# gamm4::gamm4() (for the warning of warn_instable_full_text()). The fits on a
# fixed basis (divmin_mlvl_fixed(), divmin_gamm_fixed()) and the fits at one
# theta for all draws (slopes_fixed_setup(), which covers the cases of the
# fits on a fixed basis) have a finite optimum and a stable group-level SD also
# for the submodel with all terms of the reference model. The arguments in
# `...` of the calling function are not checked here. The check is that of
# slopes_fixed_ok() and of the size limit of slopes_fixed_setup(), with these
# simplifications: the random columns of smooth terms do not count against
# `slopes_fixed_max_q`, and the availability of gamm4, the observation weights
# and a failure of the shared fit (which give draw-wise fits) are not checked.
mlvl_uses_lmer <- function(predictor_terms, refmodel) {
  fml <- make_formula(predictor_terms)
  fam <- refmodel$family
  has_add <- formula_contains_additive_terms(fml)
  bars <- reformulas::findbars(fml)
  # Monotonic projections of mo() terms are on the fixed basis only for random
  # intercepts (see divmin_mlvl_fixed() and divmin_gamm_fixed()). Without
  # smooth terms, other group-level terms give the constrained lmer() fits;
  # with smooth terms, they give the unconstrained fits at one relative
  # covariance factor (see mo_smooth_fallback()).
  if (!getOption("projpred.mlvl_fixed_basis", TRUE) ||
      (has_add && !getOption("projpred.smooth_fixed_basis", TRUE)) ||
      getOption("projpred.PQL", FALSE) ||
      !getOption("projpred.gaussian_not_as_generalized", TRUE) ||
      !uses_divmin(refmodel) || !identical(fam$link, "identity") ||
      isTRUE(fam$for_augdat) || length(bars) == 0 ||
      (has_mo_term(predictor_terms) && mo_monotone(refmodel) && !has_add &&
         is.null(mlvl_laplace_grps(fml)))) {
    return(TRUE)
  }
  # The limits of slopes_fixed_setup() on the group-level coefficients:
  data <- refmodel$fetch_data()
  rt <- tryCatch({
    vars <- unique(unlist(lapply(bars, all.vars)))
    fr <- stats::model.frame(stats::reformulate(vars), data = data)
    reformulas::mkReTrms(bars, fr)
  }, error = function(e) NULL)
  if (is.null(rt)) {
    return(TRUE)
  }
  nlev <- vapply(rt$flist, nlevels, integer(1))
  # Monotonic projections of mo() terms with more group levels than
  # divmin_mlvl_fixed() takes are draw-wise (the other cases that it leaves
  # to lme4::lmer(), for example offsets, are not checked here):
  if (has_mo_term(predictor_terms) && mo_monotone(refmodel) && !has_add &&
      sum(nlev) > mlvl_laplace_max_levels) {
    return(TRUE)
  }
  return(nrow(rt$Zt) > slopes_fixed_max_q || any(nlev >= nrow(data)))
}

# The penalized least-squares fits of all draws, or `NULL` if
# divmin_mlvl_fixed() does not apply. `formulas` are the formulas of the
# draws (see divmin()) and `dot_args` the other arguments of divmin(), after
# the removal of the rows with weight 0. `wdraws` are the weights of the draws
# (see draw_wts()). `mo_signs` (argument `projpred_mo_signs` of divmin(), an
# S x G matrix) gives the monotonic projection of mo() terms: the draws whose
# solution has a sign group with coefficients of both signs are solved again
# with the signs fixed (see mlvl_fixed_pls()).
divmin_mlvl_fixed <- function(formulas, dot_args, do_check_conv = TRUE,
                              wdraws = NULL, mo_signs = NULL) {
  if (!mlvl_fixed_ok(formulas[[1]], dot_args)) {
    return(NULL)
  }
  data <- dot_args$data
  resp_nms <- vapply(formulas, function(fml) deparse_combine(fml[[2]]),
                     character(1))
  if (!all(resp_nms %in% names(data))) {
    return(NULL)
  }
  y <- as.matrix(data[resp_nms])
  if (!is.numeric(y) || anyNA(y)) {
    return(NULL)
  }
  grps <- mlvl_laplace_grps(formulas[[1]])
  des <- mlvl_laplace_design(formulas[[1]], data, dot_args$weights, grps,
                             fam = 2L, center_rank = TRUE)
  # Without degrees of freedom for the residual variance, or with a grouping
  # variable that has a level for each observation, lme4::lmer() stops or
  # warns; leave these cases to lmer():
  if (is.null(des) || any(des$w <= 0) || nrow(des$x) - ncol(des$x) < 1 ||
      any(des$nlev >= nrow(des$x))) {
    return(NULL)
  }
  # The sign groups of the mo() terms (as columns of the population-level
  # model matrix without the intercept):
  mo_groups <- NULL
  if (!is.null(mo_signs)) {
    fr <- model.frame(reformulas::nobars(formulas[[1]]), data = data,
                      drop.unused.levels = TRUE)
    mo_groups <- mo_groups_x(fr, des$x)
  }
  # A failed fit returns NULL, and divmin() then uses lme4::lmer(). Throw
  # internal errors again.
  fit <- tryCatch(mlvl_fixed_pls(des, y, regul = dot_args$regul %||% 1e-4,
                                 wd = draw_wts(wdraws, ncol(y)),
                                 mo_groups = mo_groups, mo_signs = mo_signs),
                  error = null_unless_internal)
  if (is.null(fit)) {
    return(NULL)
  }
  optinfo <- list(lambda = setNames(fit$lambda, names(des$lvls)),
                  message = fit$message)
  outdmin <- lapply(seq_along(formulas), function(s) {
    new_projpred_mlvl(
      formula = formulas[[s]], family = "gaussian", link = "identity",
      terms = des$terms, xlevels = des$xlevels, contrasts = des$contrasts,
      coefficients = setNames(fit$beta[, s], colnames(des$x)),
      sd = setNames(sqrt(fit$tau2[, s]), names(des$lvls)),
      ranef = setNames(lapply(seq_along(des$lvls), function(k) {
        setNames(fit$u[[k]][, s], des$lvls[[k]])
      }), names(des$lvls)),
      deviance = fit$deviance, convergence = fit$convergence,
      optinfo = c(optinfo, list(sigma2 = fit$sigma2[s]))
    )
  })
  check_conv(outdmin, rep(0L, length(outdmin)), do_check = do_check_conv)
  return(outdmin)
}

# The REML criterion of mlvl_fixed_pls() for one grouping variable (columns
# `bz` of `base`) as a function of rho = log(lambda), from one
# eigendecomposition, so that one evaluation needs no Cholesky factor. With
# the population-level columns f and the group-level columns z of `base` (B,
# with the ridge), let S = B_zz - B_zf B_ff^-1 B_fz with eigenvalues `ev`, and
# let `rt2` hold the squares of the right-hand sides c_z - B_zf B_ff^-1 c_f in
# the eigenbasis (`wd`: the weights of the draws). For lambda = exp(rho),
#   c' A^-1 c = c_f' B_ff^-1 c_f + sum_i rt2_i / (ev_i + lambda),
#   log det A = log det B_ff + sum_i log(ev_i + lambda).
# Returns `NULL` (then mlvl_fixed_pls() uses one Cholesky factor per
# evaluation) if a factorization fails or if the smallest eigenvalue is so
# small relative to the largest one that the subtraction above makes it
# inaccurate (nearly collinear columns).
mlvl_fixed_crit_eig <- function(base, c_mat, yy, bz, n, p0,
                                wd = rep(1, ncol(c_mat))) {
  n_s <- ncol(c_mat)
  q <- length(bz)
  bf <- setdiff(seq_len(ncol(base)), bz)
  s_mat <- base[bz, bz, drop = FALSE]
  rhs <- c_mat[bz, , drop = FALSE]
  quad0 <- rep(0, n_s)
  ld0 <- 0
  if (length(bf)) {
    r_ff <- tryCatch(chol(base[bf, bf, drop = FALSE]),
                     error = function(e) NULL)
    if (is.null(r_ff)) {
      return(NULL)
    }
    h_fz <- forwardsolve(t(r_ff), base[bf, bz, drop = FALSE])
    h_fc <- forwardsolve(t(r_ff), c_mat[bf, , drop = FALSE])
    s_mat <- s_mat - crossprod(h_fz)
    rhs <- rhs - crossprod(h_fz, h_fc)
    quad0 <- colSums(h_fc^2)
    ld0 <- 2 * sum(log(diag(r_ff)))
  }
  eig <- tryCatch(eigen(s_mat, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eig) || !all(is.finite(eig$values))) {
    return(NULL)
  }
  ev <- eig$values
  if (min(ev) < 1e3 * .Machine$double.eps * max(abs(ev))) {
    return(NULL)
  }
  rt2 <- crossprod(eig$vectors, rhs)^2
  return(function(rho) {
    d <- ev + exp(rho)
    if (!isTRUE(all(d > 0))) {
      return(Inf)
    }
    dpen <- pmax(yy - quad0 - colSums(rt2 / d), 1e-10 * yy, 1e-300)
    ((n - p0) * sum(wd * log(dpen)) + n_s * (ld0 + sum(log(d)) - q * rho)) /
      (n_s * n)
  })
}

# The fits (see the top of this file) of the draws `y` (one column per draw)
# for the design `des` of mlvl_laplace_design(), with the weights `wd` of the
# draws (mean 1; see draw_wts()). Returns the population-level
# coefficients `beta` (with the intercept; one column per draw), the
# group-level effects `u` (one matrix per grouping variable: levels x draws),
# the variances `tau2` of the SD definition (grouping variables x draws),
# `lambda`, the residual variances `sigma2`, the REML deviance (mean over the
# draws), `convergence` (0 or 1) and `message`. Stops if the system is
# singular for all values of `lambda`.
#
# Monotonic projection of mo() terms: `mo_groups` are the sign groups (see
# mo_groups_x()) and `mo_signs` the signs from the full model (an S x G
# matrix, see mo_full_signs()). A draw whose solution has a sign group with
# coefficients of both signs (see mo_binding()) is solved again at the same
# `lambda` with the signs of the groups fixed (see mo_cons_signs()), by
# mo_bls_draw() (see mlvl_fixed_mo_fix()). `lambda` and the REML deviance come
# from the unconstrained solutions. The residual variance of such a draw comes
# from its constrained solution. The function also stops if bls_c() does not
# converge or if the Cholesky factor of the block of the columns outside the
# sign groups fails (only if a draw has a binding constraint).
mlvl_fixed_pls <- function(des, y, regul, wd = rep(1, ncol(y)),
                           mo_groups = NULL, mo_signs = NULL) {
  w <- des$w
  n <- nrow(des$x)
  n_s <- ncol(y)
  sum_w <- sum(w)
  x_noi <- des$x[, -1, drop = FALSE]
  p_fix <- ncol(x_noi)
  z_list <- lapply(seq_along(des$nlev), function(k) {
    z <- matrix(0, n, des$nlev[k])
    z[cbind(seq_len(n), des$grp[, k] + 1L)] <- 1
    z
  })
  xz <- cbind(x_noi, do.call(cbind, z_list))
  ends <- p_fix + cumsum(des$nlev)
  blocks <- Map(function(e, q) e - q + seq_len(q), ends, des$nlev)
  x_means <- colSums(xz * w) / sum_w
  y_means <- colSums(y * w) / sum_w
  xc <- sweep(xz, 2, x_means)
  yc <- sweep(y, 2, y_means)
  g_mat <- crossprod(xc, xc * w)
  sd2 <- diag(g_mat) / sum_w
  # mlvl_laplace_design() rejects a rank-deficient population-level model
  # matrix (with centered columns), so all columns are kept. A column whose
  # values differ only by rounding (variance below 1e-20 of its mean square,
  # the tolerance of smooth_pls()) passes that check; reject it as
  # gamm_fixed_pls() does. Each group level has a row with a positive weight
  # (see the caller), so the group-level columns have a variance unless a
  # factor has one level:
  keep <- rep(TRUE, ncol(xz))
  if (p_fix > 0L && any(sd2[seq_len(p_fix)] <=
                          1e-20 * colSums(x_noi * (x_noi * w)) / sum_w)) {
    stop("A column of the model matrix has no variance.")
  }
  if (any(sd2[unlist(blocks)] <= 0)) {
    stop("A grouping variable has only one level.")
  }
  g_k <- g_mat[keep, keep, drop = FALSE]
  c_mat <- crossprod(xc[, keep, drop = FALSE] * w, yc)
  yy <- colSums(yc^2 * w)
  base <- g_k
  diag(base) <- diag(base) + regul * sd2[keep]
  blocks_k <- lapply(blocks, function(bk) match(bk, which(keep)))
  q_k <- lengths(blocks_k)
  # The number of population-level coefficients (with the intercept):
  p0 <- 1L + sum(keep[seq_len(p_fix)])
  # With A = R'R, c' A^(-1) c = ||z||^2 for z = R'^(-1) c, so the criterion
  # needs only z; the coefficients b = R^(-1) z only for `with_b = TRUE`:
  solve_rho <- function(rho, with_inv = FALSE, with_b = TRUE) {
    a_mat <- base
    for (k in seq_along(blocks_k)) {
      bk <- blocks_k[[k]]
      diag(a_mat)[bk] <- diag(a_mat)[bk] + exp(rho[k])
    }
    r <- chol(a_mat)
    z <- backsolve(r, c_mat, transpose = TRUE)
    # The penalized residual sums of squares (with the ridge); below 1e-10 of
    # the total sums of squares, they are rounding noise:
    dpen <- pmax(yy - colSums(z^2), 1e-10 * yy, 1e-300)
    list(b = if (with_b) backsolve(r, z), dpen = dpen,
         logdet = 2 * sum(log(diag(r))),
         ainv = if (with_inv) {
           d_inv <- diag(chol2inv(r))
           vapply(blocks_k, function(bk) mean(d_inv[bk]), numeric(1))
         },
         a_mat = if (with_inv) a_mat)
  }
  # One grouping variable: the criterion (see crit() below) from one
  # eigendecomposition (see mlvl_fixed_crit_eig()):
  crit_eig <- NULL
  if (length(blocks_k) == 1L) {
    crit_eig <- mlvl_fixed_crit_eig(base, c_mat, yy, bz = blocks_k[[1]],
                                    n = n, p0 = p0, wd = wd)
  }
  # The REML criterion summed over the draws, divided by the number of draws
  # and the number of observations (better scaled for the optimizer):
  crit <- function(rho) {
    if (!is.null(crit_eig)) {
      return(crit_eig(rho))
    }
    f <- tryCatch(solve_rho(rho, with_b = FALSE), error = function(e) NULL)
    if (is.null(f)) {
      return(Inf)
    }
    ((n - p0) * sum(wd * log(f$dpen)) + n_s * (f$logdet - sum(q_k * rho))) /
      (n_s * n)
  }
  # Start values: a penalty of the size of the data information of the
  # columns, and 8 units of log(lambda) below and above:
  off <- vapply(blocks_k, function(bk) log(mean(diag(g_k)[bk])), numeric(1))
  run <- function(start) {
    tryCatch(stats::nlminb(start, crit, lower = off - 25, upper = off + 25),
             error = function(e) NULL)
  }
  opts <- Filter(Negate(is.null), lapply(c(0, -8, 8), function(shift) {
    run(off + shift)
  }))
  if (!length(opts)) {
    stop("The optimizer of the smoothing parameters failed.")
  }
  best <- opts[[which.min(vapply(opts, `[[`, numeric(1), "objective"))]]
  # One restart from the best point (nlminb() can stop early in flat parts of
  # the criterion):
  again <- run(best$par)
  if (!is.null(again) && again$objective < best$objective) {
    best <- again
  }
  if (!is.finite(best$objective)) {
    stop("The REML criterion is not finite.")
  }
  f <- solve_rho(best$par, with_inv = TRUE)
  dpen_unc <- f$dpen
  # Convergence: no log(lambda) at a bound, and no step of 0.5 in one
  # log(lambda) (within the bounds) lowers the mean REML deviance of the draws
  # by more than 0.01. nlminb() reports "false convergence" also in flat parts
  # of the criterion:
  at_bound <- any(abs(best$par - off) > 25 - 1e-6)
  steps <- unlist(lapply(seq_along(off), function(k) {
    lapply(c(-0.5, 0.5), function(d) {
      rho <- best$par
      rho[k] <- min(max(rho[k] + d, off[k] - 25), off[k] + 25)
      rho
    })
  }), recursive = FALSE)
  lower <- any(vapply(steps, crit, numeric(1)) < best$objective - 0.01 / n)
  if (length(mo_groups) > 0) {
    f <- mlvl_fixed_mo_fix(f, mo_groups = lapply(mo_groups, match,
                                                 which(keep)),
                           keys = attr(mo_groups, "keys"),
                           mo_signs = mo_signs, c_mat = c_mat, yy = yy,
                           sd_k = sqrt(sd2[keep]))
  }
  coefs <- matrix(0, ncol(xz), n_s)
  coefs[keep, ] <- f$b
  sigma2 <- f$dpen / (n - p0)
  u <- lapply(blocks, function(bk) coefs[bk, , drop = FALSE])
  # The conditional variances at the scale of each draw (see draw_scales()):
  scales <- draw_scales(function(l) {
    f_l <- solve_rho(best$par - 2 * l, with_b = FALSE)
    list(pwrss = f_l$dpen,
         logdet = f_l$logdet - sum(q_k * (best$par - 2 * l)))
  }, df = n - p0, n_s = n_s, add = pmax(f$dpen - dpen_unc, 0))
  ainv <- do.call(cbind, lapply(draw_scales_cov(function(l) {
    list(solve_rho(best$par - 2 * l, with_inv = TRUE, with_b = FALSE)$ainv)
  }, scales), `[[`, 1L))
  tau2 <- do.call(rbind, lapply(seq_along(blocks), function(k) {
    colMeans(u[[k]]^2) + sigma2 * ainv[k, ]
  }))
  alpha <- y_means - drop(x_means %*% coefs)
  return(list(
    beta = rbind(alpha, coefs[seq_len(p_fix), , drop = FALSE]), u = u,
    tau2 = tau2, lambda = exp(best$par),
    sigma2 = sigma2, deviance = best$objective * n,
    convergence = if (at_bound || lower) 1L else 0L,
    message = if (at_bound) {
      "a smoothing parameter is at a bound"
    } else if (lower) {
      "the REML criterion is not at its minimum"
    } else {
      best$message
    }
  ))
}

# The monotonic projection of mo() terms in mlvl_fixed_pls(). `f` is the
# output of solve_rho() there (with `a_mat`), `mo_groups` are the sign groups
# as indices of the rows of `f$b`, `keys` their keys (see mo_sign_groups()),
# `mo_signs` the signs from the full model (S x G, possibly with 0 columns),
# `c_mat` and `yy` the cross-products and the total sums of squares of
# mlvl_fixed_pls(), and `sd_k` the scales of the columns. The other columns
# (F) are profiled out: with the columns C of the sign groups, the problem of
# b_C has the matrix A_CC - A_CF A_FF^-1 A_FC and the vector
# c_C - A_CF A_FF^-1 c_F, and b_F = A_FF^-1 (c_F - A_FC b_C). As in
# gauss_mo_fix(), mo_bls_draw() solves the problem of each draw with a
# binding constraint on the scale of the standardized columns. The reduced
# system is small. A large penalty of a column outside the sign groups (for
# example a group-level variance near 0, or a smooth term that is linear in
# the projected draws) enters it only through A_FF^-1, so it does not make the
# reduced system ill-conditioned. Returns `f` with the
# constrained solutions and their penalized residual sums of squares.
mlvl_fixed_mo_fix <- function(f, mo_groups, keys, mo_signs, c_mat, yy, sd_k) {
  attr(mo_groups, "keys") <- keys
  sd_k[!(sd_k > 0)] <- 1
  binding <- which(vapply(seq_len(ncol(f$b)), function(s) {
    mo_binding(f$b[, s], x = NULL, groups = mo_groups, scale = sd_k)
  }, logical(1)))
  if (!length(binding)) {
    return(f)
  }
  a_mat <- f$a_mat
  cols_c <- unlist(mo_groups, use.names = FALSE)
  cols_f <- setdiff(seq_len(ncol(a_mat)), cols_c)
  # The sign groups as positions in `cols_c`:
  groups_c <- split(seq_along(cols_c),
                    rep(seq_along(mo_groups), lengths(mo_groups)))
  names(groups_c) <- NULL
  attr(groups_c, "keys") <- keys
  q_red <- a_mat[cols_c, cols_c, drop = FALSE]
  v_mat <- NULL
  if (length(cols_f) > 0) {
    r_f <- chol(a_mat[cols_f, cols_f, drop = FALSE])
    w_fc <- backsolve(r_f, a_mat[cols_f, cols_c, drop = FALSE],
                      transpose = TRUE)
    q_red <- q_red - crossprod(w_fc)
    # (Column j for the draw binding[j].)
    v_mat <- backsolve(r_f, c_mat[cols_f, binding, drop = FALSE],
                       transpose = TRUE)
  }
  sd_c <- sd_k[cols_c]
  q_std <- q_red / tcrossprod(sd_c)
  for (j in seq_along(binding)) {
    s <- binding[j]
    b_s <- f$b[, s]
    c_red <- c_mat[cols_c, s]
    if (!is.null(v_mat)) {
      c_red <- c_red - drop(crossprod(w_fc, v_mat[, j]))
    }
    b_cs <- mo_bls_draw(q_std, c_red / sd_c, sd_c * b_s[cols_c],
                        beta = b_s[cols_c], groups = groups_c,
                        signs_full = mo_signs_row(mo_signs, s))
    if (is.null(b_cs)) {
      stop("The bounded least-squares solution of the monotonic projection ",
           "did not converge.")
    }
    b_new <- numeric(length(b_s))
    b_new[cols_c] <- b_cs / sd_c
    if (length(cols_f) > 0) {
      b_new[cols_f] <- backsolve(
        r_f, v_mat[, j] - drop(w_fc %*% b_new[cols_c])
      )
    }
    f$b[, s] <- b_new
    f$dpen[s] <- max(yy[s] - 2 * sum(b_new * c_mat[, s]) +
                       sum(b_new * drop(a_mat %*% b_new)),
                     1e-10 * yy[s], 1e-300)
  }
  return(f)
}

# The weights of the projected draws in the criteria that the fits on a fixed
# basis sum over the draws (see mlvl_fixed_pls(), gamm_fixed_pls(),
# smooth_pls() and slopes_fixed_theta()): `wdraws` (for clustered draws, the
# cluster weights `p_ref$wdraws_prj`), normalized to mean 1. The weighted sum
# approximates the sum over all draws of the reference model. A draw with
# weight 0 (for example a cluster whose draws all have PSIS weight 0, see
# get_p_clust()) does not count in the criterion. Equal weights (and
# `wdraws = NULL` or unusable weights: negative, not finite or all 0) give
# weights of exactly 1, so the criteria are those of equal weights. `n_s` is
# the number of draws.
draw_wts <- function(wdraws, n_s) {
  if (is.null(wdraws) || length(wdraws) != n_s ||
      !all(is.finite(wdraws)) || any(wdraws < 0) || sum(wdraws) <= 0 ||
      max(wdraws) - min(wdraws) <= 1e-12 * max(wdraws)) {
    return(rep(1, n_s))
  }
  return(wdraws / mean(wdraws))
}
