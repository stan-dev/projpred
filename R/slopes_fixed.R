# Gaussian multilevel submodels with one relative covariance factor
# ------------------------------------------------------------------
#
# For a Gaussian submodel with the identity link (also in the latent
# projection) whose group-level terms the fits on a fixed basis
# (divmin_mlvl_fixed(), divmin_gamm_fixed()) do not cover, for example
# group-level slopes `(x | g)` (correlated or not) or several terms of one
# grouping variable, with or without smooth terms, divmin() fits all projected
# draws with one relative covariance factor theta (the parameter of lme4). theta
# minimizes the REML criterion of lme4 summed over the draws (each draw with its
# weight, see draw_wts(); the residual variance of each draw is profiled out),
# with one sparse Cholesky factor per value of theta for all draws (see
# slopes_fixed_theta()). The design (the model matrices and the structure of
# theta) comes from lme4::lFormula() for the first draw, or, with smooth terms,
# from a gamm4::gamm4() fit of the first draw at the start value of theta, so
# that theta has the order of the terms in the fits of lme4::lmer() and
# gamm4::gamm4(). Then each draw gets the fit of lme4::lmer() (through
# lmer_shared_fit()) or of gamm4::gamm4() (through fit_gamm_callback()) at this
# theta: the optimizer slopes_fixed_opt() only evaluates the deviance at its
# start value. So all methods for `lmerMod` and `gamm4` fits apply. The
# draw-wise divergence minimizer comes from slopes_fixed_setup(), so the
# parallel case and the capture of messages in divmin() are those of the
# draw-wise fits.
#
# The covariance matrix of the group-level effects of term k in draw s (for new
# group levels, see projpred_varcorr(), and for get_subparams()) generalizes the
# SD of the fits on a fixed basis (see mlvl_fixed_pls()):
#   Sigma_ks = mean_j(b_kjs b_kjs') + sigma_s^2 mean_j(C_kj),
# where b_kjs are the group-level effects of level j of term k, sigma_s is the
# residual SD (REML) and sigma_s^2 C_kj is the covariance matrix of b_kj given
# theta and the data (with the population-level coefficients integrated out
# under a flat prior). C_kj is the same for all draws. lme4 reports instead
# sigma_s^2 Lambda_k Lambda_k', which has no stable value if the submodel
# nearly reproduces the projected draws (then sigma_s goes to 0 and theta to
# infinity).

# The largest number of group-level coefficients (rows of `Zt`, including the
# penalized parts of smooth terms) for slopes_fixed_setup():
slopes_fixed_max_q <- 3000L

# Whether slopes_fixed_setup() applies to the formula `formula` (of one draw)
# and the arguments `dot_args` of divmin(). `has_add` indicates smooth terms.
slopes_fixed_ok <- function(formula, dot_args, has_add) {
  fam <- dot_args$family
  offs <- dot_args[["offset"]]
  formals_fitters <- c(methods::formalArgs(lme4::lmer),
                       if (has_add) methods::formalArgs(gamm4::gamm4))
  if (!getOption("projpred.mlvl_fixed_basis", TRUE) ||
      (has_add && (!getOption("projpred.smooth_fixed_basis", TRUE) ||
                     !requireNamespace("gamm4", quietly = TRUE))) ||
      getOption("projpred.PQL", FALSE) ||
      !getOption("projpred.gaussian_not_as_generalized", TRUE) ||
      is.null(fam) || !identical(fam$family, "gaussian") ||
      !identical(fam$link, "identity") || isTRUE(fam$for_augdat) ||
      !all(intersect(names(dot_args), formals_fitters) %in%
             c(mlvl_fixed_lmer_args, "family")) ||
      !is.data.frame(dot_args$data) ||
      !(is.null(offs) || all(offs == 0)) ||
      length(reformulas::findbars(formula)) == 0) {
    return(FALSE)
  }
  # (mo() terms in the population-level part are covered, also with smooth
  # terms: the gamm4::gamm4() fits at the shared factor predict them as the
  # draw-wise fits do.)
  return(TRUE)
}

# The optimizer for lme4 that returns its start value (after one evaluation of
# the deviance), so that lme4::lmer() and gamm4::gamm4() give the fit at a given
# theta (argument `start`). The signature and the output are those that lme4's
# optwrap() requires.
slopes_fixed_opt <- function(par, fn, lower, upper, control, ...) {
  return(list(par = par, fval = fn(par), conv = 0L, feval = 1L,
              message = "relative covariance factor fixed by projpred"))
}

# The control of lme4::lmer() (`gamm = FALSE`) or gamm4::gamm4() (`gamm =
# TRUE`) for the fits at a given theta: slopes_fixed_opt(), no numerical
# derivatives, no boundary check (lme4's check.boundary() could move theta),
# no restart at the boundary, and no message for a singular fit (a group-level
# variance of 0 in theta is a valid result of the shared fit).
slopes_fixed_control <- function(gamm = FALSE) {
  ctrl <- lme4::lmerControl(calc.derivs = FALSE, boundary.tol = 0,
                            restart_edge = FALSE,
                            check.conv.singular = "ignore")
  # gamm4::gamm4() takes `control$optimizer[[1]]`, and lme4::lmer() takes a
  # function:
  ctrl$optimizer <- if (gamm) {
    list(slopes_fixed_opt, slopes_fixed_opt)
  } else {
    slopes_fixed_opt
  }
  return(ctrl)
}

# The setup of the fits at one theta for all draws, or `NULL` if they do not
# apply. `formulas` are the formulas of the draws, `projpred_formulas_no_random`
# and `projpred_random` the parts of the formulas for gamm4::gamm4() (see
# divmin()), `dot_args` the other arguments of divmin() (after the removal of
# the rows with weight 0), `has_add` indicates smooth terms and `wdraws` are the
# weights of the draws (see draw_wts()). Returns a list with the draw-wise
# divergence minimizer `sdivmin` (for divmin()) and the elements that
# slopes_fixed_attach() uses.
#
# Monotonic projection of mo() terms (only with smooth terms): `mo_signs` as in
# divmin_gamm_fixed(). theta comes from the unconstrained REML criterion, and
# slopes_fixed_mo_fix() then solves the draws with a binding constraint again.
# In this case, the function also returns `NULL` if the constrained solution is
# not possible.
slopes_fixed_setup <- function(formulas, projpred_formulas_no_random,
                               projpred_random, dot_args, has_add,
                               wdraws = NULL, do_check_conv = TRUE,
                               mo_signs = NULL) {
  if (!slopes_fixed_ok(formulas[[1]], dot_args, has_add = has_add)) {
    return(NULL)
  }
  data <- dot_args$data
  n <- nrow(data)
  w <- dot_args$weights %||% rep(1, n)
  if (length(w) != n || !all(is.finite(w)) || any(w <= 0)) {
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
  ctrl <- slopes_fixed_control(gamm = has_add)
  lmer_dot_args <- dot_args[intersect(names(dot_args), c("data", "weights"))]
  # The design of the first draw. Without smooth terms, the messages and
  # warnings of lme4::lFormula() (for example about a rank-deficient model
  # matrix) go to the fit of the first draw (see slopes_fixed_sdivmin_lmer()).
  # With smooth terms, the design is a gamm4::gamm4() fit of the first draw at
  # the start value of theta, and the gamm4::gamm4() fit of each draw gives
  # these messages again. The number of group-level coefficients is known only
  # after this fit. The first draw is fitted again at the shared theta (its
  # design fit is at the start value).
  des <- tryCatch({
    if (has_add) {
      suppressMessages(suppressWarnings(slopes_fixed_design_gamm(
        formula = formulas[[1]],
        projpred_formula_no_random = projpred_formulas_no_random[[1]],
        projpred_random = projpred_random, dot_args = dot_args, ctrl = ctrl
      )))
    } else {
      slopes_fixed_design_lmer(formulas[[1]], lmer_dot_args = lmer_dot_args,
                               ctrl = ctrl)
    }
  }, error = function(e) NULL)
  if (is.null(des) || nrow(des$X) != n || ncol(des$Zt) != n ||
      nrow(des$Zt) > slopes_fixed_max_q) {
    return(NULL)
  }
  # With smooth terms, a rank-deficient population-level model matrix (for
  # example a parametric column that equals the linear part of a smooth term)
  # gives the draw-wise fits: lme4::lFormula() in gamm4::gamm4() drops columns,
  # and then the coefficients of the `gam` part do not match.
  if (has_add && !isTRUE(des$full_rank)) {
    return(NULL)
  }
  fit <- tryCatch(slopes_fixed_theta(des, y = y, w = w,
                                     wd = draw_wts(wdraws, ncol(y))),
                  error = function(e) NULL)
  if (is.null(fit)) {
    return(NULL)
  }
  mo_sol <- NULL
  if (!is.null(mo_signs)) {
    mo_sol <- tryCatch(
      slopes_fixed_mo_sol(des, f = fit$f, y = y, w = w, formula = formulas[[1]],
                          data = data, mo_signs = mo_signs),
      error = null_unless_internal
    )
    if (is.null(mo_sol)) {
      return(NULL)
    }
  }
  if (do_check_conv && !fit$converged) {
    warning(
      "The relative covariance factor of the group-level terms in the ",
      "multilevel submodel fits (shared by the ", length(formulas),
      " projected draws) might not be at the minimum of the REML criterion. ",
      "Global option `projpred.mlvl_fixed_basis = FALSE` gives draw-wise ",
      "fits of ", if (has_add) "gamm4::gamm4()" else "lme4::lmer()",
      " instead. Current submodel formula (right-hand side): ",
      deparse_combine(update(formulas[[1]], NULL ~ .))
    )
  }
  # The draw-wise divergence minimizer comes from a function of its own, so
  # that its environment (which the parallel case sends to the workers) holds
  # only the objects that it uses:
  sdivmin <- if (has_add) {
    slopes_fixed_sdivmin_gamm(theta = fit$theta, ctrl = ctrl)
  } else {
    slopes_fixed_sdivmin_lmer(
      theta = fit$theta, ctrl = ctrl, lmod0 = des$lmod, data = data,
      lmer_dot_args = lmer_dot_args[setdiff(names(lmer_dot_args), "data")],
      use_shared = getOption("projpred.lmer_shared", TRUE) &&
        lmer_shared_ok(),
      conds_first = des$conds, resp_first = formulas[[1]][[2]]
    )
  }
  return(list(sdivmin = sdivmin, theta = fit$theta, cov_rel = fit$cov_rel,
              cnms = des$cnms, Gp = des$Gp, is_grp = des$is_grp,
              do_check_conv = do_check_conv, formula = formulas[[1]],
              mo_sol = mo_sol))
}

# The constrained solutions of the monotonic projection of mo() terms at the
# theta of the output `f` of solve_theta() in slopes_fixed_theta() (with
# `full = TRUE`), for the draws whose unconstrained solution has a sign group
# with coefficients of both signs. With the group-level coefficients and the
# penalized coefficients of the smooth terms profiled out, the problem of the
# population-level coefficients beta has the matrix R_X' R_X and the
# unconstrained solution f$beta (see mlvl_fixed_mo_fix() for the constrained
# step). Then u = P' L^-T (c_u - R_ZX beta). `formula` is the formula of one
# draw, and `mo_signs` are the signs from the full model (see
# mo_full_signs()). Returns a list with the indices `binding` of these draws
# and, for all draws, the matrices `beta` and `u` and the penalized residual
# sums of squares `pwrss`; `z_sm` is the design of the penalized coefficients
# of the smooth terms (times Lambda), for slopes_fixed_mo_attach().
slopes_fixed_mo_sol <- function(des, f, y, w, formula, data, mo_signs) {
  # The sign groups from the parametric part of the formula. In the model
  # matrix of gamm4::gamm4(), its columns have the prefix "X":
  trms <- extract_terms_response(reformulas::nobars(formula))
  par_trms <- c(trms$individual_terms, trms$interaction_terms)
  fml_par <- stats::as.formula(paste("~", paste(c("1", par_trms),
                                                collapse = " + ")),
                               env = environment(formula))
  fr <- stats::model.frame(fml_par, data = data, drop.unused.levels = TRUE)
  mm <- stats::model.matrix(fml_par, data = fr)
  groups <- mo_sign_groups(fr, mm)
  keys <- attr(groups, "keys")
  groups <- lapply(groups, function(g) {
    match(paste0("X", colnames(mm)[g]), colnames(des$X))
  })
  if (anyNA(unlist(groups))) {
    stop("Internal error: the columns of the mo() terms are not in the model ",
         "matrix of the submodel. Please notify the package maintainer.")
  }
  beta <- f$beta
  u <- f$u
  pwrss <- f$pwrss
  binding <- integer()
  if (length(groups) > 0) {
    a_mat <- crossprod(f$rx)
    c_mat <- a_mat %*% beta
    sd_k <- sqrt(pmax(colSums(des$X^2 * w) / sum(w) -
                        (colSums(des$X * w) / sum(w))^2, 0))
    f_mo <- mlvl_fixed_mo_fix(
      list(b = beta, dpen = pwrss, a_mat = a_mat), mo_groups = groups,
      keys = keys, mo_signs = mo_signs, c_mat = c_mat,
      yy = pwrss + colSums(beta * c_mat), sd_k = sd_k
    )
    binding <- which(colSums(f_mo$b != beta) > 0)
    if (length(binding) > 0) {
      beta <- f_mo$b
      pwrss <- f_mo$dpen
      u[, binding] <- f$solve_u(beta[, binding, drop = FALSE], binding)
    }
  }
  sm_rows <- unlist(lapply(which(!des$is_grp), function(k) {
    (des$Gp[k] + 1L):des$Gp[k + 1L]
  }))
  z_sm <- as.matrix(Matrix::crossprod(
    des$Zt, Matrix::t(f$lt[sm_rows, , drop = FALSE])
  ))
  return(list(binding = binding, beta = beta, u = u, pwrss = pwrss,
              n = nrow(y), y = y, w = w, z_sm = z_sm, sm_rows = sm_rows))
}

# Puts the constrained solutions `sol` (see slopes_fixed_mo_sol()) into the
# gamm4::gamm4() fits `outdmin` of the draws `sol$binding`. The coefficients of
# the `gam` part are in the basis of mgcv, so they change by the coefficients
# that reproduce the change of the linear predictor (the `gam` model matrix has
# full rank, otherwise the function stops).
slopes_fixed_mo_attach <- function(outdmin, sol) {
  if (length(sol$binding) == 0) {
    return(outdmin)
  }
  x_gam <- NULL
  for (s in sol$binding) {
    fit <- outdmin[[s]]
    mer <- fit$mer
    if (is.null(x_gam)) {
      x_gam <- stats::predict(fit$gam, type = "lpmatrix")
      qr_gam <- qr(x_gam)
      if (qr_gam$rank < ncol(x_gam)) {
        stop("The model matrix of the smooth terms does not have full rank.")
      }
      x_mer <- lme4::getME(mer, "X")
    }
    beta <- sol$beta[, s]
    u <- sol$u[, s]
    d_eta <- drop(x_mer %*% (beta - mer@beta)) +
      drop(sol$z_sm %*% (u - mer@u)[sol$sm_rows])
    d_coef <- qr.coef(qr_gam, d_eta)
    if (max(abs(x_gam %*% d_coef - d_eta)) >
          1e-6 * max(abs(d_eta), .Machine$double.eps)) {
      stop("The `gam` part does not reproduce the constrained solution.")
    }
    # The lme4 part, as in mo_lmer_cons():
    mer@beta <- unname(beta)
    mer@u <- u
    pp <- mer@pp$copy()
    pp$setDelu(u - pp$u0)
    pp$setDelb(unname(beta) - pp$beta0)
    b <- drop(as.matrix(Matrix::crossprod(lme4::getME(mer, "Lambdat"), u)))
    mu <- drop(x_mer %*% beta) +
      drop(as.matrix(Matrix::crossprod(lme4::getME(mer, "Zt"), b)))
    resp <- mer@resp$copy()
    resp$updateMu(mu)
    mer@pp <- pp
    mer@resp <- resp
    cmp <- mer@devcomp$cmp
    cmp[["ussq"]] <- sum(u^2)
    cmp[["pwrss"]] <- sol$pwrss[s]
    cmp[["wrss"]] <- sol$pwrss[s] - sum(u^2)
    cmp[["sigmaML"]] <- sqrt(sol$pwrss[s] / sol$n)
    cmp[["sigmaREML"]] <- sqrt(sol$pwrss[s] / (sol$n - length(beta)))
    mer@devcomp$cmp <- cmp
    fit$mer <- mer
    fit$gam$coefficients <- fit$gam$coefficients + d_coef
    for (el in c("linear.predictors", "fitted.values")) {
      fit$gam[[el]] <- fit$gam[[el]] + d_eta
    }
    fit$gam$residuals <- fit$gam$residuals - d_eta
    fit$gam$sig2 <- stats::sigma(mer)^2
    outdmin[[s]] <- fit
  }
  return(outdmin)
}

# The draw-wise divergence minimizer of slopes_fixed_setup() without smooth
# terms: the fit of lme4::lmer() at `theta` (control `ctrl`), from the
# lme4::lFormula() result `lmod0` of the first draw (see lmer_shared_fit()) if
# `use_shared`, else from lme4::lmer() with the data `data` and the other
# arguments `lmer_dot_args` (for example `weights`). The messages and warnings
# `conds_first` of lme4::lFormula() for the design go to the draw with response
# `resp_first` (with `use_shared`; lme4::lmer() gives them for each draw), as
# from lme4::lmer(). After an error, the draw-wise fit of
# fit_glmer_callback().
slopes_fixed_sdivmin_lmer <- function(theta, ctrl, lmod0, data, lmer_dot_args,
                                      use_shared, conds_first, resp_first) {
  force(theta)
  force(ctrl)
  force(lmod0)
  force(data)
  force(lmer_dot_args)
  force(use_shared)
  force(conds_first)
  force(resp_first)
  return(function(formula, ...) {
    if (use_shared && identical(formula[[2]], resp_first)) {
      for (cnd in conds_first) {
        if (inherits(cnd, "warning")) warning(cnd) else message(cnd)
      }
    }
    # (The call stored in the fit has the same arguments in both cases.)
    lmer_args <- c(list(formula = formula, control = ctrl, data = data),
                   lmer_dot_args, list(start = theta))
    tryCatch({
      if (use_shared) {
        lmer_shared_fit(lmod0, formula = formula, data = data, control = ctrl,
                        lmer_args = lmer_args, start = theta)
      } else {
        do.call(lme4::lmer, lmer_args)
      }
    }, error = function(e) fit_glmer_callback(formula = formula, ...))
  })
}

# The draw-wise divergence minimizer of slopes_fixed_setup() with smooth terms:
# the fit of gamm4::gamm4() at `theta` (control `ctrl`) through
# fit_gamm_callback(). After an error, the draw-wise fit of
# fit_gamm_callback(). If theta has a zero element (a group-level variance at
# its lower bound 0, often the optimum), gamm4's getVb() tries the Cholesky
# factor of a singular matrix inside try(): CHOLMOD warns, and getVb() then
# computes the covariance matrix `Vp` of the `gam` part in another way. This
# warning (one per draw) is muffled; projpred does not use `Vp`.
slopes_fixed_sdivmin_gamm <- function(theta, ctrl) {
  force(theta)
  force(ctrl)
  return(function(formula, projpred_formula_no_random, projpred_random, ...) {
    tryCatch(
      withCallingHandlers(
        fit_gamm_callback(
          formula = formula,
          projpred_formula_no_random = projpred_formula_no_random,
          projpred_random = projpred_random, control = ctrl, start = theta,
          ...
        ),
        warning = function(w) {
          if (grepl("CHOLMOD warning 'not positive definite'",
                    conditionMessage(w), fixed = TRUE) &&
              any(vapply(sys.calls(), function(cl) {
                grepl("(^|:)getVb$", deparse(cl[[1]])[1])
              }, logical(1)))) {
            invokeRestart("muffleWarning")
          }
        }
      ),
      error = function(e) {
        fit_gamm_callback(
          formula = formula,
          projpred_formula_no_random = projpred_formula_no_random,
          projpred_random = projpred_random, ...
        )
      }
    )
  })
}

# The design of slopes_fixed_theta() from lme4::lFormula() for the formula
# `formula` of the first draw. Element `conds` holds the messages and warnings
# of lme4::lFormula().
slopes_fixed_design_lmer <- function(formula, lmer_dot_args, ctrl) {
  conds <- list()
  lmod <- withCallingHandlers(
    do.call(lme4::lFormula, c(list(formula = formula, control = ctrl),
                              lmer_dot_args)),
    message = function(m) {
      conds[[length(conds) + 1L]] <<- m
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      conds[[length(conds) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  rt <- lmod$reTrms
  lambdat <- methods::as(rt$Lambdat, "dgCMatrix")
  # lFormula() gives the indices of theta in the x slot:
  lambdat@x <- rt$theta[rt$Lind]
  return(list(lmod = lmod, conds = conds, X = lmod$X,
              Zt = methods::as(rt$Zt, "dgCMatrix"),
              Lambdat = lambdat, Lind = rt$Lind, theta = rt$theta,
              lower = rt$lower, cnms = rt$cnms, Gp = rt$Gp,
              is_grp = rep(TRUE, length(rt$cnms))))
}

# The design of slopes_fixed_theta() from the gamm4::gamm4() fit (through
# fit_gamm_callback()) of the first draw at the start value of theta, so that
# the order of the terms and the smooth columns are those of gamm4::gamm4().
slopes_fixed_design_gamm <- function(formula, projpred_formula_no_random,
                                     projpred_random, dot_args, ctrl) {
  fit <- do.call(fit_gamm_callback, c(
    list(formula = formula,
         projpred_formula_no_random = projpred_formula_no_random,
         projpred_random = projpred_random, control = ctrl),
    dot_args
  ))
  mer <- fit$mer
  theta <- lme4::getME(mer, "theta")
  lind <- lme4::getME(mer, "Lind")
  lambdat <- methods::as(lme4::getME(mer, "Lambdat"), "dgCMatrix")
  lambdat@x <- theta[lind]
  cnms <- mer@cnms
  sm_nms <- unlist(lapply(fit$gam$smooth, "[[", "lmer.name"))
  gp <- lme4::getME(mer, "Gp")
  x <- lme4::getME(mer, "X")
  # The coefficients of the `gam` part are the population-level coefficients
  # of `mer` and the coefficients of the random columns of the smooth terms
  # (a dropped column of a rank-deficient model matrix is missing in `mer`):
  n_sm_rnd <- sum(diff(gp)[names(cnms) %in% sm_nms])
  full_rank <- ncol(x) == length(fit$gam$coefficients) - n_sm_rnd &&
    qr(x)$rank == ncol(x)
  return(list(X = x, full_rank = full_rank,
              Zt = methods::as(lme4::getME(mer, "Zt"), "dgCMatrix"),
              Lambdat = lambdat, Lind = lind, theta = theta,
              lower = lme4::getME(mer, "lower"), cnms = cnms,
              Gp = lme4::getME(mer, "Gp"),
              is_grp = !names(cnms) %in% sm_nms))
}

# The theta that minimizes the REML criterion of lme4 summed over the draws `y`
# (one column per draw; observation weights `w`, weights `wd` of the draws with
# mean 1) for the design `des` (see slopes_fixed_design_lmer()). The residual
# variance of each draw is profiled out. Per draw (up to constants), the
# criterion is
#   log det(L L') + log det(R_X' R_X) + (n - p) log(pwrss_s),
# with L the sparse Cholesky factor of Lambda' Z' W Z Lambda + I (the same for
# all draws), R_X that of the population-level part, and pwrss_s the penalized
# weighted residual sum of squares of draw s. pwrss_s has a floor of 1e-10
# times the total sum of squares of draw s: if the submodel reproduces a draw,
# the criterion has no minimum without it. Returns `theta`, `converged`, the
# number of evaluations `n_eval` and the matrices C_k (`cov_rel`, one for each
# term of a grouping variable, `NULL` for the smooth terms; see the top of this
# file). Stops if the criterion is not finite.
slopes_fixed_theta <- function(des, y, w, wd = rep(1, ncol(y))) {
  n <- nrow(y)
  n_s <- ncol(y)
  p <- ncol(des$X)
  if (n - p < 1) {
    stop("No degrees of freedom for the residual variance.")
  }
  sw <- sqrt(w)
  xw <- des$X * sw
  yw <- y * sw
  y_means <- colSums(y * w) / sum(w)
  yy <- colSums(sweep(y, 2, y_means)^2 * w)
  ztw <- des$Zt %*% Matrix::Diagonal(x = sw)
  lt <- des$Lambdat
  # The symbolic factor at a theta without zero entries (at the start value,
  # the off-diagonal entries are 0, and the pattern would miss them):
  lt@x <- rep(1, length(lt@x))
  l_sym <- Matrix::Cholesky(Matrix::tcrossprod(lt %*% ztw), LDL = FALSE,
                            Imult = 1)
  solve_theta <- function(theta, full = FALSE) {
    lt@x <- theta[des$Lind]
    lz <- lt %*% ztw
    # At extreme values of theta, CHOLMOD can warn that the matrix is not
    # positive definite (in rounding); the factor is then not valid, and the
    # criterion is infinite (see crit()):
    l_fac <- withCallingHandlers(
      Matrix::update(l_sym, lz, mult = 1),
      warning = function(w) {
        if (grepl("CHOLMOD", conditionMessage(w), fixed = TRUE)) {
          stop("The sparse Cholesky factor is not valid.")
        }
      }
    )
    solve_l <- function(b) {
      as.matrix(Matrix::solve(l_fac, Matrix::solve(l_fac, b, system = "P"),
                              system = "L"))
    }
    cu <- solve_l(lz %*% yw)
    rzx <- solve_l(lz %*% xw)
    rx <- chol(crossprod(xw) - crossprod(rzx))
    beta <- backsolve(rx, forwardsolve(t(rx), crossprod(xw, yw) -
                                         crossprod(rzx, cu)))
    u <- as.matrix(Matrix::solve(
      l_fac, Matrix::solve(l_fac, cu - rzx %*% beta, system = "Lt"),
      system = "Pt"
    ))
    res <- yw - xw %*% beta - as.matrix(Matrix::crossprod(lz, u))
    pwrss <- pmax(colSums(res^2) + colSums(u^2), 1e-10 * yy, 1e-300)
    ld <- 2 * as.numeric(Matrix::determinant(l_fac, logarithm = TRUE,
                                             sqrt = TRUE)$modulus) +
      2 * sum(log(abs(diag(rx))))
    out <- list(crit = ld + (n - p) * sum(wd * log(pwrss)) / n_s)
    if (full) {
      # The spherical effects u of the draws `draws` for the population-level
      # coefficients `beta_new` (one column per draw):
      solve_u <- function(beta_new, draws) {
        as.matrix(Matrix::solve(
          l_fac, Matrix::solve(l_fac, cu[, draws, drop = FALSE] -
                                 rzx %*% beta_new, system = "Lt"),
          system = "Pt"
        ))
      }
      out <- c(out, nlist(solve_l, lt, rzx, rx, beta, u, pwrss, solve_u))
    }
    return(out)
  }
  n_eval <- 0L
  # The criterion of the mean draw (so that lme4's tolerances of the optimizer
  # for one fit apply):
  crit <- function(theta) {
    n_eval <<- n_eval + 1L
    f <- tryCatch(solve_theta(theta), error = function(e) NULL)
    if (is.null(f) || !is.finite(f$crit)) {
      return(Inf)
    }
    return(f$crit)
  }
  upper <- rep(Inf, length(des$theta))
  opt <- lme4::nloptwrap(des$theta, crit, lower = des$lower, upper = upper)
  # One restart from the result (the optimizer can stop early in flat parts of
  # the criterion):
  opt_2 <- lme4::nloptwrap(opt$par, crit, lower = des$lower, upper = upper)
  if (opt_2$fval < opt$fval) {
    opt <- opt_2
  }
  if (!is.finite(opt$fval)) {
    stop("The REML criterion is not finite.")
  }
  # Convergence: no step of each nonzero element of theta (by a factor of
  # exp(0.5) for the elements with lower bound 0, by half of its absolute value
  # for the others) lowers the criterion by more than 0.01:
  steps <- unlist(lapply(seq_along(opt$par), function(k) {
    th_k <- opt$par[k]
    if (th_k == 0) {
      return(list())
    }
    vals <- if (des$lower[k] == 0) {
      th_k * exp(c(-0.5, 0.5))
    } else {
      th_k + c(-0.5, 0.5) * abs(th_k)
    }
    lapply(vals, function(v) {
      th <- opt$par
      th[k] <- v
      th
    })
  }), recursive = FALSE)
  lower_found <- length(steps) > 0 &&
    any(vapply(steps, crit, numeric(1)) < opt$fval - 0.01)
  f <- solve_theta(opt$par, full = TRUE)
  return(list(theta = opt$par, converged = opt$conv == 0 && !lower_found,
              n_eval = n_eval, f = f,
              cov_rel = slopes_fixed_cov_rel(des, f)))
}

# The matrices C_k of the terms of grouping variables (see the top of this
# file), from the output `f` of solve_theta() in slopes_fixed_theta() with
# `full = TRUE`. With A = Lambda' Z' W Z Lambda + I = P' L L' P, the covariance
# of the spherical effects u given theta (with the population-level
# coefficients integrated out), divided by sigma^2, is
#   P' L^-T (I + G G') L^-1 P,  G = R_ZX R_X^-1,
# and b = Lambda u. So the covariance of b_c and b_d, divided by sigma^2, is
# K_c' K_d + (G' K_c)' (G' K_d), with the columns c and d of
# K = L^-1 P Lambda'.
# The columns of term k are level by level, with the coefficients of a level
# next to each other.
slopes_fixed_cov_rel <- function(des, f) {
  g_mat <- f$rzx %*% backsolve(f$rx, diag(ncol(f$rx)))
  lapply(seq_along(des$cnms), function(k) {
    if (!des$is_grp[k]) {
      return(NULL)
    }
    nc <- length(des$cnms[[k]])
    cols <- (des$Gp[k] + 1L):des$Gp[k + 1L]
    n_lvl <- length(cols) %/% nc
    m_k <- matrix(0, nc, nc)
    # Blocks of levels, so that K stays small:
    for (lvls in split(seq_len(n_lvl), ceiling(seq_len(n_lvl) / 200))) {
      cc <- cols[as.vector(outer(seq_len(nc), (lvls - 1L) * nc, "+"))]
      k_mat <- f$solve_l(f$lt[, cc, drop = FALSE])
      gk <- crossprod(g_mat, k_mat)
      for (a in seq_len(nc)) {
        ia <- seq(a, length(cc), by = nc)
        for (b in seq_len(a)) {
          ib <- seq(b, length(cc), by = nc)
          m_k[a, b] <- m_k[a, b] + sum(k_mat[, ia] * k_mat[, ib]) +
            sum(gk[, ia] * gk[, ib])
        }
      }
    }
    m_k[upper.tri(m_k)] <- t(m_k)[upper.tri(m_k)]
    m_k / n_lvl
  })
}

# Adds the covariance matrices of the group-level effects (see the top of this
# file) to the fits `outdmin` of the draws (from the draw-wise divergence
# minimizer of slopes_fixed_setup(), whose output is `setup`): attribute
# `projpred_vc` of an `lmerMod` fit, element `projpred_vc` of a `gamm4` fit. A
# fit at another theta (after an error, the draw-wise fit of lme4::lmer() or
# gamm4::gamm4()) keeps the covariance matrices of lme4; with
# `setup$do_check_conv`, a warning gives the number of such fits.
slopes_fixed_attach <- function(outdmin, setup) {
  if (!is.null(setup$mo_sol)) {
    outdmin <- slopes_fixed_mo_attach(outdmin, setup$mo_sol)
  }
  n_own <- 0L
  out <- lapply(outdmin, function(fit) {
    is_gamm <- inherits(fit, "gamm4")
    mer <- if (is_gamm) fit$mer else fit
    if (!inherits(mer, "merMod") || !identical(mer@cnms, setup$cnms)) {
      n_own <<- n_own + 1L
      return(fit)
    }
    theta <- lme4::getME(mer, "theta")
    if (length(theta) != length(setup$theta) ||
        any(abs(theta - setup$theta) >
              1e-10 * pmax(abs(setup$theta), 1))) {
      n_own <<- n_own + 1L
      return(fit)
    }
    b <- as.vector(lme4::getME(mer, "b"))
    sig2 <- stats::sigma(mer)^2
    vc <- lapply(seq_along(setup$cnms), function(k) {
      if (!setup$is_grp[k]) {
        return(NULL)
      }
      bm <- matrix(b[(setup$Gp[k] + 1L):setup$Gp[k + 1L]],
                   nrow = length(setup$cnms[[k]]))
      tcrossprod(bm) / ncol(bm) + sig2 * setup$cov_rel[[k]]
    })
    if (is_gamm) {
      fit$projpred_vc <- vc
    } else {
      attr(fit, "projpred_vc") <- vc
    }
    return(fit)
  })
  if (n_own > 0 && isTRUE(setup$do_check_conv)) {
    warning(
      "The multilevel submodel fits of ", n_own, " out of ", length(out),
      " projected draws failed at the relative covariance factor that the ",
      "draws share, so these draws have draw-wise fits (with the group-level ",
      "covariance matrices of lme4). Current submodel formula (right-hand ",
      "side): ", deparse_combine(update(setup$formula, NULL ~ .))
    )
  }
  return(out)
}

# lme4::VarCorr() of the lme4 fit `mer`, with the covariance matrices of
# `vc_attr` (from slopes_fixed_attach(); one element per term of `mer`, `NULL`
# keeps the matrix of lme4) and their SDs and correlations. Without `vc_attr`,
# the output of lme4::VarCorr().
projpred_varcorr <- function(mer, vc_attr = attr(mer, "projpred_vc")) {
  vc <- lme4::VarCorr(mer)
  if (is.null(vc_attr)) {
    return(vc)
  }
  if (length(vc_attr) != length(vc)) {
    stop("Internal error: the covariance matrices of a submodel fit do not ",
         "match its group-level terms. Please notify the package maintainer.")
  }
  for (k in seq_along(vc)) {
    if (is.null(vc_attr[[k]])) {
      next
    }
    m <- vc_attr[[k]]
    dimnames(m) <- dimnames(vc[[k]])
    sds <- sqrt(diag(m))
    cor_mat <- m / tcrossprod(sds)
    diag(cor_mat) <- 1
    attr(m, "stddev") <- stats::setNames(sds, rownames(m))
    attr(m, "correlation") <- cor_mat
    vc[[k]] <- m
  }
  return(vc)
}
