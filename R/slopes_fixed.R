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
# slopes_fixed_mo_sol() then solves the draws with a binding constraint again
# (element `mo_sol` of the output; `NULL` if this is not possible, see
# mo_smooth_fallback()). Element `coefs` (only with smooth terms) has the
# unconstrained population-level coefficients of the draws, one column per
# draw.
slopes_fixed_setup <- function(formulas, projpred_formulas_no_random,
                               projpred_random, dot_args, has_add,
                               wdraws = NULL, do_check_conv = TRUE,
                               mo_signs = NULL) {
  stopifnot(has_add || is.null(mo_signs))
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
      slopes_fixed_mo_sol(des, f = fit$f, w = w, formula = formulas[[1]],
                          data = data, mo_signs = mo_signs),
      error = null_unless_internal
    )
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
              mo_sol = mo_sol,
              coefs = if (has_add) {
                matrix(fit$f$beta, ncol = ncol(y), dimnames = list(
                  substring(colnames(des$X), nchar(des$prefix) + 1L), NULL
                ))
              }))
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
# and, with one column (or element) per such draw, the matrices `beta` and `u`,
# the penalized residual sums of squares `pwrss`, and the output of
# slopes_fixed_gam_change(). `groups` and `sd_k` are the sign groups and the
# scales of the columns, for mo_binding().
slopes_fixed_mo_sol <- function(des, f, w, formula, data, mo_signs) {
  # The sign groups from the parametric part of the formula (model.frame()
  # cannot evaluate s() and t2()):
  trms <- extract_terms_response(reformulas::nobars(formula))
  fml_par <- stats::as.formula(
    paste("~", paste(c(if (isTRUE(trms$global_intercept)) "1" else "0",
                       trms$individual_terms, trms$interaction_terms),
                     collapse = " + ")),
    env = environment(formula)
  )
  fr <- stats::model.frame(fml_par, data = data, drop.unused.levels = TRUE)
  mm <- stats::model.matrix(fml_par, data = fr)
  groups <- mo_sign_groups(fr, mm)
  if (length(groups) == 0) {
    return(list(binding = integer()))
  }
  keys <- attr(groups, "keys")
  groups <- lapply(groups, function(g) {
    match(paste0(des$prefix, colnames(mm)[g]), colnames(des$X))
  })
  if (anyNA(unlist(groups))) {
    stop("Internal error: the columns of the mo() terms are not in the model ",
         "matrix of the submodel. Please notify the package maintainer.")
  }
  a_mat <- crossprod(f$rx)
  c_mat <- a_mat %*% f$beta
  x_means <- colSums(des$X * w) / sum(w)
  sd_k <- sqrt(pmax(colSums(des$X^2 * w) / sum(w) - x_means^2, 0))
  f_mo <- mlvl_fixed_mo_fix(
    list(b = f$beta, dpen = f$pwrss, a_mat = a_mat), mo_groups = groups,
    keys = keys, mo_signs = mo_signs, c_mat = c_mat,
    yy = f$pwrss + colSums(f$beta * c_mat), sd_k = sd_k
  )
  binding <- which(colSums(f_mo$b != f$beta) > 0)
  if (length(binding) == 0) {
    return(nlist(binding, groups, sd_k))
  }
  beta <- f_mo$b[, binding, drop = FALSE]
  u <- f$solve_u(beta, binding)
  gam_new <- slopes_fixed_gam_change(
    des, d_beta = beta - f$beta[, binding, drop = FALSE],
    d_b = Matrix::crossprod(f$lt, u - f$u[, binding, drop = FALSE])
  )
  return(c(nlist(binding, groups, sd_k, beta = unname(beta), u,
                 pwrss = f_mo$dpen[binding]), gam_new))
}

# The changes `d_coef` of the coefficients of the `gam` part of a
# gamm4::gamm4() fit and `d_eta` of its linear predictor (one column per draw)
# for the changes `d_beta` of the population-level coefficients and `d_b` of
# the group-level coefficients of the lme4 part. `des` is the output of
# slopes_fixed_design_gamm(). The parametric coefficients are equal in both
# parts. The coefficients of a smooth term are in the basis of mgcv, so they
# come from the change of the linear predictor of this term. (One solve for
# all terms is not possible: a factor smooth contains the constant.) If the
# columns of a term do not reproduce the change, the intercept is added to the
# solve: for t2(), the `gam` part has centered columns, and the difference is a
# constant. Stops if the model matrix of a term does not have full rank, or if
# the change is not reproduced (for example t2() without an intercept).
slopes_fixed_gam_change <- function(des, d_beta, d_b) {
  x_gam <- stats::predict(des$gam, type = "lpmatrix")
  d_coef <- matrix(0, ncol(x_gam), ncol(d_beta))
  idx_par <- seq_len(des$gam$nsdf)
  d_coef[idx_par, ] <- d_beta[idx_par, ]
  d_eta <- des$X[, idx_par, drop = FALSE] %*% d_beta[idx_par, , drop = FALSE]
  cols_all <- idx_par
  for (sm in des$gam$smooth) {
    # The columns of the term without a penalty:
    pre_sm <- paste0(des$prefix, sm$label, "Fx")
    cols <- which(startsWith(colnames(des$X), pre_sm) &
                    grepl("^[0-9]+$", substring(colnames(des$X),
                                                nchar(pre_sm) + 1L)))
    cols_all <- c(cols_all, cols)
    rows <- unlist(lapply(match(sm$lmer.name, names(des$cnms)), function(k) {
      (des$Gp[k] + 1L):des$Gp[k + 1L]
    }))
    d_eta_sm <- des$X[, cols, drop = FALSE] %*% d_beta[cols, , drop = FALSE] +
      as.matrix(Matrix::crossprod(des$Zt[rows, , drop = FALSE],
                                  d_b[rows, , drop = FALSE]))
    d_eta <- d_eta + d_eta_sm
    idx <- sm$first.para:sm$last.para
    solve_sm <- function(x) {
      # (Columns of the same norm, so that the scales of the predictors do not
      # matter for the rank.)
      norms <- sqrt(colSums(x^2))
      norms[norms == 0] <- 1
      qr_x <- qr(sweep(x, 2, norms, "/"))
      if (qr_x$rank < ncol(x)) {
        stop("The model matrix of a smooth term does not have full rank.")
      }
      coefs <- qr.coef(qr_x, d_eta_sm) / norms
      # (The prediction matrix of mgcv and the columns of the lme4 part can
      # differ by more than 1e-8 of their size.)
      list(coefs = coefs, ok = max(abs(x %*% coefs - d_eta_sm)) <=
             1e-6 * max(abs(d_eta_sm), .Machine$double.xmin))
    }
    sol <- solve_sm(x_gam[, idx, drop = FALSE])
    if (!sol$ok && identical(colnames(x_gam)[1], "(Intercept)")) {
      idx <- c(1L, idx)
      sol <- solve_sm(x_gam[, idx, drop = FALSE])
    }
    if (!sol$ok) {
      stop("The `gam` part does not reproduce the constrained solution.")
    }
    d_coef[idx, ] <- d_coef[idx, ] + sol$coefs
  }
  if (!identical(sort(cols_all), seq_len(ncol(des$X)))) {
    stop("The population-level columns do not match the terms.")
  }
  return(nlist(d_coef, d_eta))
}

# Puts the constrained solutions `sol` (see slopes_fixed_mo_sol()) into the
# gamm4::gamm4() fits `outdmin` of the draws `sol$binding`. These fits must be
# at the theta of `sol`. The covariance matrices `Vp` and `Ve` and the effective
# degrees of freedom of the `gam` part stay those of the unconstrained fit
# (projpred does not use them).
slopes_fixed_mo_attach <- function(outdmin, sol) {
  # (`NA`: a draw that keeps its fit, see slopes_fixed_attach().)
  for (j in which(!is.na(sol$binding))) {
    fit <- outdmin[[sol$binding[j]]]
    mer <- fit$mer
    beta <- sol$beta[, j]
    u <- sol$u[, j]
    x <- lme4::getME(mer, "X")
    b <- Matrix::crossprod(lme4::getME(mer, "Lambdat"), u)
    # As in mo_lmer_cons(): the predictor and response modules are reference
    # objects, so update copies:
    mer@beta <- beta
    mer@u <- u
    pp <- mer@pp$copy()
    pp$setDelu(u - pp$u0)
    pp$setDelb(beta - pp$beta0)
    resp <- mer@resp$copy()
    resp$updateMu(drop(x %*% beta) + as.vector(
      Matrix::crossprod(lme4::getME(mer, "Zt"), b)
    ))
    mer@pp <- pp
    mer@resp <- resp
    df_res <- nrow(x) - ncol(x)
    cmp <- mer@devcomp$cmp
    cmp[["REML"]] <- cmp[["REML"]] +
      df_res * log(sol$pwrss[j] / cmp[["pwrss"]])
    cmp[["ussq"]] <- sum(u^2)
    cmp[["pwrss"]] <- sol$pwrss[j]
    cmp[["wrss"]] <- max(sol$pwrss[j] - sum(u^2), 0)
    cmp[["sigmaML"]] <- sqrt(sol$pwrss[j] / nrow(x))
    cmp[["sigmaREML"]] <- sqrt(sol$pwrss[j] / df_res)
    mer@devcomp$cmp <- cmp
    fit$mer <- mer
    # (`[]` keeps the attributes: gamm4::gamm4() gives a matrix with names for
    # some smooth terms. The parametric columns come first in both parts. The
    # coefficients of the sign groups are copied from the lme4 part, so that
    # those at a bound are exactly 0.)
    fit$gam$coefficients[] <- as.vector(fit$gam$coefficients) + sol$d_coef[, j]
    fit$gam$coefficients[unlist(sol$groups)] <- beta[unlist(sol$groups)]
    for (el in c("linear.predictors", "fitted.values")) {
      fit$gam[[el]] <- fit$gam[[el]] + sol$d_eta[, j]
    }
    fit$gam$residuals <- stats::residuals(mer)
    fit$gam$sig2 <- stats::sigma(mer)^2
    outdmin[[sol$binding[j]]] <- fit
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
  # The prefix that gamm4::gamm4() adds to the names of the population-level
  # columns ("X", or another one if a variable has the name `X`):
  prefix <- if (fit$gam$nsdf > 0) {
    sub(names(fit$gam$coefficients)[1], "", colnames(x)[1], fixed = TRUE)
  } else {
    "X"
  }
  return(list(X = x, full_rank = full_rank,
              Zt = methods::as(lme4::getME(mer, "Zt"), "dgCMatrix"),
              Lambdat = lambdat, Lind = lind, theta = theta,
              lower = lme4::getME(mer, "lower"), cnms = cnms,
              Gp = lme4::getME(mer, "Gp"),
              is_grp = !names(cnms) %in% sm_nms, gam = fit$gam,
              prefix = prefix))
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
# number of evaluations `n_eval`, the output `f` of solve_theta() at `theta`
# (with the coefficients of the draws) and the matrices C_k (`cov_rel`, one for
# each term of a grouping variable, `NULL` for the smooth terms; see the top of
# this file). Stops if the criterion is not finite.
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
# `setup$do_check_conv`, a warning gives the number of such fits. For the
# monotonic projection of mo() terms (`setup$mo_sol`), the constrained
# solutions are put into the fits first (see slopes_fixed_mo_attach()). If a
# draw with a fit at another theta violates the constraint, all draws keep
# their unconstrained fits (see mo_smooth_fallback()).
slopes_fixed_attach <- function(outdmin, setup) {
  at_theta <- vapply(outdmin, function(fit) {
    mer <- if (inherits(fit, "gamm4")) fit$mer else fit
    if (!inherits(mer, "merMod") || !identical(mer@cnms, setup$cnms)) {
      return(FALSE)
    }
    theta <- lme4::getME(mer, "theta")
    length(theta) == length(setup$theta) &&
      all(abs(theta - setup$theta) <= 1e-10 * pmax(abs(setup$theta), 1))
  }, logical(1))
  n_own <- sum(!at_theta)
  mo_sol <- setup$mo_sol
  if (!is.null(mo_sol)) {
    viol_own <- vapply(outdmin[!at_theta], function(fit) {
      b <- lme4::fixef(fit$mer, add.dropped = TRUE)
      b[is.na(b)] <- 0
      mo_binding(b, x = NULL, groups = mo_sol$groups, scale = mo_sol$sd_k)
    }, logical(1))
    if (any(viol_own)) {
      mo_smooth_fallback(setup$formula)
    } else {
      mo_sol$binding[!at_theta[mo_sol$binding]] <- NA
      outdmin <- slopes_fixed_mo_attach(outdmin, mo_sol)
    }
  }
  out <- Map(function(fit, ok) {
    if (!ok) {
      return(fit)
    }
    is_gamm <- inherits(fit, "gamm4")
    mer <- if (is_gamm) fit$mer else fit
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
  }, outdmin, at_theta)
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
