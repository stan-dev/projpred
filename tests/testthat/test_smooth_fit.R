# A Gaussian reference model with smooth terms (draws from the approximate
# posterior of a mgcv::gam() fit; no Stan fit is necessary).
refm_smooth_fit <- function(n = 60, ndraws = 20, seed = 7311,
                            latent = FALSE,
                            fml = y ~ s(x1) + t2(x2, x3) + f) {
  set.seed(seed)
  dat <- data.frame(x1 = runif(n), x2 = runif(n), x3 = rnorm(n),
                    f = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  # A variable on another scale (for scale(z)):
  dat$z <- 10 * dat$x3 + 5
  eta <- sin(2 * pi * dat$x1) + 2 * (dat$x2 - 0.5)^2 + 0.3 * dat$x3 +
    c(a = 0, b = 0.5, c = -0.5)[as.character(dat$f)]
  if (latent) {
    dat$y <- rbinom(n, 1, plogis(2 * eta))
    fam <- binomial()
  } else {
    dat$y <- eta + rnorm(n, sd = 0.3)
    fam <- gaussian()
  }
  fit <- suppressWarnings(mgcv::gam(fml, data = dat, family = fam,
                                    method = "REML"))
  beta <- t(mgcv::rmvn(ndraws, coef(fit), vcov(fit)))
  ref_predfun <- function(fit, newdata = NULL) {
    lp <- if (is.null(newdata)) {
      predict(fit, type = "lpmatrix")
    } else {
      predict(fit, newdata = newdata, type = "lpmatrix")
    }
    unname(lp %*% beta)
  }
  args <- list(fit, data = dat, formula = fml, family = fam,
               ref_predfun = ref_predfun,
               dis = rep(if (latent) 1 else sqrt(fit$sig2), ndraws))
  if (latent) {
    args <- c(args, list(latent = TRUE))
  }
  suppressWarnings(do.call(init_refmodel, args))
}

# Penalized weighted least squares of one draw `y` on the model matrix `x`
# (with intercept column) with the penalty `pen` (for the columns without the
# intercept) and the ridge of glm_ridge(), solved directly.
pls_direct <- function(x, y, w, pen, regul = 1e-4) {
  x_noi <- x[, -1, drop = FALSE]
  xc <- sweep(x_noi, 2, colSums(x_noi * w) / sum(w))
  sd2 <- nrow(x) / (nrow(x) - 1) * colSums(xc^2 * w) / sum(w)
  a <- crossprod(x, x * w)
  a[-1, -1] <- a[-1, -1] + pen + diag(regul * sd2, length(sd2))
  drop(solve(a, crossprod(x, y * w)))
}

test_that(paste(
  "divmin() fits Gaussian additive submodels on the fixed basis with one",
  "smoothing parameter vector for all draws"
), {
  skip_on_cran()
  refm <- refm_smooth_fit()
  for (weighted in c(FALSE, TRUE)) {
    info <- paste("weighted:", weighted)
    if (weighted) {
      set.seed(9203)
      refm$wobs <- runif(length(refm$wobs), 0.5, 2)
      refm$wobs[c(4, 11)] <- 0
    }
    p_ref <- get_refdist(refm, nclusters = 4)
    prj <- proj_to_submodl(predictor_terms = c("1", "s(x1)", "t2(x2, x3)",
                                               "f"),
                           p_ref = p_ref, refmodel = refm, verbose = FALSE)
    fits <- prj$outdmin
    expect_length(fits, 4)
    for (fit in fits) {
      expect_s3_class(fit, "subfit_smooth")
      expect_true(fit$converged, info = info)
    }
    # All draws share the design and the smoothing parameters:
    expect_identical(fits[[2]]$design, fits[[1]]$design)
    expect_identical(fits[[2]]$sp, fits[[1]]$sp)
    # s(x1) has one penalty, t2(x2, x3) has three:
    expect_length(fits[[1]]$sp, 4)
    # The coefficients solve the penalized least-squares problem of each draw
    # with these smoothing parameters (the ridge of glm_ridge() is tiny):
    dat <- refm$fetch_data()
    x <- smooth_design_x(fits[[1]]$design, dat)
    des <- fits[[1]]$design
    pen <- matrix(0, ncol(x) - 1, ncol(x) - 1)
    k <- 0
    for (j in seq_along(des$smooths)) {
      idx <- des$idxs[[j]] - 1L
      for (s_k in des$smooths[[j]]$S) {
        k <- k + 1
        pen[idx, idx] <- pen[idx, idx] + fits[[1]]$sp[k] * s_k
      }
    }
    for (s in seq_along(fits)) {
      expect_equal(unname(coef(fits[[s]])),
                   unname(pls_direct(x, p_ref$mu[, s], refm$wobs, pen)),
                   tolerance = 1e-6, info = info)
    }
    # The predictions for new data use the same basis:
    nd <- dat[c(2, 5, 9), ]
    expect_equal(drop(predict(fits[[3]], newdata = nd)),
                 drop(x[c(2, 5, 9), ] %*% coef(fits[[3]])),
                 tolerance = 1e-10)
    expect_equal(subprd(fits, nd),
                 do.call(cbind, lapply(fits, predict, newdata = nd)),
                 tolerance = 1e-10)
    expect_identical(formula(fits[[1]]), fits[[1]]$formula)
  }
})

test_that(paste(
  "the fits on the fixed basis have the basis dimension and the basis type",
  "from the arguments `k` and `bs` of the smooth terms"
), {
  # The submodel with all terms reproduces the reference model draws. Its
  # smoothing parameters are then near 0, and the convergence check of the
  # fitter can fail:
  opts_old <- options(projpred.check_convergence = FALSE)
  on.exit(options(opts_old), add = TRUE)
  s_x1 <- "s(x1, k = 4)"
  t2_x23 <- "t2(x2, x3, bs = c(\"cr\", \"ps\"), k = c(3, 4))"
  refm <- refm_smooth_fit(
    fml = as.formula(paste("y ~", s_x1, "+", t2_x23, "+ f"))
  )
  p_ref <- get_refdist(refm, nclusters = 4)
  fits <- proj_to_submodl(predictor_terms = c("1", s_x1, t2_x23, "f"),
                          p_ref = p_ref, refmodel = refm,
                          verbose = FALSE)$outdmin
  expect_length(fits, 4)
  expect_s3_class(fits[[1]], "subfit_smooth")
  des <- fits[[1]]$design
  dat <- refm$fetch_data()
  x <- smooth_design_x(des, dat)
  # The intercept, 2 columns of `f`, and the columns of the smooth terms: `k`
  # (for t2(), the product of its values) minus 1 for the constraint.
  expect_identical(unname(lengths(des$idxs)), c(3L, 11L))
  expect_identical(ncol(x), 17L)
  expect_s3_class(des$smooths[[1]], "tprs.smooth")
  expect_equal(des$smooths[[1]]$bs.dim, 4)
  mrgs <- des$smooths[[2]]$margin
  expect_identical(vapply(mrgs, function(mrg) class(mrg)[1], character(1)),
                   c("cr.smooth", "pspline.smooth"))
  expect_equal(vapply(mrgs, `[[`, numeric(1), "bs.dim"), c(3, 4))
  # The columns are the basis of mgcv for these arguments:
  for (j in 1:2) {
    spec <- eval(str2lang(c(s_x1, t2_x23)[j]),
                 list(s = mgcv::s, t2 = mgcv::t2))
    x_mgcv <- mgcv::smoothCon(spec, data = dat, absorb.cons = TRUE,
                              modCon = 3)[[1]]$X
    expect_equal(unname(x[, des$idxs[[j]]]), unname(x_mgcv),
                 tolerance = 1e-10, info = paste("smooth", j))
  }
  # One penalty of s() and three of t2(). The coefficients solve the
  # penalized least-squares problem of each draw:
  expect_length(fits[[1]]$sp, 4)
  pen <- matrix(0, ncol(x) - 1, ncol(x) - 1)
  k <- 0
  for (j in seq_along(des$smooths)) {
    idx <- des$idxs[[j]] - 1L
    for (s_k in des$smooths[[j]]$S) {
      k <- k + 1
      pen[idx, idx] <- pen[idx, idx] + fits[[1]]$sp[k] * s_k
    }
  }
  for (s in seq_along(fits)) {
    expect_equal(unname(coef(fits[[s]])),
                 unname(pls_direct(x, p_ref$mu[, s], refm$wobs, pen)),
                 tolerance = 1e-6, info = paste("draw", s))
  }
  nd <- dat[c(2, 5, 9), ]
  expect_equal(subprd(fits, nd),
               x[c(2, 5, 9), ] %*% do.call(cbind, lapply(fits, coef)),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that(paste(
  "the optimizer of the shared smoothing parameters converges also where",
  "nlminb() stops early"
), {
  skip_on_cran()
  # Seeds of the reference model for which nlminb() with one restart stopped
  # before the minimum (a step of 0.5 in one log smoothing parameter lowered
  # the log GCV score by more than 1e-3):
  for (seed in c(1, 8, 26, 33, 39)) {
    refm <- refm_smooth_fit(seed = seed)
    p_ref <- get_refdist(refm, nclusters = 4)
    prj <- proj_to_submodl(
      predictor_terms = c("1", "s(x1)", "t2(x2, x3)", "f"),
      p_ref = p_ref, refmodel = refm, verbose = FALSE
    )
    for (fit in prj$outdmin) {
      expect_true(fit$converged, info = paste("seed:", seed))
    }
  }
})

test_that(paste(
  "the fits on the fixed basis apply to the latent projection and can be",
  "turned off"
), {
  skip_on_cran()
  refm_lat <- refm_smooth_fit(latent = TRUE)
  expect_true(refm_lat$family$for_latent)
  prj_lat <- project(refm_lat, predictor_terms = c("s(x1)", "f"),
                     ndraws = 5, verbose = FALSE)
  expect_s3_class(prj_lat$outdmin[[1]], "subfit_smooth")
  expect_true(all(is.finite(proj_linpred(prj_lat)$pred)))

  refm <- refm_smooth_fit()
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  prj_gam <- project(refm, predictor_terms = c("s(x1)", "f"), ndraws = 5,
                     verbose = FALSE)
  expect_s3_class(prj_gam$outdmin[[1]], "gam")
  options(opts_old)
  prj_fixed <- project(refm, predictor_terms = c("s(x1)", "f"),
                       ndraws = 5, verbose = FALSE)
  expect_s3_class(prj_fixed$outdmin[[1]], "subfit_smooth")
  # The two fits of the same submodel give similar predictions:
  expect_equal(proj_linpred(prj_fixed)$pred, proj_linpred(prj_gam)$pred,
               tolerance = 0.1)
  # Arguments of mgcv::gam() give the fits of mgcv::gam():
  prj_gam_args <- project(refm, predictor_terms = c("s(x1)", "f"),
                          ndraws = 5, verbose = FALSE, method = "REML")
  expect_s3_class(prj_gam_args$outdmin[[1]], "gam")
})

test_that(paste(
  "the fits on the fixed basis use the basis of all rows in a LOO CV with",
  "validated search"
), {
  skip_on_cran()
  refm <- refm_smooth_fit(n = 40)
  cvvs <- suppressWarnings(cv_varsel(
    refm, cv_method = "LOO", validate_search = TRUE, nloo = 4,
    nclusters = 2, nclusters_pred = 3, seed = 5113, verbose = FALSE
  ))
  expect_true(all(is.finite(
    performances(cvvs, deltas = FALSE)$submodels$elpd
  )))
  expect_setequal(ranking(cvvs)$fulldata,
                  c("x1", "x2", "x3", "f", "s(x1)", "t2(x2, x3)"))
})

test_that(paste(
  "the fits on the fixed basis keep data-dependent terms and give the",
  "predictions of the training data for a subset of the rows"
), {
  refm <- refm_smooth_fit()
  dat <- refm$fetch_data()
  p_ref <- get_refdist(refm, nclusters = 3)
  fits <- proj_to_submodl(predictor_terms = c("1", "s(x1)", "scale(z)"),
                          p_ref = p_ref, refmodel = refm,
                          verbose = FALSE)$outdmin
  expect_s3_class(fits[[1]], "subfit_smooth")
  rows <- c(3, 7, 20)
  expect_equal(subprd(fits, dat[rows, ]), subprd(fits, dat)[rows, ],
               tolerance = 1e-10)
  # A missing predictor value gives a row of `NA` (as predict.gam()):
  nd <- dat[rows, ]
  nd$x1[1] <- NA
  nd$z[2] <- NA
  prd <- subprd(fits, nd)
  expect_true(all(is.na(prd[1:2, ])))
  expect_equal(prd[3, ], subprd(fits, dat)[rows[3], ], tolerance = 1e-10)
})

test_that(paste(
  "the fits on the fixed basis give the convergence warning of their own",
  "and fall back to mgcv::gam() for other arguments"
), {
  refm <- refm_smooth_fit()
  p_ref <- get_refdist(refm, nclusters = 3)
  trms <- c("1", "s(x1)", "f")
  pls_orig <- smooth_pls
  # (setup.R turns the convergence check off.)
  opts_old <- options(projpred.check_convergence = TRUE)
  on.exit(options(opts_old), add = TRUE)
  expect_warning(
    with_mocked_bindings(
      proj_to_submodl(predictor_terms = trms, p_ref = p_ref, refmodel = refm,
                      verbose = FALSE),
      smooth_pls = function(...) {
        out <- pls_orig(...)
        out$converged <- FALSE
        out
      }
    ),
    "might not be at the minimum of the GCV score"
  )
  fits_reml <- proj_to_submodl(predictor_terms = trms, p_ref = p_ref,
                               refmodel = refm, verbose = FALSE,
                               method = "REML")$outdmin
  expect_s3_class(fits_reml[[1]], "gam")
  fits_regul <- proj_to_submodl(predictor_terms = trms, p_ref = p_ref,
                                refmodel = refm, verbose = FALSE,
                                regul = 1e-8)$outdmin
  expect_s3_class(fits_regul[[1]], "gam")
  # Arguments that mgcv::gam() does not take (for example those of
  # proj_linpred() that reach divmin() through project()) keep the fits on the
  # fixed basis:
  fits_other <- proj_to_submodl(predictor_terms = trms, p_ref = p_ref,
                                refmodel = refm, verbose = FALSE,
                                transform = TRUE, offsetnew = NULL)$outdmin
  expect_s3_class(fits_other[[1]], "subfit_smooth")
})

test_that(paste(
  "varsel() evaluates with the fits on the fixed basis, and with mgcv::gam()",
  "if the option is FALSE"
), {
  refm <- refm_smooth_fit(n = 40)
  cls_eval <- function(expr) {
    cls <- character()
    suppressMessages(trace(
      "divmin_smooth", where = asNamespace("projpred"), print = FALSE,
      exit = bquote(assign("cls", c(get("cls", envir = .(environment())),
                                    class(returnValue(NULL)[[1]])),
                           envir = .(environment())))
    ))
    on.exit(suppressMessages(untrace("divmin_smooth",
                                     where = asNamespace("projpred"))))
    value <- expr
    list(value = value, cls = cls)
  }
  args <- list(refm, nclusters = 2, nclusters_pred = 3, seed = 4411,
               verbose = FALSE, nterms_max = 3)
  res <- cls_eval(suppressWarnings(do.call(varsel, args)))
  expect_true("subfit_smooth" %in% res$cls)
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  res_off <- cls_eval(suppressWarnings(do.call(varsel, args)))
  expect_false("subfit_smooth" %in% res_off$cls)
  expect_true(all(is.finite(
    performances(res_off$value, deltas = FALSE)$submodels$elpd
  )))
  options(opts_old)
})

# A Gaussian reference model with a predictor on a small scale (`zs`), a
# predictor with a large offset and a small spread (`tt`, a time in seconds),
# their copies on the unit scale (`zs_u`, `tt_u`), a numeric predictor that is
# nonzero in the last row only (`dmy`), one that is constant except in the
# last row (`dmyc`), and an interaction cell (f1 = "b", f2 = "v") that only the
# last row has. The draws are linear in fixed functions of the data, so no
# model fit is necessary.
refm_scales <- function(n = 50, ndraws = 20, seed = 5527) {
  set.seed(seed)
  dat <- data.frame(x1 = runif(n), zs_u = rnorm(n))
  dat$zs <- 1e-7 * dat$zs_u
  dat$tt <- 1.7e9 + round(1000 * rnorm(n))
  dat$tt_u <- (dat$tt - 1.7e9) / 1000
  dat$dmy <- c(rep(0, n - 1), 1)
  dat$dmyc <- c(rep(0.1, n - 1), 1)
  dat$f1 <- factor(c(rep(c("a", "a", "b"), length.out = n - 1), "b"))
  dat$f2 <- factor(c(rep(c("u", "v", "u"), length.out = n - 1), "v"))
  feats <- function(nd) {
    cbind(sin(2 * pi * nd$x1), nd$zs_u, nd$tt_u, nd$f1 == "b", nd$f2 == "v")
  }
  b_true <- c(1, 0.5, 0.3, 0.4, -0.3)
  dat$y <- drop(feats(dat) %*% b_true) + rnorm(n, sd = 0.3)
  fit <- list(b = b_true + matrix(rnorm(5 * ndraws, sd = 0.05), 5, ndraws),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    feats(nd) %*% fit$b
  }
  suppressWarnings(init_refmodel(
    fit, data = dat,
    formula = y ~ s(x1) + zs + tt + zs_u + tt_u + dmy + dmyc + f1 + f2 +
      f1:f2,
    family = gaussian(), ref_predfun = ref_predfun, dis = rep(0.3, ndraws)
  ))
}

test_that(paste(
  "the fits on the fixed basis keep a predictor on a small scale and a",
  "predictor with a large offset"
), {
  refm <- refm_scales()
  dat <- refm$fetch_data()
  p_ref <- get_refdist(refm, nclusters = 4)
  prj_fits <- function(trms) {
    proj_to_submodl(predictor_terms = c("1", "s(x1)", trms), p_ref = p_ref,
                    refmodel = refm, verbose = FALSE)$outdmin
  }
  fits <- prj_fits(c("zs", "tt"))
  fits_u <- prj_fits(c("zs_u", "tt_u"))
  expect_s3_class(fits[[1]], "subfit_smooth")
  expect_s3_class(fits_u[[1]], "subfit_smooth")
  # A linear change of the scale of a predictor changes only its coefficient
  # (the ridge of glm_ridge() scales with the variance of the column):
  for (s in seq_along(fits)) {
    b_u <- unname(coef(fits_u[[s]])[c("zs_u", "tt_u")])
    expect_true(all(abs(b_u) > 0.1), info = paste("draw:", s))
    expect_equal(unname(coef(fits[[s]])[c("zs", "tt")]) * c(1e-7, 1e3), b_u,
                 tolerance = 1e-4, info = paste("draw:", s))
  }
  # (The smoothing parameters come from a numerical minimization, so the
  # tolerances allow for other end points on other platforms.)
  expect_equal(fits[[1]]$sp, fits_u[[1]]$sp, tolerance = 1e-4)
  expect_equal(subprd(fits, dat), subprd(fits_u, dat), tolerance = 1e-4)
})

test_that(paste(
  "the fits on the fixed basis give the coefficient 0 to columns that are 0",
  "in all rows with a positive weight"
), {
  refm <- refm_scales()
  n <- length(refm$wobs)
  # The last row has weight 0, as the left-out observation in a LOO CV. The
  # other weights are not 1, so that the centered `dmyc` can have rounding
  # noise:
  withr::local_seed(11)
  refm$wobs <- c(runif(n - 1, 0.5, 2), 0)
  dat <- refm$fetch_data()
  expect_true(sum(dat$dmyc * refm$wobs) / sum(refm$wobs) != 0.1)
  # The other rows have all levels of `f1` and `f2`, so no level is lost, and
  # the fitter itself must set the coefficients to 0:
  expect_null(lost_levels(dat, keep = refm$wobs > 0, formula = refm$formula))
  p_ref <- get_refdist(refm, nclusters = 4)
  fits <- proj_to_submodl(
    predictor_terms = c("1", "s(x1)", "dmy", "dmyc", "f1", "f2", "f1:f2"),
    p_ref = p_ref, refmodel = refm, verbose = FALSE
  )$outdmin
  for (fit in fits) {
    expect_s3_class(fit, "subfit_smooth")
    expect_identical(unname(coef(fit)[c("dmy", "dmyc", "f1b:f2v")]),
                     c(0, 0, 0))
    expect_true(all(coef(fit)[c("f1b", "f2v")] != 0))
  }
  expect_true(all(is.finite(subprd(fits, dat[c(1, n), ]))))
})

