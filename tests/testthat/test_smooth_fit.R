# A Gaussian reference model with smooth terms (draws from the approximate
# posterior of a mgcv::gam() fit; no Stan fit is necessary).
refm_smooth_fit <- function(n = 60, ndraws = 20, seed = 7311,
                            latent = FALSE) {
  set.seed(seed)
  dat <- data.frame(x1 = runif(n), x2 = runif(n), x3 = rnorm(n),
                    f = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  # A variable on another scale (for scale(z)):
  dat$z <- 10 * dat$x3 + 5
  eta <- sin(2 * pi * dat$x1) + 2 * (dat$x2 - 0.5)^2 + 0.3 * dat$x3 +
    c(a = 0, b = 0.5, c = -0.5)[as.character(dat$f)]
  fml <- y ~ s(x1) + t2(x2, x3) + f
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
  "the shared smoothing parameters minimize the GCV score also where nlminb()",
  "stops early"
), {
  # Seeds of the reference model for which nlminb() with one restart stopped
  # before the minimum (a step of 0.5 in one log smoothing parameter lowered
  # the log GCV score by more than 1e-3):
  for (seed in c(1, 8, 26, 33, 39)) {
    refm <- refm_smooth_fit(seed = seed)
    p_ref <- get_refdist(refm, nclusters = 4)
    prj <- suppressWarnings(proj_to_submodl(
      predictor_terms = c("1", "s(x1)", "t2(x2, x3)", "f"),
      p_ref = p_ref, refmodel = refm, verbose = FALSE
    ))
    for (fit in prj$outdmin) {
      expect_true(fit$converged, info = paste("seed:", seed))
    }
  }
})

test_that(paste(
  "the fits on the fixed basis apply to the latent projection and can be",
  "turned off"
), {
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

