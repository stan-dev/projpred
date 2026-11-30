# The fits of Gaussian multilevel submodels at one relative covariance factor
# (theta) for all draws (see slopes_fixed_setup()), and the weights of the
# draws in the criteria of the fits on a fixed basis (see draw_wts()).

dat_slopes <- function(n = 240, n_draws = 3, n_g = 12, seed = 31) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = runif(n, -2, 2),
                    g = factor(sample(paste0("g", seq_len(n_g)), n, TRUE)),
                    h = factor(sample(paste0("h", 1:5), n, TRUE)))
  u0 <- rnorm(n_g)
  u1 <- rnorm(n_g, sd = 0.6)
  eta <- 0.5 * dat$x1 + sin(1.5 * dat$x2) + u0[dat$g] + u1[dat$g] * dat$x1 +
    rnorm(5, 0, 0.4)[dat$h]
  for (s in seq_len(n_draws)) {
    dat[[paste0(".y.", s)]] <- eta + rnorm(n, 0, 0.5)
  }
  dat
}
divmin_slp <- function(formula, data, weights = rep(1, nrow(data)),
                       family = extend_family(gaussian()), ...) {
  n_draws <- length(validate_response_formula(formula))
  divmin(formula = formula, data = data, family = family, weights = weights,
         projpred_var = matrix(1, nrow(data), n_draws),
         projpred_ws_aug = matrix(NA, nrow(data), n_draws),
         verbose_divmin = FALSE, ...)
}
# Counts the setups of slopes_fixed_setup() in the calling test (the fits at
# one theta ran):
local_slopes_count <- function(env = parent.frame()) {
  cnt <- new.env()
  cnt$n <- 0L
  setup_orig <- slopes_fixed_setup
  local_mocked_bindings(slopes_fixed_setup = function(...) {
    out <- setup_orig(...)
    cnt$n <- cnt$n + !is.null(out)
    out
  }, .env = env)
  cnt
}
# The covariance matrix of the group-level effects of term k of the lme4 fit
# `mer` at its theta (see the top of R/slopes_fixed.R), from a dense solve:
# the mean of b b' over the levels plus sigma^2 times the mean conditional
# covariance of the effects of a level.
dense_vc <- function(mer, k) {
  x <- lme4::getME(mer, "X")
  z <- t(as.matrix(lme4::getME(mer, "Zt")))
  lam <- t(as.matrix(lme4::getME(mer, "Lambdat")))
  w <- stats::weights(mer)
  p <- ncol(x)
  q <- ncol(z)
  iz <- p + seq_len(q)
  a <- crossprod(cbind(x, z) * sqrt(w))
  a[iz, iz] <- a[iz, iz] + solve(tcrossprod(lam))
  cb <- solve(a)[iz, iz]
  gp <- lme4::getME(mer, "Gp")
  nc <- length(mer@cnms[[k]])
  cols <- (gp[k] + 1):gp[k + 1]
  n_lvl <- length(cols) / nc
  bm <- matrix(lme4::getME(mer, "b")[cols], nc)
  m <- matrix(0, nc, nc)
  for (j in seq_len(n_lvl)) {
    cc <- cols[(j - 1) * nc + seq_len(nc)]
    m <- m + cb[cc, cc]
  }
  (tcrossprod(bm) + stats::sigma(mer)^2 * m) / n_lvl
}

test_that(paste(
  "with one draw, the fit at one theta is the REML fit of lme4::lmer(), also",
  "with uncorrelated slopes (two terms of one grouping variable), two",
  "grouping variables and observation weights"
), {
  dat <- dat_slopes(n_draws = 1)
  rnds <- c("(x1 | g)", "(1 | g) + (0 + x1 | g)", "(x1 | g) + (1 | h)")
  for (wcase in c("unit", "random")) {
    dat$w_ <- if (wcase == "unit") rep(1, nrow(dat)) else
      withr::with_seed(5, runif(nrow(dat), 0.2, 3))
    for (rnd in rnds) {
      info <- paste(wcase, rnd)
      cnt <- local_slopes_count()
      fml <- as.formula(paste(".y.1 ~ x1 + x2 +", rnd))
      fit <- divmin_slp(fml, data = dat, weights = dat$w_)[[1]]
      expect_identical(cnt$n, 1L, info = info)
      expect_s4_class(fit, "lmerMod")
      expect_false(is.null(attr(fit, "projpred_vc")), info = info)
      fit_lmer <- lme4::lmer(fml, data = dat, weights = w_, REML = TRUE)
      expect_identical(fit@cnms, fit_lmer@cnms, info = info)
      # The optimizers stop at different points within their tolerances:
      expect_lt(lme4::REMLcrit(fit) - lme4::REMLcrit(fit_lmer), 1e-4)
      expect_equal(unname(fitted(fit)), unname(fitted(fit_lmer)),
                   tolerance = 1e-4, info = info)
      expect_equal(lme4::fixef(fit), lme4::fixef(fit_lmer), tolerance = 1e-4,
                   info = info)
    }
  }
})

test_that(paste(
  "with one draw, the fit at one theta is the REML fit of gamm4::gamm4(),",
  "also if a grouping variable has fewer levels than the smooth term has",
  "random columns (other order of the terms)"
), {
  skip_if_not_installed("gamm4")
  dat <- dat_slopes(n_draws = 1)
  rnds <- list(~ (x1 | g), ~ (x1 | g) + (1 | h))
  for (rnd in rnds) {
    info <- deparse(rnd)
    cnt <- local_slopes_count()
    fml <- as.formula(paste(".y.1 ~ x1 + s(x2) +", deparse(rnd[[2]])))
    fit <- divmin_slp(fml, data = dat)[[1]]
    expect_identical(cnt$n, 1L, info = info)
    expect_s3_class(fit, "gamm4")
    expect_false(is.null(fit$projpred_vc), info = info)
    fit_g <- gamm4::gamm4(.y.1 ~ x1 + s(x2), random = rnd, data = dat,
                          REML = TRUE)
    expect_identical(fit$mer@cnms, fit_g$mer@cnms, info = info)
    expect_lt(lme4::REMLcrit(fit$mer) - lme4::REMLcrit(fit_g$mer), 1e-4)
    expect_equal(unname(fitted(fit$mer)), unname(fitted(fit_g$mer)),
                 tolerance = 1e-4, info = info)
  }
  # With `(1 | h)`, gamm4::gamm4() puts the smooth term (8 random columns)
  # before `h` (5 levels):
  expect_identical(names(fit$mer@cnms), c("g", "Xr", "h"))
})

test_that(paste(
  "the draws share theta, which minimizes the REML criterion of lme4 summed",
  "over the draws with their weights; equal weights give the fits without",
  "weights"
), {
  dat <- dat_slopes()
  fml <- cbind(.y.1, .y.2, .y.3) ~ x1 + x2 + (x1 | g)
  wd <- c(0.1, 0.3, 0.6)
  fits <- divmin_slp(fml, data = dat, projpred_wdraws = wd)
  expect_length(fits, 3)
  theta <- lme4::getME(fits[[1]], "theta")
  for (fit in fits) {
    expect_identical(lme4::getME(fit, "theta"), theta)
  }
  devs <- lapply(1:3, function(s) {
    lf <- lme4::lFormula(as.formula(paste0(".y.", s, " ~ x1 + x2 + (x1 | g)")),
                         data = dat, REML = TRUE)
    do.call(lme4::mkLmerDevfun, lf)
  })
  crit <- function(th) sum(wd * vapply(devs, function(f) f(th), numeric(1)))
  opt <- lme4::nloptwrap(c(1, 0, 1), crit, lower = c(0, -Inf, 0),
                         upper = rep(Inf, 3))
  expect_equal(unname(theta), opt$par, tolerance = 1e-3)
  expect_lt(crit(theta) - opt$fval, 1e-4)
  # The fit of each draw is that of lme4::lmer() at this theta:
  for (s in 1:3) {
    fit_s <- lme4::lmer(as.formula(paste0(".y.", s, " ~ x1 + x2 + (x1 | g)")),
                        data = dat, REML = TRUE,
                        control = slopes_fixed_control(), start = theta)
    expect_equal(lme4::fixef(fits[[s]]), lme4::fixef(fit_s),
                 tolerance = 1e-10)
    expect_equal(lme4::ranef(fits[[s]]), lme4::ranef(fit_s),
                 tolerance = 1e-10)
  }
  # Equal weights:
  fits_eq <- divmin_slp(fml, data = dat, projpred_wdraws = rep(1 / 3, 3))
  fits_none <- divmin_slp(fml, data = dat)
  expect_identical(lme4::getME(fits_eq[[1]], "theta"),
                   lme4::getME(fits_none[[1]], "theta"))
  expect_false(isTRUE(all.equal(lme4::getME(fits_none[[1]], "theta"),
                                theta)))
})

test_that(paste(
  "get_subparams() and as.matrix() give the SDs and correlations of the mean",
  "of b b' plus the mean conditional covariance, also for gamm4 fits"
), {
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  cases <- list(
    lmer = cbind(.y.1, .y.2) ~ x1 + x2 + (x1 | g),
    gamm = cbind(.y.1, .y.2) ~ x1 + s(x2) + (x1 | g)
  )
  for (nm in names(cases)) {
    fits <- divmin_slp(cases[[nm]], data = dat)
    for (s in 1:2) {
      info <- paste(nm, s)
      fit <- fits[[s]]
      mer <- if (inherits(fit, "gamm4")) fit$mer else fit
      k <- match("g", names(mer@cnms))
      vc <- dense_vc(mer, k)
      sp <- get_subparams(fit, nm_scheme = "brms")
      expect_equal(unname(sp[c("sd_g__Intercept", "sd_g__x1")]),
                   unname(sqrt(diag(vc))), tolerance = 1e-8, info = info)
      expect_equal(unname(sp[["cor_g__Intercept__x1"]]),
                   vc[1, 2] / sqrt(vc[1, 1] * vc[2, 2]), tolerance = 1e-8,
                   info = info)
      # Not the values of lme4:
      vc_lme4 <- lme4::VarCorr(mer)$g
      expect_false(isTRUE(all.equal(unname(sp[["sd_g__x1"]]),
                                    unname(attr(vc_lme4, "stddev")[2]))))
      sp_r <- get_subparams(fit, nm_scheme = "rstanarm")
      expect_equal(unname(sp_r[["Sigma[g:x1,(Intercept)]"]]), vc[2, 1],
                   tolerance = 1e-8, info = info)
    }
  }
})

test_that(paste(
  "the predictions draw the effects of new group levels from the",
  "covariance matrix of get_subparams() and use the effects of known levels"
), {
  dat <- dat_slopes()
  fits <- divmin_slp(cbind(.y.1, .y.2) ~ x1 + (x1 | g), data = dat)
  nd <- dat[1:3, ]
  nd$g <- c("g1", "g2", "gNEW")
  prd_known <- subprd(fits, nd[1:2, ])
  for (s in 1:2) {
    expect_equal(unname(prd_known[, s]),
                 unname(predict(fits[[s]], newdata = nd[1:2, ])),
                 tolerance = 1e-12)
  }
  set.seed(3)
  prd_new <- subprd(fits, nd[3, , drop = FALSE])
  set.seed(3)
  b_new <- lapply(fits, function(f) {
    drop(mvtnorm::rmvnorm(1, sigma = attr(f, "projpred_vc")[[1]],
                          checkSymmetry = FALSE))
  })
  expect_equal(unname(prd_new[1, ]), vapply(1:2, function(s) {
    bt <- lme4::fixef(fits[[s]]) + b_new[[s]]
    bt[[1]] + bt[[2]] * nd$x1[3]
  }, numeric(1)))
})

test_that(paste(
  "a row with weight 0 does not affect the fits, and its group level is a",
  "new level"
), {
  dat <- dat_slopes()
  dat$g <- factor(as.character(dat$g), levels = c(levels(dat$g), "gONE"))
  dat$g[1] <- "gONE"
  w <- c(0, rep(1, nrow(dat) - 1))
  cnt <- local_slopes_count()
  fml <- cbind(.y.1, .y.2) ~ x1 + (x1 | g)
  fits <- divmin_slp(fml, data = dat, weights = w)
  expect_identical(cnt$n, 1L)
  expect_s4_class(fits[[1]], "lmerMod")
  expect_false("gONE" %in% rownames(lme4::ranef(fits[[1]])$g))
  dat_chg <- dat
  dat_chg$.y.1[1] <- dat_chg$.y.1[1] + 10
  dat_chg$x1[1] <- dat_chg$x1[1] + 3
  fits_chg <- divmin_slp(fml, data = dat_chg, weights = w)
  expect_equal(lme4::fixef(fits_chg[[1]]), lme4::fixef(fits[[1]]))
  expect_equal(attr(fits_chg[[1]], "projpred_vc"),
               attr(fits[[1]], "projpred_vc"))
  prd <- subprd(fits, dat_chg[1:2, ])
  expect_true(all(is.finite(prd)))
})

test_that(paste(
  "a submodel that reproduces the draws gets a finite theta and the SD of",
  "its group-level effects"
), {
  dat <- dat_slopes(n_draws = 0)
  withr::local_seed(8)
  u0 <- rnorm(12)
  u1 <- rnorm(12, sd = 0.6)
  for (s in 1:2) {
    dat[[paste0(".y.", s)]] <- 0.3 * s * dat$x1 + u0[dat$g] * s +
      u1[dat$g] * dat$x1
  }
  cnt <- local_slopes_count()
  fits <- divmin_slp(cbind(.y.1, .y.2) ~ x1 + (x1 | g), data = dat)
  expect_identical(cnt$n, 1L)
  expect_true(all(is.finite(lme4::getME(fits[[1]], "theta"))))
  for (s in 1:2) {
    expect_equal(unname(fitted(fits[[s]])), dat[[paste0(".y.", s)]],
                 tolerance = 1e-6)
    sd_int <- sqrt(attr(fits[[s]], "projpred_vc")[[1]][1, 1])
    # About the root mean square of the effects (the true effects up to a
    # shift, which the intercept absorbs):
    expect_equal(sd_int, sqrt(mean((s * (u0 - mean(u0)))^2)),
                 tolerance = 0.1)
  }
})

test_that(paste(
  "a fit at one theta that is not at the minimum gives its own convergence",
  "warning"
), {
  dat <- dat_slopes()
  theta_orig <- slopes_fixed_theta
  local_mocked_bindings(slopes_fixed_theta = function(...) {
    out <- theta_orig(...)
    out$converged <- FALSE
    out
  })
  expect_warning(
    divmin_slp(cbind(.y.1, .y.2) ~ x1 + (x1 | g), data = dat,
               do_check_conv = TRUE),
    "might not be at the minimum of the REML criterion"
  )
})

test_that("the other cases keep the draw-wise fits", {
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  fml <- cbind(.y.1, .y.2) ~ x1 + (x1 | g)
  cases <- list(
    option = list(opts = list(projpred.mlvl_fixed_basis = FALSE)),
    option_smooth = list(formula = cbind(.y.1, .y.2) ~ x1 + s(x2) + (x1 | g),
                         opts = list(projpred.smooth_fixed_basis = FALSE)),
    lmer_arg = list(args = list(control = lme4::lmerControl())),
    reml = list(args = list(REML = FALSE)),
    pql = list(opts = list(projpred.PQL = TRUE))
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    cnt <- local_slopes_count()
    withr::with_options(cs$opts %||% list(), {
      fits <- suppressMessages(suppressWarnings(do.call(divmin_slp, c(
        list(formula = cs$formula %||% fml, data = dat), cs$args
      ))))
    })
    expect_identical(cnt$n, 0L, info = nm)
    if (inherits(fits[[1]], "gamm4")) {
      expect_null(fits[[1]]$projpred_vc, info = nm)
      expect_null(attr(fits[[1]]$mer, "projpred_vc"), info = nm)
    } else {
      expect_null(attr(fits[[1]], "projpred_vc"), info = nm)
    }
  }
  # mo() terms in additive multilevel submodels:
  expect_false(slopes_fixed_ok(.y.1 ~ mo(x1) + s(x2) + (x1 | g),
                               dot_args = list(data = dat,
                                               family = extend_family(
                                                 gaussian()
                                               )),
                               has_add = TRUE))
})

test_that(paste(
  "the fits on a fixed basis weight the draws by their weights; equal",
  "weights give the fits without weights"
), {
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  cases <- list(
    mlvl = list(fml = cbind(.y.1, .y.2, .y.3) ~ x1 + (1 | g),
                fml_1 = .y.3 ~ x1 + (1 | g), pen = function(f) {
                  f$optinfo$lambda
                }, cls = "projpred_mlvl"),
    gamm = list(fml = cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2) + (1 | g),
                fml_1 = .y.3 ~ x1 + s(x2) + (1 | g), pen = function(f) {
                  f$optinfo$lambda
                }, cls = "projpred_gamm_fixed"),
    smooth = list(fml = cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2),
                  fml_1 = .y.3 ~ x1 + s(x2), pen = function(f) f$sp,
                  cls = "subfit_smooth")
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    fits_none <- divmin_slp(cs$fml, data = dat)
    expect_s3_class(fits_none[[1]], cs$cls)
    fits_eq <- divmin_slp(cs$fml, data = dat,
                          projpred_wdraws = rep(1 / 3, 3))
    vals <- function(f) {
      list(pen = cs$pen(f), coefficients = f$coefficients, ranef = f$ranef,
           sd = f$sd)
    }
    expect_identical(lapply(fits_eq, vals), lapply(fits_none, vals),
                     info = nm)
    # Almost all weight on draw 3 gives the penalties of the fit of draw 3
    # alone:
    fits_w <- divmin_slp(cs$fml, data = dat,
                         projpred_wdraws = c(1e-7, 1e-7, 1))
    fit_3 <- divmin_slp(cs$fml_1, data = dat)[[1]]
    expect_false(isTRUE(all.equal(cs$pen(fits_w[[1]]),
                                  cs$pen(fits_none[[1]]))), info = nm)
    expect_equal(cs$pen(fits_w[[1]]), cs$pen(fit_3), tolerance = 1e-3,
                 info = nm)
  }
})

# A reference model with simulated draws and a group-level slope (no Stan fit
# is necessary):
refm_slopes <- function(n_g = 10, n = 150, ndraws = 20, latent = FALSE,
                        seed = 5) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                    g = factor(sample(paste0("g", seq_len(n_g)), n, TRUE)))
  u0 <- rnorm(n_g)
  u1 <- rnorm(n_g, sd = 0.7)
  eta <- 0.8 * dat$x1 + u0[dat$g] + u1[dat$g] * dat$x1
  mu <- eta + matrix(rnorm(n * ndraws, sd = 0.3), n, ndraws)
  if (latent) {
    dat$y <- rbinom(n, 1, plogis(eta))
    fam <- binomial()
  } else {
    dat$y <- eta + rnorm(n, sd = 0.5)
    fam <- gaussian()
  }
  args <- list(list(mu = mu), data = dat,
               formula = y ~ x1 + x2 + (x1 | g), family = fam,
               ref_predfun = function(fit, newdata = NULL) {
                 if (is.null(newdata)) {
                   return(fit$mu)
                 }
                 matrix(0.8 * newdata$x1, nrow(newdata), ncol(fit$mu))
               },
               dis = rep(0.5, ndraws))
  if (latent) {
    args <- c(args, list(latent = TRUE))
  }
  suppressWarnings(do.call(init_refmodel, args))
}

test_that(paste(
  "project() passes the cluster weights to the fits, and as.matrix() names",
  "the SDs and correlations as for the draw-wise fits (brms and rstanarm",
  "names), also in the latent projection"
), {
  wd_seen <- NULL
  setup_orig <- slopes_fixed_setup
  local_mocked_bindings(slopes_fixed_setup = function(...) {
    wd_seen <<- list(...)$wdraws
    setup_orig(...)
  })
  for (latent in c(FALSE, TRUE)) {
    info <- paste("latent:", latent)
    refm <- refm_slopes(latent = latent)
    wd_seen <- NULL
    prj <- suppressWarnings(project(refm, predictor_terms = c("x1", "(x1 | g)"),
                                    nclusters = 3, seed = 1, verbose = FALSE))
    expect_equal(wd_seen, prj$wdraws_prj, info = info)
    for (f in prj$outdmin) {
      expect_s4_class(f, "lmerMod")
      expect_false(is.null(attr(f, "projpred_vc")), info = info)
    }
    withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
      prj_dw <- suppressWarnings(
        project(refm, predictor_terms = c("x1", "(x1 | g)"), nclusters = 3,
                seed = 1, verbose = FALSE)
      )
    })
    expect_null(attr(prj_dw$outdmin[[1]], "projpred_vc"), info = info)
    for (nm_scheme in c("brms", "rstanarm")) {
      mat <- suppressWarnings(as.matrix(prj, nm_scheme = nm_scheme,
                                        allow_nonconst_wdraws_prj = TRUE))
      mat_dw <- suppressWarnings(as.matrix(prj_dw, nm_scheme = nm_scheme,
                                           allow_nonconst_wdraws_prj = TRUE))
      expect_identical(colnames(mat), colnames(mat_dw),
                       info = paste(info, nm_scheme))
      if (nm_scheme == "brms") {
        expect_equal(unname(mat[, "sd_g__x1"]),
                     vapply(prj$outdmin, function(f) {
                       sqrt(attr(f, "projpred_vc")[[1]][2, 2])
                     }, numeric(1)), info = info)
      }
    }
  }
})
