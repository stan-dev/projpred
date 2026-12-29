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
# covariance of the effects of a level. sigma and the conditional covariance
# are those for theta times the scale of the draw, which minimizes its REML
# criterion.
dense_vc <- function(mer, k) {
  x <- lme4::getME(mer, "X")
  z <- t(as.matrix(lme4::getME(mer, "Zt")))
  lam <- t(as.matrix(lme4::getME(mer, "Lambdat")))
  w <- stats::weights(mer)
  y <- lme4::getME(mer, "y")
  reml <- function(l) {
    v <- diag(1 / w) + exp(2 * l) * tcrossprod(z %*% lam)
    v_x <- solve(v, x)
    r <- y - x %*% solve(crossprod(x, v_x), crossprod(v_x, y))
    as.numeric(determinant(v)$modulus) +
      as.numeric(determinant(crossprod(x, v_x))$modulus) +
      (length(y) - ncol(x)) * log(sum(r * solve(v, r)))
  }
  l_s <- stats::optimize(reml, c(-5, 5), tol = 1e-4)$minimum
  lam <- lam * exp(l_s)
  # The residual variance for this scale:
  v <- diag(1 / w) + tcrossprod(z %*% lam)
  r <- y - x %*% solve(crossprod(x, solve(v, x)), crossprod(x, solve(v, y)))
  sig2 <- sum(r * solve(v, r)) / (length(y) - ncol(x))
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
  (tcrossprod(bm) + sig2 * m) / n_lvl
}

test_that(paste(
  "with one draw, the fit at one theta is the REML fit of lme4::lmer(), also",
  "with uncorrelated slopes (two terms of one grouping variable), two",
  "grouping variables and observation weights"
), {
  skip_on_cran()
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
  skip_on_cran()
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
  skip_on_cran()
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
                   unname(sqrt(diag(vc))), tolerance = 2e-3, info = info)
      expect_equal(unname(sp[["cor_g__Intercept__x1"]]),
                   vc[1, 2] / sqrt(vc[1, 1] * vc[2, 2]), tolerance = 2e-3,
                   info = info)
      # Not the values of lme4:
      vc_lme4 <- lme4::VarCorr(mer)$g
      expect_false(isTRUE(all.equal(unname(sp[["sd_g__x1"]]),
                                    unname(attr(vc_lme4, "stddev")[2]))))
      sp_r <- get_subparams(fit, nm_scheme = "rstanarm")
      expect_equal(unname(sp_r[["Sigma[g:x1,(Intercept)]"]]), vc[2, 1],
                   tolerance = 5e-3, info = info)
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
  prd_new <- withr::with_seed(3, subprd(fits, nd[3, , drop = FALSE]))
  b_new <- withr::with_seed(3, lapply(fits, function(f) {
    drop(mvtnorm::rmvnorm(1, sigma = attr(f, "projpred_vc")[[1]],
                          checkSymmetry = FALSE))
  }))
  expect_equal(unname(prd_new[1, ]), vapply(1:2, function(s) {
    bt <- lme4::fixef(fits[[s]]) + b_new[[s]]
    bt[[1]] + bt[[2]] * nd$x1[3]
  }, numeric(1)))
})

test_that(paste(
  "a row with weight 0 does not affect the fits, and its group level is a",
  "new level"
), {
  skip_on_cran()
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
})

test_that(paste(
  "the fits on a fixed basis weight the draws by their weights (a weight of",
  "0 removes a draw from the criterion); equal weights give the fits",
  "without weights, which are those before the weights"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  # `ref`: the penalties of these fits before the weights of the draws
  # (projpred 266d0436, Triton job 21954917, lme4 2.0.6, mgcv 1.9.4):
  cases <- list(
    mlvl = list(fml = cbind(.y.1, .y.2, .y.3) ~ x1 + (1 | g),
                fml_1 = .y.3 ~ x1 + (1 | g), pen = function(f) {
                  f$optinfo$lambda
                }, cls = "projpred_mlvl", ref = 1.004463643019547),
    gamm = list(fml = cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2) + (1 | g),
                fml_1 = .y.3 ~ x1 + s(x2) + (1 | g), pen = function(f) {
                  f$optinfo$lambda
                }, cls = "projpred_gamm_fixed",
                ref = c(0.073194800454879944, 0.53731475610023549)),
    smooth = list(fml = cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2),
                  fml_1 = .y.3 ~ x1 + s(x2), pen = function(f) f$sp,
                  cls = "subfit_smooth", ref = 0.153242637448123)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    fits_none <- divmin_slp(cs$fml, data = dat)
    expect_s3_class(fits_none[[1]], cs$cls)
    # (The optimizer results differ between platforms at about 1e-7
    # relative; the weights change these penalties by much more.)
    expect_equal(unname(cs$pen(fits_none[[1]])), cs$ref, tolerance = 1e-5,
                 info = nm)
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
    # Weight 0 for draws 1 and 2:
    fits_0 <- divmin_slp(cs$fml, data = dat, projpred_wdraws = c(0, 0, 0.4))
    expect_equal(cs$pen(fits_0[[1]]), cs$pen(fit_3), tolerance = 1e-6,
                 info = nm)
  }
  expect_equal(draw_wts(c(0, 0.25, 0.75), 3), c(0, 0.75, 2.25))
  expect_identical(draw_wts(c(0, 0, 0), 3), rep(1, 3))
  expect_identical(draw_wts(c(-0.1, 0.5, 0.6), 3), rep(1, 3))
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
  skip_on_cran()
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

test_that(paste(
  "the lme4 messages of the design go to the first draw (with the shared",
  "lme4::lFormula()) or to each draw (option `projpred.lmer_shared = FALSE`)"
), {
  skip_on_cran()
  dat <- dat_slopes()
  # A rank-deficient model matrix (lme4 drops x3 with a message):
  dat$x3 <- dat$x1
  fml <- cbind(.y.1, .y.2, .y.3) ~ x1 + x3 + (x1 | g)
  capts <- NULL
  warn_orig <- warn_prj_drawwise
  local_mocked_bindings(warn_prj_drawwise = function(mssgs_warns_capts, ...) {
    capts <<- mssgs_warns_capts
    warn_orig(mssgs_warns_capts, ...)
  })
  for (shared in c(TRUE, FALSE)) {
    info <- paste("shared:", shared)
    cnt <- local_slopes_count()
    withr::with_options(list(projpred.lmer_shared = shared), {
      expect_warning(
        fits <- divmin_slp(fml, data = dat, throw_warn_sdivmin = TRUE,
                           do_check_conv = FALSE),
        "rank deficient", info = info
      )
    })
    expect_identical(cnt$n, 1L, info = info)
    expect_false(is.null(attr(fits[[3]], "projpred_vc")), info = info)
    has_msg <- vapply(capts, function(cp) any(grepl("rank deficient", cp)),
                      logical(1))
    expect_identical(has_msg, c(TRUE, shared == FALSE, shared == FALSE),
                     info = info)
  }
})

test_that(paste(
  "a weight of 0 removes a draw from the criterion of the fits at one theta"
), {
  dat <- dat_slopes()
  fits_0 <- divmin_slp(cbind(.y.1, .y.2, .y.3) ~ x1 + (x1 | g), data = dat,
                       projpred_wdraws = c(0, 0, 0.2))
  fit_3 <- divmin_slp(.y.3 ~ x1 + (x1 | g), data = dat)[[1]]
  expect_equal(lme4::getME(fits_0[[1]], "theta"),
               lme4::getME(fit_3, "theta"), tolerance = 1e-6)
})

test_that(paste(
  "the parallel case of divmin() gives the fits at one theta with their",
  "covariance matrices, and the draw-wise divergence minimizer holds only",
  "the objects that it uses"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  # The parallel branch of divmin() without workers: par_lapply() runs its
  # tasks in this R session (`.backend = NULL`).
  n_par <- 0L
  par_lapply_orig <- par_lapply
  setups <- list()
  setup_orig <- slopes_fixed_setup
  local_mocked_bindings(
    par_backend = function(...) "future",
    par_lapply = function(..., .backend) {
      n_par <<- n_par + 1L
      par_lapply_orig(..., .backend = NULL)
    },
    slopes_fixed_setup = function(...) {
      out <- setup_orig(...)
      setups[[length(setups) + 1L]] <<- out
      out
    }
  )
  vc_of <- function(f) {
    if (inherits(f, "gamm4")) f$projpred_vc else attr(f, "projpred_vc")
  }
  fmls <- list(lmer = cbind(.y.1, .y.2, .y.3) ~ x1 + (x1 | g),
               gamm = cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2) + (x1 | g))
  for (nm in names(fmls)) {
    n_par <- 0L
    withr::with_options(list(projpred.parallel_proj_trigger = 1), {
      fits_par <- divmin_slp(fmls[[nm]], data = dat)
    })
    expect_gt(n_par, 0L)
    n_par <- 0L
    withr::with_options(list(projpred.parallel_proj_trigger = Inf), {
      fits_seq <- divmin_slp(fmls[[nm]], data = dat)
    })
    expect_identical(n_par, 0L)
    for (s in 1:3) {
      expect_false(is.null(vc_of(fits_par[[s]])), info = paste(nm, s))
      expect_equal(vc_of(fits_par[[s]]), vc_of(fits_seq[[s]]),
                   tolerance = 1e-12, info = paste(nm, s))
    }
  }
  expect_length(setups, 4)
  expect_setequal(ls(environment(setups[[1]]$sdivmin)),
                  c("theta", "ctrl", "lmod0", "data", "lmer_dot_args",
                    "use_shared", "conds_first", "resp_first"))
  env_lmer <- environment(setups[[1]]$sdivmin)
  expect_false("data" %in% names(env_lmer$lmer_dot_args))
  expect_setequal(ls(environment(setups[[3]]$sdivmin)), c("theta", "ctrl"))
})

test_that(paste(
  "a new level of a grouping variable with two terms gets independent",
  "effects for both terms, from their covariance matrices"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  nd <- dat[1, , drop = FALSE]
  nd$g <- "gNEW"
  # Terms (1 | g) and (0 + x1 | g): for a 1 x 1 covariance matrix, rmvnorm()
  # draws its SD times one standard normal number. The group-level design of
  # the new data has the intercept term first, so draw s uses the numbers
  # z[2 * s - 1] (intercept) and z[2 * s] (slope). `vcs` and `cnms` are the
  # covariance matrices and the terms of g in the fit (gamm4::gamm4() has the
  # slope term first):
  z <- withr::with_seed(3, rnorm(4))
  b_exp <- function(vcs, cnms, s) {
    v_of <- function(cnm) {
      vcs[[which(vapply(cnms, identical, logical(1), cnm))]][1, 1]
    }
    sqrt(v_of("(Intercept)")) * z[2 * s - 1] +
      sqrt(v_of("x1")) * z[2 * s] * nd$x1
  }
  # lme4::lmer() fits:
  fits <- divmin_slp(cbind(.y.1, .y.2) ~ x1 + (1 | g) + (0 + x1 | g),
                     data = dat)
  expect_identical(fits[[1]]@cnms,
                   list(g = "(Intercept)", g = "x1"))
  prd <- withr::with_seed(3, subprd(fits, nd))
  prd_exp <- vapply(1:2, function(s) {
    sum(lme4::fixef(fits[[s]]) * c(1, nd$x1)) +
      b_exp(attr(fits[[s]], "projpred_vc"), fits[[s]]@cnms, s)
  }, numeric(1))
  expect_equal(unname(prd[1, ]), prd_exp, tolerance = 1e-12)
  # gamm4::gamm4() fits:
  fits_g <- divmin_slp(cbind(.y.1, .y.2) ~ x1 + s(x2) + (1 | g) + (0 + x1 | g),
                       data = dat)
  is_g <- names(fits_g[[1]]$mer@cnms) == "g"
  expect_setequal(unlist(fits_g[[1]]$mer@cnms[is_g]), c("(Intercept)", "x1"))
  prd_g <- withr::with_seed(3, subprd(fits_g, nd))
  nd_i <- cbind(`(Intercept)` = 1, nd)
  prd_g_exp <- vapply(1:2, function(s) {
    f <- fits_g[[s]]
    drop(predict(f$gam, newdata = nd_i, type = "lpmatrix") %*% coef(f$gam)) +
      b_exp(f$projpred_vc[is_g], f$mer@cnms[is_g], s)
  }, numeric(1))
  expect_equal(unname(prd_g[1, ]), prd_g_exp, tolerance = 1e-12)
  # Without a match of the terms, the two terms of g stop:
  with_mocked_bindings(
    expect_error(
      subprd(fits_g, nd),
      "cannot match the group-level terms of grouping variable `g`"
    ),
    re_term_rows = function(...) NULL
  )
})

test_that(paste(
  "the fits at one theta cover the intercept-only cases that the fits on a",
  "fixed basis leave out, t2() terms and unconstrained mo() terms (also with",
  "smooth terms)"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  withr::local_seed(12)
  dat$x3 <- runif(nrow(dat))
  dat$x1_copy <- dat$x1
  dat$xm <- sample(1:4, nrow(dat), replace = TRUE)
  cases <- list(
    small_regul = list(fml = cbind(.y.1, .y.2) ~ x1 + (1 | g),
                       args = list(regul = 1e-8), cls = "lmerMod"),
    no_icpt = list(fml = cbind(.y.1, .y.2) ~ 0 + x1 + (1 | g),
                   cls = "lmerMod"),
    rank_def = list(fml = cbind(.y.1, .y.2) ~ x1 + x1_copy + (1 | g),
                    cls = "lmerMod"),
    t2 = list(fml = cbind(.y.1, .y.2) ~ x1 + t2(x2, x3) + (1 | g),
              cls = "gamm4"),
    mo_smooth = list(fml = cbind(.y.1, .y.2) ~ mo(xm) + s(x2) + (x1 | g),
                     cls = "gamm4"),
    # (The last case: the predictions below use its fits.)
    mo = list(fml = cbind(.y.1, .y.2) ~ mo(xm) + (x1 | g), cls = "lmerMod")
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    cnt <- local_slopes_count()
    # (lme4 reports the rank-deficient model matrix.)
    fits <- suppressWarnings(suppressMessages(do.call(divmin_slp, c(
      list(formula = cs$fml, data = dat), cs$args
    ))))
    expect_identical(cnt$n, 1L, info = nm)
    expect_true(inherits(fits[[1]], cs$cls), info = nm)
    vc <- if (inherits(fits[[1]], "gamm4")) {
      fits[[1]]$projpred_vc
    } else {
      attr(fits[[1]], "projpred_vc")
    }
    expect_false(is.null(vc), info = nm)
  }
  # The predictions at the mo() levels of the data are those of
  # lme4::lmer() at the shared theta:
  nd <- dat[1:8, ]
  prd <- subprd(fits, nd)
  theta <- lme4::getME(fits[[1]], "theta")
  for (s in 1:2) {
    fit_s <- lme4::lmer(as.formula(paste0(".y.", s, " ~ mo(xm) + (x1 | g)")),
                        data = dat, REML = TRUE,
                        control = slopes_fixed_control(), start = theta)
    expect_equal(unname(prd[, s]), unname(predict(fit_s, newdata = nd)),
                 tolerance = 1e-10)
  }
})

test_that(paste(
  "a GAMM with a rank-deficient population-level model matrix keeps the",
  "draw-wise fits of gamm4::gamm4()"
), {
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  # A parametric column that equals the linear part of the smooth term:
  dat$x2_copy <- dat$x2
  fml <- cbind(.y.1, .y.2) ~ x2_copy + s(x2) + (x1 | g)
  sp <- split_formula_random_gamm4(fml)
  setup <- slopes_fixed_setup(
    validate_response_formula(fml),
    projpred_formulas_no_random = validate_response_formula(sp$formula),
    projpred_random = sp$random,
    dot_args = list(data = dat, family = extend_family(gaussian()),
                    weights = rep(1, nrow(dat))),
    has_add = TRUE
  )
  expect_null(setup)
})

test_that(paste(
  "a draw whose fit at the shared theta fails gets its draw-wise fit and a",
  "warning"
), {
  dat <- dat_slopes()
  # (The check of the shared lme4::lFormula() runs before the mock.)
  expect_true(lmer_shared_ok())
  fit_orig <- lmer_shared_fit
  local_mocked_bindings(lmer_shared_fit = function(lmod0, formula, ...) {
    if (identical(formula[[2]], as.name(".y.2"))) {
      stop("A test error.")
    }
    fit_orig(lmod0, formula = formula, ...)
  })
  expect_warning(
    fits <- divmin_slp(cbind(.y.1, .y.2, .y.3) ~ x1 + (x1 | g), data = dat,
                       do_check_conv = TRUE),
    "1 out of 3 projected draws failed.*x1 \\+ \\(x1 \\| g\\)"
  )
  expect_s4_class(fits[[2]], "lmerMod")
  expect_null(attr(fits[[2]], "projpred_vc"))
  expect_false(is.null(attr(fits[[1]], "projpred_vc")))
  expect_false(isTRUE(all.equal(lme4::getME(fits[[2]], "theta"),
                                lme4::getME(fits[[1]], "theta"))))
})

test_that(paste(
  "a GAMM submodel whose shared theta has a zero element gives no CHOLMOD",
  "warning of gamm4's getVb()"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_slopes()
  # The variance of the slope effects at its lower bound 0 (a common optimum),
  # with a nonzero covariance element: then the Cholesky factor in gamm4's
  # getVb() fails inside try(), and CHOLMOD warns for each draw.
  theta_orig <- slopes_fixed_theta
  local_mocked_bindings(slopes_fixed_theta = function(des, ...) {
    out <- theta_orig(des, ...)
    k <- match("g", names(des$cnms))
    n_before <- sum(vapply(des$cnms[seq_len(k - 1L)], function(cn) {
      length(cn) * (length(cn) + 1) / 2
    }, numeric(1)))
    # Elements of the term (x1 | g): (1, 1), (2, 1), (2, 2):
    out$theta[n_before + 3L] <- 0
    out
  })
  cnt <- local_slopes_count()
  expect_no_warning(
    fits <- divmin_slp(cbind(.y.1, .y.2) ~ x1 + s(x2) + (x1 | g), data = dat),
    message = "CHOLMOD"
  )
  expect_identical(cnt$n, 1L)
  for (f in fits) {
    expect_s3_class(f, "gamm4")
    expect_true(any(lme4::getME(f$mer, "theta") == 0))
    expect_false(is.null(f$projpred_vc))
  }
})
