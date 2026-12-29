# The fits of Gaussian submodels with random intercepts on a fixed basis (see
# divmin_mlvl_fixed()).

dat_mlvl_fixed <- function(n = 120, n_draws = 4, seed = 11) {
  set.seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                    g = factor(sample(paste0("g", 1:12), n, TRUE)),
                    h = factor(sample(paste0("h", 1:5), n, TRUE)))
  eta <- 0.5 * dat$x1 + rnorm(12)[dat$g] + rnorm(5, 0, 0.5)[dat$h]
  for (s in seq_len(n_draws)) {
    dat[[paste0(".y.", s)]] <- eta + rnorm(n, 0, 0.7)
  }
  dat
}
divmin_mlvl <- function(formula, data, weights = rep(1, nrow(data)),
                        family = extend_family(gaussian()), ...) {
  n_draws <- length(validate_response_formula(formula))
  divmin(formula = formula, data = data, family = family, weights = weights,
         projpred_var = matrix(1, nrow(data), n_draws),
         projpred_ws_aug = matrix(NA, nrow(data), n_draws),
         verbose_divmin = FALSE, ...)
}

test_that(paste(
  "with one draw, the fit on the fixed basis is the REML fit of",
  "lme4::lmer(), also with observation weights"
), {
  dat <- dat_mlvl_fixed()
  for (wcase in c("unit", "random")) {
    dat$w_ <- if (wcase == "unit") rep(1, nrow(dat)) else
      runif(nrow(dat), 0.2, 3)
    fit <- divmin_mlvl(.y.1 ~ x1 + (1 | g) + (1 | h), data = dat,
                       weights = dat$w_, regul = 1e-6)[[1]]
    expect_s3_class(fit, "projpred_mlvl")
    expect_identical(fit$convergence, 0L)
    fit_lmer <- lme4::lmer(.y.1 ~ x1 + (1 | g) + (1 | h), data = dat,
                           weights = w_, REML = TRUE)
    expect_equal(fit$coefficients, lme4::fixef(fit_lmer), tolerance = 1e-5,
                 info = wcase)
    re <- lme4::ranef(fit_lmer)
    for (g in c("g", "h")) {
      expect_equal(unname(fit$ranef[[g]]),
                   re[[g]][names(fit$ranef[[g]]), "(Intercept)"],
                   tolerance = 1e-5, info = paste(wcase, g))
    }
    # lambda = sigma^2 / tau^2 of lme4::lmer():
    vc <- as.data.frame(lme4::VarCorr(fit_lmer))
    lam <- stats::sigma(fit_lmer)^2 / vc$vcov[match(c("g", "h"), vc$grp)]
    expect_equal(unname(fit$optinfo$lambda[c("g", "h")]), lam,
                 tolerance = 1e-4, info = wcase)
  }
})

test_that(paste(
  "with one grouping variable (REML criterion from the eigendecomposition)",
  "and one draw, the fit is the REML fit of lme4::lmer()"
), {
  dat <- dat_mlvl_fixed()
  for (wcase in c("unit", "random")) {
    dat$w_ <- if (wcase == "unit") rep(1, nrow(dat)) else
      runif(nrow(dat), 0.2, 3)
    fit <- divmin_mlvl(.y.1 ~ x1 + x2 + (1 | g), data = dat,
                       weights = dat$w_, regul = 1e-6)[[1]]
    expect_identical(fit$convergence, 0L)
    fit_lmer <- lme4::lmer(.y.1 ~ x1 + x2 + (1 | g), data = dat,
                           weights = w_, REML = TRUE)
    expect_equal(fit$coefficients, lme4::fixef(fit_lmer), tolerance = 1e-5,
                 info = wcase)
    expect_equal(unname(fit$ranef$g),
                 lme4::ranef(fit_lmer)$g[names(fit$ranef$g), "(Intercept)"],
                 tolerance = 1e-5, info = wcase)
    vc <- as.data.frame(lme4::VarCorr(fit_lmer))
    lam <- stats::sigma(fit_lmer)^2 / vc$vcov[vc$grp == "g"]
    expect_equal(unname(fit$optinfo$lambda[["g"]]), lam, tolerance = 1e-4,
                 info = wcase)
  }
})

test_that(paste(
  "with one grouping variable, the criterion from the eigendecomposition",
  "gives the fits of the criterion from the Cholesky factors"
), {
  dat <- dat_mlvl_fixed()
  dat$w_ <- runif(nrow(dat), 0.2, 3)
  # Nearly collinear population-level columns:
  dat$x3 <- dat$x1 + 1e-4 * rnorm(nrow(dat))
  fmls <- list(
    xs = cbind(.y.1, .y.2, .y.3, .y.4) ~ x1 + x2 + (1 | g),
    icpt = cbind(.y.1, .y.2, .y.3, .y.4) ~ 1 + (1 | g),
    collin = cbind(.y.1, .y.2) ~ x1 + x3 + (1 | g)
  )
  crit_eig_orig <- mlvl_fixed_crit_eig
  fit_case <- function(fml, use_eig) {
    n_eig <- 0L
    local_mocked_bindings(mlvl_fixed_crit_eig = function(...) {
      if (!use_eig) {
        return(NULL)
      }
      out <- crit_eig_orig(...)
      n_eig <<- n_eig + !is.null(out)
      out
    })
    fits <- divmin_mlvl(fml, data = dat, weights = dat$w_, regul = 1e-6)
    list(fits = fits, n_eig = n_eig)
  }
  for (nm in names(fmls)) {
    res_eig <- fit_case(fmls[[nm]], use_eig = TRUE)
    res_chol <- fit_case(fmls[[nm]], use_eig = FALSE)
    expect_true(all(vapply(res_eig$fits, inherits, logical(1),
                           "projpred_mlvl")), info = nm)
    # (Nearly collinear population-level columns make B_ff ill-conditioned,
    # not the group block S of mlvl_fixed_crit_eig(), so the eigendecomposition
    # gives the criterion in all three cases.)
    expect_identical(res_eig$n_eig, 1L, info = nm)
    expect_equal(res_eig$fits[[1]]$optinfo$lambda,
                 res_chol$fits[[1]]$optinfo$lambda, tolerance = 1e-6,
                 info = nm)
    for (s in seq_along(res_eig$fits)) {
      expect_equal(res_eig$fits[[s]]$coefficients,
                   res_chol$fits[[s]]$coefficients, tolerance = 1e-6,
                   info = paste(nm, s))
      expect_equal(res_eig$fits[[s]]$ranef, res_chol$fits[[s]]$ranef,
                   tolerance = 1e-6, info = paste(nm, s))
    }
  }
})

test_that(paste(
  "mlvl_fixed_crit_eig() gives the REML criterion of the Cholesky factors,",
  "and NULL for a group block that is nearly singular"
), {
  withr::local_seed(4)
  n <- 60
  n_s <- 3
  q <- 6
  grp <- sample(q, n, replace = TRUE)
  z <- outer(grp, seq_len(q), "==") * 1
  x <- cbind(rnorm(n), rnorm(n))
  xc <- scale(cbind(x, z), scale = FALSE)
  y <- matrix(rnorm(n * n_s), n, n_s)
  yc <- scale(y, scale = FALSE)
  crit_chol <- function(base, c_mat, yy, bz, p0, rho) {
    a_mat <- base
    diag(a_mat)[bz] <- diag(a_mat)[bz] + exp(rho)
    r <- chol(a_mat)
    b <- backsolve(r, forwardsolve(t(r), c_mat))
    dpen <- pmax(yy - colSums(b * c_mat), 1e-10 * yy, 1e-300)
    ((n - p0) * sum(log(dpen)) +
       n_s * (2 * sum(log(diag(r))) - length(bz) * rho)) / (n_s * n)
  }
  base <- crossprod(xc)
  diag(base) <- diag(base) + 1e-4 * diag(base) / n
  c_mat <- crossprod(xc, yc)
  yy <- colSums(yc^2)
  bz <- 2 + seq_len(q)
  crit <- mlvl_fixed_crit_eig(base, c_mat, yy, bz = bz, n = n, p0 = 3)
  expect_true(is.function(crit))
  for (rho in c(-12, -4, 0, 3, 10)) {
    # (For small penalties, both lose a few digits in the subtractions.)
    expect_equal(crit(rho), crit_chol(base, c_mat, yy, bz, 3, rho),
                 tolerance = 1e-10, info = paste("rho", rho))
  }
  # A group column that is nearly a population-level column (S nearly
  # singular), without a ridge:
  xc_sing <- xc
  xc_sing[, bz[1]] <- xc_sing[, 1] + 1e-9 * rnorm(n)
  base_sing <- crossprod(xc_sing)
  expect_null(mlvl_fixed_crit_eig(base_sing, crossprod(xc_sing, yc), yy,
                                  bz = bz, n = n, p0 = 3))
})

test_that(paste(
  "the predictions of the fits of all draws of a submodel use one model",
  "matrix"
), {
  dat <- dat_mlvl_fixed()
  fits <- divmin_mlvl(cbind(.y.1, .y.2, .y.3, .y.4) ~ x1 + (1 | g) + (1 | h),
                      data = dat)
  n_mm <- 0L
  subprd_mlvl_x_orig <- subprd_mlvl_x
  local_mocked_bindings(subprd_mlvl_x = function(...) {
    n_mm <<- n_mm + 1L
    subprd_mlvl_x_orig(...)
  })
  prd <- subprd(fits, dat)
  expect_identical(dim(prd), c(nrow(dat), 4L))
  expect_identical(n_mm, 1L)
})

test_that(paste(
  "the draws share one penalty, and their coefficients are the penalized",
  "least-squares solutions"
), {
  dat <- dat_mlvl_fixed()
  regul <- 1e-4
  fits <- divmin_mlvl(cbind(.y.1, .y.2, .y.3, .y.4) ~ x1 + (1 | g),
                      data = dat, regul = regul)
  expect_length(fits, 4)
  lam <- fits[[1]]$optinfo$lambda
  for (fit in fits) {
    expect_s3_class(fit, "projpred_mlvl")
    expect_identical(fit$optinfo$lambda, lam)
  }
  # A direct solve with the shared penalty:
  z <- stats::model.matrix(~ 0 + g, dat)
  xz <- cbind(dat$x1, z)
  xc <- sweep(xz, 2, colMeans(xz))
  pen <- diag(regul * diag(crossprod(xc)) / nrow(xc))
  pen[-1, -1] <- pen[-1, -1] + diag(lam[["g"]], ncol(z))
  for (s in 1:4) {
    y <- dat[[paste0(".y.", s)]]
    b <- solve(crossprod(xc) + pen, crossprod(xc, y - mean(y)))
    expect_equal(fits[[s]]$coefficients[["x1"]], b[1], tolerance = 1e-8)
    expect_equal(unname(fits[[s]]$ranef$g), b[-1], tolerance = 1e-8)
  }
})

test_that(paste(
  "the predictions use the effects of known group levels and draw the",
  "effects of new levels from N(0, sd)"
), {
  dat <- dat_mlvl_fixed()
  fits <- divmin_mlvl(cbind(.y.1, .y.2) ~ x1 + (1 | g), data = dat)
  nd <- dat[1:3, ]
  nd$g <- c("g1", "g2", "gNEW")
  prd <- subprd(fits, nd)
  expect_identical(dim(prd), c(3L, 2L))
  for (s in 1:2) {
    f <- fits[[s]]
    expect_equal(unname(prd[1:2, s]),
                 unname(f$coefficients[["(Intercept)"]] +
                          f$coefficients[["x1"]] * nd$x1[1:2] +
                          f$ranef$g[c("g1", "g2")]))
  }
  # A new level: the same random numbers as rnorm(1, sd = sd) in each draw:
  set.seed(3)
  prd_new <- subprd(fits, nd[3, , drop = FALSE])
  set.seed(3)
  b_new <- vapply(fits, function(f) rnorm(1, sd = f$sd[["g"]]), numeric(1))
  expect_equal(unname(prd_new[1, ]), vapply(fits, function(f) {
    f$coefficients[["(Intercept)"]] + f$coefficients[["x1"]] * nd$x1[3]
  }, numeric(1)) + b_new)
  # The SD is the root mean square of the effects plus their mean conditional
  # variance, so it is larger than the root mean square:
  for (f in fits) {
    expect_gt(f$sd[["g"]], sqrt(mean(f$ranef$g^2)))
  }
  # All levels as new levels:
  withr::local_options(projpred.mlvl_pred_new = TRUE)
  set.seed(3)
  prd_all_new <- subprd(fits, nd)
  expect_false(isTRUE(all.equal(prd_all_new[1:2, ], prd[1:2, ])))
})

test_that(paste(
  "a row with weight 0 does not affect the fit, and its level of a",
  "grouping variable is a new level"
), {
  dat <- dat_mlvl_fixed()
  dat$g <- factor(as.character(dat$g), levels = c(levels(dat$g), "gONE"))
  dat$g[1] <- "gONE"
  w <- c(0, rep(1, nrow(dat) - 1))
  fits <- divmin_mlvl(cbind(.y.1, .y.2) ~ x1 + (1 | g), data = dat,
                      weights = w)
  expect_s3_class(fits[[1]], "projpred_mlvl")
  expect_false("gONE" %in% names(fits[[1]]$ranef$g))
  dat_chg <- dat
  dat_chg$.y.1[1] <- dat_chg$.y.1[1] + 10
  dat_chg$x1[1] <- dat_chg$x1[1] + 3
  fits_chg <- divmin_mlvl(cbind(.y.1, .y.2) ~ x1 + (1 | g), data = dat_chg,
                          weights = w)
  expect_equal(fits_chg[[1]]$coefficients, fits[[1]]$coefficients)
  expect_equal(fits_chg[[1]]$ranef, fits[[1]]$ranef)
})

test_that("the latent projection uses the fit on the fixed basis", {
  dat <- dat_mlvl_fixed()
  fam <- extend_family(binomial(), latent = TRUE)
  fits <- divmin_mlvl(cbind(.y.1, .y.2) ~ x1 + (1 | g), data = dat,
                      family = fam)
  expect_s3_class(fits[[1]], "projpred_mlvl")
  expect_identical(fits[[1]]$family, "gaussian")
})

test_that("the other cases keep the fits of lme4::lmer()", {
  skip_on_cran()
  dat <- dat_mlvl_fixed()
  fml <- cbind(.y.1, .y.2) ~ x1 + (1 | g)
  cases <- list(
    slope = list(formula = cbind(.y.1, .y.2) ~ x1 + (x1 | g)),
    option = list(opts = list(projpred.mlvl_fixed_basis = FALSE)),
    small_regul = list(args = list(regul = 1e-8)),
    lmer_arg = list(args = list(control = lme4::lmerControl()))
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    withr::with_options(cs$opts %||% list(), {
      fits <- suppressWarnings(do.call(divmin_mlvl, c(
        list(formula = cs$formula %||% fml, data = dat), cs$args
      )))
    })
    expect_false(inherits(fits[[1]], "projpred_mlvl"), info = nm)
  }
  # Arguments that lme4::lmer() does not take (for example those of
  # proj_linpred() that reach divmin() through project()) keep the fits on
  # the fixed basis:
  fits <- divmin_mlvl(fml, data = dat, transform = TRUE, offsetnew = NULL)
  expect_s3_class(fits[[1]], "projpred_mlvl")
  # More than 500 group levels:
  dat_big <- dat_mlvl_fixed(n = 1100)
  dat_big$g <- factor(paste0("l", seq_len(nrow(dat_big)) %% 550))
  fits <- suppressWarnings(divmin_mlvl(fml, data = dat_big))
  expect_s4_class(fits[[1]], "lmerMod")
})

test_that("as_glmerMod() refuses the Gaussian fits on the fixed basis", {
  dat <- dat_mlvl_fixed()
  fit <- divmin_mlvl(.y.1 ~ x1 + (1 | g), data = dat)[[1]]
  expect_error(as_glmerMod(fit, data = dat), "projpred.mlvl_fixed_basis")
})

# A reference model with simulated draws (no Stan fit is necessary):
refm_mlvl_fixed <- function(n_g = 8, n = 80, ndraws = 20, family = gaussian(),
                            seed = 5) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                    g = factor(sample(paste0("g", seq_len(n_g)), n, TRUE)))
  u <- rnorm(n_g)
  eta <- 0.8 * dat$x1 + u[dat$g]
  dat$y <- eta + rnorm(n, sd = 0.5)
  mu <- eta + matrix(rnorm(n * ndraws, sd = 0.1), n, ndraws)
  suppressWarnings(init_refmodel(
    list(mu = mu), data = dat, formula = y ~ x1 + x2 + (1 | g),
    family = family,
    ref_predfun = function(fit, newdata = NULL) {
      if (is.null(newdata)) {
        return(fit$mu)
      }
      matrix(0.8 * newdata$x1, nrow(newdata), ncol(fit$mu))
    },
    dis = rep(0.5, ndraws)
  ))
}

test_that(paste(
  "the warning about the projection onto the full model applies only to the",
  "draw-wise fits of lme4::lmer() and gamm4::gamm4()"
), {
  refm <- refm_mlvl_fixed()
  expect_false(mlvl_uses_lmer(c("x1", "(1 | g)"), refm))
  # A combined term string (as in `search_terms`):
  expect_false(mlvl_uses_lmer("x1 + (1 | g)", refm))
  # Group-level slopes and smooth terms (see slopes_fixed_setup()):
  expect_false(mlvl_uses_lmer(c("x1", "(x1 | g)"), refm))
  expect_false(mlvl_uses_lmer(c("x1", "(1 | g)", "s(x2)"), refm))
  withr::with_options(list(projpred.smooth_fixed_basis = FALSE), {
    expect_true(mlvl_uses_lmer(c("x1", "(1 | g)", "s(x2)"), refm))
    expect_false(mlvl_uses_lmer(c("x1", "(x1 | g)"), refm))
  })
  withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
    expect_true(mlvl_uses_lmer(c("x1", "(1 | g)"), refm))
    expect_true(mlvl_uses_lmer(c("x1", "(x1 | g)"), refm))
  })
  refm_log <- refm
  refm_log$family$link <- "log"
  expect_true(mlvl_uses_lmer(c("x1", "(1 | g)"), refm_log))
  refm_custom <- refm
  refm_custom$div_minimizer <- function(...) NULL
  expect_true(mlvl_uses_lmer(c("x1", "(1 | g)"), refm_custom))
  # Monotonic projections of mo() terms: on the fixed basis only with random
  # intercepts (see divmin_mlvl_fixed()):
  for (mono in c(TRUE, FALSE)) {
    withr::with_options(list(projpred.mo_monotone = mono), {
      expect_false(mlvl_uses_lmer(c("mo(x1)", "(1 | g)"), refm))
      expect_identical(mlvl_uses_lmer(c("mo(x1)", "(x1 | g)"), refm), mono)
    })
  }
  # More group levels than mlvl_laplace_max_levels (the fits at one theta
  # cover them), and more group-level coefficients than slopes_fixed_max_q:
  # (About 1740 of the 2000 levels occur in the data.)
  refm_big <- refm_mlvl_fixed(n_g = 2000, n = 4100, ndraws = 2)
  expect_false(mlvl_uses_lmer(c("x1", "(1 | g)"), refm_big))
  expect_true(mlvl_uses_lmer(c("x1", "(x1 | g)"), refm_big))
  # Monotonic projections of mo() terms with more group levels than the fits
  # on the fixed basis take are draw-wise:
  for (mono in c(TRUE, FALSE)) {
    withr::with_options(list(projpred.mo_monotone = mono), {
      expect_identical(mlvl_uses_lmer(c("mo(x1)", "(1 | g)"), refm_big),
                       mono)
    })
  }
})

test_that("a population-level predictor on a small scale keeps its effect", {
  dat <- dat_mlvl_fixed()
  dat$x3 <- rnorm(nrow(dat)) * 1e-7
  dat$.y.1 <- dat$.y.1 + 3e6 * dat$x3
  fit <- divmin_mlvl(.y.1 ~ x1 + x3 + (1 | g), data = dat, regul = 1e-6)[[1]]
  expect_s3_class(fit, "projpred_mlvl")
  # (lme4 warns about the different scales of the predictors.)
  fit_lmer <- suppressWarnings(
    lme4::lmer(.y.1 ~ x1 + x3 + (1 | g), data = dat, REML = TRUE)
  )
  expect_equal(fit$coefficients[["x3"]], lme4::fixef(fit_lmer)[["x3"]],
               tolerance = 1e-4)
})

test_that(paste(
  "a predictor with a large offset and a small spread keeps the fit on the",
  "fixed basis, and a column without variance falls back to lme4::lmer()"
), {
  # The expected messages and warnings of the lme4::lmer() fallback:
  muffle_lmer <- function(expr) {
    pat <- "rank deficient|different scales|might not have converged"
    withCallingHandlers(
      expr,
      warning = function(w) {
        if (grepl(pat, conditionMessage(w))) invokeRestart("muffleWarning")
      },
      message = function(m) {
        if (grepl(pat, conditionMessage(m))) invokeRestart("muffleMessage")
      }
    )
  }
  dat <- dat_mlvl_fixed(n_draws = 1)
  fit_u <- divmin_mlvl(.y.1 ~ x1 + (1 | g), data = dat)[[1]]
  expect_s3_class(fit_u, "projpred_mlvl")
  # A time in seconds with an sd of 1000 s and of 100 s (a linear change of
  # the scale of `x1`):
  for (sc in c(1000, 100)) {
    info <- paste("scale:", sc)
    dat$tt <- 1.7e9 + sc * dat$x1
    fit <- divmin_mlvl(.y.1 ~ tt + (1 | g), data = dat)[[1]]
    expect_s3_class(fit, "projpred_mlvl")
    expect_equal(fit$coefficients[["tt"]] * sc, fit_u$coefficients[["x1"]],
                 tolerance = 1e-4, info = info)
    expect_equal(fit$sd, fit_u$sd, tolerance = 1e-4, info = info)
    expect_equal(fit$ranef, fit_u$ranef, tolerance = 1e-4, info = info)
  }
  # At an sd of 100 s, only the centered rank check accepts `tt` (the Laplace
  # fitters keep the uncentered check):
  fml_tt <- .y.1 ~ tt + (1 | g)
  expect_null(mlvl_laplace_design(fml_tt, dat, NULL, "g", 2L))
  expect_false(is.null(
    mlvl_laplace_design(fml_tt, dat, NULL, "g", 2L, center_rank = TRUE)
  ))
  # A column whose values differ only by the rounding step of 1.7e9 passes the
  # centered rank check, and the variance check of mlvl_fixed_pls() rejects it:
  dat$cc <- 1.7e9 + rep(c(0, 2^-22), length.out = nrow(dat))
  fml_cc <- .y.1 ~ x1 + cc + (1 | g)
  des <- mlvl_laplace_design(fml_cc, dat, NULL, "g", 2L, center_rank = TRUE)
  expect_false(is.null(des))
  expect_error(mlvl_fixed_pls(des, as.matrix(dat[".y.1"]), regul = 1e-4),
               "no variance")
  fits <- muffle_lmer(divmin_mlvl(fml_cc, data = dat))
  expect_s4_class(fits[[1]], "lmerMod")
  # A constant column (the rank check rejects it):
  dat$cc <- 0.7
  fits <- muffle_lmer(divmin_mlvl(fml_cc, data = dat))
  expect_s4_class(fits[[1]], "lmerMod")
})

test_that(paste(
  "the SD of a draw is the root mean square of its effects plus their mean",
  "conditional variance"
), {
  dat <- dat_mlvl_fixed()
  regul <- 1e-4
  fits <- divmin_mlvl(cbind(.y.1, .y.2) ~ x1 + (1 | g), data = dat,
                      regul = regul)
  lam <- fits[[1]]$optinfo$lambda[["g"]]
  z <- stats::model.matrix(~ 0 + g, dat)
  xz <- cbind(dat$x1, z)
  xc <- sweep(xz, 2, colMeans(xz))
  a_l <- function(l) {
    a_mat <- crossprod(xc) + diag(regul * diag(crossprod(xc)) / nrow(xc))
    a_mat[-1, -1] <- a_mat[-1, -1] + diag(lam / exp(2 * l), ncol(z))
    a_mat
  }
  for (s in 1:2) {
    f <- fits[[s]]
    # The conditional variance is that at the scale of the draw, which
    # minimizes its REML criterion:
    yc <- dat[[paste0(".y.", s)]] - mean(dat[[paste0(".y.", s)]])
    cr <- crossprod(xc, yc)
    dpen <- function(l) sum(yc^2) - sum(cr * solve(a_l(l), cr))
    reml <- function(l) {
      (nrow(xc) - 2) * log(dpen(l)) +
        as.numeric(determinant(a_l(l))$modulus) + 2 * l * ncol(z)
    }
    l_s <- stats::optimize(reml, c(-5, 5), tol = 1e-4)$minimum
    m_g <- mean(diag(solve(a_l(l_s)))[-1])
    expect_equal(f$sd[["g"]]^2,
                 mean(f$ranef$g^2) + dpen(l_s) / (nrow(xc) - 2) * m_g,
                 tolerance = 2e-3)
  }
})

test_that(paste(
  "a fit on the fixed basis that is not at the minimum gives the",
  "convergence warning of its own"
), {
  dat <- dat_mlvl_fixed()
  pls_orig <- mlvl_fixed_pls
  expect_warning(
    with_mocked_bindings(
      divmin_mlvl(cbind(.y.1, .y.2) ~ x1 + (1 | g), data = dat,
                  do_check_conv = TRUE),
      mlvl_fixed_pls = function(...) {
        out <- pls_orig(...)
        out$convergence <- 1L
        out
      }
    ),
    "might not be at the minimum of the REML criterion"
  )
})

test_that(paste(
  "project(), varsel() and cv_varsel() use the fits on the fixed basis, also",
  "with clusters, and as.matrix() gives their SDs"
), {
  skip_on_cran()
  refm <- refm_mlvl_fixed()
  prj <- suppressWarnings(project(refm, predictor_terms = c("x1", "(1 | g)"),
                                  nclusters = 3, seed = 1, verbose = FALSE))
  expect_length(prj$outdmin, 3)
  for (f in prj$outdmin) {
    expect_s3_class(f, "projpred_mlvl")
  }
  mat <- suppressWarnings(as.matrix(prj, nm_scheme = "brms",
                                    allow_nonconst_wdraws_prj = TRUE))
  expect_equal(unname(mat[, "sd_g__Intercept"]),
               vapply(prj$outdmin, function(f) f$sd[["g"]], numeric(1)))
  expect_equal(unname(mat[, "r_g[g1,Intercept]"]),
               vapply(prj$outdmin, function(f) f$ranef$g[["g1"]], numeric(1)))
  vs <- suppressWarnings(varsel(refm, nclusters = 2, nclusters_pred = 3,
                                seed = 1, verbose = FALSE))
  expect_true("(1 | g)" %in% ranking(vs)$fulldata)
  cvvs <- suppressWarnings(cv_varsel(refm, cv_method = "LOO",
                                     validate_search = TRUE, nloo = 3,
                                     nclusters = 2, nclusters_pred = 3,
                                     seed = 1, verbose = FALSE))
  expect_s3_class(cvvs, "vsel")
  expect_true(all(is.finite(performances(cvvs, deltas = FALSE)$submodels$elpd)))
})
