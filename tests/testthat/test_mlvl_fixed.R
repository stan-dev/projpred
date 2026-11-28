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

test_that(paste(
  "the warning about the projection onto the full model applies only to the",
  "fits of lme4::lmer()"
), {
  refm <- list(div_minimizer = structure(divmin, projpred_default = "divmin"))
  expect_false(mlvl_uses_lmer(c("x1", "(1 | g)"), refm))
  expect_true(mlvl_uses_lmer(c("x1", "(x1 | g)"), refm))
  expect_true(mlvl_uses_lmer(c("x1", "(1 | g)", "s(x2)"), refm))
  withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
    expect_true(mlvl_uses_lmer(c("x1", "(1 | g)"), refm))
  })
  refm_custom <- list(div_minimizer = function(...) NULL)
  expect_true(mlvl_uses_lmer(c("x1", "(1 | g)"), refm_custom))
})
