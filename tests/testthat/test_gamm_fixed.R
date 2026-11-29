# The fits of Gaussian additive submodels with random intercepts on a fixed
# basis (see divmin_gamm_fixed()).

dat_gamm_fixed <- function(n = 200, n_draws = 3, seed = 21) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = runif(n, -2, 2),
                    g = factor(sample(paste0("g", 1:10), n, TRUE)),
                    h = factor(sample(paste0("h", 1:6), n, TRUE)))
  eta <- 0.4 * dat$x1 + sin(1.5 * dat$x2) + rnorm(10)[dat$g] +
    rnorm(6, 0, 0.5)[dat$h]
  for (s in seq_len(n_draws)) {
    dat[[paste0(".y.", s)]] <- eta + rnorm(n, 0, 0.5)
  }
  dat
}
divmin_gamm_tst <- function(formula, data, weights = rep(1, nrow(data)),
                            family = extend_family(gaussian()), ...) {
  n_draws <- length(validate_response_formula(formula))
  divmin(formula = formula, data = data, family = family, weights = weights,
         projpred_var = matrix(1, nrow(data), n_draws),
         projpred_ws_aug = matrix(NA, nrow(data), n_draws),
         verbose_divmin = FALSE, ...)
}

test_that(paste(
  "with one draw, the fit on the fixed basis gives the predictions of the",
  "REML fit of gamm4::gamm4()"
), {
  skip_if_not_installed("gamm4")
  dat <- dat_gamm_fixed()
  for (rnd in list(~ (1 | g), ~ (1 | g) + (1 | h))) {
    fml <- as.formula(paste(".y.1 ~ x1 + s(x2) +",
                            deparse(rnd[[2]])))
    fit <- divmin_gamm_tst(fml, data = dat, regul = 1e-6)[[1]]
    expect_s3_class(fit, "projpred_gamm_fixed")
    expect_identical(fit$convergence, 0L)
    fit_g <- gamm4::gamm4(.y.1 ~ x1 + s(x2), random = rnd, data = dat,
                          REML = TRUE)
    prd_g <- unname(stats::fitted(fit_g$mer))
    prd <- unname(drop(predict(fit, newdata = dat)))
    expect_equal(prd, prd_g, tolerance = 1e-4, info = deparse(rnd))
  }
})

test_that(paste(
  "the draws share one vector of penalties, and the predictions of all draws",
  "are those of the single fits"
), {
  dat <- dat_gamm_fixed()
  fits <- divmin_gamm_tst(cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2) + (1 | g),
                          data = dat)
  expect_length(fits, 3)
  lam <- fits[[1]]$optinfo$lambda
  expect_named(lam, c("s(x2)", "g"))
  for (fit in fits) {
    expect_identical(fit$optinfo$lambda, lam)
  }
  nd <- dat[1:7, ]
  nd$g <- factor(c(paste0("g", 1:5), "g_new1", "g_new1"))
  prd <- withr::with_seed(3, subprd(fits, nd))
  prd_single <- withr::with_seed(3, do.call(cbind, lapply(fits, function(f) {
    predict(f, newdata = nd)
  })))
  dimnames(prd_single) <- dimnames(prd)
  expect_equal(prd, prd_single, tolerance = 1e-12)
  # One draw per new level:
  b_new <- prd[, 1] - drop(smooth_design_x(fits[[1]]$design, nd) %*%
                             fits[[1]]$coefficients)
  expect_equal(b_new[[6]], b_new[[7]])
  expect_equal(unname(b_new[1:5]),
               unname(fits[[1]]$ranef$g[paste0("g", 1:5)]))
})

test_that("the other cases keep the fits of gamm4::gamm4()", {
  skip_if_not_installed("gamm4")
  dat <- dat_gamm_fixed(n_draws = 1)
  # A group-level slope:
  fits <- suppressWarnings(divmin_gamm_tst(.y.1 ~ x1 + s(x2) + (x1 | g),
                                           data = dat))
  expect_s3_class(fits[[1]], "gamm4")
  withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
    fits <- suppressWarnings(divmin_gamm_tst(.y.1 ~ x1 + s(x2) + (1 | g),
                                             data = dat))
  })
  expect_s3_class(fits[[1]], "gamm4")
})
