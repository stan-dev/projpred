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
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_gamm_fixed()
  rnds <- list(~ (1 | g), ~ (1 | g) + (1 | h))
  for (wcase in c("unit", "random")) {
    dat$w_ <- if (wcase == "unit") rep(1, nrow(dat)) else
      withr::with_seed(5, runif(nrow(dat), 0.2, 3))
    for (rnd in rnds) {
      info <- paste(wcase, deparse(rnd))
      fml <- as.formula(paste(".y.1 ~ x1 + s(x2) +", deparse(rnd[[2]])))
      fit <- divmin_gamm_tst(fml, data = dat, weights = dat$w_,
                             regul = 1e-6)[[1]]
      expect_s3_class(fit, "projpred_gamm_fixed")
      expect_identical(fit$convergence, 0L)
      fit_g <- gamm4::gamm4(.y.1 ~ x1 + s(x2), random = rnd, data = dat,
                            weights = w_, REML = TRUE)
      prd_g <- unname(stats::fitted(fit_g$mer))
      prd <- unname(drop(predict(fit, newdata = dat)))
      expect_equal(prd, prd_g, tolerance = 1e-4, info = info)
      expect_equal(unname(fit$optinfo$sigma2), stats::sigma(fit_g$mer)^2,
                   tolerance = 1e-4, info = info)
    }
  }
})

test_that(paste(
  "with one draw, the fit on the fixed basis gives the predictions of the",
  "REML fit of gamm4::gamm4() for a smooth term with a factor `by` variable",
  "(one penalty for each level) and for a `cr` basis"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_gamm_fixed()
  dat$f <- factor(withr::with_seed(3, sample(c("a", "b", "c"), nrow(dat),
                                             TRUE)))
  dat$.y.1 <- dat$.y.1 + c(a = 0, b = 0.5, c = -0.3)[dat$f] * dat$x2^2 +
    (dat$f == "c") * 0.8
  cases <- list(
    by = list(fml = .y.1 ~ x1 + f + s(x2, by = f),
              lambda_nms = c(paste0("s(x2):f", c("a", "b", "c")), "g")),
    cr = list(fml = .y.1 ~ x1 + s(x2, bs = "cr", k = 5),
              lambda_nms = c("s(x2)", "g"))
  )
  for (case in names(cases)) {
    fml_g <- cases[[case]]$fml
    fit <- divmin_gamm_tst(update(fml_g, . ~ . + (1 | g)), data = dat,
                           regul = 1e-6)[[1]]
    expect_s3_class(fit, "projpred_gamm_fixed")
    expect_identical(fit$convergence, 0L, info = case)
    expect_named(fit$optinfo$lambda, cases[[case]]$lambda_nms)
    fit_g <- gamm4::gamm4(fml_g, random = ~ (1 | g), data = dat, REML = TRUE)
    expect_equal(unname(drop(predict(fit, newdata = dat))),
                 unname(stats::fitted(fit_g$mer)), tolerance = 1e-4,
                 info = case)
    expect_equal(unname(fit$optinfo$sigma2), stats::sigma(fit_g$mer)^2,
                 tolerance = 1e-4, info = case)
  }
})

test_that("identical draws get the fit of one draw", {
  dat <- dat_gamm_fixed(n_draws = 1)
  dat$.y.2 <- dat$.y.1
  dat$.y.3 <- dat$.y.1
  fit_1 <- divmin_gamm_tst(.y.1 ~ x1 + s(x2) + (1 | g), data = dat)[[1]]
  fits <- divmin_gamm_tst(cbind(.y.1, .y.2, .y.3) ~ x1 + s(x2) + (1 | g),
                          data = dat)
  # The smoothing parameters come from a numerical optimization, so they agree
  # only to the convergence tolerance of the optimizer:
  expect_equal(fits[[1]]$optinfo$lambda, fit_1$optinfo$lambda,
               tolerance = 1e-4)
  for (fit in fits) {
    expect_equal(fit$coefficients, fit_1$coefficients, tolerance = 1e-5)
    expect_equal(fit$ranef, fit_1$ranef, tolerance = 1e-5)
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

test_that(paste(
  "a smooth term that is linear in the projected draws counts as converged,",
  "and a fit that does not converge gives its own warning"
), {
  dat <- dat_gamm_fixed(n_draws = 1)
  dat$.y.1 <- 0.4 * dat$x1 + 0.8 * dat$x2 +
    withr::with_seed(9, rnorm(10))[dat$g]
  fit <- divmin_gamm_tst(.y.1 ~ x1 + s(x2) + (1 | g), data = dat)[[1]]
  expect_s3_class(fit, "projpred_gamm_fixed")
  expect_identical(fit$convergence, 0L)
  pls_orig <- gamm_fixed_pls
  local_mocked_bindings(gamm_fixed_pls = function(...) {
    out <- pls_orig(...)
    out$convergence <- 1L
    out
  })
  expect_warning(
    divmin_gamm_tst(.y.1 ~ x1 + s(x2) + (1 | g), data = dat,
                    do_check_conv = TRUE),
    "additive multilevel submodel fits on the fixed basis"
  )
})

test_that("the other cases keep the fits of gamm4::gamm4()", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat <- dat_gamm_fixed(n_draws = 1)
  dat$x3 <- runif(nrow(dat))
  gamm4_case <- function(fml, ...) {
    fits <- suppressMessages(suppressWarnings(
      divmin_gamm_tst(fml, data = dat, ...)
    ))
    fits[[1]]
  }
  # A group-level slope, a t2() term, an argument of gamm4::gamm4(), a small
  # ridge (the slope, the t2() term and the small ridge give gamm4 fits at one
  # theta for all draws, see test_slopes_fixed.R):
  expect_s3_class(gamm4_case(.y.1 ~ x1 + s(x2) + (x1 | g)), "gamm4")
  expect_s3_class(gamm4_case(.y.1 ~ x1 + t2(x2, x3) + (1 | g)), "gamm4")
  expect_s3_class(gamm4_case(.y.1 ~ x1 + s(x2) + (1 | g), REML = FALSE),
                  "gamm4")
  expect_s3_class(gamm4_case(.y.1 ~ x1 + s(x2) + (1 | g), regul = 1e-8),
                  "gamm4")
  for (opt in c("projpred.mlvl_fixed_basis", "projpred.smooth_fixed_basis")) {
    withr::with_options(setNames(list(FALSE), opt), {
      expect_true(inherits(gamm4_case(.y.1 ~ x1 + s(x2) + (1 | g)), "gamm4"),
                  info = opt)
    })
  }
  # A rank-deficient unpenalized part (here, a parametric column that equals
  # the linear part of the smooth term):
  dat$x2_copy <- dat$x2
  fml_rd <- .y.1 ~ x2_copy + s(x2) + (1 | g)
  expect_null(divmin_gamm_fixed(
    validate_response_formula(fml_rd),
    dot_args = list(data = dat, family = extend_family(gaussian()),
                    weights = rep(1, nrow(dat)))
  ))
})

test_that(paste(
  "a predictor with a large offset and a small spread keeps the fit on the",
  "fixed basis, and a linear change of its scale changes only its coefficient"
), {
  dat <- dat_gamm_fixed(n_draws = 1)
  fit_u <- divmin_gamm_tst(.y.1 ~ x1 + s(x2) + (1 | g), data = dat)[[1]]
  expect_s3_class(fit_u, "projpred_gamm_fixed")
  # A time in seconds with a spread of 1000 s and of 100 s:
  for (sc in c(1000, 100)) {
    info <- paste("scale:", sc)
    dat$tt <- 1.7e9 + sc * dat$x1
    fit <- divmin_gamm_tst(.y.1 ~ tt + s(x2) + (1 | g), data = dat)[[1]]
    expect_s3_class(fit, "projpred_gamm_fixed")
    # (The penalties come from a numerical minimization.)
    expect_equal(fit$optinfo$lambda, fit_u$optinfo$lambda, tolerance = 1e-4,
                 info = info)
    expect_equal(unname(fit$coefficients["tt"]) * sc,
                 unname(fit_u$coefficients["x1"]), tolerance = 1e-4,
                 info = info)
    expect_equal(unname(drop(predict(fit, newdata = dat))),
                 unname(drop(predict(fit_u, newdata = dat))),
                 tolerance = 1e-4, info = info)
  }
})
