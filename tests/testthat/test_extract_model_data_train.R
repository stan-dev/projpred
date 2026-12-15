# The reference model keeps the result of its `extract_model_data` function for
# the training data, so the prediction functions do not call this function
# again for each projection. This file builds its own reference models and does
# not use the objects of setup.R.

# Data with numbers of trials and offsets, and simulated draws of the
# coefficients (no model fit is necessary).
dat_emd <- function(n = 40, seed = 3184) {
  withr::local_seed(seed)
  data.frame(x1 = rnorm(n), x2 = rnorm(n), trials = rep(3:5, length.out = n),
             off = runif(n, -0.4, 0.4))
}
beta_emd <- function(ndraws = 20, seed = 3185) {
  withr::local_seed(seed)
  c(-0.2, 0.7, -0.3) + matrix(rnorm(3 * ndraws, sd = 0.1), 3, ndraws)
}

# A binomial reference model with the numbers of trials as observation weights
# and with offsets. The environment `calls` counts the calls of its
# `extract_model_data` function.
refm_emd <- function(calls) {
  dat <- dat_emd()
  beta <- beta_emd()
  # The linear predictor with the offsets (init_refmodel() subtracts them):
  eta_of <- function(nd) {
    cbind(1, as.matrix(nd[c("x1", "x2")])) %*% beta + nd$off
  }
  dat$y <- withr::with_seed(3186, {
    rbinom(nrow(dat), dat$trials, plogis(rowMeans(eta_of(dat))))
  })
  fit <- list(data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    eta_of(if (is.null(newdata)) fit$data else newdata)
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    calls$n <- calls$n + 1L
    y_wobs_offs(newdata = newdata %||% object$data, wrhs = wrhs %||% ~ trials,
                orhs = orhs %||% ~ off,
                resp_form = if (extract_y) ~ y else NULL)
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  init_refmodel(fit, data = dat, formula = y ~ x1 + x2, family = binomial(),
                ref_predfun = ref_predfun,
                extract_model_data = extract_model_data)
}

# Projections of `refm` onto the submodels of size 0 and 1 (the size 2 is the
# reference model), with 4 draws:
prjs_emd <- function(refm) {
  vs <- varsel(refm, nclusters = 2, nclusters_pred = 4, verbose = FALSE)
  project(vs, nterms = 0:1, ndraws = 4)
}

test_that(paste(
  "the prediction functions use the training data of extract_model_data()",
  "from init_refmodel() and give the same results as explicit `weightsnew`",
  "and `offsetnew`"
), {
  calls <- new.env()
  calls$n <- 0L
  refm <- refm_emd(calls)
  dat <- refm$fetch_data()
  prjs <- prjs_emd(refm)
  n_init <- calls$n
  # Without `newdata`, `weightsnew` and `offsetnew`, the function does not run:
  pl <- proj_linpred(prjs)
  pe <- proj_epred(prjs)
  pp <- proj_predict(prjs, .seed = 5)
  pr <- predict(refm)
  mdat <- refm$extract_model_data(refm$fit, newdata = NULL)
  mdat_noy <- refm$extract_model_data(refm$fit, newdata = NULL,
                                      extract_y = FALSE)
  expect_identical(calls$n, n_init)
  expect_identical(mdat$y, dat$y)
  expect_identical(mdat$weights, dat$trials)
  expect_identical(mdat$offset, dat$off)
  expect_null(mdat_noy$y)
  expect_identical(mdat_noy[c("weights", "offset")],
                   mdat[c("weights", "offset")])
  # With the training values as `weightsnew` and `offsetnew`, the function runs
  # and the results are the same:
  args_new <- list(weightsnew = dat$trials, offsetnew = dat$off)
  pl_new <- do.call(proj_linpred, c(list(prjs), args_new))
  expect_gt(calls$n, n_init)
  expect_identical(pl, pl_new)
  expect_identical(pe, do.call(proj_epred, c(list(prjs), args_new)))
  expect_identical(pp, do.call(proj_predict, c(list(prjs), args_new,
                                               list(.seed = 5))))
  expect_identical(pr, do.call(predict, c(list(refm), args_new)))
  # The log predictive densities use the response and the weights:
  expect_false(is.null(pl[[1]]$lpd))
})

test_that(paste(
  "extract_model_data() of a reference model runs for another fit, for new",
  "data, and for `wrhs` or `orhs`, also as positional arguments"
), {
  calls <- new.env()
  calls$n <- 0L
  refm <- refm_emd(calls)
  dat <- refm$fetch_data()
  n <- nrow(dat)
  n_init <- calls$n
  # (For `newdata = NULL`, the function gets the training data of the reference
  # model, also for another fit.)
  fit_other <- refm$fit
  fit_other$other <- TRUE
  mdat_other <- refm$extract_model_data(fit_other, newdata = NULL)
  expect_identical(calls$n, n_init + 1L)
  expect_identical(mdat_other$offset, dat$off)
  mdat_nd <- refm$extract_model_data(refm$fit, newdata = dat[1:5, ])
  expect_identical(calls$n, n_init + 2L)
  expect_identical(mdat_nd$weights, dat$trials[1:5])
  mdat_w <- refm$extract_model_data(refm$fit, newdata = NULL,
                                    wrhs = rep(1, n))
  expect_identical(calls$n, n_init + 3L)
  expect_identical(mdat_w$weights, rep(1, n))
  mdat_o <- refm$extract_model_data(refm$fit, newdata = NULL,
                                    orhs = rep(0, n))
  expect_identical(calls$n, n_init + 4L)
  expect_identical(mdat_o$offset, rep(0, n))
  mdat_pos <- refm$extract_model_data(refm$fit, NULL, rep(2, n))
  expect_identical(calls$n, n_init + 5L)
  expect_identical(mdat_pos$weights, rep(2, n))
})

test_that(paste(
  "with a 2-column response and the default `extract_model_data`, the",
  "prediction functions give the results of the training data as `newdata`"
), {
  dat <- dat_emd()
  beta <- beta_emd()
  eta_of <- function(nd) cbind(1, as.matrix(nd[c("x1", "x2")])) %*% beta
  dat$y <- withr::with_seed(3187, {
    rbinom(nrow(dat), dat$trials, plogis(rowMeans(eta_of(dat))))
  })
  dat$n_fail <- dat$trials - dat$y
  fit <- list(data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    eta_of(if (is.null(newdata)) fit$data else newdata)
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  refm <- init_refmodel(fit, data = dat, formula = cbind(y, n_fail) ~ x1 + x2,
                        family = binomial(), ref_predfun = ref_predfun)
  expect_equal(as.numeric(refm$extract_model_data(refm$fit,
                                                  newdata = NULL)$weights),
               as.numeric(dat$trials))
  prjs <- prjs_emd(refm)
  expect_equal(proj_linpred(prjs), proj_linpred(prjs, newdata = dat))
  expect_equal(proj_epred(prjs), proj_epred(prjs, newdata = dat))
  expect_equal(proj_predict(prjs, .seed = 6),
               proj_predict(prjs, newdata = dat, .seed = 6))
})
