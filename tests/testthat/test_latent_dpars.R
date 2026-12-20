# Latent projection with more than one predicted distributional parameter -----

# Latent reference models from simulated draws (no Stan fit): `mu` with an
# offset and `zi` without one. `dpars_ret` selects the dpars that
# `ref_predfun` returns: both as a list (with `dpars = c("mu", "zi")`), or one
# of them as a matrix (a reference model with one predicted dpar, for the
# comparisons).
dpars_dat <- local({
  withr::local_seed(5521)
  nobs <- 80L
  ndraws <- 60L
  xmat <- matrix(rnorm(nobs * 3), nobs, 3,
                 dimnames = list(NULL, paste0("x", 1:3)))
  dat <- data.frame(xmat)
  dat$offs <- rnorm(nobs, sd = 0.3)
  dat$y <- rpois(nobs, exp(0.3 + dat$offs + xmat %*% c(0.5, -0.4, 0)))
  b_mu <- t(c(0.3, 0.5, -0.4, 0) +
              matrix(rnorm(4 * ndraws, sd = 0.08), 4))
  b_zi <- t(c(-0.5, 0, 0.8, -0.6) +
              matrix(rnorm(4 * ndraws, sd = 0.15), 4))
  list(dat = dat, b_mu = b_mu, b_zi = b_zi)
})

refm_dpars <- function(dpars_ret = c("mu", "zi")) {
  dat <- dpars_dat$dat
  linpred <- function(nd, dpar) {
    b <- if (dpar == "mu") dpars_dat$b_mu else dpars_dat$b_zi
    lp <- cbind(1, as.matrix(nd[paste0("x", 1:3)])) %*% t(b)
    if (dpar == "mu") lp <- lp + nd$offs
    lp
  }
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) dat else newdata
    if (length(dpars_ret) == 1) {
      return(linpred(nd, dpars_ret))
    }
    lapply(setNames(nm = dpars_ret), linpred, nd = nd)
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    offs <- if (identical(dpars_ret, "zi")) 0 else nd$offs
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = offs * rep(1, nrow(nd)))
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  init_refmodel(object = list(), data = dat, formula = y ~ x1 + x2 + x3,
                family = poisson(), ref_predfun = ref_predfun,
                extract_model_data = extract_model_data, cvfun = NULL,
                latent = TRUE, latent_lost = "none",
                dpars = if (length(dpars_ret) > 1) dpars_ret)
}

test_that("init_refmodel() stores the latent predictors of all dpars", {
  refm <- refm_dpars()
  refm_mu <- refm_dpars("mu")
  refm_zi <- refm_dpars("zi")
  expect_identical(refm$dpars, c("mu", "zi"))
  expect_named(refm$dpar_preds, c("mu", "zi"))
  for (el in c("eta", "mu", "mu_offs", "dis")) {
    expect_identical(refm$dpar_preds$mu[[el]], refm[[el]], info = el)
    expect_identical(refm[[el]], refm_mu[[el]], info = el)
    expect_identical(refm$dpar_preds$zi[[el]], refm_zi[[el]], info = el)
  }
  # One predicted dpar: no new elements:
  expect_false(any(c("dpars", "dpar_preds") %in% names(refm_mu)))
  expect_identical(n_dpars(refm_mu), 1L)
  expect_identical(n_dpars(refm), 2L)
  # ref_predfun() selects one dpar or gives all of them:
  expect_identical(refm$ref_predfun(refm$fit), refm_mu$ref_predfun(refm$fit))
  expect_identical(refm$ref_predfun(refm$fit, dpar = "zi"),
                   refm_zi$ref_predfun(refm$fit))
  lp_all <- refm$ref_predfun(refm$fit, dpar = "all")
  expect_named(lp_all, c("mu", "zi"))
  expect_identical(lp_all$mu, refm_mu$ref_predfun(refm$fit))
})

test_that("init_refmodel() checks argument `dpars` and the output of `ref_predfun`", {
  dat <- dpars_dat$dat
  emd <- function(object, newdata = NULL, wrhs = NULL, orhs = NULL,
                  extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = rep(0, nrow(nd)))
  }
  rpf_mat <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) dat else newdata
    cbind(1, as.matrix(nd[paste0("x", 1:3)])) %*% t(dpars_dat$b_mu)
  }
  init <- function(dpars, latent = TRUE, ref_predfun = rpf_mat) {
    withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
    init_refmodel(object = list(), data = dat, formula = y ~ x1 + x2 + x3,
                  family = poisson(), ref_predfun = ref_predfun,
                  extract_model_data = emd, cvfun = NULL, latent = latent,
                  latent_lost = if (latent) "none", dis = if (!latent) NULL,
                  dpars = dpars)
  }
  expect_error(init(c("zi", "mu")), "first element of argument `dpars`")
  expect_error(init(c("mu", "mu")), "unique names")
  expect_error(init(1), "character vector")
  expect_error(init(c("mu", "zi"), latent = FALSE), "only for the latent")
  expect_error(init(c("mu", "zi")), "must return a named list")
  rpf_bad <- function(fit, newdata = NULL) {
    list(mu = rpf_mat(fit, newdata), zi = rpf_mat(fit, newdata)[, 1:3])
  }
  expect_error(init(c("mu", "zi"), ref_predfun = rpf_bad),
               "same dimensions")
})

test_that("project() projects each dpar as a reference model with this dpar alone", {
  refm <- refm_dpars()
  refm_mu <- refm_dpars("mu")
  refm_zi <- refm_dpars("zi")
  trms <- c("x1", "x2")
  prj <- project(refm, predictor_terms = trms, ndraws = 20, seed = 31,
                 verbose = FALSE)
  prj_mu <- project(refm_mu, predictor_terms = trms, ndraws = 20, seed = 31,
                    verbose = FALSE)
  prj_zi <- project(refm_zi, predictor_terms = trms, ndraws = 20, seed = 31,
                    verbose = FALSE)
  expect_s3_class(prj, "projection")
  expect_named(prj$dpar_submodls, "zi")
  # `mu`: the same projection as the reference model with `mu` alone:
  for (el in c("dis", "lost_sd", "ce", "wdraws_prj", "cl_ref", "nprjdraws")) {
    expect_identical(prj[[el]], prj_mu[[el]], info = el)
  }
  coef_mu <- lapply(prj$outdmin, coef)
  expect_identical(coef_mu, lapply(prj_mu$outdmin, coef))
  # `zi`: the same projection as the reference model with `zi` alone (the
  # draws of `zi` come from get_p_clust(), which scales them by 1 - 1e-10):
  sub_zi <- prj$dpar_submodls$zi
  expect_s3_class(sub_zi, "submodl")
  expect_identical(sub_zi$cl_ref, prj_zi$cl_ref)
  expect_equal(lapply(sub_zi$outdmin, coef), lapply(prj_zi$outdmin, coef),
               tolerance = 1e-8)
  expect_equal(sub_zi$ce, prj_zi$ce, tolerance = 1e-8)
  # The projections of the two dpars differ:
  expect_false(isTRUE(all.equal(coef_mu, lapply(sub_zi$outdmin, coef))))
})

test_that("proj_linpred() gives one result per dpar", {
  refm <- refm_dpars()
  trms <- c("x1", "x3")
  prj <- project(refm, predictor_terms = trms, ndraws = 20, seed = 32,
                 verbose = FALSE)
  prj_mu <- project(refm_dpars("mu"), predictor_terms = trms, ndraws = 20,
                    seed = 32, verbose = FALSE)
  prj_zi <- project(refm_dpars("zi"), predictor_terms = trms, ndraws = 20,
                    seed = 32, verbose = FALSE)
  # (Without the response: in the latent projection, a response in `newdata`
  # must be the latent one, in column `.y`.)
  nd <- dpars_dat$dat[1:7, setdiff(names(dpars_dat$dat), "y")]
  for (newdata in list(NULL, nd)) {
    pl <- suppressMessages(proj_linpred(prj, newdata = newdata))
    pl_mu <- suppressMessages(proj_linpred(prj_mu, newdata = newdata))
    pl_zi <- suppressMessages(proj_linpred(prj_zi, newdata = newdata))
    expect_named(pl$pred, c("mu", "zi"))
    expect_identical(pl$pred$mu, pl_mu$pred)
    expect_equal(pl$pred$zi, pl_zi$pred, tolerance = 1e-8)
    expect_identical(dim(pl$pred$zi), c(20L, nrow(newdata %||% dpars_dat$dat)))
  }
  # Offsets (from column `offs`, see refm_dpars()) apply to `mu` only:
  nd1 <- nd
  nd1$offs <- nd$offs + 1
  pl0 <- proj_linpred(prj, newdata = nd)
  pl1 <- proj_linpred(prj, newdata = nd1)
  expect_equal(pl1$pred$mu - pl0$pred$mu, matrix(1, 20, 7),
               ignore_attr = TRUE)
  expect_identical(pl1$pred$zi, pl0$pred$zi)
  # The integrated predictions:
  pl_int <- proj_linpred(prj, newdata = nd, integrated = TRUE)
  expect_equal(pl_int$pred$zi, colMeans(pl0$pred$zi), ignore_attr = TRUE)
})

test_that("the clustering of the draws uses the latent predictors of all dpars", {
  refm <- refm_dpars()
  prj <- project(refm, predictor_terms = "x2", nclusters = 4, seed = 33,
                 verbose = FALSE)
  expect_identical(prj$dpar_submodls$zi$cl_ref, prj$cl_ref)
  cl_expected <- withr::with_seed(33, kmeans(
    eta_for_kmeans(rbind(refm$eta, refm$dpar_preds$zi$eta)), 4,
    iter.max = 50
  )$cluster)
  expect_identical(prj$cl_ref, cl_expected)
  # The cluster centers of `zi`:
  p_ref <- withr::with_seed(33, get_refdist(refm, nclusters = 4))
  expect_named(p_ref$dpars, "zi")
  centers_zi <- vapply(seq_len(4), function(j) {
    rowMeans(refm$dpar_preds$zi$mu[, cl_expected == j, drop = FALSE])
  }, numeric(refm$nobs))
  expect_equal(unclass(p_ref$dpars$zi$mu), centers_zi, tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("functions without support for more than one dpar stop", {
  refm <- refm_dpars()
  prj <- project(refm, predictor_terms = "x1", ndraws = 20, seed = 34,
                 verbose = FALSE)
  msg <- "more than one predicted distributional parameter"
  expect_error(varsel(refm), msg)
  expect_error(cv_varsel(refm), msg)
  expect_error(proj_linpred(prj, transform = TRUE), msg)
  expect_error(proj_epred(prj), msg)
  expect_error(proj_predict(prj), msg)
  expect_error(as.matrix(prj), msg)
  expect_error(predict(refm, newdata = dpars_dat$dat), msg)
})
