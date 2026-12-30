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
  # (`dpar_preds` holds `eta` of the dpars other than `mu`; dpar_preds_all()
  # gives all elements of all dpars.)
  expect_named(refm$dpar_preds, "zi")
  expect_named(refm$dpar_preds$zi, "eta")
  expect_named(dpar_preds_all(refm), c("mu", "zi"))
  for (el in c("eta", "mu", "mu_offs", "dis")) {
    expect_identical(dpar_preds_all(refm)$mu[[el]], refm[[el]], info = el)
    expect_identical(refm[[el]], refm_mu[[el]], info = el)
    expect_identical(dpar_preds_all(refm)$zi[[el]], refm_zi[[el]], info = el)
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

test_that(paste(
  "init_refmodel() checks argument `dpars` and the output of `ref_predfun`"
), {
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
  init <- function(dpars, latent = TRUE, ref_predfun = rpf_mat,
                   latent_lost = "none") {
    withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
    init_refmodel(object = list(), data = dat, formula = y ~ x1 + x2 + x3,
                  family = poisson(), ref_predfun = ref_predfun,
                  extract_model_data = emd, cvfun = NULL, latent = latent,
                  latent_lost = if (latent) latent_lost,
                  dis = if (!latent) NULL, dpars = dpars)
  }
  expect_error(init(c("zi", "mu")), "first element of argument `dpars`")
  expect_error(init(c("mu", "mu")), "unique names")
  expect_error(init(1), "character vector")
  expect_error(init(c("mu", "zi"), latent = FALSE), "only for the latent")
  expect_error(init(c("mu", "zi", "hu"), latent_lost = "draws"),
               "at most two distributional")
  expect_error(init(c("mu", "zi")), "must return a named list")
  rpf_bad <- function(fit, newdata = NULL) {
    list(mu = rpf_mat(fit, newdata), zi = rpf_mat(fit, newdata)[, 1:3])
  }
  expect_error(init(c("mu", "zi"), ref_predfun = rpf_bad),
               "same dimensions")
})

test_that(paste(
  "project() projects each dpar as a reference model with this dpar alone"
), {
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
  for (el in c("dis", "lost_sd", "wdraws_prj", "cl_ref", "nprjdraws")) {
    expect_identical(prj[[el]], prj_mu[[el]], info = el)
  }
  # The criterion of all dpars needs `latent_kl_oscale` (see latent_kl_ce()):
  expect_identical(prj$ce, NA_real_)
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
    # (The latent response belongs to `mu`.)
    expect_identical(pl$lpd$mu, pl_mu$lpd)
    expect_null(pl$lpd$zi)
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

test_that(paste(
  "the clustering of the draws uses the latent predictors of all dpars"
), {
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
    rowMeans(refm$dpar_preds$zi$eta[, cl_expected == j, drop = FALSE])
  }, numeric(refm$nobs))
  expect_equal(unclass(p_ref$dpars$zi$mu), centers_zi, tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("functions without support for more than one dpar stop", {
  refm <- refm_dpars()
  prj <- project(refm, predictor_terms = "x1", ndraws = 20, seed = 34,
                 verbose = FALSE)
  msg <- "more than one predicted distributional parameter"
  expect_error(varsel(refm), "needs argument `latent_kl_oscale`")
  expect_error(cv_varsel(refm), "needs argument `latent_kl_oscale`")
  expect_error(proj_predict(prj, resp_oscale = FALSE), msg)
  expect_error(mo_effects(prj), msg)
  expect_error(predict(refm, newdata = dpars_dat$dat), msg)
})

test_that("as.matrix() of a projection has the columns of all dpars", {
  refm <- refm_dpars()
  prj <- project(refm, predictor_terms = "x1", ndraws = 20, seed = 34,
                 verbose = FALSE)
  m_mu <- as.matrix(proj_dpar(prj, "mu"))
  m_zi <- as.matrix(proj_dpar(prj, "zi"))
  m <- as.matrix(prj)
  expect_identical(colnames(m),
                   c(colnames(m_mu), paste0("zi_", colnames(m_zi))))
  expect_identical(unname(m), unname(cbind(m_mu, m_zi)))
  # The `zi` columns are the least-squares coefficients of the latent
  # predictor of `zi` of the thinned reference draws on the terms (up to the
  # small ridge penalty of the projection, hence the tolerance):
  s_ind <- round(seq(1, nrow(dpars_dat$b_zi), length.out = 20))
  xmat <- cbind(1, dpars_dat$dat$x1)
  coef_zi <- t(qr.coef(qr(xmat), refm$dpar_preds$zi$eta[, s_ind]))
  expect_equal(unname(m[, c("zi_(Intercept)", "zi_x1")]), unname(coef_zi),
               tolerance = 1e-5)
  m_b <- as.matrix(prj, nm_scheme = "brms")
  expect_identical(colnames(m_b), c("b_Intercept", "b_x1", "b_zi_Intercept",
                                    "b_zi_x1"))
  expect_identical(unname(m_b), unname(m))
  dm <- posterior::as_draws_matrix(prj)
  expect_identical(posterior::variables(dm), colnames(m))
  # The brms names of the other column types:
  expect_identical(
    dpar_colnames(c("b_Intercept", "bs_sx_1", "sds_sx_1", "s_sx_1[2]",
                    "bsp_mox", "simo_mox1[1]", "sd_g__Intercept",
                    "cor_g__Intercept__x1", "r_g[a,Intercept]"),
                  dpar = "zi", nm_scheme = "brms"),
    c("b_zi_Intercept", "bs_zi_sx_1", "sds_zi_sx_1", "s_zi_sx_1[2]",
      "bsp_zi_mox", "simo_zi_mox1[1]", "sd_g__zi_Intercept",
      "cor_g__zi_Intercept__zi_x1", "r_g__zi[a,Intercept]")
  )
  expect_error(dpar_colnames("sigma", dpar = "zi", nm_scheme = "brms"),
               "Internal error")
  # With clusters, the projected draws have unequal weights:
  prj_cl <- project(refm, predictor_terms = "x1", nclusters = 5, seed = 35,
                    verbose = FALSE)
  expect_error(as.matrix(prj_cl), "nonconstant")
  dm_cl <- posterior::as_draws_matrix(prj_cl)
  expect_equal(unname(weights(dm_cl)), prj_cl$wdraws_prj)
  expect_identical(posterior::variables(dm_cl), colnames(m))
})

test_that("as.matrix() names the group-level columns of all dpars", {
  dat <- dpars_dat$dat
  dat$grp_a <- factor(rep(seq_len(4), length.out = nrow(dat)))
  u <- c(-0.4, -0.1, 0.2, 0.3)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) dat else newdata
    x <- cbind(1, nd$x1)
    re <- u[as.integer(nd$grp_a)]
    list(mu = x %*% t(dpars_dat$b_mu[, 1:2]) + re + nd$offs,
         zi = x %*% t(dpars_dat$b_zi[, 1:2]) - re)
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = nd$offs)
  }
  refm_g <- withr::with_options(
    list(projpred.warn_cvrefbuilder_NULL = FALSE),
    init_refmodel(object = list(), data = dat, formula = y ~ x1 + (1 | grp_a),
                  family = poisson(), ref_predfun = ref_predfun,
                  extract_model_data = extract_model_data, cvfun = NULL,
                  latent = TRUE, latent_lost = "none", dpars = c("mu", "zi"))
  )
  prj <- suppressMessages(project(
    refm_g, predictor_terms = c("x1", "(1 | grp_a)"), ndraws = 3, seed = 36,
    verbose = FALSE
  ))
  nms_mu <- colnames(as.matrix(proj_dpar(prj, "mu"), nm_scheme = "brms"))
  nms <- colnames(as.matrix(prj, nm_scheme = "brms"))
  expect_true(all(c("sd_grp_a__Intercept", "r_grp_a[1,Intercept]") %in%
                    nms_mu))
  expect_identical(nms, c(nms_mu, dpar_colnames(nms_mu, "zi", "brms")))
  expect_true(all(c("b_zi_Intercept", "b_zi_x1", "sd_grp_a__zi_Intercept",
                    "r_grp_a__zi[1,Intercept]",
                    "r_grp_a__zi[4,Intercept]") %in% nms))
  nms_r <- colnames(as.matrix(prj, nm_scheme = "rstanarm"))
  nms_r_mu <- colnames(as.matrix(proj_dpar(prj, "mu"),
                                 nm_scheme = "rstanarm"))
  expect_identical(nms_r, c(nms_r_mu, paste0("zi_", nms_r_mu)))
})

# Zero-inflated Poisson response-scale functions --------------------------

# The response-scale functions of a zero-inflated Poisson model with the latent
# predictors `mu` (log link) and `zi` (logit link), as extend_family() gets
# them for more than one predicted dpar.
zip_ilink <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
  (1 - plogis(lpreds$zi)) * exp(lpreds$mu)
}
zip_ll <- function(ilpreds, dis = NULL, y_oscale, wobs = 1, cens = NULL,
                   cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
  lam <- exp(ilpreds$mu)
  pz <- plogis(ilpreds$zi)
  y_mat <- matrix(y_oscale, nrow(lam), ncol(lam), byrow = TRUE)
  ll <- ifelse(y_mat == 0, log(pz + (1 - pz) * exp(-lam)),
               log1p(-pz) + dpois(y_mat, lam, log = TRUE))
  ll * matrix(wobs, nrow(lam), ncol(lam), byrow = TRUE)
}
# The weighted mean over the reference draws of each cluster of the KL
# divergence from the draw to the submodel of its cluster (closed form: the
# Poisson log ratio is linear in y).
zip_kl <- function(lpreds_ref, lpreds_sub, cl_ref,
                   wdraws_ref = rep(1, length(cl_ref))) {
  used <- which(!is.na(cl_ref))
  cl <- cl_ref[used]
  lr <- exp(lpreds_ref$mu[used, , drop = FALSE])
  ls <- exp(lpreds_sub$mu[cl, , drop = FALSE])
  pr <- plogis(lpreds_ref$zi[used, , drop = FALSE])
  ps <- plogis(lpreds_sub$zi[cl, , drop = FALSE])
  p0r <- pr + (1 - pr) * exp(-lr)
  p0s <- ps + (1 - ps) * exp(-ls)
  kl <- p0r * (log(p0r) - log(p0s)) +
    (1 - pr) * ((1 - exp(-lr)) * (log1p(-pr) - log1p(-ps) - (lr - ls)) +
                  lr * (log(lr) - log(ls)))
  w <- wdraws_ref[used]
  rowsum(kl * w, cl, reorder = TRUE) / drop(rowsum(w, cl, reorder = TRUE))
}

zip_ppd <- function(ilpreds_resamp, dis_resamp = NULL, wobs = 1, cl_ref,
                    wdraws_ref = rep(1, length(cl_ref)), idxs_prjdraws) {
  lam <- exp(ilpreds_resamp$mu)
  pz <- plogis(ilpreds_resamp$zi)
  zero <- runif(length(lam)) < pz
  matrix(ifelse(zero, 0, rpois(length(lam), lam)), nrow(lam), ncol(lam))
}

# `obs`: the observations of the data (all by default; a subset for the
# reference models of the K-fold CV folds, see `cvrefbuilder` below).
refm_zip <- function(latent_lost = "draws", obs = NULL) {
  dat <- dpars_dat$dat
  if (!is.null(obs)) {
    dat <- dat[obs, , drop = FALSE]
  }
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) dat else newdata
    x <- cbind(1, as.matrix(nd[paste0("x", 1:3)]))
    list(mu = x %*% t(dpars_dat$b_mu) + nd$offs,
         zi = x %*% t(dpars_dat$b_zi))
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = nd$offs)
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  init_refmodel(object = list(), data = dat, formula = y ~ x1 + x2 + x3,
                family = poisson(), ref_predfun = ref_predfun,
                extract_model_data = extract_model_data, cvfun = NULL,
                latent = TRUE, latent_lost = latent_lost,
                latent_ilink = zip_ilink, latent_ll_oscale = zip_ll,
                latent_ppd_oscale = zip_ppd, latent_kl_oscale = zip_kl,
                dpars = c("mu", "zi"),
                cvrefbuilder = function(cvfit) {
                  refm_zip(latent_lost = latent_lost,
                           obs = setdiff(seq_len(nrow(dpars_dat$dat)),
                                         cvfit$omitted))
                })
}

# The KL divergence between two zero-inflated or hurdle (`hurdle = TRUE`) count
# distributions as the sum over the counts. `ref` and `sub` have the mean `mu`
# of the counts and the logs `lp` and `l1p` of the probability and of its
# complement.
kl_sum <- function(ref, sub, shape, hurdle) {
  y <- 0:3000
  lpmf <- function(x) {
    lp <- if (is.null(shape)) {
      dpois(y, x$mu, log = TRUE)
    } else {
      dnbinom(y, size = shape, mu = x$mu, log = TRUE)
    }
    if (hurdle) {
      return(c(x$lp, x$l1p + lp[-1] - log1p(-exp(lp[1]))))
    }
    c(log1p(exp(x$l1p) * expm1(lp[1])), x$l1p + lp[-1])
  }
  lr <- lpmf(ref)
  sum(ifelse(lr < -700, 0, exp(lr) * (lr - lpmf(sub))))
}

test_that("latent_kl_count() gives the KL divergence of count models", {
  ref <- list(mu = matrix(c(1, 2, -1)), p = matrix(c(-1, 0.5, 2)))
  sub <- list(mu = matrix(c(0.5, 2.5)), p = matrix(c(0.3, -2)))
  cl <- c(1, 2, 2)
  w <- c(0.2, 0.5, 0.3)
  ilinks <- list(NULL, function(x) x^2 + 0.1)
  ilinks_p <- list(NULL, pnorm)
  cases <- expand.grid(dpar = c("zi", "hu"), nb = c(FALSE, TRUE), link = 1:2,
                       stringsAsFactors = FALSE)
  for (k in seq_len(nrow(cases))) {
    dpar <- cases$dpar[k]
    shape <- if (cases$nb[k]) c(5, 0.7, 40)
    ilink <- ilinks[[cases$link[k]]]
    ilink_p <- ilinks_p[[cases$link[k]]]
    names(ref)[2] <- names(sub)[2] <- dpar
    parts <- function(x, s) {
      p <- (ilink_p %||% plogis)(x[[dpar]][s])
      list(mu = (ilink %||% exp)(x$mu[s]), lp = log(p), l1p = log1p(-p))
    }
    kl_draws <- vapply(1:3, function(s) {
      kl_sum(parts(ref, s), parts(sub, cl[s]), shape[s], hurdle = dpar == "hu")
    }, numeric(1))
    kl_fun <- latent_kl_count(dpar, shape = shape, linkinv = ilink,
                              linkinv_dpar = ilink_p)
    expect_equal(kl_fun(ref, sub, cl_ref = cl, wdraws_ref = w),
                 matrix(c(kl_draws[1], weighted.mean(kl_draws[2:3], w[2:3]))),
                 tolerance = 1e-10, info = paste(cases[k, ], collapse = " "))
    # The third draw is in no cluster:
    expect_equal(kl_fun(ref, sub, cl_ref = c(1, 2, NA)), matrix(kl_draws[1:2]),
                 tolerance = 1e-10, info = paste(cases[k, ], collapse = " "))
  }
})

test_that("latent_kl_count() is accurate for probabilities close to 0 or 1", {
  # 1 - plogis(40) is 0 in double precision:
  parts <- function(eta, zeta) {
    list(mu = exp(eta), lp = plogis(zeta, log.p = TRUE),
         l1p = plogis(-zeta, log.p = TRUE))
  }
  for (dpar in c("zi", "hu")) for (zeta in c(-40, 40)) {
    ref <- setNames(list(matrix(1), matrix(zeta)), c("mu", dpar))
    sub <- setNames(list(matrix(3), matrix(zeta - 2)), c("mu", dpar))
    kl <- latent_kl_count(dpar)(ref, sub, cl_ref = 1)
    kl_ref <- kl_sum(parts(1, zeta), parts(3, zeta - 2), NULL, dpar == "hu")
    expect_gt(kl_ref, 0)
    # (the ratio, because the values can be smaller than the tolerance)
    expect_equal(as.vector(kl) / kl_ref, 1, tolerance = 1e-6,
                 info = paste(dpar, zeta))
  }
})

test_that("latent_kl_count() checks its arguments", {
  lpreds <- list(mu = matrix(1, 2, 1), zi = matrix(0, 2, 1))
  expect_error(latent_kl_count("mu"), "`dpar` must be one of")
  expect_error(latent_kl_count("zi", shape = "a"), "must be a numeric vector")
  expect_error(latent_kl_count("zi", linkinv = "log"), "must be a function")
  expect_error(latent_kl_count("zi", shape = 5)(lpreds, lpreds, cl_ref = 1:2),
               "one element per reference model draw")
})

test_that("extend_family() checks argument `latent_kl_oscale`", {
  expect_error(extend_family(poisson(), latent = TRUE, latent_kl_oscale = 1),
               "must be a function or `NULL`")
  expect_error(
    extend_family(poisson(), latent = TRUE,
                  latent_kl_oscale = function(lpreds_ref, lpreds_sub) NULL),
    "Please add argument\\(s\\) `cl_ref`, `wdraws_ref`"
  )
  fam <- extend_family(poisson(), latent = TRUE, latent_kl_oscale = zip_kl)
  expect_identical(fam$latent_kl_oscale, zip_kl)
  expect_false("latent_kl_oscale" %in% names(extend_family(poisson(),
                                                           latent = TRUE)))
})

test_that(paste(
  "the integration over the lost signals of two dpars agrees with",
  "integrate()"
), {
  fam <- extend_family(poisson(), latent = TRUE, latent_ilink = zip_ilink,
                       latent_ll_oscale = zip_ll)
  y <- c(0, 1, 5, 30, 0, 12)
  lpreds <- list(mu = rbind(log(y + 0.5), log(y + 2) - 0.3),
                 zi = rbind(rep(-1, 6), c(0.5, -2, 1, -3, 2, 0)))
  lost_sd <- list(mu = c(0.5, 1.5), zi = c(1.2, 0.4))
  ll <- latent_ll_lost(fam, lpreds = lpreds, ilpreds = zip_ilink(lpreds),
                       lost_sd = lost_sd, dis = NULL, y_oscale = y,
                       wobs = rep(1, 6), cens = NULL, cl_ref = 1:2)
  expect_identical(dim(ll), c(2L, 6L))
  ll_ref <- matrix(NA_real_, 2, 6)
  for (s in 1:2) {
    for (i in 1:6) {
      lf <- function(e1, e2) {
        zip_ll(list(mu = matrix(lpreds$mu[s, i] + lost_sd$mu[s] * e1),
                    zi = matrix(lpreds$zi[s, i] + lost_sd$zi[s] * e2)),
               y_oscale = y[i], cl_ref = 1)
      }
      # Center at the maximum of the integrand on the scale of e:
      hf <- function(e) lf(e[1], e[2]) - sum(e^2) / 2
      opt <- optim(c(0, 0), function(e) -hf(e), method = "BFGS")
      h0 <- -opt$value
      inner <- function(e1) {
        vapply(e1, function(a) {
          integrate(function(b) {
            exp(vapply(b, function(bb) hf(c(a, bb)), numeric(1)) - h0)
          }, opt$par[2] - 10, opt$par[2] + 10, rel.tol = 1e-10)$value
        }, numeric(1))
      }
      val <- integrate(inner, opt$par[1] - 10, opt$par[1] + 10,
                       rel.tol = 1e-10)$value
      ll_ref[s, i] <- log(val) + h0 - log(2 * pi)
    }
  }
  # (As in the 1-D test of lost_ll_integrate(). The elements with y = 0 and
  # a wide posterior keep the first pass with the default 7 x 7 nodes, which
  # is not exact; hence the tolerance.)
  expect_equal(ll, ll_ref, tolerance = 1e-4)
  # A likelihood that couples the two lost signals (a normal likelihood whose
  # mean is the sum of the two latent predictors), with narrow posteriors, so
  # that the adaptive pass uses the full 2 x 2 Hessian. The posterior of the
  # lost signals is Gaussian, so the adaptive pass is exact, and the integral
  # is N(y | m_mu + m_zi, sigma^2 + sd_mu^2 + sd_zi^2):
  gl_ll <- function(ilpreds, dis = NULL, y_oscale, wobs = 1, cens = NULL,
                    cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    y_mat <- matrix(y_oscale, nrow(ilpreds$mu), ncol(ilpreds$mu),
                    byrow = TRUE)
    dnorm(y_mat, ilpreds$mu + ilpreds$zi, 0.2, log = TRUE) *
      matrix(wobs, nrow(y_mat), ncol(y_mat), byrow = TRUE)
  }
  fam_gl <- extend_family(poisson(), latent = TRUE, latent_ilink = zip_ilink,
                          latent_ll_oscale = gl_ll)
  y_gl <- c(2, -1.5, 0.3)
  lp_gl <- list(mu = rbind(c(0, 0.5, -1), c(1, 0, 0)),
                zi = rbind(c(0.5, -1, 0), c(-0.5, 0, 2)))
  sd_gl <- list(mu = c(1, 0.6), zi = c(0.8, 0.3))
  ll_gl <- latent_ll_lost(fam_gl, lpreds = lp_gl, ilpreds = zip_ilink(lp_gl),
                          lost_sd = sd_gl, dis = NULL, y_oscale = y_gl,
                          wobs = rep(1, 3), cens = NULL, cl_ref = 1:2)
  ll_gl_ref <- dnorm(matrix(y_gl, 2, 3, byrow = TRUE), lp_gl$mu + lp_gl$zi,
                     sqrt(0.2^2 + sd_gl$mu^2 + sd_gl$zi^2), log = TRUE)
  expect_equal(ll_gl, ll_gl_ref, tolerance = 1e-8)
  # Without a lost signal, the output of `latent_ll_oscale`:
  ll0 <- latent_ll_lost(fam, lpreds = lpreds, ilpreds = zip_ilink(lpreds),
                        lost_sd = list(mu = c(0, 0), zi = c(0, 0)),
                        dis = NULL, y_oscale = y, wobs = rep(1, 6),
                        cens = NULL, cl_ref = 1:2)
  expect_identical(ll0, zip_ll(lpreds, y_oscale = y, wobs = rep(1, 6),
                               cl_ref = 1:2))
  # The expected values: the mean over the product of the nodes
  ep <- latent_epred_lost(fam, lpreds = lpreds, ilpreds = zip_ilink(lpreds),
                          lost_sd = lost_sd, dis = NULL, cl_ref = 1:2)
  ep_ref <- matrix(NA_real_, 2, 6)
  for (s in 1:2) {
    for (i in 1:6) {
      ep_ref[s, i] <- integrate(function(e2) {
        (1 - plogis(lpreds$zi[s, i] + lost_sd$zi[s] * e2)) * dnorm(e2)
      }, -Inf, Inf, rel.tol = 1e-10)$value *
        exp(lpreds$mu[s, i] + lost_sd$mu[s]^2 / 2)
    }
  }
  # (With the default 7 x 7 nodes, the relative difference from the integral
  # is up to about 2e-5.)
  expect_equal(ep, ep_ref, tolerance = 1e-4)
})

test_that("varsel() searches with the KL criterion of all dpars", {
  refm <- refm_zip()
  vs <- varsel(refm, nclusters = 5, ndraws_pred = 20, seed = 41,
               verbose = FALSE)
  expect_s3_class(vs, "vsel")
  rk <- ranking(vs)$fulldata
  expect_setequal(rk, c("x1", "x2", "x3"))
  # The first step chooses the candidate with the smallest KL criterion, with
  # the clusters of the search:
  p_sel <- vs$search_path$p_sel
  ce_1 <- vapply(c("x1", "x2", "x3"), function(trm) {
    proj_to_submodl(trm, p_ref = p_sel, refmodel = refm, verbose = FALSE)$ce
  }, numeric(1))
  expect_identical(rk[1], names(which.min(ce_1)))
  # `ce` of a submodel is latent_kl_ce(): the mean KL over the observations
  # and the projected draws, here by hand:
  sub <- proj_to_submodl(rk[1], p_ref = p_sel, refmodel = refm,
                         verbose = FALSE)
  lp_sub <- list(mu = t(refm$mu_fun(sub$outdmin, offset = refm$offset)),
                 zi = t(refm$mu_fun(sub$dpar_submodls$zi$outdmin)))
  lp_ref <- list(mu = t(refm$mu_offs), zi = t(refm$dpar_preds$zi$eta))
  # (the search uses at most about `ndraws_pred` reference draws for the
  # KL, see thin_cl())
  expect_identical(p_sel$ndraws_kl, 20)
  kl_draws <- thin_cl(p_sel$cl, w = p_sel$wdraws_orig, ndraws = 20)
  expect_identical(p_sel$kl_draws, kl_draws)
  kl <- zip_kl(lp_ref, lp_sub, cl_ref = kl_draws$cl,
               wdraws_ref = kl_draws$w)
  expect_equal(sub$ce, weighted.mean(rowMeans(kl), p_sel$wdraws_prj))
  expect_true(all(kl >= -1e-12))
  # With unequal draw weights (as with PSIS-LOO weights), and a cluster with
  # total weight 0, the criterion uses the draws and weights of thin_cl():
  p_w <- p_sel
  p_w$kl_draws <- NULL
  p_w$wdraws_orig <- withr::with_seed(43, rexp(length(p_sel$cl)))
  p_w$wdraws_orig[which(p_sel$cl == 1)] <- 0
  # (as in get_p_clust(), the cluster with total weight 0 gets projection
  # weight 0, so its KL does not enter the criterion; the check of finite
  # values below checks its equal weights)
  expect_equal(sort(unique(p_sel$cl[!is.na(p_sel$cl)])),
               seq_along(p_sel$wdraws_prj))
  p_w$wdraws_prj[1] <- 0
  p_w$wdraws_prj <- p_w$wdraws_prj / sum(p_w$wdraws_prj)
  kl_draws_w <- thin_cl(p_sel$cl, w = p_w$wdraws_orig, ndraws = 20)
  kl_w <- zip_kl(lp_ref, lp_sub, cl_ref = kl_draws_w$cl,
                 wdraws_ref = kl_draws_w$w)
  expect_true(all(is.finite(kl_w)))
  expect_equal(latent_kl_ce(lp_sub, p_ref = p_w, refmodel = refm),
               weighted.mean(rowMeans(kl_w), p_w$wdraws_prj))
  # With all draws (`ndraws_kl = NULL`), the criterion uses all draws of each
  # cluster:
  p_all <- p_sel
  p_all$ndraws_kl <- NULL
  p_all$kl_draws <- NULL
  sub_all <- proj_to_submodl(rk[1], p_ref = p_all, refmodel = refm,
                             verbose = FALSE)
  kl_all <- zip_kl(lp_ref, lp_sub, cl_ref = p_sel$cl)
  expect_equal(sub_all$ce, weighted.mean(rowMeans(kl_all), p_sel$wdraws_prj))
  expect_false(isTRUE(all.equal(sub_all$ce, sub$ce)))
  # The search path keeps the fits of `zi`:
  expect_named(attr(vs$search_path$outdmins[[2]], "projpred_dpar_outdmins"),
               "zi")
  # The reference model: the response-scale lppd of its draws
  ll_ref <- zip_ll(lp_ref, y_oscale = refm$y_oscale,
                   wobs = rep(1, refm$nobs),
                   cl_ref = seq_len(nrow(dpars_dat$b_mu)))
  expect_equal(vs$summaries$ref$oscale$lppd,
               apply(ll_ref, 2, function(l) log(mean(exp(l)))))
  # The submodel with all terms gives the results of the reference model, and
  # its `ce` is the KL criterion of the projected reference draws. Each of
  # these is one reference draw here, so `ce` is 0 up to rounding (which can
  # make it negative):
  expect_identical(vs$summaries$sub[[4]], vs$summaries$ref)
  expect_lt(abs(vs$ce[4]), 1e-12)
  smmry <- summary(vs, stats = "elpd")
  expect_true(all(is.finite(smmry$perf_sub$elpd)))
  # The latent-scale statistics would use only `mu`:
  expect_error(summary(vs, resp_oscale = FALSE),
               "more than one predicted distributional parameter")
  # The L1 search and a test dataset are not supported:
  expect_error(varsel(refm, method = "L1"), "L1 search does not support")
  d_test <- list(data = dpars_dat$dat, offset = refm$offset,
                 weights = refm$wobs, y = refm$y, y_oscale = refm$y_oscale)
  expect_error(varsel(refm, d_test = d_test),
               "Argument `d_test` does not support")
})

test_that("proj_linpred() gives response-scale results for all dpars", {
  refm0 <- refm_zip(latent_lost = "none")
  prj0 <- project(refm0, predictor_terms = c("x1", "x3"), ndraws = 20,
                  seed = 42, verbose = FALSE)
  pl0 <- proj_linpred(prj0, transform = TRUE)
  lp_sub <- list(
    mu = t(refm0$mu_fun(prj0$outdmin, offset = refm0$offset)),
    zi = t(refm0$mu_fun(prj0$dpar_submodls$zi$outdmin))
  )
  expect_equal(pl0$pred, zip_ilink(lp_sub), ignore_attr = TRUE)
  expect_equal(pl0$lpd, zip_ll(lp_sub, y_oscale = refm0$y_oscale,
                               wobs = rep(1, refm0$nobs), cl_ref = 1),
               ignore_attr = TRUE)
  expect_equal(proj_epred(prj0), pl0$pred)
  # With the lost signals, the integrals over them (see the test of the
  # integration above):
  refm <- refm_zip()
  prj <- project(refm, predictor_terms = "x2", ndraws = 20, seed = 42,
                 verbose = FALSE)
  pl <- proj_linpred(prj, transform = TRUE)
  lost <- list(mu = prj$lost_sd, zi = prj$dpar_submodls$zi$lost_sd)
  expect_true(all(lost$mu > 0) && all(lost$zi > 0))
  lp_sub <- list(
    mu = t(refm$mu_fun(prj$outdmin, offset = refm$offset)),
    zi = t(refm$mu_fun(prj$dpar_submodls$zi$outdmin))
  )
  ll_exp <- latent_ll_lost(refm$family, lpreds = lp_sub,
                           ilpreds = zip_ilink(lp_sub), lost_sd = lost,
                           dis = prj$dis, y_oscale = refm$y_oscale,
                           wobs = rep(1, refm$nobs), cens = NULL,
                           cl_ref = prj$cl_ref)
  expect_equal(pl$lpd, ll_exp, ignore_attr = TRUE)
  expect_false(isTRUE(all.equal(pl$lpd, zip_ll(
    lp_sub, y_oscale = refm$y_oscale, wobs = rep(1, refm$nobs), cl_ref = 1
  ), check.attributes = FALSE)))
})

test_that("cv_varsel() with LOO CV supports more than one dpar", {
  refm <- refm_zip()
  # The KL criterion of the searches uses about `ndraws_pred` reference draws
  # (see thin_cl()). With the PSIS-LOO weights of the validated search, the
  # resampling selects the kept draws by weight, and in each cluster their
  # weights sum to the weight of the cluster:
  kl_chk <- new.env()
  kl_chk$w_keys <- character()
  kl_chk$resampled <- FALSE
  kl_chk$sums_ok <- TRUE
  kl_chk$nmax <- 0L
  kl_ce_orig <- latent_kl_ce
  testthat::local_mocked_bindings(
    latent_kl_ce = function(lpreds_sub, p_ref, refmodel) {
      kd <- p_ref$kl_draws
      in_cl <- !is.na(p_ref$cl)
      kept <- !is.na(kd$cl)
      w_cl <- tapply(p_ref$wdraws_orig[in_cl], p_ref$cl[in_cl], sum)
      w_kept <- tapply(kd$w[kept], kd$cl[kept], sum)
      pos <- names(w_cl)[w_cl > 0]
      kl_chk$sums_ok <- kl_chk$sums_ok &&
        isTRUE(all.equal(unname(w_kept[pos]), unname(w_cl[pos])))
      # (the calls with PSIS-LOO weights, where the resampling keeps other
      # draws than the thinning with equal weights)
      if (length(unique(p_ref$wdraws_orig[in_cl])) > 1) {
        kl_chk$w_keys <- unique(c(kl_chk$w_keys,
                                  rlang::hash(p_ref$wdraws_orig)))
        kd_eq <- thin_cl(p_ref$cl, w = rep(1, length(p_ref$cl)),
                         ndraws = p_ref$ndraws_kl)
        kl_chk$resampled <- kl_chk$resampled ||
          !identical(is.na(kd$cl), is.na(kd_eq$cl))
      }
      kl_chk$nmax <- max(kl_chk$nmax, sum(kept))
      kl_ce_orig(lpreds_sub, p_ref = p_ref, refmodel = refmodel)
    },
    .package = "projpred"
  )
  cvvs <- suppressWarnings(cv_varsel(
    refm, nclusters = 3, nclusters_pred = 5, ndraws_pred = 20, nloo = 8,
    seed = 43, verbose = FALSE
  ))
  expect_true(kl_chk$sums_ok)
  # (one weight vector per LOO fold, `nloo` = 8)
  expect_gte(length(kl_chk$w_keys), 8L)
  expect_true(kl_chk$resampled)
  # (about 20 plus less than 1 per cluster, with at most 5 clusters)
  expect_lte(kl_chk$nmax, 24L)
  expect_s3_class(cvvs, "vsel")
  expect_setequal(ranking(cvvs)$fulldata, c("x1", "x2", "x3"))
  smmry <- suppressWarnings(summary(cvvs, stats = "elpd"))
  expect_true(all(is.finite(smmry$perf_sub$elpd)))
  # The PSIS-LOO results of the reference model come from the
  # response-scale log likelihood of all dpars:
  lp_ref <- list(mu = t(refm$mu_offs), zi = t(refm$dpar_preds$zi$eta))
  ll_ref <- zip_ll(lp_ref, y_oscale = refm$y_oscale,
                   wobs = rep(1, refm$nobs),
                   cl_ref = seq_len(nrow(dpars_dat$b_mu)))
  loo_ref <- suppressWarnings(loo::loo(ll_ref, r_eff = NA))
  expect_equal(cvvs$summaries$ref$oscale$lppd,
               unname(loo_ref$pointwise[, "elpd_loo"]))
  # Without a validated search:
  cvvs0 <- suppressWarnings(cv_varsel(
    refm, validate_search = FALSE, nclusters = 3, nclusters_pred = 5,
    seed = 44, verbose = FALSE
  ))
  smmry0 <- suppressWarnings(summary(cvvs0, stats = "elpd"))
  expect_true(all(is.finite(smmry0$perf_sub$elpd)))
  expect_identical(ranking(cvvs0)$fulldata, ranking(varsel(
    refm, nclusters = 3, nclusters_pred = 5, seed = 44, verbose = FALSE
  ))$fulldata)
})

test_that("cv_varsel() with K-fold CV supports more than one dpar", {
  refm <- refm_zip()
  folds <- rep(1:3, length.out = refm$nobs)
  cvfits <- structure(lapply(1:3, function(k) list()), folds = folds)
  cvvs <- suppressWarnings(cv_varsel(
    refm, cv_method = "kfold", cvfits = cvfits, nclusters = 3,
    nclusters_pred = 5, seed = 45, verbose = FALSE
  ))
  smmry <- suppressWarnings(summary(cvvs, stats = "elpd"))
  expect_true(all(is.finite(smmry$perf_sub$elpd)))
  # The reference model results of each fold use all dpars of the fold
  # reference model, for the left-out observations:
  k <- 2
  refm_k <- refm_zip(obs = which(folds != k))
  nd <- dpars_dat$dat[folds == k, ]
  lp_k <- lapply(refm_k$ref_predfun(refm_k$fit, newdata = nd,
                                    excl_offs = FALSE, dpar = "all"), t)
  ll_k <- zip_ll(lp_k, y_oscale = nd$y, wobs = rep(1, nrow(nd)),
                 cl_ref = seq_len(nrow(dpars_dat$b_mu)))
  expect_equal(cvvs$summaries$ref$oscale$lppd[folds == k],
               apply(ll_k, 2, function(l) log(mean(exp(l)))))
  # The fold reference models must have the same dpars:
  refm_bad <- refm
  refm_bad$cvrefbuilder <- function(cvfit) refm_dpars("mu")
  expect_error(
    suppressWarnings(cv_varsel(refm_bad, cv_method = "kfold", cvfits = cvfits,
                               nclusters = 3, verbose = FALSE)),
    "must have the same predicted"
  )
})

test_that("proj_predict() draws from the response-scale model of all dpars", {
  refm0 <- refm_zip(latent_lost = "none")
  prj0 <- project(refm0, predictor_terms = c("x1", "x3"), ndraws = 20,
                  seed = 46, verbose = FALSE)
  pp0 <- proj_predict(prj0, .seed = 47)
  lp_sub <- list(
    mu = t(refm0$mu_fun(prj0$outdmin, offset = refm0$offset)),
    zi = t(refm0$mu_fun(prj0$dpar_submodls$zi$outdmin))
  )
  expect_identical(unname(pp0),
                   withr::with_seed(47, zip_ppd(lp_sub, cl_ref = 1)))
  # With the lost signals:
  refm <- refm_zip()
  prj <- project(refm, predictor_terms = "x2", ndraws = 20, seed = 48,
                 verbose = FALSE)
  pp <- proj_predict(prj, .seed = 49)
  expect_identical(dim(pp), c(20L, refm$nobs))
  expect_true(all(pp >= 0 & pp == round(pp)))
})

test_that("latent_lpreds_resamp_lost() shifts each element to a drawn node", {
  lp <- list(mu = matrix(1:6, 2, 3) / 10, zi = -matrix(1:6, 2, 3) / 10)
  di <- c(2L, 1L, 2L)
  grid <- gh_product(latent_lost_nodes(2L))
  node <- withr::with_seed(51, sample.int(length(grid$w), size = 9,
                                          replace = TRUE, prob = grid$w))
  # The lost signal of `mu` uses the first coordinate of the nodes, that of
  # `zi` the second one, each with the SD of the resampled draw:
  sds <- list(mu = c(0.5, 2), zi = c(0, 0))
  out <- withr::with_seed(51, latent_lpreds_resamp_lost(lp, sds, di))
  expect_equal(out$mu, lp$mu[di, ] + matrix(sds$mu[di], 3, 3) * grid$x1[node])
  expect_equal(out$zi, lp$zi[di, ])
  sds2 <- list(mu = c(0, 0), zi = c(1, 3))
  out2 <- withr::with_seed(51, latent_lpreds_resamp_lost(lp, sds2, di))
  expect_equal(out2$zi, lp$zi[di, ] + matrix(sds2$zi[di], 3, 3) * grid$x2[node])
  expect_equal(out2$mu, lp$mu[di, ])
  # Without a lost signal, the resampled draws:
  out0 <- latent_lpreds_resamp_lost(lp, list(mu = 0, zi = 0), di)
  expect_identical(out0, lapply(lp, function(m) m[di, , drop = FALSE]))
})

test_that(paste(
  "cv_varsel() with LOO CV, more than one dpar, and validate_search = FALSE",
  "weights the submodel results with the PSIS weights"
), {
  refm0 <- refm_zip(latent_lost = "none")
  cvvs0 <- suppressWarnings(cv_varsel(
    refm0, validate_search = FALSE, nclusters = 3, ndraws_pred = 20,
    nclusters_pred = NULL, seed = 52, verbose = FALSE
  ))
  rk <- ranking(cvvs0)$fulldata
  # The submodel of size 1 with the 20 thinned draws of the evaluation:
  prj <- project(refm0, predictor_terms = rk[1], ndraws = 20, verbose = FALSE)
  lp_sub <- list(
    mu = t(refm0$mu_fun(prj$outdmin, offset = refm0$offset)),
    zi = t(refm0$mu_fun(prj$dpar_submodls$zi$outdmin))
  )
  ll_sub <- zip_ll(lp_sub, y_oscale = refm0$y_oscale,
                   wobs = rep(1, refm0$nobs), cl_ref = 1)
  s_ind <- round(seq(1, length(refm0$wdraws_ref), length.out = 20))
  lp_ref <- list(mu = t(refm0$mu_offs)[s_ind, ],
                 zi = t(refm0$dpar_preds$zi$eta)[s_ind, ])
  ll_ref <- zip_ll(lp_ref, y_oscale = refm0$y_oscale,
                   wobs = rep(1, refm0$nobs), cl_ref = 1)
  lw <- -ll_ref + log(1 / 20)
  lw <- sweep(lw, 2, apply(lw, 2, log_sum_exp))
  # (20 draws: standard importance sampling, see loo_varsel())
  lw <- weights(suppressWarnings(loo::sis(lw, r_eff = NA)))
  expect_equal(cvvs0$summaries$sub[[2]]$oscale$lppd,
               apply(ll_sub + lw, 2, log_sum_exp))
})

test_that(paste(
  "cv_varsel() with more than one dpar does not perturb the PSIS-LOO weights",
  "and stops for new group-level effects in LOO CV"
), {
  refm <- refm_zip()
  args_cv <- list(refm, nclusters = 3, nclusters_pred = 5, nloo = 4,
                  seed = 53, verbose = FALSE)
  cvvs_a <- suppressWarnings(do.call(cv_varsel, c(args_cv,
                                                  loo_perturb_alpha = 10)))
  cvvs_b <- suppressWarnings(do.call(cv_varsel, c(args_cv,
                                                  loo_perturb_alpha = Inf)))
  expect_identical(cvvs_a$loo_perturb_alpha, Inf)
  expect_identical(cvvs_a$summaries, cvvs_b$summaries)
  expect_identical(ranking(cvvs_a), ranking(cvvs_b))
  # New group-level effects (global option `projpred.mlvl_pred_new`):
  refm_g <- refm
  refm_g$formula <- update(refm$formula, . ~ . + (1 | g))
  withr::local_options(projpred.mlvl_pred_new = TRUE)
  expect_error(cv_varsel(refm_g), "LOO CV with global option")
})

test_that("thin_cl() keeps systematically thinned draws in each cluster", {
  cl <- c(rep(1, 50), rep(2, 30), rep(3, 4), NA, NA)[c(seq(1, 86, 2),
                                                       seq(2, 86, 2))]
  w1 <- rep(1, length(cl))
  th <- thin_cl(cl, w = w1, ndraws = 21)
  cl_t <- th$cl
  # only draws of `cl`, at least one per cluster, about 21 in total, and in
  # proportion to the cluster sizes
  expect_true(all(is.na(cl_t) | cl_t == cl))
  counts <- table(cl_t)
  expect_identical(names(counts), c("1", "2", "3"))
  # (21 / 84 of 50, 30 and 4 draws, rounded half to even)
  expect_identical(as.vector(counts), c(12L, 8L, 1L))
  # each cluster keeps draws across its range of draws
  ind_1 <- which(cl == 1)
  expect_identical(range(which(cl_t == 1)), range(ind_1))
  # with equal weights, the kept draws of a cluster share its weight
  in_cl <- !is.na(cl)
  expect_equal(as.vector(tapply(th$w[in_cl], cl[in_cl], sum)), c(50, 30, 4))
  expect_true(all(th$w[is.na(cl_t)] == 0))
  # nothing to thin
  expect_identical(thin_cl(cl, w = w1, ndraws = 100)$cl, cl)
  expect_identical(thin_cl(cl, w = w1, ndraws = NULL)$cl, cl)
  expect_identical(thin_cl(cl, w = w1, ndraws = NULL)$w,
                   ifelse(is.na(cl), 0, 1))
  # weights that are not finite, or not one per draw
  expect_error(thin_cl(cl, w = replace(w1, 1, NaN), ndraws = 21),
               "Internal error")
  expect_error(thin_cl(cl, w = w1[-1], ndraws = 21), "Internal error")
})

test_that(paste(
  "thin_cl() resamples draws with unequal weights in proportion to the",
  "weights and gives a cluster with total weight 0 equal weights"
), {
  # Cluster 1: 10 draws, the weight on draws 3 and 8 (3 : 1); cluster 2:
  # 6 draws with weight 0 (for example PSIS-LOO weights that underflow);
  # cluster 3: 4 draws with weights 1 to 4
  cl <- c(rep(1, 10), rep(2, 6), rep(3, 4))
  w <- c(0, 0, 3, 0, 0, 0, 0, 1, 0, 0, rep(0, 6), 1:4)
  th <- thin_cl(cl, w = w, ndraws = 10)
  # (10 / 20 of 10, 6 and 4 draws: 5, 3 and 2 kept draws)
  # Cluster 1: systematic resampling at (1:5 - 0.5) / 5 on the cumulative
  # weights (0.75 at draw 3, 1 at draw 8) selects draw 3 four times and
  # draw 8 once; the kept weights sum to the weight of the cluster:
  expect_identical(which(th$cl == 1), c(3L, 8L))
  expect_equal(th$w[c(3, 8)], c(4, 1) * 4 / 5)
  expect_true(all(th$w[cl == 1 & is.na(th$cl)] == 0))
  # Cluster 2: equal weights, systematically thinned
  expect_identical(which(th$cl == 2), c(11L, 14L, 16L))
  expect_identical(th$w[c(11, 14, 16)], c(2, 2, 2))
  # Cluster 3: (0.25, 0.75) on the cumulative weights (0.1, 0.3, 0.6, 1)
  # selects draws 2 and 4 of the cluster, each once:
  expect_identical(which(th$cl == 3), c(18L, 20L))
  expect_equal(th$w[c(18, 20)], c(5, 5))
  # Without thinning, all draws with their weights, and equal weights for the
  # cluster with total weight 0:
  th_all <- thin_cl(cl, w = w, ndraws = NULL)
  expect_identical(th_all$cl, cl)
  expect_identical(th_all$w, c(w[1:10], rep(1, 6), w[17:20]))
})
