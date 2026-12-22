# A Gaussian reference model with simulated draws of the coefficients (no model
# fit is necessary), with a `cvfun` and a `cvrefbuilder` for K-fold CV.
refm_scv <- function(dat, ndraws = 100, seed = 5813) {
  fml <- y ~ x1 + x2 + x3
  mm <- model.matrix(fml, dat)
  beta_hat <- drop(solve(crossprod(mm), crossprod(mm, dat$y)))
  beta <- beta_hat + withr::with_seed(seed, {
    matrix(rnorm(ncol(mm) * ndraws, sd = 0.05), ncol(mm))
  })
  fit <- list(beta = beta, data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    unname(model.matrix(~ x1 + x2 + x3, nd) %*% fit$beta)
  }
  cvfun <- function(folds) {
    lapply(seq_len(max(folds)), function(k) {
      list(dat = dat[folds != k, , drop = FALSE])
    })
  }
  cvrefbuilder <- function(cvfit) {
    refm_scv(cvfit$dat, ndraws = ndraws, seed = seed)
  }
  suppressWarnings(init_refmodel(
    fit, data = dat, formula = fml, family = gaussian(),
    ref_predfun = ref_predfun, dis = rep(0.7, ndraws), cvfun = cvfun,
    cvrefbuilder = cvrefbuilder
  ))
}

dat_scv <- function(n = 40, seed = 6011) {
  withr::with_seed(seed, {
    dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
    dat$y <- 0.8 * dat$x1 - 0.4 * dat$x2 + rnorm(n, sd = 0.7)
    dat
  })
}

cvvs_scv <- function(refm, ...) {
  suppressWarnings(cv_varsel(
    refm, nclusters = 2, nclusters_pred = 20, nterms_max = 2, seed = 5,
    verbose = 0, ...
  ))
}

# The elpd of submodel size `k` from summary.vsel():
summary_elpd_scv <- function(vs, k) {
  ps <- summary(vs, stats = "elpd", deltas = FALSE)$perf_sub
  return(ps$elpd[ps$size == k])
}

test_that("submodel_cv() gives the validated LOO CV of a submodel", {
  skip_on_cran()
  dat <- dat_scv()
  n <- nrow(dat)
  refm <- refm_scv(dat)
  cvvs <- cvvs_scv(refm, validate_search = TRUE)
  res <- submodel_cv(cvvs, nterms = 2)
  expect_identical(res$criterion, "loo")
  expect_null(res$reason)
  lo <- res$cv
  expect_s3_class(lo, c("projpred_loo", "loo"), exact = TRUE)
  expect_equal(unname(lo$pointwise[, "elpd_loo"]), cvvs$summaries$sub[[3]]$lppd)
  expect_equal(lo$estimates["elpd_loo", "Estimate"],
               summary_elpd_scv(cvvs, 2))
  # without `prj`, p_loo is NA
  expect_true(all(is.na(lo$pointwise[, "p_loo"])))
  expect_true(any(grepl("p_loo is NA (no in-sample lpd).",
                        capture.output(print(lo)), fixed = TRUE)))
  # the Pareto k values of the reference model weights
  expect_equal(lo$diagnostics$pareto_k, loo::pareto_k_values(cvvs$loo_ref))
  # no Pareto k line if no value is above the threshold
  lo_good <- lo
  lo_good$diagnostics$pareto_k[] <- 0
  expect_true(!any(grepl("Pareto k", capture.output(print(lo_good)),
                         fixed = TRUE)))
  # the Pareto k threshold is at most 0.7
  lo_big <- lo
  attr(lo_big, "dims")[1] <- 1e5
  lo_big$diagnostics$pareto_k[] <- c(NA, 1, rep(0, n - 2))
  pr_big <- capture.output(print(lo_big))
  expect_true(any(grepl("1 Pareto k values of the reference PSIS-LOO weights",
                        pr_big, fixed = TRUE)))
  expect_true(any(grepl("are > 0.7.", pr_big, fixed = TRUE)))
  expect_identical(attr(lo, "dims"), c(100L, n))
  expect_identical(attr(lo, "nterms"), 2L)
  expect_identical(attr(lo, "cv_method"), "LOO")
  # the in-sample lpd of a projection
  prj <- suppressWarnings(project(cvvs, nterms = 2, ndraws = 50, seed = 7,
                                  verbose = 0))
  lo_prj <- submodel_cv(cvvs, prj = prj)$cv
  lpd <- as.vector(proj_linpred(prj, transform = TRUE,
                                integrated = TRUE)$lpd)
  expect_equal(unname(lo_prj$pointwise[, "p_loo"]),
               lpd - cvvs$summaries$sub[[3]]$lppd)
  expect_identical(attr(lo_prj, "ndraws_prj"), 50L)
  pr <- capture.output(print(lo_prj))
  expect_true(any(grepl("with validated search, submodel size 2", pr,
                        fixed = TRUE)))
  expect_true(any(grepl("uses the 50 projected draws", pr, fixed = TRUE)))
  # the in-sample lpd of some projected draws
  ids <- c(3, 1, 10:40)
  lo_ids <- submodel_cv(cvvs, prj = prj, draw_ids = ids)$cv
  ll <- proj_linpred(prj, transform = TRUE, integrated = FALSE)$lpd
  lpd_ids <- unname(apply(ll[ids, , drop = FALSE], 2,
                         function(x) log(mean(exp(x)))))
  expect_equal(unname(lo_ids$pointwise[, "p_loo"]),
               lpd_ids - cvvs$summaries$sub[[3]]$lppd)
  expect_identical(attr(lo_ids, "ndraws_prj"), 33L)
  expect_null(rownames(lo_ids$pointwise))
  expect_true(any(grepl("uses the 33 projected draws",
                        capture.output(print(lo_ids)), fixed = TRUE)))
  msg_ids <- "must be distinct indices of the projected draws"
  expect_error(submodel_cv(cvvs, prj = prj, draw_ids = c(1, 51)), msg_ids)
  expect_error(submodel_cv(cvvs, prj = prj, draw_ids = c(1, 1)), msg_ids)
  expect_error(submodel_cv(cvvs, prj = prj, draw_ids = 1.5), msg_ids)
  expect_error(submodel_cv(cvvs, prj = prj, draw_ids = 0), msg_ids)
  expect_error(submodel_cv(cvvs, prj = prj, draw_ids = integer(0)), msg_ids)
  expect_error(submodel_cv(cvvs, prj = prj, draw_ids = c(1, NA)), msg_ids)
  expect_error(submodel_cv(cvvs, nterms = 2, draw_ids = 1), "requires `prj`")
  # (`submodel_cv()` has no argument `lpd`)
  expect_warning(submodel_cv(cvvs, prj = prj, lpd = rep(0, n)), "lpd")
  # projected draws with different weights (clustering)
  prj_cl <- suppressWarnings(project(cvvs, nterms = 2, nclusters = 5,
                                     seed = 7, verbose = 0))
  w_cl <- prj_cl$wdraws_prj
  expect_false(isTRUE(all.equal(w_cl, rep(0.2, 5))))
  expect_equal(
    unname(submodel_cv(cvvs, prj = prj_cl)$cv$pointwise[, "p_loo"]),
    as.vector(proj_linpred(prj_cl, transform = TRUE, integrated = TRUE)$lpd) -
      cvvs$summaries$sub[[3]]$lppd
  )
  ll_cl <- unclass(proj_linpred(prj_cl, transform = TRUE, integrated = FALSE,
                                allow_nonconst_wdraws_prj = TRUE)$lpd)
  ids_cl <- c(2, 4, 5)
  lpd_cl <- unname(log(colSums(exp(ll_cl[ids_cl, ]) * w_cl[ids_cl]) /
                         sum(w_cl[ids_cl])))
  expect_equal(
    unname(submodel_cv(cvvs, prj = prj_cl,
                       draw_ids = ids_cl)$cv$pointwise[, "p_loo"]),
    lpd_cl - cvvs$summaries$sub[[3]]$lppd
  )
  # size 0 (the intercept-only submodel)
  lo_0 <- submodel_cv(cvvs, nterms = 0)$cv
  expect_equal(unname(lo_0$pointwise[, "elpd_loo"]),
               cvvs$summaries$sub[[1]]$lppd)
  prj_0 <- suppressWarnings(project(cvvs, nterms = 0, ndraws = 50, seed = 7,
                                    verbose = 0))
  expect_identical(submodel_cv(cvvs, prj = prj_0)$criterion, "loo")
  expect_error(submodel_cv(cvvs, prj = prj, nterms = 1), "size of `prj`")
  # the same terms in another order
  prj_rev <- suppressWarnings(project(
    refm, predictor_terms = rev(cvvs$predictor_ranking[1:2]), ndraws = 50,
    seed = 7, verbose = 0
  ))
  expect_identical(submodel_cv(cvvs, prj = prj_rev)$criterion, "loo")
  expect_error(submodel_cv(cvvs$summaries), "an object of class `vsel`")
  expect_error(submodel_cv(cvvs, prj = list()), "of class `projection`")
  # (the size 2 of `prj` must not match a truncated `nterms`)
  expect_error(submodel_cv(cvvs, prj = prj, nterms = 2.5),
               "`nterms` must be a whole number")
  expect_error(submodel_cv(cvvs, nterms = 1.5),
               "`nterms` must be a whole number")
})

test_that("submodel_cv() gives the subsampled LOO CV of a submodel", {
  skip_on_cran()
  dat <- dat_scv()
  n <- nrow(dat)
  refm <- refm_scv(dat)
  cvvs <- cvvs_scv(refm, validate_search = TRUE, nloo = 20)
  prj <- suppressWarnings(project(cvvs, nterms = 2, ndraws = 50, seed = 7,
                                  verbose = 0))
  mcse <- seq_len(n) / 100
  res <- submodel_cv(cvvs, prj = prj, mcse = mcse)
  expect_identical(res$criterion, "loo_subsample")
  ss <- res$cv
  expect_s3_class(ss, c("projpred_loo_ss", "psis_loo_ss", "psis_loo",
                        "importance_sampling_loo", "loo"), exact = TRUE)
  idx <- sort(cvvs$loo_inds)
  expect_equal(unname(ss$pointwise[, "idx"]), idx)
  expect_equal(unname(ss$pointwise[, "elpd_loo"]),
               cvvs$summaries$sub[[3]]$lppd[idx])
  expect_equal(unname(ss$pointwise[, "elpd_loo_approx"]),
               cvvs$summaries_fast$sub[[3]]$lppd[idx])
  expect_equal(unname(ss$pointwise[, "mcse_elpd_loo"]), mcse[idx])
  expect_equal(ss$estimates["elpd_loo", "Estimate"],
               summary_elpd_scv(cvvs, 2))
  # the estimates of the loo package for the same pointwise values (an
  # internal function of loo 2.10.1)
  ss_loo <- loo:::loo_subsample_estimation_diff_srs(
    structure(unclass(ss), class = class(ss)[-1])
  )
  expect_equal(ss$estimates, ss_loo$estimates, tolerance = 1e-10)
  expect_equal(ss$diagnostics$pareto_k,
               loo::pareto_k_values(cvvs$loo_ref)[idx])
  expect_identical(attr(ss, "dims"), c(100L, 20L))
  overfit <- attr(ss, "search_overfit")
  expect_named(overfit, c("Estimate", "SE", "subsampling SE"))
  expect_true(all(is.finite(overfit)))
  # the approximation error of the difference is that of the validated elpd
  expect_equal(overfit[["subsampling SE"]],
               ss$estimates["elpd_loo", "subsampling SE"])
  expect_identical(attr(ss, "search_overfit_source"), "psis")
  expect_equal(overfit[["Estimate"]],
               sum(cvvs$summaries_fast$sub[[3]]$lppd) -
                 ss$estimates["elpd_loo", "Estimate"])
  pr <- capture.output(print(ss))
  i_head <- grep("elpd from projpred (LOO-CV with validated search",
                 pr, fixed = TRUE)
  expect_length(i_head, 1)
  expect_true(any(grepl("20 of 40 observations in the subsample", pr,
                        fixed = TRUE)))
  # the lines of the header have at most 80 characters
  i_end <- grep("reference PSIS-LOO weights", pr, fixed = TRUE)
  expect_length(i_end, 1)
  expect_true(all(nchar(pr[i_head:i_end]) <= 80))
  expect_true(any(grepl("Search overfit .* subsampling SE", pr)))
  i_loo <- grep("Estimate +SE +subsampling SE", pr)
  expect_length(i_loo, 1)
  expect_lt(i_head, i_loo)
  # the source "folds" (here the validated results plus 0.5 in the
  # subsample, `NA` elsewhere): the subsample differences scaled to all
  # observations
  cvvs_fd <- cvvs
  cvvs_fd$summaries_fulldata_path <- cvvs$summaries
  for (k in seq_along(cvvs_fd$summaries_fulldata_path$sub)) {
    lppd_k <- cvvs_fd$summaries_fulldata_path$sub[[k]]$lppd + 0.5
    lppd_k[-idx] <- NA
    cvvs_fd$summaries_fulldata_path$sub[[k]]$lppd <- lppd_k
  }
  ss_fd <- submodel_cv(cvvs_fd, prj = prj)$cv
  expect_identical(attr(ss_fd, "search_overfit_source"), "folds")
  expect_equal(unname(attr(ss_fd, "search_overfit")), c(0.5 * n, 0, 0))
  # without `mcse`, the MCSE column is NA
  expect_true(all(is.na(submodel_cv(cvvs, prj = prj)$cv$pointwise[
    , "mcse_elpd_loo"
  ])))
  # reasons
  cvvs_fast <- cvvs
  cvvs_fast$summaries_fast$sub[[3]]$lppd[1] <- NA
  expect_identical(
    submodel_cv(cvvs_fast, prj = prj)$reason,
    "no fast LOO results for all observations of the subsampled LOO"
  )
  cvvs_pk <- cvvs
  cvvs_pk["loo_ref"] <- list(NULL)
  expect_identical(submodel_cv(cvvs_pk, prj = prj)$reason,
                   "no Pareto k values for the subsampled LOO")
})

test_that("submodel_cv() gives the validated K-fold CV of a submodel", {
  skip_on_cran()
  dat <- dat_scv()
  n <- nrow(dat)
  refm <- refm_scv(dat)
  folds <- rep(1:2, length.out = n)
  cvfits <- structure(refm$cvfun(folds), folds = folds)
  cvvs <- cvvs_scv(refm, cv_method = "kfold", cvfits = cvfits,
                   validate_search = TRUE)
  prj <- suppressWarnings(project(cvvs, nterms = 1, ndraws = 20, seed = 7,
                                  verbose = 0))
  res <- submodel_cv(cvvs, prj = prj)
  expect_identical(res$criterion, "kfold")
  kf <- res$cv
  expect_s3_class(kf, c("projpred_loo", "kfold", "loo"), exact = TRUE)
  expect_equal(unname(kf$pointwise[, "elpd_kfold"]),
               cvvs$summaries$sub[[2]]$lppd)
  lpd <- as.vector(proj_linpred(prj, transform = TRUE,
                                integrated = TRUE)$lpd)
  expect_equal(unname(kf$pointwise[, "p_kfold"]),
               lpd - cvvs$summaries$sub[[2]]$lppd)
  expect_identical(attr(kf, "dims"), c(20L, n))
  # without `prj`
  kf0 <- submodel_cv(cvvs, nterms = 1)$cv
  expect_true(all(is.na(kf0$pointwise[, "p_kfold"])))
  expect_identical(attr(kf0, "dims"), c(NA_integer_, n))
  expect_true(any(grepl("p_kfold is NA (no in-sample lpd).",
                        capture.output(print(kf0)), fixed = TRUE)))
  expect_equal(attr(kf, "K"), 2)
  expect_identical(attr(kf, "folds"), folds)
  expect_null(attr(kf, "search_overfit"))
  expect_true(any(grepl("2-fold CV with validated search",
                        capture.output(print(kf)), fixed = TRUE)))
})

test_that("submodel_cv() uses the response scale of a latent projection", {
  skip_on_cran()
  withr::local_seed(7302)
  n <- 40L
  ndraws <- 100L
  xmat <- matrix(rnorm(n * 2), n, 2, dimnames = list(NULL, c("x1", "x2")))
  dat <- data.frame(xmat)
  dat$y <- rpois(n, exp(0.5 + xmat %*% c(0.6, 0)))
  beta_draws <- t(c(0.5, 0.6, 0) + matrix(rnorm(3 * ndraws, sd = 0.06), 3))
  ref_predfun <- function(fit, newdata = NULL, excl_offs = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    cbind(1, as.matrix(nd[c("x1", "x2")])) %*% t(beta_draws)
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = rep(0, nrow(nd)))
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  refm <- init_refmodel(object = list(), data = dat, formula = y ~ x1 + x2,
                        family = poisson(), ref_predfun = ref_predfun,
                        extract_model_data = extract_model_data,
                        cvfun = NULL, latent = TRUE)
  cvvs <- suppressWarnings(cv_varsel(
    refm, validate_search = TRUE, nclusters = 2, nclusters_pred = 20,
    nterms_max = 1, seed = 5, verbose = 0
  ))
  prj <- suppressWarnings(project(cvvs, nterms = 1, ndraws = 50, seed = 7,
                                  verbose = 0))
  lo <- submodel_cv(cvvs, prj = prj)$cv
  elpd <- cvvs$summaries$sub[[2]]$oscale$lppd
  expect_equal(unname(lo$pointwise[, "elpd_loo"]), elpd)
  lpd <- as.vector(proj_linpred(prj, transform = TRUE, integrated = TRUE)$lpd)
  lpd_lat <- as.vector(proj_linpred(prj, integrated = TRUE)$lpd)
  expect_false(isTRUE(all.equal(lpd, lpd_lat)))
  expect_equal(unname(lo$pointwise[, "p_loo"]), lpd - elpd)
  # a projection of the traditional projection approach
  refm_t <- init_refmodel(object = list(), data = dat, formula = y ~ x1 + x2,
                          family = poisson(), ref_predfun = ref_predfun,
                          extract_model_data = extract_model_data,
                          cvfun = NULL)
  prj_t <- suppressWarnings(project(refm_t, predictor_terms = "x1",
                                    ndraws = 10, verbose = 0))
  expect_error(submodel_cv(cvvs, prj = prj_t),
               "must use the same projection approach")
  # the search overfit on the response scale
  src <- attr(lo, "search_overfit_source")
  summ_nv <- switch(src, folds = cvvs$summaries_fulldata_path,
                    psis = cvvs$summaries_fast)
  expect_equal(attr(lo, "search_overfit")[["Estimate"]],
               sum(summ_nv$sub[[2]]$oscale$lppd) - sum(elpd))
  # subsampled LOO CV
  cvvs_ss <- suppressWarnings(cv_varsel(
    refm, validate_search = TRUE, nloo = 20, nclusters = 2,
    nclusters_pred = 20, nterms_max = 1, seed = 5, verbose = 0
  ))
  ss <- submodel_cv(cvvs_ss, prj = prj)$cv
  idx <- sort(cvvs_ss$loo_inds)
  expect_equal(unname(ss$pointwise[, "elpd_loo"]),
               cvvs_ss$summaries$sub[[2]]$oscale$lppd[idx])
  expect_equal(unname(ss$pointwise[, "elpd_loo_approx"]),
               cvvs_ss$summaries_fast$sub[[2]]$oscale$lppd[idx])
  expect_identical(attr(ss, "search_overfit_source"), "psis")
  expect_equal(attr(ss, "search_overfit")[["Estimate"]],
               sum(cvvs_ss$summaries_fast$sub[[2]]$oscale$lppd) -
                 ss$estimates["elpd_loo", "Estimate"])
})

test_that("submodel_cv() works with the augmented-data projection", {
  skip_on_cran()
  withr::local_seed(3381)
  n <- 40L
  ndraws <- 60L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  thr <- c(-1, 0.3, 1.2)
  dat$y <- cut(1.2 * dat$x1 + rlogis(n), c(-Inf, thr, Inf),
               labels = paste0("c", 1:4), ordered_result = TRUE)
  fit <- list(beta = rbind(rnorm(ndraws, 1.2, 0.2), rnorm(ndraws, 0, 0.2)),
              thr = t(sapply(thr, function(t) t + rnorm(ndraws, 0, 0.05))),
              data = dat)
  # The latent predictors `thr_k - lp` (S x N x C_lat):
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    lp <- t(as.matrix(nd[, c("x1", "x2")]) %*% fit$beta)
    simplify2array(lapply(seq_len(nrow(fit$thr)), function(k) {
      fit$thr[k, ] - lp
    }))
  }
  extract_model_data <- function(object, newdata, wrhs = NULL, orhs = NULL,
                                 extract_y = TRUE) {
    y_wobs_offs(newdata = newdata, wrhs = wrhs, orhs = orhs,
                resp_form = if (extract_y) ~ y else NULL)
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  refm <- init_refmodel(
    fit, data = dat, formula = y ~ x1 + x2,
    family = structure(list(family = "cumulative_rstanarm", link = "logit"),
                       class = "family"),
    ref_predfun = ref_predfun, extract_model_data = extract_model_data,
    cvfun = NULL, augdat_y_unqs = paste0("c", 1:4),
    augdat_link = augdat_link_cumul, augdat_ilink = augdat_ilink_cumul,
    augdat_args_link = list(link = "logit"),
    augdat_args_ilink = list(link = "logit")
  )
  cvvs <- suppressWarnings(cv_varsel(
    refm, validate_search = TRUE, nterms_max = 1, method = "forward",
    seed = 5, verbose = 0
  ))
  prj <- suppressWarnings(project(cvvs, nterms = 1, ndraws = 20, seed = 7,
                                  verbose = 0))
  res <- submodel_cv(cvvs, prj = prj)
  expect_identical(res$criterion, "loo")
  lo <- res$cv
  elpd <- cvvs$summaries$sub[[2]]$lppd
  expect_equal(unname(lo$pointwise[, "elpd_loo"]), elpd)
  lpd <- as.vector(proj_linpred(prj, transform = TRUE, integrated = TRUE)$lpd)
  expect_length(lpd, n)
  expect_true(all(is.finite(lpd)))
  expect_equal(unname(lo$pointwise[, "p_loo"]), lpd - elpd)
})

test_that("submodel_cv() gives the reason if there is no validated elpd", {
  skip_on_cran()
  dat <- dat_scv()
  n <- nrow(dat)
  refm <- refm_scv(dat)
  expect_reason <- function(object, reason, ...) {
    res <- submodel_cv(object, ...)
    expect_identical(res$criterion, NA_character_)
    expect_null(res$cv)
    expect_match(res$reason, reason, fixed = TRUE)
  }
  vs <- suppressWarnings(varsel(refm, nclusters = 2, nclusters_pred = 20,
                                nterms_max = 2, seed = 5, verbose = 0))
  expect_reason(vs, "varsel() results", nterms = 1)
  cvvs_nv <- cvvs_scv(refm, validate_search = FALSE)
  expect_reason(cvvs_nv, "no validated search results", nterms = 1)
  cvvs <- cvvs_scv(refm, validate_search = TRUE)
  rk <- cvvs$predictor_ranking
  prj_2nd <- suppressWarnings(project(refm, predictor_terms = rk[2],
                                      ndraws = 20, seed = 7, verbose = 0))
  expect_reason(cvvs, "not the first terms of the predictor ranking",
                prj = prj_2nd)
  cvvs_sz <- cvvs
  cvvs_sz$summaries$sub <- cvvs$summaries$sub[1:2]
  expect_reason(cvvs_sz, "no cross-validation results for this submodel size",
                nterms = 2)
  cvvs_na <- cvvs
  cvvs_na$summaries$sub[[3]]$lppd[1] <- NA
  expect_reason(cvvs_na, "do not have the validated elpd values of the 40",
                nterms = 2)
  # a group-level term with option `projpred.mlvl_pred_new = TRUE`
  cvvs_grp <- cvvs
  cvvs_grp$predictor_ranking[1] <- "(1 | g)"
  withr::with_options(
    list(projpred.mlvl_pred_new = TRUE),
    expect_reason(cvvs_grp,
                  "option projpred.mlvl_pred_new = TRUE with group-level terms",
                  nterms = 1)
  )
  expect_null(submodel_cv(cvvs_grp, nterms = 1)$reason)
  # the latent projection without a response-scale log likelihood
  cvvs_lat <- cvvs
  cvvs_lat$refmodel$family$for_latent <- TRUE
  cvvs_lat$refmodel$family$family_oscale <- "poisson"
  cvvs_lat$summaries$sub[[3]]$oscale <- list(lppd = rep(NA_real_, n))
  expect_reason(cvvs_lat, "no response-scale log likelihood", nterms = 2)
  expect_reason(cvvs_lat, "for family 'poisson'", nterms = 2)
  # the submodel with all terms has the results of the reference model
  cvvs_full <- suppressWarnings(cv_varsel(
    refm, validate_search = TRUE, nclusters = 2, nclusters_pred = 20,
    seed = 5, verbose = 0
  ))
  expect_true(cvvs_full$full_ref)
  expect_reason(cvvs_full, "those of the reference model", nterms = 3)
})

test_that("the search overfit of submodel_cv() uses the first usable source", {
  skip_on_cran()
  dat <- dat_scv()
  n <- nrow(dat)
  refm <- refm_scv(dat)
  cvvs <- cvvs_scv(refm, validate_search = TRUE)
  # the fast PSIS-LOO CV along the full-data search path (here the validated
  # results plus `sh`)
  sh <- 0.5 * seq_len(n) / n
  vs_ps <- cvvs
  vs_ps$summaries_fulldata_path <- NULL
  vs_ps$summaries_fast <- cvvs$summaries
  for (k in seq_along(vs_ps$summaries_fast$sub)) {
    vs_ps$summaries_fast$sub[[k]]$lppd <-
      vs_ps$summaries_fast$sub[[k]]$lppd + sh
  }
  lo_ps <- submodel_cv(vs_ps, nterms = 2)$cv
  expect_equal(attr(lo_ps, "search_overfit"),
               c(Estimate = sum(sh), SE = sqrt(n) * sd(sh)))
  expect_identical(attr(lo_ps, "search_overfit_source"), "psis")
  expect_true(any(grepl("Search overfit (one projection): ",
                        capture.output(print(lo_ps)), fixed = TRUE)))
  # the LOO CV along the full-data predictor ranking in the folds (here the
  # validated results plus 0.5) comes first
  vs_fd <- vs_ps
  vs_fd$summaries_fulldata_path <- cvvs$summaries
  for (k in seq_along(vs_fd$summaries_fulldata_path$sub)) {
    vs_fd$summaries_fulldata_path$sub[[k]]$lppd <-
      vs_fd$summaries_fulldata_path$sub[[k]]$lppd + 0.5
  }
  lo_fd <- submodel_cv(vs_fd, nterms = 2)$cv
  expect_equal(attr(lo_fd, "search_overfit"), c(Estimate = 0.5 * n, SE = 0))
  pr_fd <- capture.output(print(lo_fd))
  expect_true(any(grepl(
    "Search overfit (fold-wise projections): 20.0 (SE 0.0).", pr_fd,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "Search overfit = elpd without validated search minus validated elpd.",
    pr_fd, fixed = TRUE
  )))
  # `NA` for a validated observation: the next source, with a message
  vs_fd$summaries_fulldata_path$sub[[3]]$lppd[1] <- NA
  expect_message(lo_fd_na <- submodel_cv(vs_fd, nterms = 2)$cv,
                 "so the search overfit does not use them")
  expect_equal(attr(lo_fd_na, "search_overfit"),
               attr(lo_ps, "search_overfit"))
  expect_identical(attr(lo_fd_na, "search_overfit_source"), "psis")
  # no usable source: no search overfit
  vs_none <- vs_ps
  vs_none$summaries_fast$sub[[3]]$lppd[1] <- NA
  lo_none <- submodel_cv(vs_none, nterms = 2)$cv
  expect_s3_class(lo_none, c("projpred_loo", "loo"), exact = TRUE)
  expect_null(attr(lo_none, "search_overfit"))
  expect_true(!any(grepl("Search overfit", capture.output(print(lo_none)),
                         fixed = TRUE)))
})
