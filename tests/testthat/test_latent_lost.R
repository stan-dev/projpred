# Lost signal of latent submodels -----------------------------------------

# A latent Poisson reference model from simulated draws (no Stan fit), with
# `dis` given (the default `dis` of a Poisson model with the log link is NA).
refm_lost <- function(latent_lost = NULL, dis = NULL, nobs = 120L,
                      ndraws = 200L) {
  withr::local_seed(7302)
  npred <- 4L
  xmat <- matrix(rnorm(nobs * npred), nobs, npred,
                 dimnames = list(NULL, paste0("x", seq_len(npred))))
  dat <- data.frame(xmat)
  dat$y <- rpois(nobs, exp(0.5 + xmat %*% c(0.6, -0.4, 0.2, 0)))
  beta_draws <- t(c(0.5, 0.6, -0.4, 0.2, 0) +
                    matrix(rnorm((npred + 1) * ndraws, sd = 0.06), npred + 1))
  ref_predfun <- function(fit, newdata = NULL, excl_offs = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    cbind(1, as.matrix(nd[paste0("x", seq_len(npred))])) %*% t(beta_draws)
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = rep(0, nrow(nd)))
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  init_refmodel(object = list(), data = dat,
                formula = y ~ x1 + x2 + x3 + x4, family = poisson(),
                ref_predfun = ref_predfun,
                extract_model_data = extract_model_data, cvfun = NULL,
                latent = TRUE, latent_lost = latent_lost, dis = dis)
}

# The integral of exp(lf(m + s * e)) over e ~ N(0, 1) with integrate(), in
# units of the scale of the peak.
ref_integral <- function(lf, m, s, interval = c(-60, 60)) {
  hf <- function(e) lf(m + s * e) - e^2 / 2
  o <- optimize(hf, interval, maximum = TRUE, tol = 1e-10)$maximum
  ho <- hf(o)
  dd <- 1e-4
  d2 <- (hf(o + dd) - 2 * ho + hf(o - dd)) / dd^2
  sc <- if (is.finite(d2) && d2 < 0) min(1, 1 / sqrt(-d2)) else 1
  log(integrate(function(t) exp(hf(o + sc * t) - ho), -Inf, Inf,
                rel.tol = 1e-12, subdivisions = 2000)$value) + log(sc) + ho -
    log(sqrt(2 * pi))
}

test_that("extend_family() sets `latent_lost`", {
  expect_identical(extend_family(poisson(), latent = TRUE)$latent_lost,
                   "draws")
  expect_identical(
    suppressMessages(extend_family(gaussian(), latent = TRUE))$latent_lost,
    "none"
  )
  expect_identical(
    extend_family(poisson(), latent = TRUE, latent_lost = "none")$latent_lost,
    "none"
  )
  withr::with_options(list(projpred.latent_lost = "mean"), {
    expect_identical(extend_family(binomial(), latent = TRUE)$latent_lost,
                     "mean")
  })
  expect_error(extend_family(poisson(), latent = TRUE, latent_lost = "x"),
               "must be")
  expect_null(extend_family(poisson())$latent_lost)
})

test_that(paste(
  "lost_ll_integrate() agrees with integrate() also where plain",
  "Gauss-Hermite does not"
), {
  withr::local_seed(4417)
  nodes <- gh_normal(10)
  cases <- list(
    pois = list(lf = function(x, y) dpois(y, exp(x), log = TRUE),
                ry = function(n, z) rpois(n, exp(z)), eta = c(-1, 1, 3)),
    binom = list(lf = function(x, y) dbinom(y, 20, plogis(x), log = TRUE),
                 ry = function(n, z) rbinom(n, 20, plogis(z)), eta = c(-1, 1)),
    bern = list(lf = function(x, y) dbinom(y, 1, plogis(x), log = TRUE),
                ry = function(n, z) rbinom(n, 1, plogis(z)), eta = c(-1, 1))
  )
  sds <- c(0.5, 1)
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    nobs <- 12L
    lpreds <- matrix(rep(cs$eta, length.out = length(sds) * nobs),
                     length(sds), nobs)
    y <- cs$ry(nobs, lpreds[2, ] + rnorm(nobs))
    ll_at <- function(lp, cols, ...) {
      matrix(cs$lf(lp, rep(y[cols], each = nrow(lp))), nrow(lp))
    }
    out <- lost_ll_integrate(ll_at, lpreds = lpreds, lost_sd = sds,
                             nodes = nodes)
    ref <- outer(seq_along(sds), seq_len(nobs), Vectorize(function(s, i) {
      ref_integral(function(x) cs$lf(x, y[i]), lpreds[s, i], sds[s])
    }))
    expect_equal(out, ref, tolerance = 1e-4, info = nm)
    if (nm == "pois") {
      # plain Gauss-Hermite with the same nodes is not accurate here:
      plain <- Reduce(log_add_exp, lapply(seq_along(nodes$x), function(g) {
        ll_at(lpreds + sds * nodes$x[g], seq_len(nobs)) + log(nodes$w[g])
      }))
      expect_gt(max(abs(plain - ref)), 1e-2)
    }
  }
})

test_that(paste(
  "latent_ll_lost() and latent_epred_lost() integrate over the lost signal",
  "and give the old results without it"
), {
  fam <- extend_family(poisson(), latent = TRUE)
  lpreds <- rbind(c(-1, 0.5, 2), c(0, 1, 3))
  ilpreds <- fam$latent_ilink(lpreds, cl_ref = 1:2)
  y <- c(0, 4, 30)
  sds <- c(0.4, 0.9)
  wobs <- c(1, 2, 0.5)
  ll <- latent_ll_lost(fam, lpreds = lpreds, ilpreds = ilpreds,
                       lost_sd = sds, dis = c(NA, NA), y_oscale = y,
                       wobs = wobs, cens = NULL, cl_ref = 1:2)
  # (the weights act inside the integral: the lost signal is the same for all
  # copies of an observation)
  ref <- outer(1:2, 1:3, Vectorize(function(s, i) {
    ref_integral(function(x) wobs[i] * dpois(y[i], exp(x), log = TRUE),
                 lpreds[s, i], sds[s])
  }))
  expect_equal(ll, ref, tolerance = 1e-6)
  # binomial with trials as weights (projpred's latent binomial functions):
  fam_b <- extend_family(binomial(), latent = TRUE)
  trials <- c(1, 20, 5)
  y_prop <- c(1, 13, 0) / trials
  ll_b <- latent_ll_lost(fam_b, lpreds = lpreds,
                         ilpreds = fam_b$latent_ilink(lpreds, cl_ref = 1:2),
                         lost_sd = sds, dis = c(1.6, 1.6), y_oscale = y_prop,
                         wobs = trials, cens = NULL, cl_ref = 1:2)
  ref_b <- outer(1:2, 1:3, Vectorize(function(s, i) {
    ref_integral(function(x) {
      trials[i] * (y_prop[i] * plogis(x, log.p = TRUE) +
                     (1 - y_prop[i]) * plogis(-x, log.p = TRUE))
    }, lpreds[s, i], sds[s])
  }))
  expect_equal(ll_b, ref_b, tolerance = 1e-6)
  # without a lost signal, the result of `latent_ll_oscale`:
  expect_identical(
    latent_ll_lost(fam, lpreds = lpreds, ilpreds = ilpreds, lost_sd = c(0, 0),
                   dis = c(NA, NA), y_oscale = y, wobs = wobs, cens = NULL,
                   cl_ref = 1:2),
    fam$latent_ll_oscale(ilpreds, dis = c(NA, NA), y_oscale = y, wobs = wobs,
                         cens = NULL, cl_ref = 1:2)
  )
  # Poisson expected values: exp(eta + sd^2 / 2)
  ep <- latent_epred_lost(fam, lpreds = lpreds, ilpreds = ilpreds,
                          lost_sd = sds, dis = c(NA, NA), cl_ref = 1:2)
  expect_equal(ep, exp(lpreds + sds^2 / 2), tolerance = 1e-6)
  # Bernoulli with categories: the probabilities are the integrals of the
  # category probabilities
  fam_c <- extend_family(binomial(), latent = TRUE,
                         latent_y_unqs = c("0", "1"))
  il_c <- fam_c$latent_ilink(lpreds, cl_ref = 1:2)
  ep_c <- latent_epred_lost(fam_c, lpreds = lpreds, ilpreds = il_c,
                            lost_sd = sds, dis = c(NA, NA), cl_ref = 1:2)
  expect_identical(dim(ep_c), dim(il_c))
  p1 <- outer(1:2, 1:3, Vectorize(function(s, i) {
    integrate(function(e) plogis(lpreds[s, i] + sds[s] * e) * dnorm(e),
              -Inf, Inf, rel.tol = 1e-12)$value
  }))
  expect_equal(ep_c[, , 2], p1, tolerance = 1e-6)
  y_c <- factor(c("0", "1", "1"), levels = c("0", "1"))
  ll_c <- latent_ll_lost(fam_c, lpreds = lpreds, ilpreds = il_c,
                         lost_sd = sds, dis = c(NA, NA), y_oscale = y_c,
                         wobs = rep(1, 3), cens = NULL, cl_ref = 1:2)
  expect_equal(ll_c, log(cbind(1 - p1[, 1], p1[, 2:3])), tolerance = 1e-6)
})

test_that(paste(
  "the SD of the lost signal is the projected latent dispersion without the",
  "dispersion of the reference model"
), {
  refm <- refm_lost(dis = rep(1, 200))
  for (ncl in c(1, 10, 200)) {
    prj <- project(refm, predictor_terms = c("x1", "x2"), nclusters = ncl,
                   verbose = FALSE, seed = 5)
    expect_equal(prj$lost_sd^2, prj$dis^2 - 1, tolerance = 1e-12,
                 info = paste("nclusters:", ncl))
  }
  prj <- project(refm, predictor_terms = c("x1", "x2"), ndraws = 25,
                 verbose = FALSE, seed = 5)
  expect_equal(prj$lost_sd^2, prj$dis^2 - 1, tolerance = 1e-12)
  # "mean": one value from the means over the projected draws
  refm_m <- refm_lost(latent_lost = "mean", dis = rep(1, 200))
  prj_m <- project(refm_m, predictor_terms = "x1", nclusters = 10,
                   verbose = FALSE, seed = 5)
  pl <- proj_linpred(prj_m, integrated = TRUE)$pred
  mu_ref <- rowMeans(refm_m$ref_predfun(refm_m$fit))
  # (the cluster centers have the factor 1 - 1e-10, see get_p_clust())
  expect_equal(prj_m$lost_sd, rep(sqrt(mean((mu_ref - pl[1, ])^2)), 10),
               tolerance = 1e-8)
  # "none": no lost signal
  prj_n <- project(refm_lost(latent_lost = "none"), predictor_terms = "x1",
                   nclusters = 10, verbose = FALSE, seed = 5)
  expect_identical(prj_n$lost_sd, rep(0, 10))
})

test_that(paste(
  "varsel() changes only the response-scale results of the submodels, and",
  "`latent_lost = \"none\"` gives the results without the term"
), {
  skip_on_cran()
  vs <- lapply(c(none = "none", draws = "draws"), function(lost) {
    varsel(refm_lost(latent_lost = lost), nclusters = 5, nclusters_pred = 20,
           verbose = FALSE, seed = 8)
  })
  expect_identical(vs$none$summaries$ref, vs$draws$summaries$ref)
  expect_identical(ranking(vs$none)$fulldata, ranking(vs$draws)$fulldata)
  sub_n <- vs$none$summaries$sub
  sub_d <- vs$draws$summaries$sub
  for (k in seq_along(sub_n)) {
    expect_identical(sub_n[[k]]$lppd, sub_d[[k]]$lppd)
    expect_identical(sub_n[[k]]$mu, sub_d[[k]]$mu)
  }
  # the submodel of size 0 loses most of the signal:
  expect_gt(sum(sub_d[[1]]$oscale$lppd), sum(sub_n[[1]]$oscale$lppd) + 10)
  # `latent_lost = "none"` gives the results without the term:
  vs_old <- with_mocked_bindings(
    varsel(refm_lost(latent_lost = "draws"), nclusters = 5,
           nclusters_pred = 20, verbose = FALSE, seed = 8),
    latent_lost_sd = function(family, p_ref, mu, wobs) rep(0, NCOL(mu))
  )
  expect_identical(vs_old$summaries, vs$none$summaries)
})

test_that(paste(
  "LOO CV with validated search: the cross-product evaluation gives the",
  "lost signal of the draw-wise evaluation"
), {
  skip_on_cran()
  ns <- asNamespace("projpred")
  calls <- new.env()
  calls$n <- 0L
  suppressMessages(trace(
    "perf_eval_gauss", where = ns, print = FALSE,
    exit = bquote(if (!is.null(returnValue(NULL))) {
      assign("n", get("n", envir = .(calls)) + 1L, envir = .(calls))
    })
  ))
  on.exit(suppressMessages(untrace("perf_eval_gauss", where = ns)),
          add = TRUE)
  for (lost in c("draws", "mean")) {
    # clusters with several draws, and thinned draws (one draw per cluster:
    # the `p_ref` without the draw matrices, see get_p_clust()):
    for (prd in list(list(nclusters_pred = 8), list(ndraws_pred = 15))) {
      calls$n <- 0L
      args_cv <- c(list(refm_lost(latent_lost = lost), cv_method = "LOO",
                        validate_search = TRUE, nclusters = 4, nterms_max = 3,
                        nloo = 6, verbose = FALSE, seed = 9), prd)
      info_crr <- paste(lost, names(prd))
      cv_fast <- suppressWarnings(do.call(cv_varsel, args_cv))
      expect_gt(calls$n, 0L)
      cv_slow <- withr::with_options(
        list(projpred.search_gauss_crossprod = FALSE),
        suppressWarnings(do.call(cv_varsel, args_cv))
      )
      expect_equal(cv_fast$summaries$sub, cv_slow$summaries$sub,
                   tolerance = 1e-10, info = info_crr)
    }
  }
})

test_that("proj_predict() draws from the integrated predictive distribution", {
  refm <- refm_lost(dis = rep(1, 200))
  # (clusters have nonconstant weights, so proj_predict() resamples them)
  prj <- project(refm, predictor_terms = "x1", nclusters = 20, verbose = FALSE,
                 seed = 5)
  expect_false(prj$const_wdraws_prj)
  pp <- proj_predict(prj, nresample_clusters = 4000, .seed = 2)
  ep <- proj_epred(prj, integrated = TRUE)
  expect_equal(unname(colMeans(pp)), unname(ep[1, ]), tolerance = 0.1)
  expect_equal(mean(pp), mean(ep), tolerance = 0.01)
  # with the lost signal, the variance is larger than without it:
  prj0 <- prj
  prj0$lost_sd <- rep(0, length(prj$lost_sd))
  pp0 <- proj_predict(prj0, nresample_clusters = 4000, .seed = 2)
  expect_gt(var(as.vector(pp)), 1.2 * var(as.vector(pp0)))
})

test_that("lost_ll_integrate() keeps NA, NaN and +Inf values of a node", {
  lpreds <- matrix(c(0, 1, 2), nrow = 1)
  ll_at <- function(lp, cols, ...) {
    out <- matrix(dpois(3, exp(lp), log = TRUE), nrow(lp))
    # NaN at one node for observation 1, NA for observation 3:
    out[, cols == 1 & lp[1, ] > 0.5] <- NaN
    out[, cols == 3] <- NA_real_
    out
  }
  out <- lost_ll_integrate(ll_at, lpreds = lpreds, lost_sd = 0.5,
                           nodes = gh_normal(10))
  expect_true(is.na(out[1, 1]))
  expect_true(is.finite(out[1, 2]))
  expect_true(is.na(out[1, 3]))
  # a function that gives only NA (see latent_ll_oscale_NA()):
  fam_na <- suppressMessages(extend_family(Gamma(link = "log"), latent = TRUE))
  ll_na <- latent_ll_lost(fam_na, lpreds = lpreds,
                          ilpreds = fam_na$latent_ilink(lpreds, cl_ref = 1),
                          lost_sd = 0.5, dis = NA, y_oscale = c(1, 2, 3),
                          wobs = rep(1, 3), cens = NULL, cl_ref = 1)
  expect_true(all(is.na(ll_na)))
})

test_that(paste(
  "latent_ll_lost() passes the censoring indicators of a subset of the",
  "observations to `latent_ll_oscale`"
), {
  # right-censored Poisson counts: log P(Y >= y) for censored observations
  ll_cens <- function(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)),
                      cens, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    stopifnot(length(cens) == ncol(ilpreds), length(y_oscale) == ncol(ilpreds))
    lam <- t(ilpreds)
    out <- ifelse(cens == 1,
                  ppois(y_oscale - 1, lam, lower.tail = FALSE, log.p = TRUE),
                  dpois(y_oscale, lam, log = TRUE))
    t(wobs * out)
  }
  fam <- extend_family(poisson(), latent = TRUE, latent_ll_oscale = ll_cens)
  lpreds <- matrix(c(-1, 0, 2, 3), nrow = 1)
  y <- c(0, 1, 40, 25)
  cens <- c(0, 1, 0, 1)
  # observations 3 and 4 need the adaptive passes, 1 and 2 do not
  ll <- latent_ll_lost(fam, lpreds = lpreds,
                       ilpreds = fam$latent_ilink(lpreds, cl_ref = 1),
                       lost_sd = 0.8, dis = NA, y_oscale = y,
                       wobs = rep(1, 4), cens = cens, cl_ref = 1)
  ref <- vapply(1:4, function(i) {
    lf <- if (cens[i] == 1) {
      function(x) ppois(y[i] - 1, exp(x), lower.tail = FALSE, log.p = TRUE)
    } else {
      function(x) dpois(y[i], exp(x), log = TRUE)
    }
    ref_integral(lf, lpreds[1, i], 0.8)
  }, numeric(1))
  # (a one-sided likelihood, as for observation 4, has a skewed integrand, and
  # the adaptive quadrature is less accurate there: error 2e-3)
  expect_equal(ll[1, ], ref, tolerance = 1e-3)
})

test_that(paste(
  "latent_ilink_resamp_lost() draws from the integrated predictive",
  "distribution, also for category probabilities"
), {
  withr::local_seed(2203)
  fam <- extend_family(poisson(), latent = TRUE)
  lpreds <- matrix(c(0.5, 1.5), nrow = 1)
  sd_l <- 0.6
  draw_inds <- rep(1L, 40000)
  il <- latent_ilink_resamp_lost(fam, lpreds = lpreds,
                                 ilpreds = fam$latent_ilink(lpreds, cl_ref = 1),
                                 lost_sd = sd_l, draw_inds = draw_inds,
                                 cl_ref = 1)
  ppd <- fam$latent_ppd_oscale(il, dis_resamp = rep(NA, 40000),
                               wobs = rep(1, 2), cl_ref = 1,
                               idxs_prjdraws = draw_inds)
  mu <- exp(lpreds[1, ] + sd_l^2 / 2)
  expect_equal(colMeans(ppd), mu, tolerance = 0.02)
  expect_equal(apply(ppd, 2, var), mu + (exp(sd_l^2) - 1) * mu^2,
               tolerance = 0.05)
  # category probabilities (S x N x C array): the mean over the resampled
  # draws is the integrated probability
  fam_c <- extend_family(binomial(), latent = TRUE,
                         latent_y_unqs = c("0", "1"))
  il_c <- latent_ilink_resamp_lost(
    fam_c, lpreds = lpreds, ilpreds = fam_c$latent_ilink(lpreds, cl_ref = 1),
    lost_sd = sd_l, draw_inds = draw_inds, cl_ref = 1
  )
  expect_identical(dim(il_c), c(40000L, 2L, 2L))
  expect_equal(il_c[, , 1] + il_c[, , 2], matrix(1, 40000, 2))
  p1 <- vapply(lpreds[1, ], function(m) {
    integrate(function(e) plogis(m + sd_l * e) * dnorm(e), -Inf, Inf)$value
  }, numeric(1))
  expect_equal(colMeans(il_c[, , 2]), p1, tolerance = 0.01)
})

test_that(paste(
  "projection and reference model objects without the lost-signal elements",
  "give the results without the term"
), {
  refm <- refm_lost(latent_lost = "none")
  prj <- project(refm, predictor_terms = "x1", nclusters = 5, verbose = FALSE,
                 seed = 5)
  pl <- proj_linpred(prj, transform = TRUE, integrated = TRUE)
  prj_old <- prj
  prj_old$lost_sd <- NULL
  prj_old$refmodel$family$latent_lost <- NULL
  expect_identical(latent_lost_mode(prj_old$refmodel$family), "none")
  expect_identical(proj_linpred(prj_old, transform = TRUE, integrated = TRUE),
                   pl)
  expect_identical(proj_predict(prj_old, .seed = 3),
                   proj_predict(prj, .seed = 3))
})

test_that("ll_at_stacked() gives the results of one call per matrix", {
  fam_c <- extend_family(binomial(), latent = TRUE,
                         latent_y_unqs = c("0", "1"))
  y <- factor(c("0", "1", "1", "0"), levels = c("0", "1"))
  ll_at <- function(lp, cols, first = FALSE) {
    il <- fam_c$latent_ilink(lp, cl_ref = 1:3)
    out <- fam_c$latent_ll_oscale(il, y_oscale = y[cols],
                                  wobs = rep(1, length(cols)), cens = NULL,
                                  cl_ref = 1:3)
    if (first) attr(out, "ilpreds") <- il
    out
  }
  lps <- lapply(1:5, function(j) matrix(j / 5 + seq(-1, 1, length.out = 12), 3))
  cols <- c(1L, 2L, 4L, 3L)
  one <- lapply(lps, function(lp) ll_at(lp, cols, first = TRUE))
  for (max_el in c(1, 24, 1e7)) {
    got <- vector("list", 5)
    res <- ll_at_stacked(ll_at, function(j) lps[[j]], 5, cols = cols,
                         each = function(j, r) got[[j]] <<- r, first = TRUE,
                         max_el = max_el)
    expect_null(res)
    for (j in 1:5) {
      expect_equal(unclass(got[[j]])[, ], unclass(one[[j]])[, ],
                   info = paste("max_el:", max_el))
      expect_equal(attr(got[[j]], "ilpreds"), attr(one[[j]], "ilpreds"),
                   ignore_attr = TRUE, info = paste("max_el:", max_el))
    }
  }
})

test_that(paste(
  "lost_ll_integrate() gives the same values for an observation in any block",
  "of observations"
), {
  withr::local_seed(2214)
  nodes <- gh_normal(10)
  S <- 30L
  nobs <- 90L
  # Poisson observations with large and small counts (narrow and wide
  # likelihoods, so the elements need different numbers of Newton steps):
  y <- rpois(nobs, exp(rnorm(nobs, 1.5, 1.2)))
  lpreds <- matrix(log(y + 0.5), S, nobs, byrow = TRUE) +
    matrix(rnorm(S * nobs, sd = 0.3), S)
  sds <- runif(S, 0.2, 1.5)
  ll_at_obs <- function(obs) {
    function(lp, cols, first = FALSE) {
      matrix(dpois(rep(y[obs[cols]], each = nrow(lp)), exp(lp), log = TRUE),
             nrow(lp))
    }
  }
  all_obs <- lost_ll_integrate(ll_at_obs(seq_len(nobs)), lpreds = lpreds,
                               lost_sd = sds, nodes = nodes)
  expect_true(all(is.finite(all_obs)))
  for (n_blocks in c(2L, 7L, nobs)) {
    blocks <- parallel::splitIndices(nobs, n_blocks)
    by_block <- do.call(cbind, lapply(blocks, function(obs) {
      lost_ll_integrate(ll_at_obs(obs), lpreds = lpreds[, obs, drop = FALSE],
                        lost_sd = sds, nodes = nodes)
    }))
    expect_identical(by_block, all_obs, info = paste("blocks:", n_blocks))
  }
})

test_that(paste(
  "loo_oscale_blocks() gives the same results in several blocks as in one,",
  "and the results of the PSIS weighting, also for category probabilities"
), {
  skip_if_not_installed("future")
  withr::local_seed(5531)
  fam_c <- extend_family(binomial(), latent = TRUE,
                         latent_y_unqs = c("0", "1"))
  S <- 12L
  nobs <- 15L
  y <- factor(sample(c("0", "1"), nobs, replace = TRUE), levels = c("0", "1"))
  # Size 1 without predictions (as the full-size submodel), size 2 with a lost
  # signal, size 3 without:
  perf_eval_out <- list(
    mu_by_size = list(NULL, matrix(rnorm(nobs * S), nobs, S),
                      matrix(rnorm(nobs * S, 0.5), nobs, S)),
    lost_sd_sub = list(NULL, runif(S, 0.2, 1), rep(0, S)),
    dis_sub = list(NULL, rep(NA_real_, S), rep(NA_real_, S))
  )
  lw <- matrix(rnorm(S * nobs), S, nobs)
  lw <- sweep(lw, 2, apply(lw, 2, log_sum_exp))
  refm <- list(family = fam_c, y_oscale = y, wobs = rep(1, nobs),
               fetch_data = function(obs) data.frame(obs = obs))
  refdist <- list(cl = seq_len(S), wdraws_orig = rep(1, S))
  oscale_of <- function(parallel) {
    loo_oscale_blocks(refm, inds = seq_len(nobs), sizes = 1:3,
                      perf_eval_out = perf_eval_out, lw_sub = lw,
                      refdist_eval = refdist, data_oscale_inds = NULL,
                      parallel = parallel)
  }
  one <- oscale_of(parallel = FALSE)
  expect_null(one$loo[[1]])
  expect_null(one$mu[[1]])
  # Several blocks (3 with the sequential plan), each block in this R session:
  n_blocks <- 0L
  local({
    local_mocked_bindings(
      par_has_workers = function() TRUE,
      par_lapply = function(.X, .FUN, ..., .backend) {
        n_blocks <<- length(.X)
        lapply(.X, .FUN, ...)
      }
    )
    withr::local_options(projpred.parallel_chunks_per_worker = 3L)
    expect_identical(oscale_of(parallel = TRUE), one)
  })
  expect_identical(n_blocks, 3L)
  # The PSIS weighting of the response-scale results:
  for (k in 2:3) {
    lpreds <- t(perf_eval_out$mu_by_size[[k]])
    ilpreds <- fam_c$latent_ilink(lpreds, cl_ref = refdist$cl)
    oscale_k <- latent_oscale_lost(
      fam_c, lpreds = lpreds, ilpreds = ilpreds,
      lost_sd = perf_eval_out$lost_sd_sub[[k]],
      dis = perf_eval_out$dis_sub[[k]], y_oscale = y, wobs = rep(1, nobs),
      cens = NULL, cl_ref = refdist$cl
    )
    expect_equal(one$loo[[k]], apply(oscale_k$ll + lw, 2, log_sum_exp),
                 info = k)
    ep_aug <- arr2augmat(oscale_k$epred, margin_draws = 1)
    mu_k <- matrix(NA_real_, nobs, 2)
    for (i in seq_len(nobs)) {
      for (cat_idx in 1:2) {
        row_aug <- i + (cat_idx - 1L) * nobs
        mu_k[i, cat_idx] <- ep_aug[row_aug, , drop = FALSE] %*% exp(lw[, i])
      }
    }
    expect_equal(one$mu[[k]], mu_k, info = k)
  }
})

test_that(paste(
  "extend_family() gives the binomial response-scale functions of projpred",
  "for the brms family bernoulli()"
), {
  skip_if_not_installed("brms")
  fam <- extend_family(brms::bernoulli(), latent = TRUE)
  fam_b <- extend_family(binomial(), latent = TRUE)
  expect_identical(fam$family_oscale, "binomial")
  lpreds <- matrix(c(-1, 0.5, 2, 0), nrow = 2)
  expect_identical(fam$latent_ilink(lpreds, cl_ref = 1:2),
                   fam_b$latent_ilink(lpreds, cl_ref = 1:2))
  expect_identical(fam$latent_ll_oscale, fam_b$latent_ll_oscale)
  expect_identical(fam$latent_ppd_oscale, fam_b$latent_ppd_oscale)
  fam_p <- extend_family(brms::bernoulli(link = "probit"), latent = TRUE)
  expect_identical(fam_p$family_oscale, "binomial")
  expect_equal(unclass(fam_p$latent_ilink(lpreds, cl_ref = 1:2)),
               pnorm(lpreds), ignore_attr = TRUE)
})

test_that(paste(
  "lost_ll_integrate() gives a finite value if a node has -Inf, and +Inf if",
  "a node has +Inf"
), {
  nodes <- gh_normal(10)
  lpreds <- matrix(0, nrow = 1, ncol = 3)
  sd_l <- 0.5
  # (the first node is the largest: lpreds + sd_l * x[1] is about 2.4)
  expect_gt(sd_l * nodes$x[1], 2.2)
  expect_lt(sd_l * max(nodes$x[-1]), 2.2)
  ll_at <- function(lp, cols, ...) {
    out <- matrix(dpois(3, exp(lp), log = TRUE), nrow(lp))
    # -Inf at the first node for observation 1:
    out[, cols == 1 & lp[1, ] > 2.2] <- -Inf
    # +Inf at a later node for observation 2 and at the first node for
    # observation 3:
    out[, cols == 2 & lp[1, ] < -1.5] <- Inf
    out[, cols == 3 & lp[1, ] > 2.2] <- Inf
    out
  }
  out <- lost_ll_integrate(ll_at, lpreds = lpreds, lost_sd = sd_l,
                           nodes = nodes)
  ref <- ref_integral(function(x) dpois(3, exp(x), log = TRUE), 0, sd_l)
  expect_true(is.finite(out[1, 1]))
  expect_equal(out[1, 1], ref, tolerance = 1e-3)
  expect_identical(out[1, 2:3], c(Inf, Inf))
})

test_that(paste(
  "lost_ll_integrate() gives a finite value if the first node has -Inf and",
  "exp() underflows to 0 at the other nodes"
), {
  nodes <- gh_normal(10)
  lpreds <- matrix(0, nrow = 1, ncol = 2)
  sd_l <- 0.5
  # (the first node is the largest)
  expect_gt(sd_l * nodes$x[1], 2.2)
  expect_lt(sd_l * max(nodes$x[-1]), 2.2)
  ll_at <- function(lp, cols, ...) {
    out <- matrix(dpois(3, exp(lp), log = TRUE) - 1000, nrow(lp))
    # -Inf at the first node for observation 1, at all nodes for observation 2:
    out[, cols == 1 & lp[1, ] > 2.2] <- -Inf
    out[, cols == 2] <- -Inf
    out
  }
  out <- lost_ll_integrate(ll_at, lpreds = lpreds, lost_sd = sd_l,
                           nodes = nodes)
  ref <- ref_integral(function(x) dpois(3, exp(x), log = TRUE), 0, sd_l)
  expect_equal(out[1, 1] + 1000, ref, tolerance = 1e-3)
  # (-Inf, not NaN)
  expect_identical(out[1, 2], -Inf)
})

test_that(paste(
  "ll_at_stacked() gives the results of one call per matrix also with",
  "observation weights, a matrix `cens`, and without attribute \"ilpreds\""
), {
  y <- c(0.25, 0.5, 1, 0)
  wobs <- c(4, 2, 1, 8)
  cens <- cbind(c(0, 1, 0, 1), c(1, 2, 3, 4))
  fam_b <- extend_family(binomial(), latent = TRUE)
  ll_at <- function(lp, cols, first = FALSE) {
    il <- fam_b$latent_ilink(lp, cl_ref = 1:3)
    out <- fam_b$latent_ll_oscale(il, y_oscale = y[cols], wobs = wobs[cols],
                                  cens = NULL, cl_ref = 1:3)
    # a term from the matrix `cens`, per column:
    out <- out + rep(cens[cols, 1] * cens[cols, 2], each = nrow(out))
    # (`ll_at_stacked()` without `first` must give `first = FALSE`)
    if (first) attr(out, "ilpreds") <- il
    out
  }
  lps <- lapply(1:5, function(j) matrix(j / 5 + seq(-1, 1, length.out = 12), 3))
  cols <- c(1L, 2L, 4L, 3L)
  one <- lapply(lps, function(lp) ll_at(lp, cols))
  for (max_el in c(1, 24, 1e7)) {
    got <- vector("list", 5)
    res <- ll_at_stacked(ll_at, function(j) lps[[j]], 5, cols = cols,
                         each = function(j, r) got[[j]] <<- r,
                         max_el = max_el)
    expect_null(res)
    for (j in 1:5) {
      expect_equal(got[[j]], one[[j]], info = paste("max_el:", max_el))
      expect_null(attr(got[[j]], "ilpreds"))
    }
  }
  # a result that is not a matrix is returned:
  expect_identical(
    ll_at_stacked(function(lp, cols, first = FALSE) NA_real_,
                  function(j) lps[[j]], 5, cols = cols,
                  each = function(j, r) stop("not called")),
    NA_real_
  )
})

test_that(paste(
  "latent_ll_lost() passes the rows of a matrix `cens` for a subset of the",
  "observations to `latent_ll_oscale`"
), {
  # interval-censored Poisson counts: column 1 of `cens` is the indicator,
  # column 2 the upper bound (log P(y <= Y <= upper) for censored
  # observations)
  ll_int <- function(ilpreds, dis, y_oscale, wobs = rep(1, ncol(ilpreds)),
                     cens, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    stopifnot(is.matrix(cens), nrow(cens) == ncol(ilpreds),
              length(y_oscale) == ncol(ilpreds))
    lam <- t(ilpreds)
    p_int <- pmax(ppois(cens[, 2], lam) - ppois(y_oscale - 1, lam), 0)
    out <- ifelse(cens[, 1] == 1, log(p_int), dpois(y_oscale, lam, log = TRUE))
    t(wobs * out)
  }
  fam <- extend_family(poisson(), latent = TRUE, latent_ll_oscale = ll_int)
  lpreds <- matrix(c(-1, 3.5, 0.5, 4), nrow = 1)
  y <- c(0, 30, 1, 50)
  cens <- cbind(c(0, 1, 1, 0), c(0, 40, 3, 50))
  # observations 2 and 4 need the adaptive passes, 1 and 3 do not
  ll <- latent_ll_lost(fam, lpreds = lpreds,
                       ilpreds = fam$latent_ilink(lpreds, cl_ref = 1),
                       lost_sd = 0.8, dis = NA, y_oscale = y,
                       wobs = rep(1, 4), cens = cens, cl_ref = 1)
  ref <- vapply(1:4, function(i) {
    lf <- if (cens[i, 1] == 1) {
      function(x) {
        p <- ppois(cens[i, 2], exp(x)) - ppois(y[i] - 1, exp(x))
        # (NaN where exp(x) overflows, far out in the tails)
        p[!is.finite(p) | p < 0] <- 0
        log(p)
      }
    } else {
      function(x) dpois(y[i], exp(x), log = TRUE)
    }
    # (the integrand of the censored observation 2 is -Inf outside a narrow
    # range, so the search for the mode starts in a smaller interval, and
    # optimize() warns about the -Inf values)
    suppressWarnings(ref_integral(lf, lpreds[1, i], 0.8, interval = c(-8, 8)))
  }, numeric(1))
  expect_equal(ll[1, ], ref, tolerance = 1e-3)
})
