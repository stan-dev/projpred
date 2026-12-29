# Approximation of the lost signal (latent_lost_approx()) ------------------

# A latent reference model from simulated draws (no Stan fit) with the
# family `family` and the offsets `offs`. The submodel with the term "x1"
# loses the signal of "x2" and "x3". latent_lost_approx() reads only the
# link of the family; the type of the response-scale model is its argument.
refm_lla <- function(family, offs = 0, nobs = 60L, ndraws = 40L) {
  withr::local_seed(5173)
  xmat <- matrix(rnorm(nobs * 3), nobs, 3,
                 dimnames = list(NULL, paste0("x", 1:3)))
  dat <- data.frame(xmat)
  offs <- rep_len(offs, nobs)
  beta_draws <- t(c(0.3, 0.8, -0.6, 0.5) +
                    matrix(rnorm(4 * ndraws, sd = 0.05), 4))
  lp <- drop(cbind(1, xmat) %*% c(0.3, 0.8, -0.6, 0.5)) + offs
  dat$y <- if (family$family == "binomial") {
    rbinom(nobs, 1, family$linkinv(lp))
  } else {
    rpois(nobs, pmax(family$linkinv(lp), 0.1))
  }
  ref_predfun <- function(fit, newdata = NULL, excl_offs = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    out <- cbind(1, as.matrix(nd[paste0("x", 1:3)])) %*% t(beta_draws)
    if (!excl_offs) {
      out <- out + offs[seq_len(nrow(nd))]
    }
    out
  }
  extract_model_data <- function(object, newdata = NULL, wrhs = NULL,
                                 orhs = NULL, extract_y = TRUE) {
    nd <- if (is.null(newdata)) dat else newdata
    list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
         offset = offs[seq_len(nrow(nd))])
  }
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  suppressMessages(init_refmodel(
    object = list(), data = dat, formula = y ~ x1 + x2 + x3,
    family = family, ref_predfun = ref_predfun,
    extract_model_data = extract_model_data, cvfun = NULL, latent = TRUE,
    latent_lost = "draws", dis = rep(1, ndraws)
  ))
}

prj_lla <- function(refm, ndraws = 10L) {
  suppressWarnings(project(refm, predictor_terms = "x1", ndraws = ndraws,
                           seed = 3, verbose = 0))
}

# The latent predictor of the projected draws (draws x observations).
eta_lla <- function(prj) {
  unclass(proj_linpred(prj, transform = FALSE)$pred)
}

# An inverse link (or its derivative) that keeps the dimensions of a matrix.
dim_fun <- function(f) function(x) keep_dim(f, x)

test_that("extend_family() keeps the response-scale inverse link", {
  fam <- extend_family(binomial("cloglog"), latent = TRUE)
  expect_identical(fam$linkinv_oscale, binomial("cloglog")$linkinv)
  expect_identical(fam$mu.eta_oscale, binomial("cloglog")$mu.eta)
  # the derivative: the element of the family, stats::make.link() or a
  # central difference
  expect_identical(lost_mu_eta(fam), fam$mu.eta_oscale)
  fam$mu.eta_oscale <- NULL
  expect_identical(lost_mu_eta(fam), make.link("cloglog")$mu.eta)
  fam_sp <- list(link_oscale = "softplus",
                 linkinv_oscale = function(x) log1p(exp(x)))
  x <- c(-25, -3, -0.5, 0, 0.4, 2.5, 25)
  expect_equal(lost_mu_eta(fam_sp)(x), plogis(x), tolerance = 1e-8)
})

test_that("latent_lost_approx() gives the closed forms", {
  # probit and logit without offsets: a = 0 and the scale factor of b
  for (link in c("probit", "logit")) {
    prj <- prj_lla(refm_lla(binomial(link)))
    d <- prj$lost_sd
    expect_true(all(d > 0))
    res <- latent_lost_approx(prj, "binary")
    expect_equal(res$a, rep(0, length(d)))
    b_exp <- if (link == "probit") 1 / sqrt(1 + d^2) else
      1 / sqrt(1 + pi * d^2 / 8)
    expect_equal(res$b, b_exp, info = link)
    expect_equal(res$sd, d)
    expect_false(any(res$failed))
    expect_null(res$reason)
    expect_null(res$sbhaz)
    expect_true(all(is.finite(res$dis) & res$dis > 0 & res$dis < 1e10))
    thres <- matrix(c(-0.5, 0.7), length(d), 2, byrow = TRUE)
    res_o <- latent_lost_approx(prj, "ordinal", thres = thres)
    expect_equal(res_o$b, b_exp, info = link)
    expect_null(res_o$dis)
  }
  # log link of counts: a = d^2 / 2, b = 1, 1 / shape = exp(d^2) - 1
  prj <- prj_lla(refm_lla(poisson()))
  d <- prj$lost_sd
  res <- latent_lost_approx(prj, "counts")
  expect_equal(res$a, d^2 / 2)
  expect_equal(res$b, rep(1, length(d)))
  expect_equal(res$dis, 1 / expm1(d^2))
  # with the shape of the reference draws
  res <- latent_lost_approx(prj, "counts", dis_ref = rep(5, length(d)))
  expect_equal(res$dis, 1 / (1 / 5 + (1 + 1 / 5) * expm1(d^2)))
  # a draw without a lost signal: no change and the reference shape (or
  # almost no overdispersion)
  prj0 <- prj
  prj0$lost_sd[1] <- 0
  res0 <- latent_lost_approx(prj0, "counts")
  expect_equal(c(res0$a[1], res0$b[1], res0$sd[1]), c(0, 1, 0))
  expect_equal(res0$dis[1], 1e10)
  # a subset of the draws, in another order
  res_ids <- latent_lost_approx(prj, "counts", draw_ids = c(4, 2))
  expect_equal(res_ids$a, d[c(4, 2)]^2 / 2)
})

test_that("latent_lost_approx() treats the link probit_approx as probit", {
  for (offs in list(0, seq(-0.3, 0.3, length.out = 60))) {
    prj <- prj_lla(refm_lla(binomial("probit"), offs = offs))
    # (without element mu.eta, the derivative comes from the link)
    prj$refmodel$family$mu.eta_oscale <- NULL
    prj_pa <- prj
    prj_pa$refmodel$family$link_oscale <- "probit_approx"
    expect_equal(latent_lost_approx(prj_pa, "binary"),
                 latent_lost_approx(prj, "binary"))
  }
  # (with offsets, the derivative is the only use of the link)
  eta <- seq(-3, 3, by = 0.5)
  expect_identical(lost_mu_eta(prj_pa$refmodel$family)(eta),
                   stats::make.link("probit")$mu.eta(eta))
})

test_that("latent_lost_approx() fits (a, b) where no closed form holds", {
  # cloglog with offsets: (a, b) is the optimum of the Bernoulli loss, and
  # the means at a + b * u + offs are closer to the Gauss-Hermite means than
  # the means of the projected draw (about 0.022 and 0.043 on average)
  offs <- seq(-0.5, 0.5, length.out = 60)
  fam <- binomial("cloglog")
  prj <- prj_lla(refm_lla(fam, offs = offs))
  d <- prj$lost_sd
  res <- latent_lost_approx(prj, "binary")
  expect_false(any(res$failed))
  expect_true(all(res$b < 1))
  eta <- eta_lla(prj)
  gh <- gh_normal(10)
  for (s in seq_along(d)) {
    pbar <- Reduce(`+`, lapply(seq_along(gh$x), function(j) {
      gh$w[j] * fam$linkinv(eta[s, ] + d[s] * gh$x[j])
    }))
    u <- eta[s, ] - offs
    loss <- function(p) {
      m <- fam$linkinv(p[1] + p[2] * u + offs)
      -sum(pbar * log(m) + (1 - pbar) * log1p(-m))
    }
    o <- optim(c(0, 0), function(lp) loss(c(lp[1], exp(lp[2]))),
               method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    expect_equal(c(res$a[s], res$b[s]), c(o$par[1], exp(o$par[2])),
                 tolerance = 1e-4)
    err <- abs(fam$linkinv(res$a[s] + res$b[s] * u + offs) - pbar)
    err0 <- abs(fam$linkinv(eta[s, ]) - pbar)
    expect_lt(mean(err), 0.6 * mean(err0))
    expect_lt(max(err), 0.07)
  }
  # trials weight the loss: the result differs from one trial (0 trials are
  # possible)
  res_tr <- latent_lost_approx(prj, "binary", trials = rep(c(0, 9), 30))
  expect_gt(max(abs(res_tr$b - res$b)), 1e-6)
  expect_true(all(is.finite(res_tr$dis) & res_tr$dis > 0))
  # a subset of the draws, in another order (the fits start from the result
  # of the draw before, so the results agree up to the convergence tolerance)
  res_ids <- latent_lost_approx(prj, "binary", draw_ids = c(4, 2))
  expect_equal(res_ids$a, res$a[c(4, 2)], tolerance = 1e-4)
  expect_equal(res_ids$b, res$b[c(4, 2)], tolerance = 1e-4)
  expect_equal(res_ids$sd, d[c(4, 2)])
})

test_that("latent_lost_approx() takes the thresholds of the reference draws", {
  # ordinal with the cloglog link and offsets (no closed form). The thresholds
  # are on the scale of the latent predictor of projpred, which includes the
  # projected intercept
  offs <- seq(-0.5, 0.5, length.out = 60)
  fam <- binomial("cloglog")
  prj <- prj_lla(refm_lla(fam, offs = offs))
  d <- prj$lost_sd
  thres <- matrix(c(-0.5, 0.7), length(d), 2, byrow = TRUE)
  res <- latent_lost_approx(prj, "ordinal", thres = thres)
  expect_false(any(res$failed))
  eta <- eta_lla(prj)
  gh <- gh_normal(10)
  cat_pr <- function(th, et) {
    cdf <- fam$linkinv(outer(-et, th, "+"))
    cbind(cdf, 1) - cbind(0, cdf)
  }
  for (s in seq_along(d)) {
    pbar <- Reduce(`+`, lapply(seq_along(gh$x), function(j) {
      gh$w[j] * cat_pr(thres[s, ], eta[s, ] + d[s] * gh$x[j])
    }))
    u <- eta[s, ] - offs
    loss <- function(p) {
      -sum(pbar * log(cat_pr(p[1] + p[2] * thres[s, ], p[2] * u + offs)))
    }
    o <- optim(c(0, 0), function(lp) loss(c(lp[1], exp(lp[2]))),
               method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    expect_equal(c(res$a[s], res$b[s]), c(o$par[1], exp(o$par[2])),
                 tolerance = 1e-4)
    err <- abs(cat_pr(res$a[s] + res$b[s] * thres[s, ], res$b[s] * u + offs) -
                 pbar)
    err0 <- abs(cat_pr(thres[s, ], eta[s, ]) - pbar)
    expect_lt(mean(err), 0.6 * mean(err0))
  }
  # a subset of the draws with their own rows of thresholds
  thres_s <- thres + seq(0, 0.9, by = 0.1)
  res_s <- latent_lost_approx(prj, "ordinal", thres = thres_s)
  res_ids <- latent_lost_approx(prj, "ordinal", draw_ids = c(4, 2),
                                thres = thres_s[c(4, 2), ])
  expect_equal(res_ids$a, res_s$a[c(4, 2)], tolerance = 1e-4)
  expect_equal(res_ids$b, res_s$b[c(4, 2)], tolerance = 1e-4)
  expect_gt(abs(res_s$a[4] - res_s$a[2]), 1e-3)
  # the same constant subtracted from u and from the thresholds (for example
  # the projected intercept) gives the same (a, b)
  s <- 1
  pbar <- Reduce(`+`, lapply(seq_along(gh$x), function(j) {
    gh$w[j] * cat_pr(thres[s, ], eta[s, ] + d[s] * gh$x[j])
  }))
  fit_of <- function(shift) {
    lost_fit_ab("ordinal", u = eta[s, ] - offs - shift, offs = offs,
                wt = rep(1, 60), pbar = pbar,
                linkinv = dim_fun(fam$linkinv), mu_eta = dim_fun(fam$mu.eta),
                start = c(0, 1), thres = thres[s, ] - shift)
  }
  expect_equal(as.vector(fit_of(0.37)), c(res$a[s], res$b[s]),
               tolerance = 1e-6)
})

test_that("lost_fit_ab() finds the KL optimum of each loss type", {
  gh <- gh_normal(10)
  u <- seq(-2, 2, length.out = 30)
  offs <- rep(c(0, 0.5), 15)
  w30 <- rep(1, 30)
  thres <- c(-1, 0.2, 1.1)
  d <- 0.8
  gh_mean <- function(f) {
    Reduce(`+`, lapply(seq_along(gh$x), function(j) gh$w[j] * f(gh$x[j])))
  }
  cases <- list(
    list(type = "ordinal", fam = binomial("cloglog"), u = u),
    list(type = "binary", fam = binomial("cauchit"), u = u),
    list(type = "counts", fam = poisson("sqrt"), u = u + 3)
  )
  for (cs in cases) {
    linkinv <- dim_fun(cs$fam$linkinv)
    mu_eta <- dim_fun(cs$fam$mu.eta)
    cat_pr <- function(e) {
      cdf <- linkinv(outer(-e, thres, "+"))
      cbind(cdf, 1) - cbind(0, cdf)
    }
    mean_fun <- if (cs$type == "ordinal") cat_pr else linkinv
    pbar <- gh_mean(function(x) mean_fun(cs$u + offs + d * x))
    loss_ab <- function(p, deriv = FALSE, pb = pbar) {
      lost_loss_ab(p, cs$type, u = cs$u, offs = offs, wt = w30, pbar = pb,
                   linkinv = linkinv, mu_eta = mu_eta, thres = thres,
                   deriv = deriv)
    }
    # the gradient against finite differences of the loss
    p0 <- c(0.1, 0.8)
    h <- 1e-5
    num <- vapply(1:2, function(j) {
      e <- replace(c(0, 0), j, h)
      (loss_ab(p0 + e)$loss - loss_ab(p0 - e)$loss) / (2 * h)
    }, numeric(1))
    expect_equal(loss_ab(p0, deriv = TRUE)$grad, num, tolerance = 1e-6,
                 info = cs$type)
    # the scoring converges to the optimum of a tight BFGS fit
    ab <- lost_fit_ab(cs$type, cs$u, offs, w30, pbar, linkinv, mu_eta,
                      start = c(0, 1), thres = thres)
    expect_identical(attr(ab, "method"), "scoring", info = cs$type)
    # (a wrong Fisher information makes the scoring slow)
    expect_lte(attr(ab, "iter"), 10)
    o <- optim(c(0, 0), function(lp) loss_ab(c(lp[1], exp(lp[2])))$loss,
               method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    expect_equal(as.vector(ab), c(o$par[1], exp(o$par[2])),
                 tolerance = 1e-4, info = cs$type)
    expect_lte(loss_ab(ab)$loss, o$value + 1e-8)
    # the lost signal makes the slope smaller
    expect_lt(ab[2], 1)
    # without the lost signal (pbar are the means of the draw): c(0, 1)
    pbar0 <- mean_fun(cs$u + offs)
    ab0 <- lost_fit_ab(cs$type, cs$u, offs, w30, pbar0, linkinv, mu_eta,
                       start = c(0.5, 2), thres = thres)
    expect_equal(as.vector(ab0), c(0, 1), tolerance = 1e-6, info = cs$type)
    # there, the Fisher information is the Hessian of the loss
    hess <- sapply(1:2, function(j) {
      e <- replace(c(0, 0), j, h)
      (loss_ab(c(0, 1) + e, TRUE, pbar0)$grad -
         loss_ab(c(0, 1) - e, TRUE, pbar0)$grad) / (2 * h)
    })
    expect_equal(loss_ab(c(0, 1), TRUE, pbar0)$info, hess, tolerance = 1e-5,
                 info = cs$type)
    # a central difference of the inverse link gives the same fit
    mu_eta_num <- lost_mu_eta(list(link_oscale = "none",
                                   linkinv_oscale = linkinv))
    ab_num <- lost_fit_ab(cs$type, cs$u, offs, w30, pbar, linkinv,
                          dim_fun(mu_eta_num), start = c(0, 1),
                          thres = thres)
    expect_equal(as.vector(ab_num), as.vector(ab), tolerance = 1e-8,
                 info = cs$type)
  }
})

test_that("lost_fit_ab() keeps b = 1 if only a + b * u is identified", {
  gh <- gh_normal(10)
  w30 <- rep(1, 30)
  d <- 0.8
  fam <- binomial("cloglog")
  linkinv <- dim_fun(fam$linkinv)
  mu_eta <- dim_fun(fam$mu.eta)
  gh_mean <- function(f) {
    Reduce(`+`, lapply(seq_along(gh$x), function(j) gh$w[j] * f(gh$x[j])))
  }
  # a constant predictor (a submodel with only the intercept) identifies only
  # a + b * u, so b stays 1 (u = eta - offsets is constant only up to
  # rounding)
  offs_r <- log(seq(0.5, 2, length.out = 30))
  u_c <- (0.3 + offs_r) - offs_r
  pbar_c <- gh_mean(function(x) linkinv(0.3 + offs_r + d * x))
  ab <- lost_fit_ab("binary", u_c, offs_r, w30, pbar_c, linkinv, mu_eta,
                    start = c(0.2, 0.7))
  expect_identical(attr(ab, "method"), "scoring")
  expect_equal(ab[2], 1)
  a_opt <- optimize(function(a) {
    lost_loss_ab(c(a, 1), "binary", u = u_c, offs = offs_r, wt = w30,
                 pbar = pbar_c, linkinv = linkinv, mu_eta = mu_eta,
                 deriv = FALSE)$loss
  }, c(-3, 3), tol = 1e-10)$minimum
  expect_equal(ab[1], a_opt, tolerance = 1e-5)
  # ordinal with one threshold: only a + b * theta is identified
  cdf1 <- function(e) linkinv(-e + 0.4)
  pbar1 <- gh_mean(function(x) cbind(cdf1(d * x), 1 - cdf1(d * x)))
  ab <- lost_fit_ab("ordinal", rep(0, 30), rep(0, 30), w30,
                    matrix(pbar1, 30, 2, byrow = TRUE), linkinv, mu_eta,
                    start = c(0.2, 0.7), thres = 0.4)
  expect_identical(attr(ab, "method"), "scoring")
  expect_equal(ab[2], 1)
  expect_equal(fam$linkinv(ab[1] + 0.4), pbar1[1], tolerance = 1e-6)
})

test_that("lost_disp() matches the variance that the lost signal adds", {
  gh <- gh_normal(10)
  m <- c(2, 5, 10)
  pr <- c(0.2, 0.5, 0.7)
  one <- rep(1, 3)
  same <- function(x) rep(list(x), length(gh$w))
  # all nodes equal (no lost signal): the dispersion of the reference, or
  # almost no overdispersion
  expect_equal(lost_disp("counts", same(m), gh$w, dis_ref = 5, d = 0,
                         log_link = FALSE, trials = one), 5)
  expect_gt(lost_disp("counts", same(m), gh$w, dis_ref = NULL, d = 0,
                      log_link = FALSE, trials = one), 1e6)
  expect_equal(lost_disp("binary", same(pr), gh$w, dis_ref = 20, d = 0,
                         log_link = FALSE, trials = one), 20)
  # the moment match with a lost signal and a reference dispersion: the
  # variance of the means at the nodes is c^2
  c_id <- 0.7
  nodes_id <- lapply(gh$x, function(x) m + c_id * x)
  r <- 3 * c_id^2 / sum(m^2)
  expect_equal(lost_disp("counts", nodes_id, gh$w, dis_ref = 5, d = 0.7,
                         log_link = FALSE, trials = one),
               1 / (1 / 5 + (1 + 1 / 5) * r))
  expect_equal(lost_disp("counts", nodes_id, gh$w, dis_ref = 5, d = 0.7,
                         log_link = TRUE, trials = one),
               1 / (1 / 5 + (1 + 1 / 5) * expm1(0.7^2)))
  nodes_bb <- lapply(gh$x, function(x) pr + 0.05 * x)
  r <- 3 * 0.05^2 / sum(pr * (1 - pr))
  rho <- 1 / 21 + (1 - 1 / 21) * r
  expect_equal(lost_disp("binary", nodes_bb, gh$w, dis_ref = 20, d = 0.3,
                         log_link = FALSE, trials = one), 1 / rho - 1)
  # unequal trials: the weights n * (n - 1), so the observation with one
  # trial has no weight
  tr3 <- c(1, 5, 30)
  wt3 <- tr3 * (tr3 - 1)
  r <- sum(wt3 * 0.05^2) / sum(wt3 * pr * (1 - pr))
  rho <- 1 / 21 + (1 - 1 / 21) * r
  expect_equal(lost_disp("binary", nodes_bb, gh$w, dis_ref = 20, d = 0.3,
                         log_link = FALSE, trials = tr3), 1 / rho - 1)
})

test_that("latent_lost_approx() fits the shape of Weibull models", {
  gh <- gh_normal(10)
  # without a lost signal: no shift and the shape of the reference draw
  expect_equal(lost_weibull_kl(k_ref = 2, d = 0, gh = gh), c(0, 2),
               tolerance = 1e-5)
  # the scalar fit has the optimum of the KL divergence summed over
  # observations with different eta and weights
  ak <- lost_weibull_kl(k_ref = 2, d = 0.5, gh = gh)
  expect_lt(ak[2], 2)
  eta <- c(-1, 0.3, 2)
  w_eta <- c(1, 3, 0.5)
  euler <- -digamma(1)
  kl_full <- function(p) {
    k <- exp(p[2])
    log_lam_new <- eta + p[1] - lgamma(1 + 1 / k)
    -sum(w_eta * vapply(seq_along(eta), function(i) {
      log_lam <- eta[i] + 0.5 * gh$x - lgamma(1 + 1 / 2)
      e_log_y <- log_lam - euler / 2
      e_y_k <- exp(k * log_lam) * gamma(1 + k / 2)
      sum(gh$w * (log(k) - k * log_lam_new[i] + (k - 1) * e_log_y -
                    e_y_k / exp(k * log_lam_new[i])))
    }, numeric(1)))
  }
  o <- optim(c(0, log(2)), kl_full, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(ak, c(o$par[1], exp(o$par[2])), tolerance = 1e-5)
  # ... and differs from the shape that matches the variance of log(y)
  k_mm <- pi / sqrt(6 * (pi^2 / 24 + 0.25))
  expect_gt(abs(ak[2] - k_mm), 1e-3)
  # latent_lost_approx() with the log link (the family name is not used)
  prj <- prj_lla(refm_lla(poisson()))
  d <- prj$lost_sd
  res <- latent_lost_approx(prj, "weibull", dis_ref = rep(2, length(d)))
  expect_equal(res$b, rep(1, length(d)))
  expect_equal(cbind(res$a, res$dis),
               t(vapply(d, function(x) lost_weibull_kl(2, x, gh),
                        numeric(2))))
  expect_true(all(res$dis < 2))
  # a subset of the draws
  # (a shape per draw, so that a swap of the rows shows)
  k_ref <- seq(1.5, 2.4, length.out = length(d))
  res_k <- latent_lost_approx(prj, "weibull", dis_ref = k_ref)
  res_ids <- latent_lost_approx(prj, "weibull", draw_ids = c(4, 2),
                                dis_ref = k_ref[c(4, 2)])
  expect_equal(res_ids[c("a", "b", "dis", "sd")],
               lapply(res_k[c("a", "b", "dis", "sd")], `[`, c(4, 2)))
  # another link: no approximation, with the reason
  prj_id <- prj_lla(refm_lla(poisson("identity")))
  res_id <- latent_lost_approx(prj_id, "weibull", dis_ref = rep(2, 10))
  expect_identical(res_id$reason, "type \"weibull\" with link 'identity'")
  # (without a lost signal: no reason)
  prj_id0 <- prj_id
  prj_id0$lost_sd[] <- 0
  expect_null(latent_lost_approx(prj_id0, "weibull",
                                 dis_ref = rep(2, 10))$reason)
  expect_equal(res_id$sd, rep(0, 10))
  expect_equal(res_id$dis, rep(2, 10))
  expect_equal(c(res_id$a, res_id$b), rep(c(0, 1), each = 10))
})

# A baseline hazard that is constant in each of 4 intervals between the knots
# 0 and 3 (the M-spline basis of degree 0, normalized to integrate to 1).
basis_pc <- function(t, integrate = FALSE) {
  br <- seq(0, 3, length.out = 5)
  vapply(1:4, function(k) {
    w <- br[k + 1] - br[k]
    if (integrate) {
      pmin(pmax(t - br[k], 0), w) / w
    } else {
      as.numeric(t >= br[k] & t < br[k + 1]) / w
    }
  }, numeric(length(t)))
}

test_that("latent_lost_approx() fits the lost signal of Cox models", {
  bhaz_of <- function(nd) {
    list(sbhaz = matrix(c(0.1, 0.2, 0.3, 0.4), nd, 4, byrow = TRUE),
         basis = basis_pc, knots = c(0, 3))
  }
  for (offs in list(0, seq(-0.3, 0.3, length.out = 60))) {
    prj <- prj_lla(refm_lla(poisson(), offs = offs))
    prj$lost_sd[3] <- 0
    res <- latent_lost_approx(prj, "cox", bhaz = bhaz_of(10))
    expect_false(any(res$failed))
    # the lost signal shrinks the slope
    expect_true(all(res$b[-3] < 1))
    expect_equal(rowSums(res$sbhaz), rep(1, 10))
    # a draw without a lost signal does not change
    expect_equal(c(res$a[3], res$b[3]), c(0, 1))
    expect_equal(res$sbhaz[3, ], bhaz_of(1)$sbhaz[1, ])
    # draw 1 against the optimum of the objective: the predictor
    # b * (u - mean_u) + offs + log(sum(beta)) and the baseline hazard
    # beta / sum(beta)
    offs_n <- rep_len(offs, 60)
    u <- eta_lla(prj)[1, ] - offs_n
    obj <- lost_cox_objective(
      bhaz_of(1)$sbhaz[1, ], u = u, offs = offs_n, d = prj$lost_sd[1],
      grid = lost_cox_grid(basis_pc, c(0, 3), n = 200L), gh = gh_normal(5L),
      nbin = if (all(offs_n == 0)) 100L else 0L
    )
    o <- optim(obj$start, obj$loss, obj$grad, method = "BFGS",
               control = list(reltol = 1e-12, maxit = 500L))
    beta <- exp(o$par[-1])
    expect_equal(res$b[1], o$par[1])
    expect_equal(res$a[1] + res$b[1] * u,
                 o$par[1] * (u - obj$mean_u) + log(sum(beta)))
    expect_equal(res$sbhaz[1, ], beta / sum(beta))
  }
  # a subset of the draws (the projection of the last run of the loop, with
  # offsets; a baseline hazard per draw, so that a swap of the rows shows)
  bh <- bhaz_of(10)
  bh$sbhaz <- prop.table(bh$sbhaz + outer(seq_len(10), 1:4) / 50, 1)
  res_bh <- latent_lost_approx(prj, "cox", bhaz = bh)
  bh_ids <- bh
  bh_ids$sbhaz <- bh$sbhaz[c(4, 3), ]
  res_ids <- latent_lost_approx(prj, "cox", draw_ids = c(4, 3), bhaz = bh_ids)
  expect_equal(res_ids[c("a", "b", "sd")],
               lapply(res_bh[c("a", "b", "sd")], `[`, c(4, 3)))
  expect_equal(res_ids$sbhaz, res_bh$sbhaz[c(4, 3), ])
  prj_id <- prj_lla(refm_lla(poisson("identity")))
  res_id <- latent_lost_approx(prj_id, "cox", bhaz = bhaz_of(10))
  expect_identical(res_id$reason, "type \"cox\" with link 'identity'")
  expect_identical(res_id$sbhaz, bhaz_of(10)$sbhaz)

  # the objective: the gradient, with offsets and with groups
  withr::local_seed(812)
  n <- 40
  grid <- lost_cox_grid(basis_pc, c(0, 3), n = 200L)
  gh <- gh_normal(5L)
  sb <- c(0.1, 0.2, 0.3, 0.4)
  u <- -1 + 0.5 * rnorm(n)
  obj_of <- function(u, offs = rep(0, length(u)), d = 0.5, nbin = 0L) {
    lost_cox_objective(sb, u = u, offs = offs, d = d, grid = grid, gh = gh,
                       nbin = nbin)
  }
  num_grad <- function(f, x, h = 1e-6) {
    vapply(seq_along(x), function(j) {
      e <- replace(numeric(length(x)), j, h)
      (f(x + e) - f(x - e)) / (2 * h)
    }, numeric(1))
  }
  par <- c(0.9, log(sb) + 0.3)
  for (obj in list(obj_of(u, offs = 0.3 * rnorm(n)), obj_of(u, nbin = 10L))) {
    expect_equal(unname(obj$grad(par)), num_grad(obj$loss, par),
                 tolerance = 1e-5)
  }
  # without a lost signal, the optimum is the reference draw (up to the error
  # of the grid)
  obj0 <- obj_of(u, d = 1e-4)
  o <- optim(obj0$start, obj0$loss, obj0$grad, method = "BFGS",
             control = list(reltol = 1e-12, maxit = 500L))
  expect_identical(o$convergence, 0L)
  expect_equal(o$par[1], 1, tolerance = 1e-3)
  beta0 <- exp(o$par[-1])
  expect_equal(beta0 / sum(beta0), sb, tolerance = 1e-2)
  expect_equal(log(sum(beta0)) - o$par[1] * obj0$mean_u, 0, tolerance = 1e-2)
  # few distinct predictors: one group each, so the loss is that of all
  # observations. A constant predictor gives one group
  uf <- rep(c(-1, -0.5, 0.2), length.out = 300)
  expect_equal(lost_cox_groups(uf, 100L), rep(1:3, length.out = 300))
  expect_equal(obj_of(uf, nbin = 100L)$loss(par), obj_of(uf)$loss(par))
  expect_equal(lost_cox_groups(rep(-1, 300), 100L), rep(1L, 300))
  expect_true(is.finite(obj_of(rep(-1, 300), nbin = 100L)$loss(par)))
  # more distinct values than bins: 100 groups
  expect_identical(max(lost_cox_groups(rnorm(300), 100L)), 100L)
})

test_that("latent_lost_approx() checks its arguments", {
  prj <- prj_lla(refm_lla(poisson()))
  expect_error(latent_lost_approx(list(), "counts"), "of class `projection`")
  expect_error(latent_lost_approx(prj, "gaussian"), "must be one of")
  expect_error(latent_lost_approx(prj, c("binary", "counts")),
               "single string")
  expect_error(latent_lost_approx(prj, NA_character_), "single string")
  expect_error(latent_lost_approx(prj, "counts", trials = rep(2, 60)),
               "only possible with")
  expect_error(latent_lost_approx(prj, "binary", trials = rep(0, 60)),
               "not all")
  expect_error(latent_lost_approx(prj, "ordinal",
                                  thres = matrix(c(1, 0), 10, 2, byrow = TRUE)),
               "increasing")
  msg_ids <- "must be distinct indices of the projected draws"
  expect_error(latent_lost_approx(prj, "counts", draw_ids = c(1, 1)), msg_ids)
  expect_error(latent_lost_approx(prj, "counts", draw_ids = 11), msg_ids)
  expect_error(latent_lost_approx(prj, "binary", trials = 1:3), "`trials`")
  expect_error(latent_lost_approx(prj, "counts", dis_ref = 1:3), "`dis_ref`")
  expect_error(latent_lost_approx(prj, "weibull"), "requires `dis_ref`")
  expect_error(latent_lost_approx(prj, "ordinal"), "requires `thres`")
  expect_error(latent_lost_approx(prj, "cox"), "requires `bhaz`")
  bhaz_bad <- list(sbhaz = matrix(0.2, 10, 5), basis = basis_pc,
                   knots = c(0, 3))
  expect_error(latent_lost_approx(prj, "cox", bhaz = bhaz_bad),
               "one column per basis function")
  expect_error(latent_lost_approx(prj, "ordinal", dis_ref = rep(1, 10),
                                  thres = matrix(0, 10, 1)),
               "not possible with")
  # a reference model of an older projpred version
  prj_old <- prj
  prj_old$refmodel$family$linkinv_oscale <- NULL
  expect_error(latent_lost_approx(prj_old, "counts"), "older version")
  # not the latent projection
  prj_trad <- prj
  prj_trad$refmodel$family$for_latent <- FALSE
  expect_error(latent_lost_approx(prj_trad, "counts"),
               "projection of the latent projection")
})

test_that("latent_lost_approx() works with clusters and the reference draws", {
  refm <- refm_lla(poisson())
  prj_cl <- suppressWarnings(project(refm, predictor_terms = "x1",
                                     nclusters = 3, seed = 3, verbose = 0))
  res_cl <- latent_lost_approx(prj_cl, "counts")
  expect_length(res_cl$a, 3)
  expect_equal(res_cl$sd, prj_cl$lost_sd)
  expect_equal(res_cl$a, prj_cl$lost_sd^2 / 2)
  # the submodel with all terms of a search is the reference model: no lost
  # signal
  vs <- suppressWarnings(varsel(refm, nclusters = 2, nclusters_pred = 5,
                                seed = 3, verbose = 0))
  prj_full <- suppressWarnings(project(vs, nterms = 3, ndraws = 10, seed = 3,
                                       verbose = 0))
  expect_s3_class(prj_full$outdmin, "projpred_ref_draws")
  res_full <- latent_lost_approx(prj_full, "counts")
  expect_equal(res_full$sd, rep(0, 10))
  expect_equal(c(res_full$a, res_full$b), rep(c(0, 1), each = 10))
  expect_equal(res_full$dis, rep(1e10, 10))
})
