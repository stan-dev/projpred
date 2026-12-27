if (exists(".Random.seed", envir = .GlobalEnv)) {
  rng_old <- get(".Random.seed", envir = .GlobalEnv)
}
set.seed(13579)
n_mp <- 150
dat_mp <- data.frame(
  x1 = rnorm(n_mp), x2 = rnorm(n_mp),
  f = factor(sample(c("a", "b", "c"), n_mp, replace = TRUE)),
  g = factor(paste0("g", sample(8, n_mp, replace = TRUE))),
  h = factor(paste0("h", sample(4, n_mp, replace = TRUE)))
)
eta_mp <- with(dat_mp, 0.5 * x1 - 0.3 * x2 + rnorm(8)[as.integer(g)] +
                 0.5 * rnorm(4)[as.integer(h)])
# Draw-wise fits of one submodel (as from a projection):
fits_mp <- function(fml, family = NULL, n_draws = 4) {
  lapply(seq_len(n_draws), function(s) {
    dat_s <- dat_mp
    dat_s$y <- eta_mp + rnorm(n_mp, 0, 0.3)
    if (is.null(family)) {
      suppressMessages(lme4::lmer(fml, data = dat_s))
    } else {
      dat_s$y <- plogis(dat_s$y)
      suppressWarnings(lme4::glmer(fml, data = dat_s, family = family))
    }
  })
}
# The per-draw predictions of subprd() on master:
prd_per_draw <- function(fits, newdata) {
  do.call(cbind, lapply(fits, function(fit) {
    predict(fit, newdata = newdata, re.form = NULL, allow.new.levels = TRUE) +
      repair_re(fit, newdata = newdata)
  }))
}

test_that("subprd_mer_direct() gives the predictions of the draw-wise path", {
  cases <- list(
    lmer_slope = fits_mp(y ~ x1 + x2 + f + (1 + x1 | g) + (1 | h)),
    lmer_icpt = fits_mp(y ~ x1 + (1 | g)),
    lmer_nofix = fits_mp(y ~ 1 + (1 | g) + (1 | h)),
    glmer = fits_mp(y ~ x1 + (1 | g) + (1 | h), family = binomial()),
    # Special formula (functions in the fixed-effects terms):
    lmer_spcl = fits_mp(y ~ poly(x1, 2, raw = TRUE) +
                          sqrt(abs(x2)^2) * I(!as.logical(x2 > 0)) + f +
                          (x1 | g))
  )
  newdat <- dat_mp[sample(n_mp, 30), ]
  for (nm in names(cases)) {
    for (nd in list(dat_mp, newdat)) {
      set.seed(1)
      prd_expected <- prd_per_draw(cases[[nm]], nd)
      seed_expected <- .Random.seed
      set.seed(1)
      prd <- subprd_mer_direct(cases[[nm]], nd)
      expect_false(is.null(prd), info = nm)
      expect_equal(prd, prd_expected, tolerance = 1e-12, info = nm)
      # No random numbers are drawn:
      expect_identical(.Random.seed, seed_expected, info = nm)
      expect_equal(subprd(cases[[nm]], nd), prd_expected, tolerance = 1e-12,
                   info = nm)
    }
  }
})

test_that("subprd_mer_direct() returns `NULL` for other cases", {
  fits <- fits_mp(y ~ x1 + (1 | g))
  # New group level:
  nd_new <- dat_mp[1:10, ]
  nd_new$g <- factor(c("gnew", as.character(nd_new$g[-1])))
  expect_null(subprd_mer_direct(fits, nd_new))
  # All group levels are treated as new:
  opts_old <- options(projpred.mlvl_pred_new = TRUE)
  expect_null(subprd_mer_direct(fits, dat_mp))
  options(opts_old)
  # Other fits, no `newdata`, fits of different submodels:
  expect_null(subprd_mer_direct(list(lm(x1 ~ x2, data = dat_mp)), dat_mp))
  expect_null(subprd_mer_direct(fits, NULL))
  fits_2 <- c(fits[1], fits_mp(y ~ x2 + (1 | g), n_draws = 1))
  expect_null(subprd_mer_direct(fits_2, dat_mp))
})

# Group-level terms of g (7 levels) and h (4 levels). The fit has the formula
# order of the terms for `fml_fwd` and `fml_dv` and the reverse formula order
# for `fml_rev`. New data `nd_rt` has one level of g and two levels of h, so it
# has the reverse formula order for `fml_fwd` and `fml_dv` and the formula
# order for `fml_rev` (see re_term_ord()).
dat_rt <- withr::with_seed(5, {
  n <- 140
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  g = factor(paste0("g", sample(7, n, replace = TRUE))),
                  h = factor(paste0("h", sample(4, n, replace = TRUE))))
  d$y <- d$x + rnorm(7)[d$g] + d$x * rnorm(7)[d$g] + d$z * rnorm(7)[d$g] +
    rnorm(4)[d$h] + rnorm(n, 0, 0.3)
  d
})
fml_fwd <- y ~ x + (1 | g) + (0 + x + z | g) + (1 | h)
fml_rev <- y ~ x + (1 | h) + (1 | g) + (0 + x + z | g)
fml_dv <- y ~ x + (1 | g) + (x + z || g) + (1 | h)
nd_rt <- data.frame(x = c(0.5, -1), z = c(2, 1), g = "gNEW", h = c("h1", "h2"))
# `fml_dv` has two intercept terms of g, so the convergence checks of lme4 can
# warn; the tests do not need converged fits:
fit_rt <- function(fml) {
  withr::with_options(list(lme4.doublevert.default = "split"), {
    suppressMessages(lme4::lmer(
      fml, data = dat_rt, control = lme4::lmerControl(calc.derivs = FALSE)
    ))
  })
}
flist_rt <- function(fit, newdata) {
  lme4::mkNewReTrms(fit, newdata = newdata,
                    re.form = ("lme4" %:::% "reOnly")(formula(fit)),
                    allow.new.levels = TRUE)$flist
}

test_that("re_term_ord() gives the order of reformulas::mkReTrms()", {
  nl_list <- list(c(7, 7, 4), c(1, 1, 2), c(4, 7, 7), c(3, 3, 3),
                  c(2, 5, 2, 5))
  for (nl in nl_list) {
    fr <- as.data.frame(lapply(
      setNames(nl, paste0("f", seq_along(nl))),
      function(nl_j) factor(rep_len(seq_len(nl_j), 7))
    ))
    bars <- lapply(paste0("1 | ", names(fr)), str2lang)
    expect_identical(re_term_ord(nl), reformulas::mkReTrms(bars, fr)$ord,
                     info = paste(nl, collapse = ", "))
  }
})

test_that(paste(
  "re_newdata_term_k() gives the terms of the fit for the group-level terms",
  "of new data in the order of lme4::mkNewReTrms()"
), {
  cnms_i <- "(Intercept)"
  fits <- lapply(list(fwd = fml_fwd, rev = fml_rev, dv = fml_dv), fit_rt)
  expect_identical(fits$fwd@cnms, list(g = cnms_i, g = c("x", "z"),
                                       h = cnms_i))
  expect_identical(fits$rev@cnms, list(g = c("x", "z"), g = cnms_i,
                                       h = cnms_i))
  expect_identical(fits$dv@cnms, list(g = cnms_i, g = cnms_i, g = "x",
                                      g = "z", h = cnms_i))
  k_exp <- list(fwd = 3:1, rev = 3:1, dv = 5:1)
  nd_fr <- within(nd_rt, {
    g <- factor(g)
    h <- factor(h)
  })
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    term_k <- withr::with_options(
      list(lme4.doublevert.default = "split"),
      re_newdata_term_k(fit, flist_rt(fit, nd_rt))
    )
    expect_identical(term_k, k_exp[[nm]], info = nm)
    # The coefficient names of the terms of new data from
    # reformulas::mkReTrms():
    bars <- reformulas::findbars(("lme4" %:::% "reOnly")(formula(fit)))
    expect_identical(fit@cnms[term_k],
                     reformulas::mkReTrms(bars, nd_fr)$cnms, info = nm)
  }
  # Three levels of g and two of h give the order of the fit:
  nd_3 <- data.frame(x = 1, z = 1, g = c("g1", "g2", "gNEW"),
                     h = c("h1", "h2", "h2"))
  expect_identical(re_newdata_term_k(fits$fwd, flist_rt(fits$fwd, nd_3)), 1:3)
  # `NULL` cases: grouping factors of new data that do not match the formula,
  # and terms of the fit that do not match the formula:
  flist_new <- flist_rt(fits$fwd, nd_rt)
  flist_bad <- flist_new
  attr(flist_bad, "assign") <- rev(attr(flist_bad, "assign"))
  expect_null(re_newdata_term_k(fits$fwd, flist_bad))
  expect_null(re_newdata_term_k(fits$fwd, flist_new["g"]))
  fit_bad <- fits$fwd
  fit_bad@cnms <- fit_bad@cnms[c(3, 1, 2)]
  expect_null(re_newdata_term_k(fit_bad, flist_new))
})

test_that(paste(
  "repair_re() draws the effects of a new level of a grouping variable with",
  "the covariance matrix of the right term if new data has another order of",
  "the terms of that grouping variable than the fit"
), {
  withr::local_options(projpred.mlvl_pred_new = FALSE,
                       lme4.doublevert.default = "split")
  # The terms of g in the fit, in the order of new data:
  k_draws <- list(fml_fwd = c(2, 1), fml_rev = c(2, 1), fml_dv = c(4, 3, 2, 1))
  des <- cbind(`(Intercept)` = 1, x = nd_rt$x, z = nd_rt$z)
  for (fml_nm in names(k_draws)) {
    fit <- fit_rt(get(fml_nm))
    vc <- lme4::VarCorr(fit)
    # One rmvnorm() call per term of g, in the order of new data. The existing
    # levels of h get zero:
    re_k <- function(k) {
      b_k <- mvtnorm::rmvnorm(1, sigma = vc[[k]][, , drop = FALSE])
      drop(des[, fit@cnms[[k]], drop = FALSE] %*% t(b_k))
    }
    re_exp <- withr::with_seed(3, Reduce(`+`, lapply(k_draws[[fml_nm]], re_k)))
    re_prd <- withr::with_seed(3, repair_re(fit, newdata = nd_rt))
    expect_equal(unname(re_prd), re_exp, tolerance = 1e-12, info = fml_nm)
  }
})

test_that(paste(
  "repair_re() stops if it cannot match the terms of a grouping variable",
  "with new levels, and subprd_mer_direct() returns `NULL` for another order",
  "of the terms"
), {
  withr::local_options(projpred.mlvl_pred_new = FALSE)
  fit <- fit_rt(fml_fwd)
  nd_old <- nd_rt
  nd_old$g <- "g1"
  fit_1 <- fit_rt(y ~ x + (x + z | g) + (1 | h))
  des <- cbind(1, nd_rt$x, nd_rt$z)
  b_g <- withr::with_seed(3, mvtnorm::rmvnorm(
    1, sigma = lme4::VarCorr(fit_1)$g[, , drop = FALSE]
  ))
  with_mocked_bindings(
    {
      expect_error(
        repair_re(fit, newdata = nd_rt),
        "cannot match the group-level terms of grouping variable `g`"
      )
      # Without new levels, no draws are needed:
      expect_identical(unname(repair_re(fit, newdata = nd_old)), c(0, 0))
      # One term per grouping variable:
      re_prd <- withr::with_seed(3, repair_re(fit_1, newdata = nd_rt))
      expect_equal(unname(re_prd), drop(des %*% t(b_g)), tolerance = 1e-12)
    },
    re_newdata_term_k = function(...) NULL
  )
  # Existing levels only, in another order of the terms than in the fit:
  expect_null(subprd_mer_direct(list(fit), nd_old))
  expect_equal(unname(drop(subprd(list(fit), nd_old))),
               unname(predict(fit, newdata = nd_old)), tolerance = 1e-12)
})

test_that(paste(
  "repair_re() draws the effects of a new level with the covariance matrix of",
  "each term for a clmm() fit with two terms of one grouping variable"
), {
  skip_on_cran()
  withr::local_options(projpred.mlvl_pred_new = FALSE)
  dat_cl <- dat_rt
  dat_cl$yo <- cut(dat_cl$y, breaks = c(-Inf, quantile(dat_cl$y, 1:3 / 4), Inf),
                   ordered_result = TRUE)
  # Two rows of a new level of g and one row of an existing level:
  nd <- data.frame(x = c(0.5, -1, 2), g = c("gNEW", "gNEW", "g1"),
                   h = c("h1", "h2", "h1"))
  # With the term of h, the fit can have another order of the terms of g than
  # new data, so the terms must be matched by their coefficient names:
  fmls <- list(g = yo ~ x + (1 | g) + (0 + x | g),
               gh = yo ~ x + (1 | g) + (0 + x | g) + (1 | h))
  fits <- lapply(fmls, function(fml) {
    suppressWarnings(ordinal::clmm(fml, data = dat_cl))
  })
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    vc <- ordinal::VarCorr(fit)
    cnms_vc <- vapply(vc, rownames, character(1))
    k_int <- which(names(vc) == "g" & cnms_vc == "(Intercept)")
    k_x <- which(names(vc) == "g" & cnms_vc == "x")
    expect_identical(c(length(k_int), length(k_x)), c(1L, 1L), info = nm)
    # One rmvnorm() call per term of g, in the order of the terms of new data
    # (the formula order):
    b_new <- withr::with_seed(3, {
      c(mvtnorm::rmvnorm(1, sigma = vc[[k_int]][, , drop = FALSE]),
        mvtnorm::rmvnorm(1, sigma = vc[[k_x]][, , drop = FALSE]))
    })
    re_fit <- ordinal::ranef(fit)
    b_old <- unlist(re_fit$g["g1", c("(Intercept)", "x")])
    re_exp <- c(b_new[1] + nd$x[1:2] * b_new[2], b_old[1] + nd$x[3] * b_old[2])
    if (nm == "gh") {
      re_exp <- re_exp + re_fit$h[nd$h, "(Intercept)"]
    }
    re_prd <- withr::with_seed(3, repair_re(fit, newdata = nd))
    expect_equal(unname(re_prd), -unname(re_exp), tolerance = 1e-12, info = nm)
  }
  # Without a match of the terms, two terms of g stop, and one term of g gets
  # the draws of its covariance matrix:
  fit_1 <- suppressWarnings(ordinal::clmm(yo ~ x + (1 + x | g), data = dat_cl))
  b_1 <- withr::with_seed(3, mvtnorm::rmvnorm(
    1, sigma = ordinal::VarCorr(fit_1)$g[, , drop = FALSE]
  ))
  with_mocked_bindings(
    {
      expect_error(
        repair_re(fits$g, newdata = nd),
        "cannot match the group-level terms of grouping variable `g`"
      )
      re_prd_1 <- withr::with_seed(3, repair_re(fit_1, newdata = nd[1:2, ]))
      expect_equal(unname(re_prd_1), -drop(cbind(1, nd$x[1:2]) %*% t(b_1)),
                   tolerance = 1e-12)
    },
    re_term_rows = function(...) NULL
  )
})

test_that("lme4 submodels with an interaction of grouping variables", {
  dat <- withr::with_seed(8101, {
    dat <- expand.grid(g1 = c("a", "b", "c"), g2 = c("p", "q", "r"), rep = 1:8,
                       stringsAsFactors = FALSE)
    dat$x <- rnorm(nrow(dat))
    eff <- rnorm(9, sd = 1.5)
    dat$y <- eff[as.integer(interaction(dat$g1, dat$g2))] + rnorm(nrow(dat))
    dat
  })
  fits <- list(lme4::lmer(y ~ x + (1 | g1:g2), data = dat),
               lme4::lmer(y ~ x + (x | g1:g2), data = dat,
                          control = lme4::lmerControl(
                            check.conv.singular = "ignore"
                          )))
  # The column of a brms reference model has the levels `a_p` (those of lme4 are
  # `a:p`):
  dat_brms <- dat
  dat_brms[["g1:g2"]] <- paste(dat$g1, dat$g2, sep = "_")
  for (fit in fits) {
    prd <- unname(predict(fit))
    expect_equal(unname(subprd(list(fit), dat_brms)[, 1]), prd)
    # `newdata` without this column, in another order:
    expect_equal(unname(subprd(list(fit), dat[20:3, ])[, 1]), prd[20:3])
    # A new level gets a random draw, and the others keep their effects:
    nd <- dat_brms[1:3, ]
    nd$g1[1] <- "z"
    nd[["g1:g2"]][1] <- "z_p"
    prd_nd <- withr::with_seed(5, unname(subprd(list(fit), nd)[, 1]))
    expect_equal(prd_nd[2:3], prd[2:3])
    fix_1 <- sum(lme4::fixef(fit) * c(1, nd$x[1]))
    expect_gt(abs(prd_nd[1] - fix_1), 1e-6)
    # With `projpred.mlvl_pred_new`, all levels get random draws, as with a
    # column that has the levels of lme4:
    nd_lme4 <- nd
    nd_lme4[["g1:g2"]] <- paste(nd$g1, nd$g2, sep = ":")
    withr::with_options(list(projpred.mlvl_pred_new = TRUE), {
      prd_new <- withr::with_seed(6, subprd(list(fit), nd)[, 1])
      expect_identical(prd_new, withr::with_seed(6, subprd(list(fit),
                                                           nd_lme4)[, 1]))
      expect_gt(min(abs(prd_new[2:3] - prd[2:3])), 1e-6)
    })
  }
  # Three grouping variables, one of them numeric and with a name that is not
  # syntactic:
  dat$`my g` <- rep(1:2, length.out = nrow(dat))
  fit_3 <- suppressMessages(lme4::lmer(y ~ x + (1 | g1:g2:`my g`), data = dat))
  expect_equal(unname(subprd(list(fit_3), dat)[, 1]), unname(predict(fit_3)))
  # A nested grouping variable is still not supported:
  fit_n <- suppressMessages(lme4::lmer(y ~ x + (1 | g1 / g2), data = dat))
  expect_error(repair_re(fit_n, newdata = dat), "The `/` syntax")
})

test_that("clmm() submodels with an interaction of grouping variables", {
  skip_if_not_installed("ordinal")
  dat <- withr::with_seed(8105, {
    dat <- expand.grid(g1 = c("a", "b", "c"), g2 = c("p", "q", "r"), rep = 1:20)
    eff <- rnorm(9, sd = 1.5)
    dat$y <- cut(eff[as.integer(interaction(dat$g1, dat$g2))] +
                   rlogis(nrow(dat)), c(-Inf, -1, 1, Inf),
                 labels = c("1", "2", "3"), ordered_result = TRUE)
    dat
  })
  fit <- ordinal::clmm(y ~ 1 + (1 | g1:g2), data = dat, model = TRUE)
  nd <- data.frame(g1 = c("a", "z"), g2 = c("p", "p"), stringsAsFactors = TRUE)
  nd_brms <- nd_lme4 <- nd
  nd_brms[["g1:g2"]] <- c("a_p", "z_p")
  nd_lme4[["g1:g2"]] <- c("a:p", "z:p")
  re_brms <- withr::with_seed(7, repair_re(fit, newdata = nd_brms))
  expect_equal(abs(re_brms[1]), abs(ordinal::ranef(fit)[[1]]["a:p", 1]),
               ignore_attr = TRUE)
  # The new level gets a random draw:
  expect_gt(abs(re_brms[2]), 1e-6)
  expect_identical(re_brms,
                   withr::with_seed(7, repair_re(fit, newdata = nd_lme4)))
})

test_that("varsel() with the grouping variable column of brms", {
  # The same reference model with `g1:g2` (fitted by lme4) and with one column
  # for the interaction (fitted by projpred) gives the same results:
  dat <- withr::with_seed(8102, {
    dat <- expand.grid(g1 = c("a", "b", "c"), g2 = c("p", "q", "r"), rep = 1:8)
    dat$x <- rnorm(nrow(dat))
    dat$g12 <- paste(dat$g1, dat$g2, sep = "_")
    eff <- rnorm(9, sd = 1.5)
    dat$mu <- eff[as.integer(factor(dat$g12))] + 0.3 * dat$x
    dat$y <- dat$mu + rnorm(nrow(dat))
    dat
  })
  dat[["g1:g2"]] <- dat$g12
  eta <- withr::with_seed(8103, dat$mu + matrix(rnorm(72 * 40, sd = 0.1), 72))
  perf <- lapply(c("g1:g2", "g12"), function(grp) {
    refm <- suppressWarnings(init_refmodel(
      object = list(), data = dat,
      formula = as.formula(paste0("y ~ x + (1 | ", grp, ")")),
      family = gaussian(), dis = rep(1, 40),
      ref_predfun = function(fit, newdata = NULL) eta,
      extract_model_data = function(object, newdata = NULL, wrhs = NULL,
                                    orhs = NULL, extract_y = TRUE) {
        list(y = dat$y, weights = rep(1, 72), offset = rep(0, 72))
      }
    ))
    vs <- suppressWarnings(varsel(refm, nclusters = 2, nclusters_pred = 3,
                                  seed = 8104, verbose = FALSE))
    summary(vs, stats = c("elpd", "rmse"))$perf_sub
  })
  expect_equal(perf[[1]]$elpd, perf[[2]]$elpd, tolerance = 1e-6)
  expect_equal(perf[[1]]$rmse, perf[[2]]$rmse, tolerance = 1e-6)
})

if (exists("rng_old")) assign(".Random.seed", rng_old, envir = .GlobalEnv)
