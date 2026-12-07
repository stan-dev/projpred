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

# Two group-level terms of g (7 levels) and one of h (4 levels), in formula
# order `fml_rest` (fit order: the same) or `fml_rev` (fit order: the reverse).
# In new data with one level of g and two levels of h, the order of the terms
# is the reverse of the formula order for `fml_rest` and the formula order for
# `fml_rev` (see re_term_ord()).
dat_rt <- withr::with_seed(5, {
  n <- 140
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  g = factor(paste0("g", sample(7, n, replace = TRUE))),
                  h = factor(paste0("h", sample(4, n, replace = TRUE))))
  d$y <- d$x + rnorm(7)[d$g] + d$x * rnorm(7)[d$g] + d$z * rnorm(7)[d$g] +
    rnorm(4)[d$h] + rnorm(n, 0, 0.3)
  d
})
fml_rest <- y ~ x + (1 | g) + (0 + x + z | g) + (1 | h)
fml_rev <- y ~ x + (1 | h) + (1 | g) + (0 + x + z | g)
nd_rt <- data.frame(x = c(0.5, -1), z = c(2, 1), g = "gNEW", h = c("h1", "h2"))
flist_rt <- function(fit, newdata) {
  lme4::mkNewReTrms(fit, newdata = newdata,
                    re.form = ("lme4" %:::% "reOnly")(formula(fit)),
                    allow.new.levels = TRUE)$flist
}

test_that(paste(
  "re_newdata_term_cnms() gives the coefficient names of the group-level",
  "terms of new data in the order of lme4::mkNewReTrms()"
), {
  cnms_i <- "(Intercept)"
  cnms_xz <- c("x", "z")
  fit <- lme4::lmer(fml_rest, data = dat_rt)
  expect_identical(fit@cnms, list(g = cnms_i, g = cnms_xz, h = cnms_i))
  expect_identical(re_newdata_term_cnms(fit, flist_rt(fit, nd_rt)),
                   list(h = cnms_i, g = cnms_xz, g = cnms_i))
  # Three levels of g and two of h give the order of the fit:
  nd_3 <- data.frame(x = 1, z = 1, g = c("g1", "g2", "gNEW"),
                     h = c("h1", "h2", "h2"))
  expect_identical(re_newdata_term_cnms(fit, flist_rt(fit, nd_3)), fit@cnms)
  fit_rev <- lme4::lmer(fml_rev, data = dat_rt)
  expect_identical(fit_rev@cnms, list(g = cnms_xz, g = cnms_i, h = cnms_i))
  expect_identical(re_newdata_term_cnms(fit_rev, flist_rt(fit_rev, nd_rt)),
                   list(h = cnms_i, g = cnms_i, g = cnms_xz))
  # `NULL` cases: grouping factors of new data that do not match the formula,
  # and two terms of the fit with the same grouping variable and the same
  # coefficient names:
  flist_new <- flist_rt(fit, nd_rt)
  flist_bad <- flist_new
  attr(flist_bad, "assign") <- rev(attr(flist_bad, "assign"))
  expect_null(re_newdata_term_cnms(fit, flist_bad))
  expect_null(re_newdata_term_cnms(fit, flist_new["g"]))
  fit_dup <- fit
  fit_dup@cnms[[2]] <- cnms_i
  expect_null(re_newdata_term_cnms(fit_dup, flist_new))
})

test_that(paste(
  "repair_re() draws the effects of a new level of a grouping variable with",
  "the covariance matrix of the right term if new data has another order of",
  "the terms of that grouping variable than the fit"
), {
  withr::local_options(projpred.mlvl_pred_new = FALSE)
  for (fml_nm in c("fml_rest", "fml_rev")) {
    fit <- lme4::lmer(get(fml_nm), data = dat_rt)
    vc <- lme4::VarCorr(fit)
    k_i <- which(vapply(fit@cnms, identical, logical(1), "(Intercept)") &
                   names(fit@cnms) == "g")
    k_xz <- which(lengths(fit@cnms) == 2)
    # The draws come in the order of the terms of g in new data, one rmvnorm()
    # call per term. The existing levels of h get zero.
    b_g <- withr::with_seed(3, {
      if (fml_nm == "fml_rest") {
        b_xz <- mvtnorm::rmvnorm(1, sigma = vc[[k_xz]][, , drop = FALSE])
        b_i <- mvtnorm::rmvnorm(1, sigma = vc[[k_i]][, , drop = FALSE])
      } else {
        b_i <- mvtnorm::rmvnorm(1, sigma = vc[[k_i]][, , drop = FALSE])
        b_xz <- mvtnorm::rmvnorm(1, sigma = vc[[k_xz]][, , drop = FALSE])
      }
      c(b_i, b_xz)
    })
    re_exp <- b_g[1] + b_g[2] * nd_rt$x + b_g[3] * nd_rt$z
    re_prd <- withr::with_seed(3, repair_re(fit, newdata = nd_rt))
    expect_equal(unname(re_prd), re_exp, tolerance = 1e-12, info = fml_nm)
  }
})

if (exists("rng_old")) assign(".Random.seed", rng_old, envir = .GlobalEnv)
