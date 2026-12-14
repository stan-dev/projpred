# Grouping variables whose levels share names (for example the codes 1, 2, ...
# in two grouping variables). The predictions of each multilevel submodel
# fitter must equal those for the same data with the levels renamed to
# disjoint names (prefixed by the name of the grouping variable, which keeps
# the order of the levels), also the draws for new group levels. These tests
# need no reference model fits, so the fast ones also run on CRAN.

# Data with grouping variables `g` (7 levels) and `h` (4 levels). The codes
# have one digit, so the alphabetical order of the level names is the numeric
# order. The versions of the level names:
# * "shared": factors with the codes as level names ("1", "2", ...), so all
#   levels of `h` are also levels of `g`;
# * "int": the integer codes themselves (not factors);
# * "prefix": factors with the level names "g1", "g2", ... and "h1", "h2", ...
dat_shared <- function(version, n = 160, seed = 9) {
  withr::local_seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  gi = sample(7, n, replace = TRUE),
                  hi = sample(4, n, replace = TRUE))
  b_g <- rnorm(7, sd = 0.8)
  b_h <- rnorm(4, sd = 0.6)
  d$eta <- -0.2 + 0.7 * d$x + b_g[d$gi] + b_h[d$hi]
  d$y1 <- d$eta + rnorm(n, sd = 0.5)
  d$y2 <- d$eta + rnorm(n, sd = 0.5)
  d$y_bern <- rbinom(n, 1, plogis(d$eta))
  d$y_ord <- factor(cut(d$eta + rlogis(n), c(-Inf, -1, 0, 1, Inf),
                        labels = FALSE), levels = 1:4, ordered = TRUE)
  eta_c <- cbind(0, d$eta, -0.5 * d$eta + 0.3 * d$x)
  P <- exp(eta_c) / rowSums(exp(eta_c))
  colnames(P) <- c("a", "b", "c")
  d$P <- P
  shared_codes(d, version)
}

# Sets the grouping variables `g` and `h` from the codes `gi` and `hi`:
shared_codes <- function(d, version) {
  if (version == "int") {
    d$g <- d$gi
    d$h <- d$hi
  } else {
    pre <- if (version == "prefix") c("g", "h") else c("", "")
    d$g <- factor(paste0(pre[1], d$gi))
    d$h <- factor(paste0(pre[2], d$hi))
  }
  d
}

# New data: the training data, rows with existing levels only, and rows with
# new levels. The new levels 5 and 6 of `h` are existing levels of `g`, and
# the new level 8 of `g` is a new level of `h` too.
newdata_shared <- function(d, version) {
  nd_new <- d[1:8, ]
  nd_new$gi <- c(8L, 8L, 1L, 2L, 9L, 3L, 4L, 8L)
  nd_new$hi <- c(5L, 1L, 6L, 2L, 3L, 8L, 5L, 1L)
  list(train = d, exist = d[c(3, 1, 20, 7, 11), ],
       new = shared_codes(nd_new, version))
}

# Compares the predictions `prd_fun(fits, newdata)` of the fits for each
# version of the level names in `versions` with those for the version
# "prefix", with the same seed, and with option `projpred.mlvl_pred_new` set to
# `FALSE` and to `TRUE`. `fit_fun(d)` returns the fits for the data `d`.
# Returns the fits of all versions.
expect_shared_invariant <- function(fit_fun, prd_fun = subprd, info = "",
                                    versions = "shared", tolerance = 1e-10) {
  versions_all <- c("prefix", versions)
  dats <- lapply(setNames(nm = versions_all), dat_shared)
  fits <- lapply(dats, fit_fun)
  nds <- lapply(setNames(nm = versions_all), function(vrsn) {
    newdata_shared(dats[[vrsn]], vrsn)
  })
  for (pred_new in c(FALSE, TRUE)) {
    for (nd_nm in names(nds$prefix)) {
      prds <- lapply(setNames(nm = versions_all), function(vrsn) {
        withr::with_options(list(projpred.mlvl_pred_new = pred_new), {
          withr::with_seed(11, prd_fun(fits[[vrsn]], nds[[vrsn]][[nd_nm]]))
        })
      })
      for (vrsn in versions) {
        info_crr <- paste0(info, ", ", vrsn, ", newdata: ", nd_nm,
                           ", pred_new: ", pred_new)
        expect_equal(prds[[vrsn]], prds$prefix, tolerance = tolerance,
                     info = info_crr)
        expect_true(all(is.finite(prds[[vrsn]])), info = info_crr)
      }
    }
  }
  # The draws for existing levels (with `projpred.mlvl_pred_new = TRUE`) are
  # not all zero, so the comparisons above cover the draws:
  nd_exist <- nds$prefix$exist
  prd_new <- withr::with_options(list(projpred.mlvl_pred_new = TRUE), {
    withr::with_seed(11, prd_fun(fits$prefix, nd_exist))
  })
  prd_exist <- withr::with_options(list(projpred.mlvl_pred_new = FALSE), {
    prd_fun(fits$prefix, nd_exist)
  })
  expect_false(isTRUE(all.equal(prd_new, prd_exist)), info = info)
  invisible(fits)
}

test_that(paste(
  "lmer() and glmer() submodels predict for grouping variables that share",
  "level names"
), {
  skip_on_cran()
  fit_lmer <- function(d) {
    lapply(c("y1", "y2"), function(y_nm) {
      d$y <- d[[y_nm]]
      suppressMessages(lme4::lmer(y ~ x + (1 | g) + (1 + x | h), data = d))
    })
  }
  fits <- expect_shared_invariant(fit_lmer, info = "lmer",
                                  versions = c("shared", "int"))
  # The fast path of subprd() applies to shared level names, too:
  for (vrsn in c("shared", "int")) {
    nds <- newdata_shared(dat_shared(vrsn), vrsn)
    for (nd_nm in c("train", "exist")) {
      info_crr <- paste0(vrsn, ", newdata: ", nd_nm)
      prd_direct <- subprd_mer_direct(fits[[vrsn]], nds[[nd_nm]])
      expect_false(is.null(prd_direct), info = info_crr)
      prd_drawwise <- do.call(cbind, lapply(fits[[vrsn]], function(fit) {
        predict(fit, newdata = nds[[nd_nm]], re.form = NULL,
                allow.new.levels = TRUE)
      }))
      expect_equal(prd_direct, prd_drawwise, tolerance = 1e-12,
                   info = info_crr)
    }
  }
  # The parameter names of the group-level effects are unique:
  prms <- get_subparams(fits$shared[[1]], nm_scheme = "brms")
  expect_false(anyDuplicated(names(prms)) > 0)
  expect_identical(length(grep("^r_g\\[", names(prms))), 7L)
  expect_identical(length(grep("^r_h\\[", names(prms))), 8L)
  expect_equal(unname(prms),
               unname(get_subparams(fits$prefix[[1]], nm_scheme = "brms")),
               tolerance = 1e-10)

  fit_glmer <- function(d) {
    list(suppressWarnings(suppressMessages(lme4::glmer(
      y_bern ~ x + (1 | g) + (1 | h), data = d, family = binomial()
    ))))
  }
  expect_shared_invariant(fit_glmer, info = "glmer",
                          versions = c("shared", "int"))
})

test_that(paste(
  "lmer() submodels with two terms of one grouping variable predict for",
  "new data with one level of it"
), {
  d <- dat_shared("shared")
  fit <- suppressWarnings(suppressMessages(lme4::lmer(
    y1 ~ x + (1 | g) + (0 + x + z | g) + (1 | h), data = d
  )))
  nd <- d[1, ]
  prd_direct <- subprd_mer_direct(list(fit), nd)
  expect_false(is.null(prd_direct))
  expect_equal(prd_direct[, 1],
               predict(fit, newdata = nd, re.form = NULL), tolerance = 1e-12)
  expect_equal(unname(repair_re(fit, newdata = nd)), 0)
})

test_that(paste(
  "projpred's Laplace fits predict for grouping variables that share level",
  "names"
), {
  fit_laplace <- function(d) {
    fit <- fit_glmer_callback(
      y_bern ~ x + (1 | g) + (1 | h), projpred_formula_no_random = NA,
      projpred_random = NA, family = extend_family(binomial()), data = d,
      weights = rep(1, nrow(d))
    )
    expect_s3_class(fit, "projpred_mlvl")
    list(fit)
  }
  expect_shared_invariant(fit_laplace, info = "Laplace",
                          versions = c("shared", "int"))
})

test_that(paste(
  "gamm4() submodels predict for grouping variables that share level names"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  fit_gamm <- function(d, y_nms = c("y1", "y2")) {
    lapply(y_nms, function(y_nm) {
      d$y <- d[[y_nm]]
      suppressWarnings(suppressMessages(fit_gamm_callback(
        formula = y ~ s(x) + (1 | g) + (1 | h),
        projpred_formula_no_random = y ~ s(x),
        projpred_random = ~ (1 | g) + (1 | h), data = d,
        family = extend_family(gaussian()), weights = rep(1, nrow(d))
      )))
    })
  }
  # Several draws (subprd_gamm4_direct()) and one draw (repair_re.gamm4()):
  fits <- expect_shared_invariant(fit_gamm, info = "gamm4",
                                  versions = c("shared", "int"))
  expect_shared_invariant(function(d) fit_gamm(d, y_nms = "y1"),
                          info = "gamm4, 1 draw")
  for (vrsn in c("shared", "int")) {
    nds <- newdata_shared(dat_shared(vrsn), vrsn)
    for (nd_nm in names(nds)) {
      nd <- cbind(`(Intercept)` = 1, nds[[nd_nm]])
      expect_false(is.null(subprd_gamm4_direct(fits[[vrsn]], nd)),
                   info = paste0(vrsn, ", newdata: ", nd_nm))
    }
  }
})

test_that(paste(
  "the Gaussian fits of all draws at once predict for grouping variables",
  "that share level names"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  divmin_shared <- function(formula, cls) {
    function(d) {
      fits <- suppressWarnings(suppressMessages(divmin(
        formula = formula, data = d, family = extend_family(gaussian()),
        weights = rep(1, nrow(d)), projpred_var = matrix(1, nrow(d), 2),
        projpred_ws_aug = matrix(NA, nrow(d), 2), verbose_divmin = FALSE
      )))
      # (lme4 fits are S4 objects)
      expect_true(inherits(fits[[1]], cls), info = cls)
      fits
    }
  }
  # Random intercepts (fixed basis), smooth terms with random intercepts
  # (fixed basis) and group-level slopes (fits at one theta):
  expect_shared_invariant(
    divmin_shared(cbind(y1, y2) ~ x + (1 | g) + (1 | h), "projpred_mlvl"),
    info = "mlvl fixed", versions = c("shared", "int")
  )
  expect_shared_invariant(
    divmin_shared(cbind(y1, y2) ~ s(x) + (1 | g) + (1 | h),
                  "projpred_gamm_fixed"),
    info = "gamm fixed", versions = c("shared", "int")
  )
  fits_slp <- expect_shared_invariant(
    divmin_shared(cbind(y1, y2) ~ x + (1 | g) + (1 + x | h), "merMod"),
    info = "one theta", versions = c("shared", "int")
  )
  expect_false(is.null(attr(fits_slp$shared[[1]], "projpred_vc")))
})

test_that(paste(
  "clmm() submodels predict for grouping variables that share level names"
), {
  skip_if_not_installed("ordinal")
  fit_clmm <- function(d) {
    list(suppressWarnings(fit_cumul_mlvl(
      formula = y_ord ~ x + (1 | g) + (1 | h), data = d,
      family = list(link = "logit"), weights = rep(1, nrow(d)),
      mlvl_laplace = FALSE
    )))
  }
  expect_shared_invariant(fit_clmm, prd_fun = subprd_augdat, info = "clmm")
})

# The categorical augmented-data fits: projpred's PQL fit and mblogit(). The
# arguments in `...` go to fit_categ_mlvl().
fit_categ_shared <- function(d, ...) {
  P <- d$P
  d$P <- NULL
  d_aug <- d[rep(seq_len(nrow(d)), ncol(P)), ]
  d_aug$y <- factor(rep(colnames(P), each = nrow(d)))
  list(suppressWarnings(fit_categ_mlvl(
    formula = y ~ x + (1 | g) + (1 | h),
    projpred_formula_no_random = y ~ x,
    projpred_random = ~ (1 | g) + (1 | h), data = d_aug,
    family = list(link = "logit"), weights = as.vector(P), ...
  )))
}

test_that(paste(
  "categorical PQL submodels predict for grouping variables that share level",
  "names"
), {
  skip_if_not_installed("mclogit")
  withr::local_options(projpred.categ_mlvl_mblogit = FALSE)
  expect_shared_invariant(fit_categ_shared, prd_fun = subprd_augdat,
                          info = "PQL")
})

test_that(paste(
  "mblogit() submodels predict for grouping variables that share level names"
), {
  skip_on_cran()
  skip_if_not_installed("mclogit")
  withr::local_options(projpred.categ_mlvl_mblogit = TRUE)
  # The predictions must agree for any fit, so 2 iterations of mblogit() are
  # sufficient (the fit to convergence takes much longer):
  expect_shared_invariant(function(d) fit_categ_shared(d, maxit = 2),
                          prd_fun = subprd_augdat, info = "mblogit")
})

test_that("re_row_groups() gives the grouping variable of each row", {
  lvls <- list(g = c("1", "2", "3"), h = c("1", "2"))
  # Two terms with shared level names, the second with two coefficients:
  rnms <- c("1", "2", "3", "1", "1", "2", "2")
  expect_identical(
    re_row_groups(rnms, grps = c("g", "h"), lvls = lvls,
                  ncs = list(1L, c(1L, 2L))),
    c("g", "g", "g", "h", "h", "h", "h")
  )
  # One level: the first number of coefficients that agrees with the first
  # rows does not agree with the other rows:
  expect_identical(
    re_row_groups(c("1", "1", "1", "2"), grps = c("g", "g", "h"),
                  lvls = list(g = "1", h = c("1", "2")),
                  ncs = list(c(2L, 1L), c(2L, 1L), 1L)),
    c("g", "g", "h", "h")
  )
  # Rows that do not agree with the terms:
  expect_error(
    re_row_groups(rnms, grps = c("g", "h"), lvls = lvls, ncs = list(1L, 1L)),
    "Unexpected rows"
  )
  expect_error(
    re_row_groups(rnms[-7], grps = c("g", "h"), lvls = lvls,
                  ncs = list(1L, 2L)),
    "Unexpected rows"
  )
  # Combinations that agree with the rows but give different grouping
  # variables:
  expect_error(
    re_row_groups(c("1", "1"), grps = c("g", "h"),
                  lvls = list(g = "1", h = "1"),
                  ncs = list(c(0L, 1L), c(1L, 2L))),
    "cannot find the grouping variable of each row"
  )
})

# Two terms with different numbers of coefficients for each of `g` and `h`.
# With all coefficient numbers of a grouping variable possible, the rows of
# new data with one level "1" of both have several splits.
fml_2x2 <- y1 ~ x + (1 | g) + (0 + x + z | g) + (1 | h) + (0 + x + z | h)
fit_2x2 <- function(d) {
  suppressMessages(lme4::lmer(
    fml_2x2, data = d, control = lme4::lmerControl(calc.derivs = FALSE)
  ))
}
# New data from the codes `gi` and `hi`:
nd_codes <- function(d, version, gi, hi) {
  nd <- d[rep(1, length(hi)), ]
  nd$gi <- gi
  nd$hi <- hi
  shared_codes(nd, version)
}

test_that(paste(
  "lme4 submodels with two terms of each grouping variable predict for",
  "shared level names in one-row new data and in another order of the terms"
), {
  skip_on_cran()
  vrsns <- c("prefix", "shared")
  dats <- lapply(setNames(nm = vrsns), dat_shared)
  fits <- lapply(dats, fit_2x2)
  # One row with level 1 of `g` and `h` (existing levels; the order of the
  # terms of the fit), and one level of `g` with two levels of `h` (the
  # reverse order of the terms):
  nd_args <- list(one_row = list(gi = 1L, hi = 1L),
                  reord = list(gi = 1L, hi = c(1L, 2L)),
                  reord_new = list(gi = 8L, hi = c(1L, 8L)))
  for (nd_nm in names(nd_args)) {
    nds <- lapply(setNames(nm = vrsns), function(vrsn) {
      do.call(nd_codes, c(list(dats[[vrsn]], vrsn), nd_args[[nd_nm]]))
    })
    re_new <- lme4::mkNewReTrms(
      fits$shared, newdata = nds$shared,
      re.form = ("lme4" %:::% "reOnly")(formula(fits$shared)),
      allow.new.levels = TRUE
    )
    n_h <- length(nd_args[[nd_nm]]$hi)
    grps_exp <- if (nd_nm == "one_row") {
      rep(c("g", "h"), each = 3)
    } else {
      rep(c("h", "g"), c(3 * n_h, 3))
    }
    expect_identical(re_row_groups_mer(re_new, fits$shared), grps_exp,
                     info = nd_nm)
    if (nd_nm != "reord_new") {
      # The fast path and predict.merMod():
      prd_direct <- subprd_mer_direct(list(fits$shared), nds$shared)
      expect_identical(is.null(prd_direct), nd_nm == "reord", info = nd_nm)
      expect_equal(
        unname(drop(subprd(list(fits$shared), nds$shared))),
        unname(predict(fits$shared, newdata = nds$shared, re.form = NULL)),
        tolerance = 1e-12, info = nd_nm
      )
    }
    # The same predictions as for disjoint level names, also with draws:
    for (pred_new in c(FALSE, TRUE)) {
      prds <- lapply(vrsns, function(vrsn) {
        withr::with_options(list(projpred.mlvl_pred_new = pred_new), {
          withr::with_seed(11, subprd(list(fits[[vrsn]]), nds[[vrsn]]))
        })
      })
      expect_equal(unname(prds[[2]]), unname(prds[[1]]), tolerance = 1e-10,
                   info = paste0(nd_nm, ", pred_new: ", pred_new))
    }
  }
  # Without the indices of the terms, the rows of the one-row new data have
  # several splits:
  nd_one <- nd_codes(dats$shared, "shared", gi = 1L, hi = 1L)
  with_mocked_bindings(
    expect_error(repair_re(fits$shared, newdata = nd_one),
                 "cannot find the grouping variable of each row"),
    re_newdata_term_k = function(...) NULL
  )
})

test_that(paste(
  "varsel() and cv_varsel() with K-fold CV and new group levels give the same",
  "results for grouping variables that share level names"
), {
  skip_on_cran()
  # The only submodel with both grouping variables is the full model, so it is
  # projected:
  withr::local_options(projpred.full_size_ref = FALSE)
  S <- 10
  withr::local_seed(4)
  draws <- list(beta = rbind(rnorm(S, -0.2, 0.1), rnorm(S, 0.7, 0.1)),
                bg = matrix(rnorm(9 * S, sd = 0.8), 9, S),
                bh = matrix(rnorm(8 * S, sd = 0.6), 8, S))
  ref_predfun <- function(fit, newdata = NULL) {
    if (is.null(newdata)) newdata <- fit$data
    cbind(1, newdata$x) %*% fit$beta + fit$bg[newdata$gi, , drop = FALSE] +
      fit$bh[newdata$hi, , drop = FALSE]
  }
  res <- lapply(c(shared = "shared", prefix = "prefix"), function(vrsn) {
    d <- dat_shared(vrsn, n = 80)
    d$y <- d$y_bern
    d$P <- NULL
    # Bernoulli submodels with random intercepts use projpred's Laplace fit:
    init_shared <- function(fit, called_from_cvrefbuilder = FALSE) {
      init_refmodel(
        fit, data = fit$data, formula = y ~ x + (1 | g) + (1 | h),
        family = binomial(), ref_predfun = ref_predfun,
        cvfun = function(folds) {
          lapply(seq_len(max(folds)), function(k) {
            c(fit[c("beta", "bg", "bh")], list(data = fit$data[folds != k, ]))
          })
        },
        cvrefbuilder = function(cvfit) {
          init_shared(cvfit, called_from_cvrefbuilder = TRUE)
        },
        called_from_cvrefbuilder = called_from_cvrefbuilder
      )
    }
    ref <- suppressWarnings(init_shared(c(draws, list(data = d))))
    vs <- suppressWarnings(suppressMessages(varsel(
      ref, method = "forward", nclusters = 2, ndraws_pred = 4, nterms_max = 3,
      seed = 5, verbose = FALSE
    )))
    # The folds by `g`: the test data of each fold have only new levels of `g`:
    folds <- ifelse(d$gi <= 4, 1L, 2L)
    cvvs <- suppressWarnings(suppressMessages(cv_varsel(
      ref, cv_method = "kfold",
      cvfits = structure(ref$cvfun(folds), folds = folds), method = "forward",
      nclusters = 2, ndraws_pred = 4, nterms_max = 3, seed = 5, verbose = FALSE
    )))
    list(vs = vs, cvvs = cvvs)
  })
  for (nm in c("vs", "cvvs")) {
    smmry_shrd <- summary(res$shared[[nm]])$perf_sub
    smmry_pref <- summary(res$prefix[[nm]])$perf_sub
    expect_identical(smmry_shrd$ranking_fulldata, smmry_pref$ranking_fulldata,
                     info = nm)
    expect_equal(smmry_shrd$elpd, smmry_pref$elpd, tolerance = 1e-10,
                 info = nm)
    expect_true(all(is.finite(smmry_shrd$elpd)), info = nm)
  }
})
