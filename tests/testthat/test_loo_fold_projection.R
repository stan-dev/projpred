# A Gaussian reference model with fixed draws and more predictors than
# observations, so that submodels with at least n - 1 terms can interpolate
# the reference predictions at the observations used in the projection.
cre_ref_interp <- function(n = 8, p = 9, S = 20) {
  set.seed(5309)
  x <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  dat <- data.frame(y = x[, 1] + rnorm(n), x)
  beta <- matrix(rnorm((p + 1) * S, sd = 0.3), p + 1, S)
  beta[2, ] <- beta[2, ] + 1
  ref_predfun <- function(fit, newdata = NULL) {
    if (is.null(newdata)) newdata <- dat
    cbind(1, as.matrix(newdata[, colnames(x), drop = FALSE])) %*% fit$beta
  }
  ref <- init_refmodel(
    object = list(beta = beta), data = dat,
    formula = reformulate(colnames(x), response = "y"), family = gaussian(),
    ref_predfun = ref_predfun, dis = rep(1, S)
  )
  list(ref = ref, n = n, p = p, S = S)
}

test_that(paste(
  "cv_varsel() with LOO and `validate_search = TRUE` does not use the",
  "left-out observation in the projections of its fold"
), {
  skip_on_cran()
  # The default option `projpred.full_size_ref` avoids the projection onto
  # the full model (see test_full_size_ref.R):
  withr::local_options(projpred.full_size_ref = FALSE)
  r <- cre_ref_interp()
  cvvs <- suppressWarnings(cv_varsel(
    r$ref, cv_method = "LOO", validate_search = TRUE, method = "forward",
    nterms_max = r$p, nclusters = NULL, ndraws = 5, ndraws_pred = r$S,
    refit_prj = TRUE, seed = 1, verbose = FALSE
  ))
  lppd <- sapply(cvvs$summaries$sub, `[[`, "lppd")
  expect_equal(dim(lppd), c(r$n, r$p + 1))
  # Columns `r$n` to `r$p + 1` are the sizes n - 1 to p. If the left-out
  # observation were used in the fold projections, these submodels would
  # interpolate the reference predictions at it, and their fold lppd would be
  # the same for all these sizes.
  sizes_interp <- seq(r$n, r$p + 1L)
  spread <- apply(lppd[, sizes_interp, drop = FALSE], 1, function(z) diff(range(z)))
  expect_gt(max(spread), 1e-2)
})

test_that(paste(
  "an observation with weight 0 does not affect the projection (all model",
  "types, families and projection types of the test setups)"
), {
  skip_if_not(run_prj)
  # Changes the reference target of observation `i` in a way that changes the
  # projection if the observation has a positive weight. The target is
  # `p_ref$mu` or, if the fits use the offsets (see proj_offs_fit()),
  # `p_ref$mu_offs`; both are changed:
  change_target <- function(p_ref, refm, i) {
    fam <- refm$family
    for (el in c("mu", "mu_offs")) {
      mu <- p_ref[[el]]
      if (fam$for_augdat) {
        # Reverse the order of the category probabilities of observation `i`:
        n <- refm$nobs
        idx <- i + n * (seq_len(nrow(mu) / n) - 1L)
        mu[idx, ] <- mu[rev(idx), ]
      } else if (fam$for_latent || fam$family %in% c("gaussian", "Student_t")) {
        mu[i, ] <- mu[i, ] + 5
      } else if (fam$family == "binomial") {
        mu[i, ] <- 1 - mu[i, ]
      } else {
        mu[i, ] <- 3 * mu[i, ] + 1
      }
      p_ref[[el]] <- mu
    }
    p_ref
  }
  # One linear term and, depending on the model type, one group-level term
  # and one smooth term, so that each submodel fitter is used:
  terms_case <- function(refm) {
    trms <- setdiff(split_formula(refm$formula, data = refm$fetch_data()), "1")
    trms <- trms[!grepl("\\+", trms)]
    is_grp <- grepl("\\|", trms)
    is_smooth <- grepl("^s\\(", trms)
    c(trms[!is_grp & !is_smooth][1], trms[is_grp][1], trms[is_smooth][1])[
      c(TRUE, any(is_grp), any(is_smooth))
    ]
  }
  # One test setup per combination of model type, family, projection type and
  # observation weights:
  case_key <- function(tstsetup) {
    refm <- get_ref(tstsetup)
    mod_nm <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", tstsetup)
    paste(mod_nm, refm$family$family, refm$family$for_latent,
          refm$family$for_augdat, any(refm$wobs != 1))
  }
  # The augmented-data projection supports only these families:
  is_projectable <- function(tstsetup) {
    fam <- get_ref(tstsetup)$family
    !fam$for_augdat ||
      fam$family %in% c("cumulative", "cumulative_rstanarm", "categorical")
  }
  tstsetups <- kept_tst("ref", names(args_ref))
  keys <- vapply(tstsetups, case_key, character(1))
  tstsetups <- tstsetups[!duplicated(keys)]
  tstsetups <- Filter(is_projectable, tstsetups)
  expect_gt(length(tstsetups), 5)
  for (tstsetup in tstsetups) {
    refm <- get_ref(tstsetup)
    trms <- terms_case(refm)
    p_ref <- get_refdist(refm, ndraws = 3)
    p_ref_chg <- change_target(p_ref, refm, i = 1)
    refm_w0 <- refm
    refm_w0$wobs[1] <- 0
    # The same with other predictor values of observation 1 (in the training
    # data of the projection only):
    refm_w0_x <- refm_w0
    refm_w0_x$fetch_data <- function(obs = NULL) {
      dat <- refm_w0$fetch_data(obs = obs)
      if (is.null(obs)) {
        trms_ref <- delete.response(terms(refm$formula))
        offs_vars <- unlist(lapply(attr(trms_ref, "offset"), function(i) {
          all.vars(attr(trms_ref, "variables")[[i + 1L]])
        }))
        x_nms <- setdiff(intersect(all.vars(trms_ref), names(dat)), offs_vars)
        x_nms <- x_nms[vapply(dat[x_nms], is.numeric, logical(1))]
        dat[1, x_nms] <- dat[1, x_nms] + 3
      }
      dat
    }
    is_mlvl_add <- any(grepl("\\||^s\\(", trms))
    # The predictions of the submodel fits for the training data:
    prd <- function(p, r) {
      outdmin <- suppressWarnings(suppressMessages(proj_to_submodl(
        predictor_terms = trms, p_ref = p, refmodel = r, verbose = FALSE
      )$outdmin))
      unclass(refm$mu_fun(outdmin, offset = refm$offset))
    }
    # Additive submodels without group-level terms can get the fits on the fixed
    # basis, which use the predictor values of all rows for the smooth bases.
    # For them, `w0_x` is checked with the fits of mgcv::gam(); the fits on the
    # fixed basis are checked with `w0_chg` only:
    is_fixed_basis <- any(grepl("^s\\(", trms)) && !any(grepl("\\|", trms))
    prd_w0_x <- function() {
      if (is_fixed_basis) {
        withr::local_options(projpred.smooth_fixed_basis = FALSE)
        return(list(w0_x = prd(p_ref, refm_w0_x), w0 = prd(p_ref, refm_w0)))
      }
      list(w0_x = prd(p_ref, refm_w0_x), w0 = NULL)
    }
    # An error in one setup is a failure for that setup only:
    res <- tryCatch(
      list(w0_chg = prd(p_ref_chg, refm_w0), w0 = prd(p_ref, refm_w0),
           w1_chg = prd(p_ref_chg, refm), w1 = prd(p_ref, refm),
           w0x = if (is_mlvl_add) prd_w0_x()),
      error = function(e) conditionMessage(e)
    )
    if (is.character(res)) {
      if (grepl("\\.gamm\\.", tstsetup) && is_gamm_getvb_msg(res)) {
        next
      }
      expect_true(FALSE, label = paste(tstsetup, "error:", res))
      next
    }
    # With weight 0, the changed target of observation 1 does not matter:
    expect_equal(res$w0_chg, res$w0, tolerance = 1e-5, info = tstsetup)
    # The multilevel fitters and mgcv::gam() get the data without the rows with
    # weight 0, so the predictor values of observation 1 must not matter
    # either:
    if (is_mlvl_add) {
      expect_equal(res$w0x$w0_x, res$w0x$w0 %||% res$w0, tolerance = 1e-5,
                   info = tstsetup)
    }
    # With its original weight, it does:
    expect_gt(max(abs(res$w1_chg - res$w1)), 1e-4, label = tstsetup)
  }
})

test_that(paste(
  "the submodel fits predict a factor level that only an observation with",
  "weight 0 has as the reference level"
), {
  skip_on_cran()
  # The gam() fits (the fits on the fixed basis are checked below):
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  set.seed(4)
  n <- 40
  dat <- data.frame(x = rnorm(n), g = factor(rep(paste0("g", 1:5), 8)),
                    xc = factor(c(rep(c("a", "b"), length.out = n - 1), "r")))
  # Group-level intercepts and slopes of `xc`, so that the fits of
  # `(1 + xc | g)` are not singular. For a singular fit, getVb() of gamm4 can
  # stop with "D[i,i] is negative" (in mgcv::mchol()) on some platforms.
  b0 <- rnorm(5, sd = 1.5)
  b1 <- rnorm(5, sd = 1.5)
  eta <- dat$x + b0[dat$g] + b1[dat$g] * (dat$xc == "b")
  for (s in 1:2) dat[[paste0(".y.", s)]] <- eta + rnorm(n)
  dat_fit <- droplevels(dat[-n, ])
  for (s in 1:2) {
    dat_fit$y <- dat_fit[[paste0(".y.", s)]]
    expect_false(lme4::isSingular(suppressMessages(
      lme4::lmer(y ~ x + (1 + xc | g), data = dat_fit)
    )), info = paste("draw", s))
  }
  # Observation n is the only one with level "r", and it has weight 0:
  wobs <- c(rep(1, n - 1), 0)
  dat_ref <- dat
  dat_ref$xc[n] <- "a"
  dat_ref$xc <- droplevels(dat_ref$xc)
  divmin_w0 <- function(fml, data = dat) {
    suppressWarnings(divmin(
      formula = fml, data = data, family = extend_family(gaussian()),
      weights = wobs, projpred_var = matrix(NA, n, 2),
      projpred_ws_aug = matrix(NA, n, 2), verbose_divmin = FALSE
    ))
  }
  # Also for a factor only in a group-level term (lme4::mkNewReTrms() stops
  # for a level that the fit does not know), with lmer() and gamm4():
  fmls <- list(glmm = cbind(.y.1, .y.2) ~ x + xc + (1 | g),
               gam = cbind(.y.1, .y.2) ~ s(x) + xc,
               glmm_re = cbind(.y.1, .y.2) ~ x + (1 + xc | g),
               gamm_re = cbind(.y.1, .y.2) ~ s(x) + (1 + xc | g))
  for (nm in names(fmls)) {
    fits <- divmin_w0(fmls[[nm]])
    expect_identical(attr(fits, "projpred_lost_lvls"),
                     list(xc = list(lost = "r", ref = "a")), info = nm)
    prd <- subprd(fits, recode_lost_levels(
      dat, attr(fits, "projpred_lost_lvls")
    ))
    expect_identical(prd, subprd(fits, dat_ref), info = nm)
  }
  # With sum contrasts in the data: drop_lost_levels() removes them, so the fit
  # and the prediction (without the `contrasts` attributes, as in `mu_fun()`)
  # use the default contrasts:
  dat_sum <- dat
  contrasts(dat_sum$xc) <- contr.sum(3)
  for (nm in c("glmm_re", "gamm_re")) {
    fits <- divmin_w0(fmls[[nm]], data = dat_sum)
    expect_identical(attr(fits, "projpred_lost_lvls"),
                     list(xc = list(lost = "r", ref = "a")), info = nm)
    prd <- subprd(fits, recode_lost_levels(
      strip_contrasts(dat_sum), attr(fits, "projpred_lost_lvls")
    ))
    expect_identical(prd, subprd(fits, dat_ref), info = nm)
    expect_equal(prd, subprd(divmin_w0(fmls[[nm]]), dat_ref), info = nm)
  }
  # The fits on the fixed basis recode the lost level in the same way, also
  # with sum contrasts:
  options(projpred.smooth_fixed_basis = TRUE)
  prd_fixed <- list()
  for (dat_crr in list(dat, dat_sum)) {
    fits_fixed <- divmin_w0(fmls$gam, data = dat_crr)
    expect_s3_class(fits_fixed[[1]], "subfit_smooth")
    expect_identical(attr(fits_fixed, "projpred_lost_lvls"),
                     list(xc = list(lost = "r", ref = "a")))
    prd <- subprd(fits_fixed, recode_lost_levels(
      strip_contrasts(dat_crr), attr(fits_fixed, "projpred_lost_lvls")
    ))
    expect_equal(prd, subprd(fits_fixed, dat_ref), tolerance = 1e-12)
    prd_fixed <- c(prd_fixed, list(prd))
  }
  # Without the lost level, the contrasts are those of the default; the fits
  # differ only by the ridge (which depends on the coding of the columns):
  expect_equal(prd_fixed[[2]], prd_fixed[[1]], tolerance = 1e-4)
  options(projpred.smooth_fixed_basis = FALSE)
  # Augmented-data projection (rows: the observations within the response
  # categories):
  ncat <- 3
  lv <- paste0("c", seq_len(ncat))
  dat_aug <- dat[rep(seq_len(n), ncat), ]
  ws_aug <- matrix(runif(n * ncat * 2), ncol = 2)
  for (fam_nm in c("cumulative", "categorical")) {
    if (fam_nm == "cumulative") {
      skip_if_not_installed("ordinal")
    } else {
      skip_if_not_installed("mclogit")
    }
    dat_aug$y <- factor(rep(lv, each = n), levels = lv,
                        ordered = fam_nm == "cumulative")
    fam <- structure(list(family = fam_nm, link = "logit"), class = "family")
    # With and without group-level terms (clmm() or polr(), mblogit() or
    # multinom()), and for clmm() with `xc` only in a group-level term:
    fmls_aug <- list(y ~ x + xc + (1 | g), y ~ x + xc)
    if (fam_nm == "cumulative") {
      fmls_aug <- c(fmls_aug, list(y ~ x + (1 + xc | g)))
    }
    for (fml in fmls_aug) {
      info_txt <- paste(fam_nm, deparse(fml))
      fits <- suppressWarnings(divmin_augdat(
        formula = fml, data = dat_aug, family = fam,
        weights = wobs, projpred_var = matrix(NA, n * ncat, 2),
        projpred_ws_aug = ws_aug, verbose_divmin = FALSE
      ))
      expect_identical(attr(fits, "projpred_lost_lvls"),
                       list(xc = list(lost = "r", ref = "a")), info = info_txt)
      prd <- subprd_augdat(fits, recode_lost_levels(
        dat, attr(fits, "projpred_lost_lvls")
      ))
      expect_identical(prd, subprd_augdat(fits, dat_ref), info = info_txt)
    }
  }
  # Other factor-like predictors: a lost first level, a character variable and
  # a numeric variable inside factor():
  dat2 <- dat
  dat2$xf <- factor(c(rep(c("a", "b"), length.out = n - 1), "r"),
                    levels = c("r", "a", "b"))
  dat2$xs <- c(rep(c("u", "v"), length.out = n - 1), "w")
  dat2$z <- c(rep(1:3, length.out = n - 1), 9)
  fits2 <- suppressWarnings(divmin(
    formula = cbind(.y.1, .y.2) ~ x + xf + xs + factor(z) + (1 | g),
    data = dat2, family = extend_family(gaussian()), weights = wobs,
    projpred_var = matrix(NA, n, 2), projpred_ws_aug = matrix(NA, n, 2),
    verbose_divmin = FALSE
  ))
  expect_identical(attr(fits2, "projpred_lost_lvls"), list(
    xf = list(lost = "r", ref = "a"), xs = list(lost = "w", ref = "u"),
    z = list(lost = 9, ref = 1)
  ))
  dat2_ref <- dat2
  dat2_ref$xf[n] <- "a"
  dat2_ref$xf <- droplevels(dat2_ref$xf)
  dat2_ref$xs[n] <- "u"
  dat2_ref$z[n] <- 1
  expect_identical(
    subprd(fits2, recode_lost_levels(dat2, attr(fits2, "projpred_lost_lvls"))),
    subprd(fits2, dat2_ref)
  )
  # A grouping factor is not recoded, also if it is a fixed-effect predictor:
  # its lost level is a new group.
  dat3 <- dat
  dat3$g <- factor(c(as.character(dat$g[-n]), "g9"))
  expect_null(lost_levels(dat3, keep = wobs != 0,
                          formula = .y.1 ~ x + g + (1 | g)))
  # A numeric variable inside factor() in a group-level term:
  expect_identical(lost_levels(dat2, keep = wobs != 0,
                               formula = .y.1 ~ x + (1 + factor(z) | g)),
                   list(z = list(lost = 9, ref = 1)))
  # Through proj_to_submodl() and the `mu_fun()` of a reference model:
  n_drws <- 4
  dat_r <- dat[, c("x", "g", "xc")]
  dat_r$y <- dat$.y.1
  refm <- suppressWarnings(init_refmodel(
    object = list(beta = rnorm(n_drws, 1, 0.1)), data = dat_r,
    formula = y ~ x + xc + (1 | g), family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      outer((newdata %||% dat_r)$x, fit$beta)
    },
    dis = rep(1, n_drws)
  ))
  refm$wobs[n] <- 0
  submodl <- suppressWarnings(proj_to_submodl(
    predictor_terms = c("x", "xc", "(1 | g)"),
    p_ref = get_refdist(refm, ndraws = 2), refmodel = refm, verbose = FALSE
  ))
  expect_identical(attr(submodl$outdmin, "projpred_lost_lvls"),
                   list(xc = list(lost = "r", ref = "a")))
  dat_r_ref <- dat_r
  dat_r_ref$xc[n] <- "a"
  dat_r_ref$xc <- droplevels(dat_r_ref$xc)
  expect_equal(refm$mu_fun(submodl$outdmin),
               refm$mu_fun(submodl$outdmin, newdata = dat_r_ref))
  # The same with `xc` only in a group-level term:
  refm_re <- suppressWarnings(init_refmodel(
    object = list(beta = rnorm(n_drws, 1, 0.1)), data = dat_r,
    formula = y ~ x + (1 + xc | g), family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      outer((newdata %||% dat_r)$x, fit$beta)
    },
    dis = rep(1, n_drws)
  ))
  refm_re$wobs[n] <- 0
  submodl_re <- suppressWarnings(proj_to_submodl(
    predictor_terms = c("x", "(1 | g)", "(xc | g)"),
    p_ref = get_refdist(refm_re, ndraws = 2), refmodel = refm_re,
    verbose = FALSE
  ))
  expect_identical(attr(submodl_re$outdmin, "projpred_lost_lvls"),
                   list(xc = list(lost = "r", ref = "a")))
  expect_equal(refm_re$mu_fun(submodl_re$outdmin, obs = n),
               refm_re$mu_fun(submodl_re$outdmin, newdata = dat_r_ref[n, ]))
  # No level is lost if observation n has a positive weight:
  wobs[n] <- 1
  expect_null(attr(divmin_w0(fmls$glmm), "projpred_lost_lvls"))
})

test_that(paste(
  "GLM submodels and the LOO CV with validated search handle a factor level",
  "that only the observation with weight 0 has"
), {
  skip_on_cran()
  set.seed(4)
  n <- 30
  wobs <- c(rep(1, n - 1), 0)
  # Factor `xc` with levels `lv`; only observation n has level `lv_n`:
  make_dat <- function(lv, lv_n) {
    xc <- factor(c(rep(setdiff(lv, lv_n), length.out = n - 1), lv_n),
                 levels = lv)
    dat <- data.frame(x = rnorm(n), xc = xc)
    eff <- c(a = 0, b = 1, c = -1)[as.character(xc)]
    for (s in 1:2) dat[[paste0(".y.", s)]] <- dat$x + eff + rnorm(n, sd = 0.3)
    dat
  }
  fit_w0 <- function(dat) {
    suppressWarnings(divmin(
      formula = cbind(.y.1, .y.2) ~ x + xc, data = dat,
      family = extend_family(gaussian()), weights = wobs,
      projpred_var = matrix(NA, n, 2), projpred_ws_aug = matrix(NA, n, 2),
      verbose_divmin = FALSE
    ))
  }
  prd_n <- function(fits, dat, lvl = NULL) {
    if (!is.null(lvl)) dat$xc[n] <- lvl
    subprd(fits, dat)[n, ]
  }
  dats <- list(A = make_dat(c("a", "b", "c"), "c"),
               B = make_dat(c("a", "b", "c"), "a"),
               B2 = make_dat(c("a", "b"), "a"))
  fits <- lapply(dats, fit_w0)
  # The GLM fitter keeps the rows with weight 0:
  for (nm in names(fits)) {
    expect_null(attr(fits[[nm]], "projpred_lost_lvls"), info = nm)
  }
  # A lost level other than the reference level gets the coefficient 0, so its
  # prediction is the one for the reference level:
  expect_equal(prd_n(fits$A, dats$A), prd_n(fits$A, dats$A, "a"))
  # A lost reference level gets the midpoint of the two other levels, or the
  # prediction for the only other level:
  expect_equal(prd_n(fits$B, dats$B),
               (prd_n(fits$B, dats$B, "b") + prd_n(fits$B, dats$B, "c")) / 2,
               tolerance = 1e-6)
  expect_equal(prd_n(fits$B2, dats$B2), prd_n(fits$B2, dats$B2, "b"))
  # cv_varsel() with validated LOO must give the same results with and without
  # the cross-product computations. In the fold of observation n, the
  # cross-product evaluation applies only in case B. In cases A and B2, a dummy
  # column is constant over the rows with positive weight. Count the
  # cross-product evaluations of this fold:
  calls <- new.env()
  calls$n <- 0L
  ns <- asNamespace("projpred")
  suppressMessages(trace(
    "perf_eval_gauss", where = ns, print = FALSE,
    exit = bquote(if (!is.null(returnValue(NULL)) &&
                      isTRUE(all(indices_test == .(n)))) {
      assign("n", get("n", envir = .(calls)) + 1L, envir = .(calls))
    })
  ))
  on.exit(suppressMessages(untrace("perf_eval_gauss", where = ns)),
          add = TRUE)
  n_crossprod_exp <- c(A = 0L, B = 1L, B2 = 0L)
  S <- 20
  for (nm in names(dats)) {
    dat_r <- data.frame(y = dats[[nm]]$.y.1, x = dats[[nm]]$x,
                        xc = dats[[nm]]$xc)
    mm <- model.matrix(~ x + xc, dat_r)
    beta <- qr.solve(mm, dat_r$y) +
      matrix(rnorm(ncol(mm) * S, sd = 0.05), ncol(mm))
    refm <- suppressWarnings(init_refmodel(
      object = list(beta = beta), data = dat_r, formula = y ~ x + xc,
      family = gaussian(),
      ref_predfun = function(fit, newdata = NULL) {
        model.matrix(~ x + xc, newdata %||% dat_r) %*% fit$beta
      },
      dis = rep(0.3, S)
    ))
    args_cv <- list(refm, cv_method = "LOO", validate_search = TRUE,
                    method = "forward", nclusters = 3, ndraws_pred = S,
                    seed = 5, verbose = FALSE)
    calls$n <- 0L
    cv_cp <- suppressWarnings(do.call(cv_varsel, args_cv))
    expect_identical(calls$n, n_crossprod_exp[[nm]], info = nm)
    opts_old <- options(projpred.search_gauss_crossprod = FALSE)
    on.exit(options(opts_old), add = TRUE)
    cv_dw <- suppressWarnings(do.call(cv_varsel, args_cv))
    options(opts_old)
    expect_identical(ranking(cv_cp), ranking(cv_dw), info = nm)
    expect_equal(performances(cv_cp, deltas = FALSE),
                 performances(cv_dw, deltas = FALSE), tolerance = 1e-6,
                 info = nm)
  }
})

test_that(paste(
  "cv_varsel() with LOO and validated search works if the PSIS weights of",
  "all draws of a cluster underflow to 0"
), {
  skip_on_cran()
  withr::local_seed(5311)
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  n <- 30
  S <- 40
  x <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  dat <- data.frame(x)
  dat$y_pois <- rpois(n, exp(0.5 + 0.5 * x[, 1]))
  dat$y_gauss <- 0.5 + 0.5 * x[, 1] + rnorm(n)
  beta <- rbind(rnorm(S, 0.5, 0.1), rnorm(S, 0.5, 0.1),
                matrix(rnorm(2 * S, 0, 0.1), 2, S))
  # Draws 1 to 4 predict a huge mean for observation 1. If observation 1 is
  # left out, the PSIS weights of all other draws underflow to 0, so the
  # clusters (or thinned draws) without draws 1 to 4 get weight sum 0:
  eta_obs1 <- c(poisson = 20, gaussian = 1e4)
  refs <- lapply(c(poisson = "poisson", gaussian = "gaussian"), function(fam) {
    ref_predfun <- function(fit, newdata = NULL) {
      nd <- if (is.null(newdata)) dat else newdata
      eta <- cbind(1, as.matrix(nd[, colnames(x)])) %*% fit$beta
      if (is.null(newdata)) {
        eta[1, 1:4] <- eta_obs1[[fam]]
      }
      eta
    }
    y_nm <- c(poisson = "y_pois", gaussian = "y_gauss")[[fam]]
    init_refmodel(object = list(beta = beta), data = dat,
                  formula = reformulate(colnames(x), response = y_nm),
                  family = get(fam)(), ref_predfun = ref_predfun,
                  dis = if (fam == "gaussian") rep(1, S))
  })
  # The extreme draws give the expected warnings about the Pareto k values and
  # about the weight perturbation:
  muffle_expected <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      if (grepl("Pareto|weight perturbation", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    })
  }
  # Counts the calls of get_p_clust() that give a projected draw (or cluster)
  # with weight 0, to show that the case occurs:
  zero_calls <- new.env()
  ns <- asNamespace("projpred")
  withr::defer(suppressMessages(untrace("get_p_clust", where = ns)))
  suppressMessages(trace(
    "get_p_clust", where = ns, print = FALSE,
    exit = bquote(if (any(returnValue()$wdraws_prj == 0, na.rm = TRUE)) {
      assign("n", get("n", envir = .(zero_calls)) + 1L,
             envir = .(zero_calls))
    })
  ))
  args_draws <- list(clusters = list(nclusters = 5, nclusters_pred = 5),
                     thinned = list(ndraws = S, nclusters = NULL,
                                    ndraws_pred = S))
  for (fam in names(refs)) {
    for (case_name in names(args_draws)) {
      info <- paste(fam, case_name)
      zero_calls$n <- 0L
      cvvs <- muffle_expected(do.call(cv_varsel, c(
        list(refs[[fam]], cv_method = "LOO", validate_search = TRUE,
             nterms_max = 2, seed = 1, verbose = FALSE),
        args_draws[[case_name]]
      )))
      expect_s3_class(cvvs, "vsel")
      expect_gt(zero_calls$n, 0L, label = info)
      lppd <- sapply(cvvs$summaries$sub, `[[`, "lppd")
      expect_all_true_tst(is.finite(lppd), info = info)
    }
  }
})
