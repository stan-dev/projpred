# get_refmodel() ----------------------------------------------------------

test_that("`object` of class `stanreg` or `brmsfit` works", {
  skip_if_no_setups(args_ref)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    tstsetup_fit <- args_ref[[tstsetup]]$tstsetup_fit
    with_spclformul_crr <- grepl("\\.spclformul", tstsetup)
    if (args_ref[[tstsetup]]$fam_nm == "binom" ||
        grepl("\\.with_wobs", tstsetup)) {
      wobs_expected_crr <- wobs_tst
    } else {
      wobs_expected_crr <- rep(1, nobsv)
    }
    if (grepl("\\.with_offs", tstsetup)) {
      offs_expected_crr <- offs_tst
    } else {
      offs_expected_crr <- rep(0, nobsv)
    }
    if (args_ref[[tstsetup]]$prj_nm == "latent") {
      fam_orig_expected <- f_gauss
    } else if (args_ref[[tstsetup]]$pkg_nm == "brms" &&
               args_ref[[tstsetup]]$fam_nm %in% fam_nms_aug) {
      fam_orig_expected <- eval(args_fit[[tstsetup_fit]]$family)
    } else {
      if (args_ref[[tstsetup]]$pkg_nm == "rstanarm" &&
          args_ref[[tstsetup]]$fam_nm == "cumul") {
        f_cumul <- get_f_cumul()
      }
      fam_orig_expected <- get(paste0("f_", args_fit[[tstsetup_fit]]$fam_nm))
    }
    refmodel_tester(
      get_ref(tstsetup),
      pkg_nm = args_ref[[tstsetup]]$pkg_nm,
      fit_expected = get_fit(tstsetup_fit),
      with_spclformul = with_spclformul_crr,
      wobs_expected = wobs_expected_crr,
      offs_expected = offs_expected_crr,
      fam_orig = fam_orig_expected,
      mod_nm = args_ref[[tstsetup]]$mod_nm,
      fam_nm = args_ref[[tstsetup]]$fam_nm,
      augdat_expected = args_ref[[tstsetup]]$prj_nm == "augdat",
      latent_expected = args_ref[[tstsetup]]$prj_nm == "latent",
      info_str = tstsetup
    )
  }
})

test_that("missing `data` fails", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  fit_nodata <- suppressWarnings(rstanarm::stan_glm(
    dat$y_glm_gauss ~ dat$xco.1 + dat$xco.2 + dat$xco.3 +
      dat$xca.1 + dat$xca.2 + offset(dat$offs_col),
    family = f_gauss,
    weights = dat$wobs_col,
    chains = chains_tst, seed = seed_fit, iter = iter_tst, QR = TRUE,
    refresh = 0
  ))
  expect_error(
    get_refmodel(fit_nodata),
    "^The rstanarm fit has no data frame of the data\\."
  )
})

test_that("`formula` as a character string fails", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  # If `formula` is a character string, rstanarm::stan_glm() is not able to find
  # objects supplied to arguments `weights` or `offset`, at least when using
  # devtools::test():
  fit_str <- suppressWarnings(rstanarm::stan_glm(
    "y_glm_gauss ~ xco.1 + xco.2 + xco.3 + xca.1 + xca.2",
    family = f_gauss, data = dat,
    chains = chains_tst, seed = seed_fit, iter = iter_tst, QR = TRUE,
    refresh = 0
  ))
  expect_error(get_refmodel(fit_str),
               "^The formula of the rstanarm fit is not a formula object")
})

test_that("reference models lacking an intercept work", {
  args_fit_i <- args_fit$rstanarm.glm.gauss.stdformul.with_wobs.with_offs
  skip_if_not(!is.null(args_fit_i))
  fit_fun_nm <- get_fit_fun_nm(args_fit_i)
  fit_no_icpt <- suppressWarnings(do.call(
    get(fit_fun_nm, asNamespace(args_fit_i$pkg_nm)),
    c(list(formula = update(args_fit_i$formula, . ~ . - 1)),
      excl_nonargs(args_fit_i, nms_excl_add = "formula"))
  ))
  expect_message(
    refmod_no_icpt <- get_refmodel(fit_no_icpt),
    "Adding an intercept to `formula`",
    info = "rstanarm.glm.gauss.stdformul.with_wobs.with_offs"
  )
  nms_compare <- c("formula", "div_minimizer", "y", "wobs", "wdraws_ref",
                   "offset", "y_oscale")
  expect_equal(
    refmod_no_icpt[nms_compare],
    get_ref(
      "rstanarm.glm.gauss.stdformul.with_wobs.with_offs.trad"
    )[nms_compare],
    tolerance = .Machine$double.eps,
    info = "rstanarm.glm.gauss.stdformul.with_wobs.with_offs"
  )
})

test_that("offsets specified via argument `offset` work", {
  args_fit_i <- args_fit$rstanarm.glm.gauss.stdformul.with_wobs.with_offs
  skip_if_not(!is.null(args_fit_i))
  fit_fun_nm <- get_fit_fun_nm(args_fit_i)
  upd_no_offs <- paste(". ~", sub(" \\+ offset\\(offs_col\\)", "",
                                  as.character(args_fit_i$formula[3])))
  fit_offs_arg <- suppressWarnings(do.call(
    get(fit_fun_nm, asNamespace(args_fit_i$pkg_nm)),
    c(list(formula = update(args_fit_i$formula, upd_no_offs),
           offset = offs_tst),
      excl_nonargs(args_fit_i, nms_excl_add = "formula"))
  ))
  refmod_offs_arg <- get_refmodel(fit_offs_arg)
  expect_equal(
    as.matrix(fit_offs_arg),
    as.matrix(get_fit("rstanarm.glm.gauss.stdformul.with_wobs.with_offs")),
    tolerance = 1e-12,
    info = "rstanarm.glm.gauss.stdformul.with_wobs.with_offs"
  )
  nms_compare <- c("div_minimizer", "eta", "mu", "mu_offs", "dis", "y", "wobs",
                   "wdraws_ref", "offset", "y_oscale")
  expect_equal(
    refmod_offs_arg[nms_compare],
    get_ref(
      "rstanarm.glm.gauss.stdformul.with_wobs.with_offs.trad"
    )[nms_compare],
    tolerance = .Machine$double.eps,
    info = "rstanarm.glm.gauss.stdformul.with_wobs.with_offs"
  )

  # The fit call holds the offsets as a numeric vector, which cannot be
  # evaluated in `newdata`:
  dat_new <- dat[c(2, 5, 11), ]
  expect_error(
    refmod_offs_arg$extract_model_data(fit_offs_arg, newdata = dat_new,
                                       wrhs = ~ wobs_col, extract_y = FALSE),
    "cannot compute them from the columns of `newdata`"
  )
  # As for a fit with `offset = offs_col`:
  fit_offs_arg$call$offset <- quote(offs_col)
  emd <- get_refmodel(fit_offs_arg)$extract_model_data(
    fit_offs_arg, newdata = dat_new, wrhs = ~ wobs_col, extract_y = FALSE
  )
  expect_equal(emd$offset, dat_new$offs_col)
})

test_that(paste(
  "get_refmodel.stanreg() takes the observation weights and the offsets for",
  "`newdata` from the columns of `newdata`"
), {
  tstsetups <- grep("^rstanarm\\.glmm?\\.gauss\\..*\\.with_wobs\\.with_offs$",
                    names(args_fit), value = TRUE)
  skip_if_not(length(tstsetups) > 0)
  dat_new <- dat[c(2, 5, 11), ]
  for (tstsetup in tstsetups) {
    fit <- get_fit(tstsetup)
    # The test fits pass the weights as a numeric vector, which cannot be
    # evaluated in `newdata`. The offsets of the formula come from `newdata`:
    refmod <- get_refmodel(fit)
    expect_error(
      refmod$extract_model_data(fit, newdata = dat_new, extract_y = FALSE),
      "cannot compute them from the columns of `newdata`",
      info = tstsetup
    )
    emd <- refmod$extract_model_data(fit, newdata = dat_new, wrhs = ~ wobs_col,
                                     extract_y = FALSE)
    expect_equal(emd$offset, dat_new$offs_col, info = tstsetup)

    # As for a fit with `weights = wobs_col`:
    fit$call$weights <- quote(wobs_col)
    refmod <- get_refmodel(fit)
    emd <- refmod$extract_model_data(fit, newdata = dat_new)
    expect_equal(emd$weights, dat_new$wobs_col, info = tstsetup)
    expect_equal(emd$offset, dat_new$offs_col, info = tstsetup)
    withCallingHandlers(
      expect_equal(
        predict(refmod, dat_new, ynew = emd$y),
        predict(refmod, dat_new, ynew = emd$y, weightsnew = ~ wobs_col,
                offsetnew = ~ offs_col),
        info = tstsetup
      ),
      warning = function(w) {
        # rstanarm calls functions that lme4 moved to reformulas:
        if (grepl("(nobars|subbars|findbars|mkReTrms).*reformulas",
                  conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
    # `wrhs` and `orhs` (`weightsnew` and `offsetnew`) take priority:
    emd <- refmod$extract_model_data(fit, newdata = dat_new, wrhs = rep(2, 3),
                                     orhs = ~ xco.1, extract_y = FALSE)
    expect_equal(emd$weights, rep(2, 3), info = tstsetup)
    expect_equal(emd$offset, dat_new$xco.1, info = tstsetup)
    expect_error(
      refmod$extract_model_data(
        fit, newdata = dat_new[setdiff(names(dat_new), "offs_col")],
        extract_y = FALSE
      ),
      "^`newdata` lacks the variable\\(s\\) `offs_col` that give the offsets",
      info = tstsetup
    )

    # Expressions with an object that is not a column of the data, or that
    # depend on all rows, cannot be computed for `newdata`:
    # The check of single rows needs a first or last row without the minimum:
    stopifnot(any(dat$wobs_col[c(1, nrow(dat))] != min(dat$wobs_col)))
    # The check of the rows between the first and the last row needs more than
    # 3 rows:
    stopifnot(nrow(dat) > 3)
    wexprs <- list(
      quote(dat$wobs_col),
      bquote(wobs_col * length(wobs_col) / .(nrow(dat))),
      bquote(wobs_col / min(wobs_col) * .(min(dat$wobs_col))),
      # Wrong only for `nrow(dat) - 2` rows, so only the check of the rows
      # between the first and the last row finds it (as `w / max(w)` with the
      # maximum in the first and the last row):
      bquote(wobs_col * (length(wobs_col) != .(nrow(dat) - 2)))
    )
    for (wexpr in wexprs) {
      fit$call$weights <- wexpr
      expect_error(
        get_refmodel(fit)$extract_model_data(fit, newdata = dat_new,
                                             extract_y = FALSE),
        "cannot compute them from the columns of `newdata`",
        info = paste(tstsetup, deparse1(wexpr))
      )
    }
    fit$call$weights <- quote(wobs_col)

    # The offsets of the formula and an `offset` argument with the same
    # variable do not give the stored offsets:
    fit$call$offset <- quote(offs_col)
    expect_error(
      get_refmodel(fit)$extract_model_data(fit, newdata = dat_new,
                                           extract_y = FALSE),
      "cannot compute them from the columns of `newdata`",
      info = tstsetup
    )
  }

  tstsetup <- grep("^rstanarm\\.glm\\.", tstsetups, value = TRUE)[1]
  skip_if(is.na(tstsetup))
  # An offset term longer than one line of deparse():
  fit <- get_fit(tstsetup)
  fit$call$weights <- quote(wobs_col)
  fit$formula <- as.formula(
    sub("offset(offs_col)",
        "offset(offs_col + 0 * (xco.1 + xco.2 + xco.3 + xco.1 * xco.2 * xco.3))",
        deparse1(fit$formula), fixed = TRUE),
    env = environment(fit$formula)
  )
  emd <- get_refmodel(fit)$extract_model_data(fit, newdata = dat_new,
                                              extract_y = FALSE)
  expect_equal(emd$offset, dat_new$offs_col)

  # proj_linpred():
  prj_nms <- Filter(function(nm) {
    identical(args_prj[[nm]]$tstsetup_ref, paste0(tstsetup, ".trad"))
  }, names(args_prj))
  prj_nms <- kept_tst("prj", prj_nms)
  skip_if(length(prj_nms) == 0)
  prj <- get_prj(prj_nms[1])
  expect_equal(
    proj_linpred(prj, newdata = dat_new, weightsnew = ~ wobs_col),
    proj_linpred(prj, newdata = dat_new, weightsnew = ~ wobs_col,
                 offsetnew = ~ offs_col),
    info = prj_nms[1]
  )
})

test_that(paste(
  "get_refmodel.stanreg() takes the numbers of trials of a 2-column binomial",
  "response for `newdata` from the response columns"
), {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  fit_binom <- suppressWarnings(rstanarm::stan_glm(
    cbind(y_glm_binom, wobs_col - y_glm_binom) ~ xco.1 + xco.2,
    family = f_binom, data = dat,
    chains = 1L, seed = seed_fit, iter = 200L, refresh = 0
  ))
  refmod <- get_refmodel(fit_binom)
  dat_new <- dat[c(2, 5, 11), ]
  emd <- refmod$extract_model_data(fit_binom, newdata = dat_new)
  expect_equal(emd$weights, dat_new$wobs_col)
  expect_equal(
    predict(refmod, dat_new, ynew = emd$y),
    predict(refmod, dat_new, ynew = emd$y, weightsnew = ~ wobs_col)
  )
})

test_that(paste(
  "binomial family with 1-column response and weights which are not all ones",
  "errors"
), {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  dat_prop <- within(dat, {
    ybinprop_glm <- y_glm_binom / wobs_col
  })
  fit_binom_1col_wobs <- suppressWarnings(rstanarm::stan_glm(
    ybinprop_glm ~ xco.1 + xco.2 + xco.3 + xca.1 + xca.2 + offset(offs_col),
    family = f_binom, data = dat_prop,
    weights = wobs_tst,
    chains = chains_tst, seed = seed_fit, iter = iter_tst, QR = TRUE,
    refresh = 0
  ))
  if ("rstanarm.glm.binom.stdformul.without_wobs.with_offs" %in%
      names(args_fit)) {
    expect_equal(
      as.matrix(fit_binom_1col_wobs),
      as.matrix(get_fit("rstanarm.glm.binom.stdformul.without_wobs.with_offs"))
    )
  }
  expect_error(get_refmodel(fit_binom_1col_wobs),
               "response values must be numbers of successes")
})

test_that(paste(
  "rstanarm::stan_gamm4() with argument `random` and a two-column response",
  "fails with an informative error, and the workaround works"
), {
  skip_if_not_installed("rstanarm")
  skip_if_not(run_additive)
  fit_gamm_cbind <- suppressWarnings(rstanarm::stan_gamm4(
    cbind(y_glm_binom, wobs_col - y_glm_binom) ~ xco.1 + s(s.1),
    random = ~ (1 | z.1), family = f_binom, data = dat,
    chains = 1L, seed = seed_fit, iter = 200L, refresh = 0
  ))
  expect_error(
    get_refmodel(fit_gamm_cbind),
    paste("lacks the variable\\(s\\) `y_glm_binom`, `wobs_col` of the model",
          "formula\\. This is rstanarm issue #545")
  )
  fit_rows <- fit_gamm_cbind
  fit_rows$data <- dat[-1, ]
  expect_error(get_refmodel(fit_rows),
               paste("has", nrow(dat) - 1L, "rows, but the fit has",
                     nrow(dat), "rows"))
  fit_gamm_cbind$data <- dat
  refmod_cbind <- get_refmodel(fit_gamm_cbind)
  expect_equal(refmod_cbind$y, dat$y_glm_binom)
  expect_equal(refmod_cbind$wobs, dat$wobs_col)
})

test_that(paste(
  "get_refmodel.stanreg() gives the linear predictors of the Stan fit for",
  "rstanarm::stan_gamm4() fits with a t2() term"
), {
  skip_if_not_installed("rstanarm")
  skip_if_not(run_additive)
  n_t2 <- 60L
  i_t2 <- seq_len(n_t2)
  dat_t2 <- data.frame(x = (i_t2 * 0.618) %% 1, z = (i_t2 * 0.4142) %% 1,
                       g = gl(6L, 10L))
  dat_t2$y <- sin(2 * pi * dat_t2$x) + cos(3 * dat_t2$z) +
    as.numeric(dat_t2$g) / 3 + 0.3 * sin(7 * i_t2)
  fits_t2 <- suppressWarnings(list(
    gam = rstanarm::stan_gamm4(
      y ~ s(x) + t2(x, z), data = dat_t2,
      chains = 1L, seed = seed_fit, iter = 200L, refresh = 0
    ),
    gamm = rstanarm::stan_gamm4(
      y ~ s(x) + t2(x, z), random = ~ (1 | g), data = dat_t2,
      chains = 1L, seed = seed_fit, iter = 200L, refresh = 0
    )
  ))
  # New data: rows of the fit data, so that the design matrix of the Stan fit
  # (`fit$x`) gives the population-level part. The last row has a new group
  # level.
  idx_new <- c(5:1, 31:35, 40L)
  dat_new <- dat_t2[idx_new, ]
  dat_new$g <- factor(as.character(dat_new$g),
                      levels = c(levels(dat_t2$g), "7"))
  dat_new$g[length(idx_new)] <- "7"
  for (nm in names(fits_t2)) {
    fit <- fits_t2[[nm]]
    expect_false(is.null(fit$jam$P), info = nm)
    # For a GAMM, `fit$x` also has the columns of the group-level terms:
    x_all <- as.matrix(fit$x)
    eta_stan <- t(tcrossprod(as.matrix(fit$stanfit)[, colnames(x_all)], x_all))
    ncoef <- ncol(predict(fit$jam, type = "lpmatrix"))
    beta <- as.matrix(fit)[, seq_len(ncoef), drop = FALSE]
    eta_pop_new <- t(tcrossprod(beta,
                                x_all[idx_new, seq_len(ncoef), drop = FALSE]))
    re_new <- 0
    if (!is.null(fit$glmod)) {
      re_new <- t(rstanarm::posterior_linpred(fit, newdata = dat_new) -
                    rstanarm::posterior_linpred(fit, newdata = dat_new,
                                                re.form = NA))
    }
    refmod <- get_refmodel(fit)
    expect_equal(unname(refmod$eta), unname(eta_stan), tolerance = 1e-8,
                 info = nm)
    expect_equal(unname(refmod$ref_predfun(fit, newdata = dat_new)),
                 unname(eta_pop_new + re_new), tolerance = 1e-8, info = nm)
    # With `mlvl_allrandom = TRUE`, all observations get new group levels, so
    # the group-level part is the same for all observations of a draw:
    re_allr <- unname(refmod$ref_predfun(fit, newdata = dat_new,
                                         mlvl_allrandom = TRUE) - eta_pop_new)
    expect_equal(re_allr,
                 matrix(re_allr[1, ], nrow(re_allr), ncol(re_allr),
                        byrow = TRUE),
                 tolerance = 1e-8, info = nm)
  }
})

test_that(paste(
  "get_refmodel.stanreg() expands `.` in the formula without the columns for",
  "the observation weights and offsets"
), {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  xco <- dat[c("xco.1", "xco.2", "xco.3")]
  dat_dot <- data.frame(y = dat$y_glm_gauss, xco)
  dat_dot_o <- cbind(dat_dot, o = offs_tst)
  dat_dot_b <- data.frame(ys = dat$y_glm_binom,
                          nf = dat$wobs_col - dat$y_glm_binom, xco)
  # rstanarm evaluates `weights` and `offset` with model.frame(), so the calls
  # cannot go through the `...` of a helper function. Each case has the fit
  # and the expected observation weights and offsets:
  cases <- suppressWarnings(list(
    weights = list(fit = rstanarm::stan_glm(
      y ~ ., data = dat_dot, weights = wobs_tst,
      chains = 1L, iter = 200L, seed = seed_fit, refresh = 0
    ), wobs = wobs_tst, offs = rep(0, nobsv)),
    offset_arg = list(fit = rstanarm::stan_glm(
      y ~ ., data = dat_dot, offset = offs_tst,
      chains = 1L, iter = 200L, seed = seed_fit, refresh = 0
    ), wobs = rep(1, nobsv), offs = offs_tst),
    offset_formula = list(fit = rstanarm::stan_glm(
      y ~ . - o + offset(o), data = dat_dot_o,
      chains = 1L, iter = 200L, seed = seed_fit, refresh = 0
    ), wobs = rep(1, nobsv), offs = offs_tst),
    weights_offset = list(fit = rstanarm::stan_glm(
      y ~ ., data = dat_dot, weights = wobs_tst, offset = offs_tst,
      chains = 1L, iter = 200L, seed = seed_fit, refresh = 0
    ), wobs = wobs_tst, offs = offs_tst),
    binom_2col_offset = list(fit = rstanarm::stan_glm(
      cbind(ys, nf) ~ ., family = binomial(), data = dat_dot_b,
      offset = offs_tst,
      chains = 1L, iter = 200L, seed = seed_fit, refresh = 0
    ), wobs = dat$wobs_col, offs = offs_tst)
  ))
  for (nm in names(cases)) {
    refmod_dot <- get_refmodel(cases[[nm]]$fit)
    expect_identical(sort(labels(terms(refmod_dot$formula))),
                     c("xco.1", "xco.2", "xco.3"), info = nm)
    expect_equal(refmod_dot$wobs, cases[[nm]]$wobs, info = nm)
    expect_equal(refmod_dot$offset, cases[[nm]]$offs, info = nm)
  }
})

test_that("function calls in group terms fail", {
  tstsetup <- "brms.glmm.brnll.stdformul.without_wobs.without_offs"
  args_fit_i <- args_fit[[tstsetup]]
  skip_if_not(!is.null(args_fit_i))
  fit_gr <- get_fit(tstsetup)
  fit_gr$formula <- update(fit_gr$formula,
                           . ~ . - (xco.1 | z.1) + (xco.1 | gr(z.1)))
  expect_error(
    refmod_gr <- get_refmodel(fit_gr),
    paste("Function calls on the right-hand side of a group-term `|` character",
          "are not allowed\\."),
    info = tstsetup
  )
})

test_that(paste(
  "get_refmodel() removes a brms correlation ID with a message and keeps",
  "`||`"
), {
  tstsetup <- "brms.glmm.brnll.stdformul.without_wobs.without_offs"
  args_fit_i <- args_fit[[tstsetup]]
  skip_if_not(!is.null(args_fit_i))
  fit_id <- get_fit(tstsetup)
  fit_id$formula <- update(fit_id$formula,
                           . ~ . - (xco.1 | z.1) + (xco.1 |p| z.1))
  expect_message(refmod_id <- get_refmodel(fit_id),
                 "correlation ID(s) `p`", fixed = TRUE, info = tstsetup)
  expect_identical(extract_terms_response(refmod_id$formula)$group_terms,
                   "xco.1 | z.1", info = tstsetup)
  fit_dbar <- get_fit(tstsetup)
  fit_dbar$formula <- update(fit_dbar$formula,
                             . ~ . - (xco.1 | z.1) + (xco.1 || z.1))
  refmod_dbar <- get_refmodel(fit_dbar)
  expect_identical(extract_terms_response(refmod_dbar$formula)$group_terms,
                   "xco.1 || z.1", info = tstsetup)
})

test_that(paste(
  "arguments other than `k` and `bs` in s() or t2() terms fail, and `k` and",
  "`bs` are accepted"
), {
  args_fit_i <- args_fit$rstanarm.gam.gauss.spclformul.with_wobs.without_offs
  skip_if_not(!is.null(args_fit_i))
  fit_fun_nm <- get_fit_fun_nm(args_fit_i)
  fit_with <- function(trm_new) {
    suppressWarnings(do.call(
      get(fit_fun_nm, asNamespace(args_fit_i$pkg_nm)),
      c(list(formula = update(
        args_fit_i$formula,
        as.formula(paste(". ~ . - s(s.1) +", trm_new))
      )),
      excl_nonargs(args_fit_i, nms_excl_add = "formula"))
    ))
  }
  # `m = 2` is the default penalty order of the "tp" basis, and the "cr" basis
  # of t2() ignores it:
  for (trm_new in c("s(s.1, m = 2)", "t2(s.1, m = 2)")) {
    expect_error(
      get_refmodel(fit_with(trm_new)),
      "only the arguments `k`, `bs` and `by` are allowed apart from the",
      fixed = TRUE, info = trm_new
    )
  }
  for (trm_new in c("s(s.1, bs = \"cr\", k = 5)", "t2(s.1, bs = \"tp\")")) {
    refmod_i <- suppressWarnings(get_refmodel(fit_with(trm_new)))
    expect_true(
      trm_new %in% extract_terms_response(refmod_i$formula)$additive_terms,
      info = trm_new
    )
  }
})

test_that(paste(
  "the formula of an rstanarm GAMM reference model has no linear terms for",
  "the variables of the smooth terms, as for an rstanarm GAM"
), {
  skip_if_no_setups(args_ref)
  skip_if_not(run_additive)
  tstsetups <- grep("^rstanarm\\.gam{1,2}\\.", names(args_ref), value = TRUE)
  expect_true(any(grepl("^rstanarm\\.gamm\\.", tstsetups)))
  for (tstsetup in kept_tst("ref", tstsetups)) {
    fml <- get_ref(tstsetup)$formula
    expect_identical(smooth_covered_terms(fml), character(0), info = tstsetup)
    expect_true(formula_contains_additive_terms(fml), info = tstsetup)
    if (grepl("^rstanarm\\.gamm\\.", tstsetup)) {
      expect_true(formula_contains_group_terms(fml), info = tstsetup)
    }
  }
})

test_that("get_refmodel() is idempotent", {
  skip_if_no_setups(args_ref)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    expect_identical(get_refmodel(get_ref(tstsetup)),
                     get_ref(tstsetup),
                     info = tstsetup)
  }
})

test_that(paste(
  "the `cvrefbuilder` of get_refmodel.stanreg() takes the default `dis` from",
  "the fold-wise fit and passes a user-supplied `dis` unchanged"
), {
  tstsetups <- grep("^rstanarm\\..*\\.gauss\\.", names(args_fit), value = TRUE)
  skip_if_not(length(tstsetups) >= 2)
  # The second fit stands in for a fold refit:
  fit_full <- get_fit(tstsetups[1])
  fit_fold <- get_fit(tstsetups[2])
  sigma_full <- data.frame(fit_full)[, "sigma"]
  sigma_fold <- data.frame(fit_fold)[, "sigma"]
  skip_if(isTRUE(all.equal(sigma_full, sigma_fold)))

  refmod <- get_refmodel(fit_full)
  expect_identical(refmod$dis, sigma_full)
  expect_identical(refmod$cvrefbuilder(fit_fold)$dis, sigma_fold)

  dis_user <- rep(0.7, length(sigma_full))
  refmod_user <- get_refmodel(fit_full, dis = dis_user)
  expect_identical(refmod_user$cvrefbuilder(fit_fold)$dis, dis_user)
})

test_that(paste(
  "get_refmodel.stanreg() uses user-supplied `cvfun` and `cvrefbuilder`",
  "functions in K-fold CV"
), {
  tstsetups <- grep("^rstanarm\\..*\\.gauss\\.", names(args_fit), value = TRUE)
  skip_if_not(length(tstsetups) >= 1)
  fit <- get_fit(tstsetups[1])

  # The user-supplied `cvfun` returns the full-data fit for each fold, so no
  # refit is needed:
  cvfun_folds <- list()
  cvfun_user <- function(folds) {
    cvfun_folds[[length(cvfun_folds) + 1L]] <<- folds
    rep(list(fit), max(folds))
  }
  cvrefbuilder_ks <- integer()
  cvrefbuilder_user <- function(cvfit) {
    cvrefbuilder_ks <<- c(cvrefbuilder_ks, cvfit$projpred_k)
    get_refmodel(cvfit, called_from_cvrefbuilder = TRUE)
  }
  refmod <- get_refmodel(fit, cvfun = cvfun_user,
                         cvrefbuilder = cvrefbuilder_user)
  expect_identical(refmod$cvfun, cvfun_user)
  expect_identical(refmod$cvrefbuilder, cvrefbuilder_user)

  folds <- rep_len(seq_len(K_tst), refmod$nobs)
  cvfits <- run_cvfun(refmod, folds = folds)
  expect_length(cvfun_folds, 1)
  expect_identical(cvfun_folds[[1]], folds)
  expect_identical(attr(cvfits, "folds"), folds)
  expect_length(cvfits, K_tst)

  cvvs <- cv_varsel(refmod, cv_method = "kfold", K = K_tst, cvfits = cvfits,
                    nclusters = nclusters_tst,
                    nclusters_pred = nclusters_pred_tst, nterms_max = 1,
                    verbose = FALSE, seed = seed_tst)
  expect_s3_class(cvvs, "vsel")
  expect_identical(cvrefbuilder_ks, seq_len(K_tst))
})

test_that(paste(
  "get_refmodel.stanreg() with only one of `cvfun` and `cvrefbuilder` keeps",
  "the default of the other, and the default `cvrefbuilder` does not pass a",
  "user-supplied `cvfun` to the folds"
), {
  tstsetups <- grep("^rstanarm\\..*\\.gauss\\.", names(args_fit), value = TRUE)
  skip_if_not(length(tstsetups) >= 2)
  # The second fit stands in for a fold refit:
  fit_full <- get_fit(tstsetups[1])
  fit_fold <- get_fit(tstsetups[2])
  sigma_fold <- data.frame(fit_fold)[, "sigma"]
  refmod_dflt <- get_refmodel(fit_full)

  cvfun_user <- function(folds) stop("Not used.")
  refmod <- get_refmodel(fit_full, cvfun = cvfun_user)
  expect_identical(refmod$cvfun, cvfun_user)
  refmod_fold <- refmod$cvrefbuilder(fit_fold)
  expect_false(identical(refmod_fold$cvfun, cvfun_user))
  expect_identical(refmod_fold$dis, sigma_fold)

  cvrefbuilder_user <- function(cvfit) stop("Not used.")
  refmod <- get_refmodel(fit_full, cvrefbuilder = cvrefbuilder_user)
  expect_identical(refmod$cvrefbuilder, cvrefbuilder_user)
  # The default `cvfun` is kept:
  expect_identical(body(refmod$cvfun), body(refmod_dflt$cvfun))
})

test_that(paste(
  "get_refmodel.stanreg() rejects a `cvfun` or `cvrefbuilder` that is not a",
  "function"
), {
  tstsetups <- grep("^rstanarm\\.", names(args_fit), value = TRUE)
  skip_if_not(length(tstsetups) >= 1)
  fit <- get_fit(tstsetups[1])
  expect_error(get_refmodel(fit, cvfun = "a"),
               paste0("^`cvfun` must be a function or `NULL`, not the ",
                      "string \"a\"\\.$"))
  expect_error(get_refmodel(fit, cvrefbuilder = 1),
               paste0("^`cvrefbuilder` must be a function or `NULL`, not ",
                      "the number 1\\.$"))
})

# predict.refmodel() ------------------------------------------------------

test_that("invalid `type` fails", {
  skip_if_not(length(args_fit) > 0)
  expect_error(predict(get_ref(names(args_ref)[1]), dat, type = "zzz"),
               "^`type` must be one of \"response\" or \"link\"")
})

test_that("invalid `ynew` fails", {
  skip_if_not(length(args_fit) > 0)
  expect_error(predict(get_ref(names(args_ref)[1]), dat, ynew = dat),
               "^Argument `ynew` must be a numeric vector\\.$")
})

test_that(paste(
  "`object` of class `refmodel` and arguments `newdata`, `ynew`, and `type`",
  "work"
), {
  skip_if_no_setups(args_ref)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    pkg_crr <- args_ref[[tstsetup]]$pkg_nm
    mod_crr <- args_ref[[tstsetup]]$mod_nm
    fam_crr <- args_ref[[tstsetup]]$fam_nm
    prj_crr <- args_ref[[tstsetup]]$prj_nm

    if (grepl("\\.with_wobs|\\.binom", tstsetup)) {
      wobs_crr <- wobs_tst
    } else {
      wobs_crr <- NULL
    }
    if (grepl("\\.with_offs", tstsetup)) {
      offs_crr <- offs_tst
    } else {
      offs_crr <- NULL
    }

    y_crr <- dat[, paste("y", mod_crr, fam_crr, sep = "_")]
    if (prj_crr == "latent") {
      dat_crr <- dat
      if (pkg_crr == "rstanarm" && grepl("\\.with_offs\\.", tstsetup)) {
        dat_crr$projpred_internal_offs_stanreg <- 0
      }
      y_nm <- stdize_lhs(get_ref(tstsetup)$formula)$y_nm
      y_crr_link <- rowMeans(get_ref(tstsetup)$ref_predfun(
        fit = get_ref(tstsetup)$fit, newdata = dat_crr, excl_offs = FALSE,
        mlvl_allrandom = getOption("projpred.mlvl_proj_ref_new", FALSE)
      ))
    } else {
      y_crr_link <- y_crr
    }

    # Without `ynew`:
    expect_warning_all(
      withCallingHandlers(
        predref_resp <- predict(get_ref(tstsetup), dat, weightsnew = wobs_crr,
                                offsetnew = offs_crr, type = "response"),
        warning = function(w) {
          if (grepl("(nobars|subbars|findbars|mkReTrms).*reformulas", conditionMessage(w))) {
            invokeRestart("muffleWarning")
          }
        }
      ),
      get_warn_wrhs_orhs(tstsetup, weightsnew = wobs_crr,
                         offsetnew = offs_crr),
      info = tstsetup
    )

    expect_warning_all(
      predref_link <- predict(get_ref(tstsetup), dat, weightsnew = wobs_crr,
                              offsetnew = offs_crr, type = "link"),
      get_warn_wrhs_orhs(tstsetup, weightsnew = wobs_crr,
                         offsetnew = offs_crr),
      info = tstsetup
    )

    # With `ynew`:
    expect_warning_all(
      predref_ynew_resp <- predict(get_ref(tstsetup), dat,
                                   weightsnew = wobs_crr, offsetnew = offs_crr,
                                   ynew = y_crr, type = "response"),
      get_warn_wrhs_orhs(tstsetup, weightsnew = wobs_crr,
                         offsetnew = offs_crr),
      info = tstsetup
    )
    expect_warning_all(
      predref_ynew_link <- predict(get_ref(tstsetup), dat,
                                   weightsnew = wobs_crr, offsetnew = offs_crr,
                                   ynew = y_crr_link, type = "link"),
      get_warn_wrhs_orhs(tstsetup, weightsnew = wobs_crr,
                         offsetnew = offs_crr),
      info = tstsetup
    )

    # Checks without `ynew`:
    if (prj_crr %in% c("latent", "augdat")) {
      if (prj_crr == "augdat" || !is.null(get_ref(tstsetup)$family$cats)) {
        expect_identical(dim(predref_resp),
                         c(nobsv, length(get_ref(tstsetup)$family$cats)),
                         info = tstsetup)
        expect_all_true_tst(predref_resp >= 0 & predref_resp <= 1,
                            info = tstsetup)
      } else {
        expect_true(is.vector(predref_resp, "double"), info = tstsetup)
        expect_length(predref_resp, nobsv)
        if (fam_crr %in% c("brnll", "binom")) {
          expect_all_true_tst(predref_resp >= 0 & predref_resp <= 1,
                              info = tstsetup)
        }
      }
      if (prj_crr == "augdat") {
        expect_identical(dim(predref_link),
                         c(nobsv, length(get_ref(tstsetup)$family$cats) - 1L),
                         info = tstsetup)
      } else if (prj_crr == "latent") {
        expect_true(is.vector(predref_link, "double"), info = tstsetup)
        expect_length(predref_link, nobsv)
      }
    } else {
      expect_true(is.vector(predref_resp, "double"), info = tstsetup)
      expect_length(predref_resp, nobsv)
      if (fam_crr %in% c("brnll", "binom")) {
        expect_all_true_tst(predref_resp >= 0 & predref_resp <= 1,
                            info = tstsetup)
      }
      expect_true(is.vector(predref_link, "double"), info = tstsetup)
      expect_length(predref_link, nobsv)
      if (fam_crr == "gauss") {
        expect_equal(predref_resp, predref_link, info = tstsetup)
      }
    }

    # Checks with `ynew`:
    if (prj_crr != "latent") {
      expect_equal(predref_ynew_resp, predref_ynew_link, info = tstsetup)
    } else {
      expect_false(isTRUE(all.equal(predref_ynew_resp, predref_ynew_link)),
                   info = tstsetup)
    }
    expect_true(is.vector(predref_ynew_resp, "double"), info = tstsetup)
    expect_length(predref_ynew_resp, nobsv)
    expect_false(isTRUE(all.equal(predref_ynew_resp, predref_resp)),
                 info = tstsetup)
    expect_false(isTRUE(all.equal(predref_ynew_resp, predref_link)),
                 info = tstsetup)

    # Snapshots:
    if (run_snaps) {
      withr::with_options(list(width = 145), {
        expect_snapshot({
          print(tstsetup)
          print(rlang::hash(predref_resp))
          print(rlang::hash(predref_link))
          print(rlang::hash(predref_ynew_resp))
          print(rlang::hash(predref_ynew_link))
        })
      })
    }
  }
})

# 2-column binomial response ----------------------------------------------

test_that(paste(
  "init_refmodel() with a 2-column binomial response and the default",
  "`extract_model_data` uses the numbers of trials as observation weights"
), {
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  set.seed(5302)
  n <- 40
  ndraws <- 20
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                    trials = sample(2:10, n, replace = TRUE))
  dat$y <- rbinom(n, dat$trials, plogis(0.5 * dat$x1))
  fit <- list(beta = rbind(rnorm(ndraws, 0, 0.1), rnorm(ndraws, 0.5, 0.1),
                           rnorm(ndraws, 0, 0.1)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    model.matrix(~ x1 + x2, nd) %*% fit$beta
  }
  refm_2col <- init_refmodel(
    fit, data = dat, formula = cbind(y, trials - y) ~ x1 + x2,
    family = binomial(), ref_predfun = ref_predfun
  )
  # The same model with a 1-column response and the trials as weights:
  emd_1col <- function(object, newdata, wrhs = NULL, orhs = NULL,
                       extract_y = TRUE) {
    y_wobs_offs(newdata = newdata, wrhs = wrhs %||% ~ trials, orhs = orhs,
                resp_form = if (extract_y) ~ y else NULL)
  }
  refm_1col <- init_refmodel(
    fit, data = dat, formula = y ~ x1 + x2, family = binomial(),
    ref_predfun = ref_predfun, extract_model_data = emd_1col
  )
  expect_equal(refm_2col$wobs, dat$trials)
  expect_equal(refm_2col$y, refm_1col$y)
  prj_2col <- suppressMessages(
    project(refm_2col, predictor_terms = "x1", ndraws = ndraws, seed = 5302)
  )
  prj_1col <- suppressMessages(
    project(refm_1col, predictor_terms = "x1", ndraws = ndraws, seed = 5302)
  )
  expect_equal(as.matrix(prj_2col), as.matrix(prj_1col))
  expect_equal(proj_linpred(prj_2col, newdata = dat)$lpd,
               proj_linpred(prj_1col, newdata = dat)$lpd)
  # Without the response columns in `newdata`, the weights need `weightsnew`:
  nd <- dat[1:5, c("x1", "x2")]
  expect_error(proj_linpred(prj_2col, newdata = nd),
               "or supply argument `weightsnew`", fixed = TRUE)
  # `pred` does not use the weights; this checks that the call with
  # `weightsnew` does not stop:
  expect_equal(
    proj_linpred(prj_2col, newdata = nd, weightsnew = dat$trials[1:5])$pred,
    proj_linpred(prj_1col, newdata = nd, weightsnew = dat$trials[1:5])$pred
  )
  expect_error(predict(refm_2col, newdata = nd),
               "or supply argument `weightsnew`", fixed = TRUE)
  expect_equal(
    predict(refm_2col, newdata = nd, weightsnew = dat$trials[1:5]),
    predict(refm_1col, newdata = nd, weightsnew = dat$trials[1:5])
  )
  expect_error(proj_predict(prj_2col, newdata = nd),
               "or supply argument `weightsnew`", fixed = TRUE)
  expect_equal(
    proj_predict(prj_2col, newdata = nd, weightsnew = dat$trials[1:5],
                 .seed = 5302),
    proj_predict(prj_1col, newdata = nd, weightsnew = dat$trials[1:5],
                 .seed = 5302)
  )

  # Two response columns that are both columns of `data`: the second column
  # must stay unchanged in the stored data.
  dat$fail <- dat$trials - dat$y
  fit$data <- dat
  refm_sf <- init_refmodel(
    fit, data = dat, formula = cbind(y, fail) ~ x1 + x2,
    family = binomial(), ref_predfun = ref_predfun
  )
  expect_equal(refm_sf$wobs, dat$trials)
  expect_equal(refm_sf$fetch_data()$fail, dat$fail)
  prj_sf <- suppressMessages(
    project(refm_sf, predictor_terms = "x1", ndraws = ndraws, seed = 5302)
  )
  expect_equal(proj_linpred(prj_sf)$lpd, proj_linpred(prj_1col)$lpd)

  # A constant number of trials from the formula environment: only the
  # response variables that are columns of `data` must be in `newdata`.
  nt <- 10L
  dat_nt <- dat
  dat_nt$y <- rbinom(n, nt, plogis(0.5 * dat_nt$x1))
  fit_nt <- fit
  fit_nt$data <- dat_nt
  refm_nt <- init_refmodel(
    fit_nt, data = dat_nt, formula = cbind(y, nt - y) ~ x1 + x2,
    family = binomial(), ref_predfun = ref_predfun
  )
  expect_equal(refm_nt$wobs, rep(nt, n))
  prj_nt <- suppressMessages(
    project(refm_nt, predictor_terms = "x1", ndraws = ndraws, seed = 5302)
  )
  expect_no_error(
    proj_linpred(prj_nt, newdata = dat_nt[1:5, c("x1", "x2", "y")])
  )
})

test_that(paste(
  "init_refmodel() warns about multilevel models with a binomial response or",
  "with the augmented-data projection, and not about Poisson or latent ones"
), {
  withr::local_options(projpred.warn_instable_projections = TRUE)
  withr::local_seed(4410)
  n <- 40L
  ndraws <- 10L
  dat <- data.frame(x1 = rnorm(n), g = gl(4, 10))
  # Linear predictors (N x S):
  eta <- 0.3 * dat$x1 + matrix(rnorm(n * ndraws, sd = 0.05), n, ndraws)
  dat$y_binom <- rbinom(n, 1, plogis(eta[, 1]))
  dat$y_pois <- rpois(n, exp(eta[, 1]))
  dat$y_bfac <- factor(dat$y_binom, levels = c("0", "1"))
  dat$y_cumul <- cut(eta[, 1] + rlogis(n), c(-Inf, -0.5, 0.5, Inf),
                     labels = paste0("c", 1:3), ordered_result = TRUE)
  # N x S (also for the binomial augmented-data projection); the cumulative
  # augmented-data projection: S x N x (number of categories - 1).
  ref_predfun <- function(fit, newdata = NULL) {
    stopifnot(is.null(newdata))
    fit$eta
  }
  eta_aug_cumul <- simplify2array(lapply(c(-0.5, 0.5), function(thr) {
    thr - t(eta)
  }))
  warns_init <- function(fml, family, eta_fit, ...) {
    warns <- character()
    suppressMessages(withCallingHandlers(
      init_refmodel(list(eta = eta_fit), data = dat, formula = fml,
                    family = family, ref_predfun = ref_predfun, ...),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ))
    return(any(grepl("group-level standard deviations can be near zero",
                     warns)))
  }
  expect_true(warns_init(y_binom ~ x1 + (1 | g), binomial(), eta),
              info = "binomial, traditional")
  expect_false(warns_init(y_binom ~ x1, binomial(), eta),
               info = "binomial, traditional, no group-level terms")
  expect_false(warns_init(y_binom ~ x1 + (1 | g), binomial(), eta,
                          called_from_cvrefbuilder = TRUE),
               info = "binomial, traditional, cvrefbuilder")
  expect_false(warns_init(y_binom ~ x1 + (1 | g), binomial(), eta,
                          latent = TRUE, dis = rep(1, ndraws)),
               info = "binomial, latent")
  expect_false(warns_init(y_pois ~ x1 + (1 | g), poisson(), eta),
               info = "Poisson, traditional")
  expect_true(
    warns_init(y_bfac ~ x1 + (1 | g), binomial(), eta,
               augdat_y_unqs = c("0", "1"), augdat_link = augdat_link_binom,
               augdat_ilink = augdat_ilink_binom),
    info = "binomial, augmented-data"
  )
  expect_true(
    warns_init(y_cumul ~ x1 + (1 | g),
               structure(list(family = "cumulative_rstanarm", link = "logit"),
                         class = "family"),
               eta_aug_cumul,
               augdat_y_unqs = paste0("c", 1:3),
               augdat_link = augdat_link_cumul,
               augdat_ilink = augdat_ilink_cumul,
               augdat_args_link = list(link = "logit"),
               augdat_args_ilink = list(link = "logit")),
    info = "cumulative, augmented-data"
  )
})
