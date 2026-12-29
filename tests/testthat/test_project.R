# object, predictor_terms, ndraws / nclusters, nterms ---------------------

test_that(paste(
  "`object` of class `refmodel` and arguments `predictor_terms` and `ndraws`",
  "(or `nclusters`) work"
), {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst("prj", names(args_prj))) {
    args_prj_i <- args_prj[[tstsetup]]
    ndr_ncl <- ndr_ncl_dtls(args_prj_i)
    projection_tester(get_prj(tstsetup),
                      refmod_expected = get_ref(args_prj_i$tstsetup_ref),
                      prd_trms_expected = args_prj_i$predictor_terms,
                      nprjdraws_expected = ndr_ncl$nprjdraws,
                      with_clusters = ndr_ncl$clust_used,
                      uses_nagq = !is.null(args_prj_i$nAGQ),
                      info_str = tstsetup)
  }
})

test_that("invalid `predictor_terms` warns or fails", {
  skip_if_not(run_prj)
  tstsetups <- grep("\\.glm\\.gauss.*\\.prd_trms_x\\.clust$", names(args_prj),
                    value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]

    # Non-`vsel` object combined with `predictor_terms = NULL`:
    expect_error(
      do.call(project, c(
        list(object = get_ref(args_prj_i$tstsetup_ref),
             predictor_terms = NULL),
        excl_nonargs(args_prj_i, nms_excl_add = "predictor_terms")
      )),
      paste("^Please provide an `object` of class `vsel` or use argument",
            "`predictor_terms`\\.$"),
      info = tstsetup
    )

    # Repeating `predictor_terms`:
    p_long <- do.call(project, c(
      list(object = get_ref(args_prj_i$tstsetup_ref),
           predictor_terms = rep_len(args_prj_i$predictor_terms,
                                     length.out = 1e4)),
      excl_nonargs(args_prj_i, nms_excl_add = "predictor_terms")
    ))
    expect_equal(p_long, get_prj(tstsetup), info = tstsetup)

    # Invalid type:
    for (prd_trms_crr in list(2, 1:3, list(prd_trms_x, prd_trms_x))) {
      tstsetup_crr <- paste(tstsetup, paste(prd_trms_crr, collapse = ","),
                            sep = "__")
      expect_error(
        do.call(project, c(
          list(object = get_ref(args_prj_i$tstsetup_ref),
               predictor_terms = prd_trms_crr),
          excl_nonargs(args_prj_i, nms_excl_add = "predictor_terms")
        )),
        "^`predictor_terms` must be a character vector or `NULL`, not ",
        info = tstsetup_crr
      )
    }

    # Should be working, but result in a projection onto the intercept-only
    # submodel:
    for (prd_trms_crr in list("1",
                              c("some_dummy_string", "another_dummy_string"))) {
      tstsetup_crr <- paste(tstsetup, paste(prd_trms_crr, collapse = ","),
                            sep = "__")
      expect_warning(
        p <- do.call(project, c(
          list(object = get_ref(args_prj_i$tstsetup_ref),
               predictor_terms = prd_trms_crr),
          excl_nonargs(args_prj_i, nms_excl_add = "predictor_terms")
        )),
        paste("The following element\\(s\\) of `predictor_terms` could not be",
              "found in the table of possible predictor terms"),
        info = tstsetup_crr
      )
      projection_tester(p,
                        refmod_expected = get_ref(args_prj_i$tstsetup_ref),
                        prd_trms_expected = character(),
                        nprjdraws_expected = nclusters_pred_tst,
                        with_clusters = TRUE,
                        info_str = tstsetup_crr)
    }
  }
})

test_that("`object` of class `stanreg` or `brmsfit` works", {
  skip_if_not(run_prj)
  tstsetups <- grep("\\.brnll\\..*\\.prd_trms_x\\.clust$", names(args_prj),
                    value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]
    p_fit <- do.call(project, c(
      list(object = get_fit(args_prj_i$tstsetup_fit)),
      excl_nonargs(args_prj_i),
      excl_nonargs(args_ref[[args_prj_i$tstsetup_ref]])
    ))
    expect_identical(p_fit, get_prj(tstsetup), ignore_function_env = TRUE,
                     info = tstsetup)
  }
})

test_that(paste(
  "`object` of class `vsel` (created by varsel()) and arguments `nclusters`",
  "and `nterms` work"
), {
  skip_if_not(run_vs)
  for (tstsetup in kept_tst("prj_vs", names(args_prj_vs))) {
    tstsetup_vs <- args_prj_vs[[tstsetup]]$tstsetup_vsel
    stopifnot(length(tstsetup_vs) > 0)
    mod_crr <- args_vs[[tstsetup_vs]]$mod_nm
    fam_crr <- args_vs[[tstsetup_vs]]$fam_nm
    nterms_crr <- args_prj_vs[[tstsetup]]$nterms
    if (is.null(nterms_crr)) {
      nterms_crr <- suggest_size(get_vs(tstsetup_vs), warnings = FALSE)
    }
    if (length(nterms_crr) == 1) {
      prd_trms_expected_crr <- get_vs(tstsetup_vs)$predictor_ranking[
        seq_len(nterms_crr)
      ]
      projection_tester(
        get_prj_vs(tstsetup),
        refmod_expected = get_ref(args_prj_vs[[tstsetup]]$tstsetup_ref),
        prd_trms_expected = prd_trms_expected_crr,
        nprjdraws_expected = args_prj_vs[[tstsetup]]$nclusters,
        with_clusters = TRUE,
        info_str = tstsetup
      )
      # Check that projecting from the `vsel` object onto a single submodel
      # gives the same output as projecting the reference model onto that
      # submodel directly:
      tstsetup_tries <- kept_tst("prj", grep(
        paste0("^",
               gsub("\\.", "\\\\.",
                    sub("(with_offs|without_offs).*", "\\1", tstsetup)),
               ".*\\.clust$"),
        names(args_prj),
        value = TRUE
      ))
      match_prj <- vapply(tstsetup_tries, function(tstsetup_try) {
        setequal(prd_trms_expected_crr,
                 get_prj(tstsetup_try)$predictor_terms) &&
          args_prj_vs[[tstsetup]]$prj_nm == args_prj[[tstsetup_try]]$prj_nm
      }, logical(1))
      tstsetup_match_prj <- tstsetup_tries[match_prj]
      if (length(tstsetup_match_prj) == 1) {
        prj_match <- get_prj(tstsetup_match_prj)
        if (identical(get_prj_vs(tstsetup)$predictor_terms,
                      prj_match$predictor_terms)) {
          expect_identical(get_prj_vs(tstsetup), prj_match,
                           ignore_function_env = TRUE, info = tstsetup)
        } else {
          expect_setequal(get_prj_vs(tstsetup)$predictor_terms,
                          prj_match$predictor_terms)
          expect_equal(
            lapply(seq_along(get_prj_vs(tstsetup)$outdmin), function(s_idx) {
              outdmin_s <- get_prj_vs(tstsetup)$outdmin[[s_idx]]
              outdmin_s$beta <- outdmin_s$beta[
                rownames(prj_match$outdmin[[s_idx]]$beta), ,
                drop = FALSE
              ]
              outdmin_s$formula <- prj_match$outdmin[[s_idx]][[
                "formula"
              ]]
              outdmin_s$x <- outdmin_s$x[
                , colnames(prj_match$outdmin[[s_idx]]$x),
                drop = FALSE
              ]
              return(outdmin_s)
            }),
            prj_match$outdmin,
            tolerance = 1e1 * .Machine$double.eps, info = tstsetup
          )
          prj_nms <- names(get_prj_vs(tstsetup))
          expect_identical(prj_nms, names(prj_match),
                           info = tstsetup)
          prj_el_excl <- !prj_nms %in% c("predictor_terms", "outdmin")
          expect_equal(get_prj_vs(tstsetup)[prj_el_excl],
                       prj_match[prj_el_excl],
                       tolerance = .Machine$double.eps, info = tstsetup)
        }
      } else if (length(tstsetup_match_prj) > 1) {
        stop("Unexpected number of matches.")
      }
    } else {
      proj_list_tester(
        get_prj_vs(tstsetup),
        len_expected = length(nterms_crr),
        is_seq = all(diff(nterms_crr) == 1),
        info_str = tstsetup,
        refmod_expected = get_ref(args_prj_vs[[tstsetup]]$tstsetup_ref),
        nprjdraws_expected = args_prj_vs[[tstsetup]]$nclusters,
        with_clusters = TRUE,
        prjdraw_weights_expected = get_prj_vs(tstsetup)[[1]]$wdraws_prj
      )
    }
  }
})

test_that(paste(
  "`object` of class `vsel` (created by cv_varsel()) and arguments",
  "`nclusters` and `nterms` work"
), {
  skip_if_not(run_cvvs)
  for (tstsetup in kept_tst("prj_cvvs", names(args_prj_cvvs))) {
    tstsetup_cvvs <- args_prj_cvvs[[tstsetup]]$tstsetup_vsel
    stopifnot(length(tstsetup_cvvs) > 0)
    mod_crr <- args_cvvs[[tstsetup_cvvs]]$mod_nm
    fam_crr <- args_cvvs[[tstsetup_cvvs]]$fam_nm
    nterms_crr <- args_prj_cvvs[[tstsetup]]$nterms
    if (is.null(nterms_crr)) {
      nterms_crr <- suggest_size(get_cvvs(tstsetup_cvvs), warnings = FALSE)
    }
    if (length(nterms_crr) == 1) {
      prd_trms_expected_crr <- get_cvvs(tstsetup_cvvs)$predictor_ranking[
        seq_len(nterms_crr)
      ]
      projection_tester(
        get_prj_cvvs(tstsetup),
        refmod_expected = get_ref(args_prj_cvvs[[tstsetup]]$tstsetup_ref),
        prd_trms_expected = prd_trms_expected_crr,
        nprjdraws_expected = args_prj_cvvs[[tstsetup]]$nclusters,
        with_clusters = TRUE,
        info_str = tstsetup
      )
      # Check that projecting from the `vsel` object onto a single submodel
      # gives the same output as projecting the reference model onto that
      # submodel directly:
      tstsetup_tries <- kept_tst("prj", grep(
        paste0("^",
               gsub("\\.", "\\\\.",
                    sub("(with_offs|without_offs).*", "\\1", tstsetup)),
               ".*\\.clust$"),
        names(args_prj),
        value = TRUE
      ))
      match_prj <- vapply(tstsetup_tries, function(tstsetup_try) {
        setequal(prd_trms_expected_crr,
                 get_prj(tstsetup_try)$predictor_terms) &&
          args_prj_cvvs[[tstsetup]]$prj_nm == args_prj[[tstsetup_try]]$prj_nm
      }, logical(1))
      tstsetup_match_prj <- tstsetup_tries[match_prj]
      if (length(tstsetup_match_prj) == 1) {
        prj_match <- get_prj(tstsetup_match_prj)
        if (identical(get_prj_cvvs(tstsetup)$predictor_terms,
                      prj_match$predictor_terms)) {
          expect_identical(get_prj_cvvs(tstsetup), prj_match,
                           ignore_function_env = TRUE, info = tstsetup)
        } else {
          expect_setequal(get_prj_cvvs(tstsetup)$predictor_terms,
                          prj_match$predictor_terms)
          expect_equal(
            lapply(seq_along(get_prj_cvvs(tstsetup)$outdmin), function(s_idx) {
              outdmin_s <- get_prj_cvvs(tstsetup)$outdmin[[s_idx]]
              outdmin_s$beta <- outdmin_s$beta[
                rownames(prj_match$outdmin[[s_idx]]$beta), ,
                drop = FALSE
              ]
              outdmin_s$formula <- prj_match$outdmin[[s_idx]][[
                "formula"
              ]]
              outdmin_s$x <- outdmin_s$x[
                , colnames(prj_match$outdmin[[s_idx]]$x),
                drop = FALSE
              ]
              return(outdmin_s)
            }),
            prj_match$outdmin,
            tolerance = 1e1 * .Machine$double.eps, info = tstsetup
          )
          prj_nms <- names(get_prj_cvvs(tstsetup))
          expect_identical(prj_nms, names(prj_match),
                           info = tstsetup)
          prj_el_excl <- !prj_nms %in% c("predictor_terms", "outdmin")
          expect_equal(get_prj_cvvs(tstsetup)[prj_el_excl],
                       prj_match[prj_el_excl],
                       tolerance = .Machine$double.eps, info = tstsetup)
        }
      } else if (length(tstsetup_match_prj) > 1) {
        stop("Unexpected number of matches.")
      }
    } else {
      proj_list_tester(
        get_prj_cvvs(tstsetup),
        len_expected = length(nterms_crr),
        is_seq = all(diff(nterms_crr) == 1),
        info_str = tstsetup,
        refmod_expected = get_ref(args_prj_cvvs[[tstsetup]]$tstsetup_ref),
        nprjdraws_expected = args_prj_cvvs[[tstsetup]]$nclusters,
        with_clusters = TRUE,
        prjdraw_weights_expected = get_prj_cvvs(tstsetup)[[1]]$wdraws_prj
      )
    }
  }
})

test_that("`object` not of class `vsel` and missing `predictor_terms` fails", {
  skip_if_not(length(args_fit) > 0)
  expect_error(
    project(get_fit(names(args_fit)[1])),
    paste("^Please provide an `object` of class `vsel` or use argument",
          "`predictor_terms`\\.$")
  )
  expect_error(
    project(get_ref(names(args_ref)[1])),
    paste("^Please provide an `object` of class `vsel` or use argument",
          "`predictor_terms`\\.$")
  )
})

# nterms ------------------------------------------------------------------

test_that("invalid `nterms` fails", {
  skip_if_not(run_vs)
  tstsetups <- kept_tst(
    "vs", grep("\\.glm\\.gauss", names(args_vs), value = TRUE), 1
  )
  for (tstsetup in tstsetups) {
    for (nterms_crr in nterms_unavail) {
      expect_error(project(get_vs(!!tstsetup), nterms = !!nterms_crr),
                   paste0("Argument `nterms` \\(", max(nterms_crr), "\\) is ",
                          "larger than the number of terms"))
    }
    for (nterms_crr in list(neg = -1, char = "a", dafr = dat, frac = 1.5,
                            na = NA, na_real = NA_real_, inf = Inf,
                            empty = numeric(0), vec_frac = c(0, 1.5))) {
      expect_error(project(get_vs(!!tstsetup), nterms = !!nterms_crr),
                   "must contain non-negative whole numbers")
    }
  }
})

test_that("vsel_nterms() checks `nterms` and uses suggest_size()", {
  vs <- structure(list(predictor_ranking = c("x1", "x2", "x3")),
                  class = "vsel")
  expect_identical(vsel_nterms(vs, 0L), 0L)
  expect_identical(vsel_nterms(vs, c(3, 1)), c(3, 1))
  expect_identical(vsel_nterms(vs, 2, single = TRUE), 2)
  expect_identical(vsel_nterms(vs, c(2 - 1e-10, 3 + 1e-10)), c(2, 3))
  expect_error(vsel_nterms(vs, c(1, 4)),
               "^Argument `nterms` \\(4\\) is larger than the number of terms")
  expect_error(vsel_nterms(vs, 1:2, single = TRUE),
               "^Argument `nterms` must be a single non-negative whole number")
  for (nterms_wrong in list(-1, 1.5, NA, Inf, numeric(0), "2", c(1, NA))) {
    expect_error(vsel_nterms(vs, nterms_wrong),
                 "^Argument `nterms` must contain non-negative whole numbers",
                 info = deparse(nterms_wrong))
  }
  with_mocked_bindings(
    {
      expect_identical(vsel_nterms(vs, NULL), 2)
      expect_identical(vsel_nterms(vs, NULL, single = TRUE), 2)
    },
    suggest_size = function(...) 2
  )
  with_mocked_bindings(
    expect_identical(vsel_nterms(vs, NULL), 3),
    suggest_size = function(...) 9
  )
  with_mocked_bindings(
    expect_error(vsel_nterms(vs, NULL, nterms_alt = "`nterms` or `x`"),
                 "please specify `nterms` or `x`\\.$"),
    suggest_size = function(...) NA
  )
  with_mocked_bindings(
    expect_error(vsel_nterms(vs, NULL), "please specify `nterms`\\.$"),
    suggest_size = function(...) stop("no size")
  )
})

test_that(paste(
  "project(), formula() and submodel_cv() with `nterms = NULL` keep the",
  "warning of suggest_size() if no size of a shorter search meets the criterion"
), {
  withr::local_seed(8215)
  n <- 40
  dat <- as.data.frame(matrix(rnorm(n * 4), n, dimnames = list(
    NULL, paste0("x", 1:4)
  )))
  noise <- rnorm(n, sd = 0.1)
  # The search for a reference model with the coefficients `b`:
  vs_b <- function(b, nterms_max = NULL) {
    dat$y <- drop(as.matrix(dat) %*% b) + noise
    ref <- suppressWarnings(init_refmodel(
      list(beta = b + matrix(rnorm(4 * 30, sd = 0.02), 4)), data = dat,
      formula = y ~ x1 + x2 + x3 + x4, family = gaussian(),
      dis = rep(0.1, 30),
      ref_predfun = function(fit, newdata = NULL) {
        nd <- if (is.null(newdata)) dat else newdata
        as.matrix(nd[paste0("x", 1:4)]) %*% fit$beta
      }
    ))
    varsel(ref, nterms_max = nterms_max, nclusters = 2, nclusters_pred = 2,
           verbose = 0)
  }
  vs <- vs_b(rep(1, 4), nterms_max = 2)
  msg <- "Could not suggest submodel size.*largest size of the search \\(2\\)"
  expect_warning(size <- suggest_size(vs), msg)
  expect_identical(as.integer(size), 2L)
  expect_warning(fml <- formula(vs), msg)
  expect_equal(fml, formula(vs, nterms = 2))
  expect_warning(prj <- project(vs, nclusters = 2, verbose = 0), msg)
  expect_length(predictor_terms(prj), 2)
  expect_warning(submodel_cv(vs), msg)
  # No warning with `nterms`:
  expect_no_warning(formula(vs, nterms = 1))
  expect_no_warning(project(vs, nterms = 1, nclusters = 2, verbose = 0))
  # No warning if a size meets the criterion:
  expect_no_warning(fml_x1 <- formula(vs_b(c(1, 0, 0, 0), nterms_max = 2)))
  expect_equal(fml_x1, y ~ x1, ignore_formula_env = TRUE)
  # No warning if the search has all terms:
  expect_no_warning(formula(vs_b(rep(1, 4))))
})

# seed --------------------------------------------------------------------

# Smooth terms ------------------------------------------------------------

test_that(paste(
  "a linear term next to a smooth term of the same variable is dropped, with",
  "a message"
), {
  skip_if_no_setups(args_ref)
  skip_if_not(run_additive)
  withr::local_options(projpred.mssg_smooth_linear = TRUE)
  tstsetups <- grep("^rstanarm\\.gam\\..*\\.trad$", names(args_ref),
                    value = TRUE)
  expect_gt(length(tstsetups), 0)
  refmod <- get_ref(kept_tst("ref", tstsetups, 1))
  expect_message(
    prj_dup <- project(refmod, predictor_terms = c("s.1", "s(s.1)"),
                       ndraws = 3, seed = seed_tst, verbose = 0),
    "drops the linear term(s) `s.1` from a submodel that also has the smooth term(s) `s(s.1)`",
    fixed = TRUE
  )
  prj <- project(refmod, predictor_terms = "s(s.1)", ndraws = 3,
                 seed = seed_tst, verbose = 0)
  expect_identical(prj_dup$predictor_terms, c("s.1", "s(s.1)"))
  for (j in seq_along(prj$outdmin)) {
    expect_false("s.1" %in% names(coef(prj_dup$outdmin[[j]])))
    expect_equal(coef(prj_dup$outdmin[[j]]), coef(prj$outdmin[[j]]))
  }
  expect_equal(proj_linpred(prj_dup, .seed = seed2_tst),
               proj_linpred(prj, .seed = seed2_tst))
  # Without the smooth term, the linear term stays (no message):
  expect_no_message(
    prj_lin <- project(refmod, predictor_terms = "s.1", ndraws = 3,
                       seed = seed_tst, verbose = 0)
  )
  expect_true("s.1" %in% names(coef(prj_lin$outdmin[[1]])))
})

test_that(paste(
  "project() warns about the projection onto the full Gaussian multilevel",
  "model, also for a smooth term without the linear term of its variable"
), {
  skip_on_cran()
  withr::local_options(projpred.warn_instable_projections = TRUE,
                       projpred.warn_proj_drawwise = FALSE,
                       projpred.check_convergence = FALSE,
                       projpred.mssg_smooth_linear = FALSE)
  withr::local_seed(7350)
  n <- 60L
  dat <- data.frame(x1 = runif(n), g = gl(6, 10))
  u <- rnorm(6, sd = 1)
  dat$y <- sin(2 * pi * dat$x1) + u[dat$g] + rnorm(n, sd = 0.3)
  # Simulated reference model draws (no model fit is necessary):
  ndraws <- 20L
  mu <- (sin(2 * pi * dat$x1) + u[dat$g]) +
    matrix(rnorm(n * ndraws, sd = 0.05), n, ndraws)
  refmod_tst <- function(fml) {
    suppressWarnings(init_refmodel(
      list(mu = mu), data = dat, formula = fml, family = gaussian(),
      ref_predfun = function(fit, newdata = NULL) {
        stopifnot(is.null(newdata))
        fit$mu
      },
      dis = rep(0.3, ndraws)
    ))
  }
  warn_full <- "the projection onto the full model can be instable"
  prj_tst <- function(refmod, predictor_terms) {
    project(refmod, predictor_terms = predictor_terms, ndraws = 2,
            seed = 1234, verbose = 0)
  }

  refmod <- refmod_tst(y ~ x1 + (1 | g))
  # The fits on the fixed basis have a finite optimum also for the full model:
  expect_no_warning(prj_tst(refmod, c("x1", "(1 | g)")), message = warn_full)
  # The warning applies to the fits of lme4::lmer():
  withr::local_options(projpred.mlvl_fixed_basis = FALSE)
  warns <- capture_warnings(prj_tst(refmod, c("x1", "(1 | g)")))
  expect_match(warns, warn_full, all = FALSE)
  expect_match(warns, "sqrt(q / (n - p))", fixed = TRUE, all = FALSE)
  expect_no_warning(prj_tst(refmod, "(1 | g)"), message = warn_full)
  expect_no_warning(prj_tst(refmod, "x1"), message = warn_full)

  # The full model of a GAMM has the smooth term, also without the linear term
  # of its variable:
  refmod <- refmod_tst(y ~ s(x1) + (1 | g))
  expect_warning(prj_tst(refmod, c("s(x1)", "(1 | g)")), warn_full)
  expect_no_warning(prj_tst(refmod, c("x1", "(1 | g)")), message = warn_full)
})

test_that(paste(
  "project() accepts `predictor_terms` in another notation than the term",
  "labels (spacing, order of the variables of an interaction)"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE)
  withr::local_seed(8421)
  n <- 50L
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), f = gl(2, 25))
  dat$y <- dat$x1^2 + dat$x1 * dat$x2 + rnorm(n, sd = 0.3)
  # Simulated reference model draws (no model fit is necessary):
  ndraws <- 6L
  mu <- (dat$x1^2 + dat$x1 * dat$x2) +
    matrix(rnorm(n * ndraws, sd = 0.1), n, ndraws)
  refmod <- suppressWarnings(init_refmodel(
    list(mu = mu), data = dat,
    formula = y ~ poly(x1, 2) + x2 + I(x2^2) + f + x1:x2, family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      stopifnot(is.null(newdata))
      fit$mu
    },
    dis = rep(0.3, ndraws)
  ))
  prj_tst <- function(object, predictor_terms, ...) {
    project(object, predictor_terms = predictor_terms, ndraws = 3,
            seed = 1234, verbose = 0, ...)
  }
  lp <- function(prj) proj_linpred(prj, .seed = 5678)$pred
  # The term labels. (terms() gives the interaction the label `x2:x1`, because
  # `x2` is the first of the two variables in the formula.)
  trms <- c("poly(x1, 2)", "x2:x1", "I(x2^2)")
  prj_ref <- prj_tst(refmod, trms)
  expect_identical(prj_ref$predictor_terms, trms)
  expect_no_warning(
    prj <- prj_tst(refmod, c("poly(x1,2)", "x1:x2", "I(x2 ^ 2)"))
  )
  expect_identical(prj$predictor_terms, trms)
  expect_equal(lp(prj), lp(prj_ref))

  # A term that is not in the formula is ignored with a warning, as before
  # (also a string that is not R code):
  for (trm_bad in c("x3", "poly(x1,3)", "x1 +")) {
    expect_warning(
      prj_bad <- prj_tst(refmod, c("poly(x1,2)", trm_bad)),
      paste0("could not be found in the table of possible predictor terms: ",
             "`c(\"", trm_bad, "\")`"),
      fixed = TRUE, info = trm_bad
    )
    expect_identical(prj_bad$predictor_terms, "poly(x1, 2)", info = trm_bad)
  }

  # A `vsel` object: the terms of the ranking in another notation use the
  # submodel fits of the search.
  vs <- varsel(refmod, method = "forward", nclusters = 2, nclusters_pred = 2,
               refit_prj = FALSE, seed = 1234, verbose = 0)
  rk <- ranking(vs)$fulldata
  # The start of the ranking up to an element with a space and the element
  # with the interaction (an element can be a sum, for example
  # `x1 + x1:x2`). The other notation: no spaces, the interaction reversed.
  k_sp <- grep(" ", rk, fixed = TRUE)[1]
  k_int <- grep("x1:x2", rk, fixed = TRUE)[1]
  expect_false(anyNA(c(k_sp, k_int)))
  rk_k <- rk[seq_len(max(k_sp, k_int))]
  trms_vs <- gsub(" ", "", rk_k, fixed = TRUE)
  trms_vs <- sub("x1:x2", "x2:x1", trms_vs, fixed = TRUE)
  expect_gte(sum(trms_vs != rk_k), 2L)
  expect_true(any(grepl("x2:x1", trms_vs, fixed = TRUE)))
  expect_no_warning(
    prj_vs <- project(vs, predictor_terms = trms_vs, refit_prj = FALSE,
                      verbose = 0)
  )
  expect_identical(prj_vs$predictor_terms, rk_k)
  # (The submodel fits of the search are fits of clusters.)
  lp_cl <- function(prj) {
    proj_linpred(prj, .seed = 5678, allow_nonconst_wdraws_prj = TRUE)$pred
  }
  expect_equal(lp_cl(prj_vs),
               lp_cl(project(vs, predictor_terms = rk_k, refit_prj = FALSE,
                             verbose = 0)))
})

test_that("non-clustered projection does not require a seed", {
  skip_if_not(run_prj)
  # This test is important to ensure that we don't have to set a seed where we
  # don't expect it to be necessary.
  tstsetups <- grep("\\.noclust$|\\.default_ndr_ncl$", names(args_prj),
                    value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]
    p_orig <- get_prj(tstsetup)
    rand_new1 <- runif(1) # Just to advance `.Random.seed[2]`.
    # Use suppressWarnings() because test_that() somehow redirects stderr() and
    # so throws warnings that projpred wants to capture internally:
    p_new <- suppressWarnings(do.call(project, c(
      list(object = get_ref(args_prj_i$tstsetup_ref)),
      excl_nonargs(args_prj_i, nms_excl_add = "seed")
    )))
    if (args_prj_i$mod_nm %in% c("glmm", "gamm") &&
        any(grepl("\\|", args_prj_i$predictor_terms))) {
      if (getOption("projpred.mlvl_pred_new", FALSE)) {
        # In this case, the multilevel submodel fitters (fit_glmer_callback(),
        # fit_gamm_callback(), fit_cumul_mlvl(), fit_categ_mlvl()) should still
        # be deterministic, but the prediction from the fitted submodels is not
        # (because of the group-level effects drawn randomly by repair_re() (for
        # all group levels; here, only the existing ones are relevant)). Thus,
        # we cannot test the whole project() output, but need to restrict
        # ourselves to the output of as.matrix.projection().
        if (args_prj_i$mod_nm == "gamm") {
          # TODO (GAMMs): Compare the as.matrix() output for GAMMs too.
          next
        }
        prjmat_orig <- as.matrix(p_orig)
        prjmat_new <- as.matrix(p_new)
        if (args_prj_i$fam_nm == "gauss" || args_prj_i$prj_nm == "latent") {
          # The projected dispersion parameter is affected by the group-level
          # effects drawn randomly by repair_re() (for all group levels):
          prjmat_new[, "sigma"] <- prjmat_orig[, "sigma"]
        }
        expect_equal(prjmat_new, prjmat_orig, info = tstsetup,
                     tolerance = .Machine$double.eps)
        # To facilitate the `if` conditions here:
        p_new <- p_orig
      } else if (args_prj_i$prj_nm == "augdat" &&
                 args_prj_i$fam_nm == "cumul" && args_prj_i$mod_nm == "glmm") {
        for (idx_s in seq_along(p_new$outdmin)) {
          if (!is.null(p_new$outdmin[[idx_s]][["L"]])) {
            # We could also use `sparseMatrix` instead of `Matrix`:
            expect_equal(as(p_new$outdmin[[idx_s]][["L"]], "Matrix"),
                         as(p_orig$outdmin[[idx_s]][["L"]], "Matrix"),
                         info = tstsetup)
            p_new$outdmin[[idx_s]][["L"]] <- p_orig$outdmin[[idx_s]][["L"]]
          }
        }
      }
    }
    expect_equal(drop_mer_ptrs(p_new), drop_mer_ptrs(p_orig),
                 info = tstsetup)
  }
})

test_that("`seed` works (and restores the RNG state afterwards)", {
  skip_if_not(run_prj)
  tstsetups <- grep("\\.glm\\.gauss.*\\.prd_trms_x\\.clust$", names(args_prj),
                    value = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]
    p_orig <- get_prj(tstsetup)
    rand_orig <- runif(1) # Just to advance `.Random.seed[2]`.
    .Random.seed_new1 <- .Random.seed
    p_new <- do.call(project, c(
      list(object = get_ref(args_prj_i$tstsetup_ref),
           seed = args_prj_i$seed + 10L),
      excl_nonargs(args_prj_i, nms_excl_add = "seed")
    ))
    .Random.seed_new2 <- .Random.seed
    rand_new <- runif(1) # Just to advance `.Random.seed[2]`.
    .Random.seed_repr1 <- .Random.seed
    p_repr <- do.call(project, c(
      list(object = get_ref(args_prj_i$tstsetup_ref)),
      excl_nonargs(args_prj_i)
    ))
    .Random.seed_repr2 <- .Random.seed
    # Expected equality:
    expect_equal(p_repr, p_orig, info = tstsetup)
    expect_equal(.Random.seed_new2, .Random.seed_new1, info = tstsetup)
    expect_equal(.Random.seed_repr2, .Random.seed_repr1, info = tstsetup)
    # Expected inequality:
    expect_false(isTRUE(all.equal(p_new, p_orig)), info = tstsetup)
    expect_false(isTRUE(all.equal(rand_new, rand_orig)), info = tstsetup)
    expect_false(isTRUE(all.equal(.Random.seed_repr2, .Random.seed_new2)),
                 info = tstsetup)
  }
})

# regul -------------------------------------------------------------------

test_that("for GLMs, `regul` has an expected effect", {
  skip_if_not(run_prj)
  regul_tst <- c(regul_default, 1e-1, 1e2)
  stopifnot(regul_tst[1] == regul_default)
  stopifnot(all(diff(regul_tst) > 0))
  tstsetups <- grep("\\.glm\\..*\\.clust$", names(args_prj), value = TRUE)
  tstsetups <- grep(fam_nms_aug_regex, tstsetups, value = TRUE, invert = TRUE)
  for (tstsetup in kept_tst("prj", tstsetups)) {
    args_prj_i <- args_prj[[tstsetup]]
    ndr_ncl <- ndr_ncl_dtls(args_prj_i)

    # Calculate the objects for which to run checks:
    ssq_regul_alpha <- rep(NA, length(regul_tst))
    ssq_regul_beta <- rep(NA, length(regul_tst))
    for (j in seq_along(regul_tst)) {
      # Run project() if necessary:
      if (regul_tst[j] == regul_default) {
        prj_regul <- get_prj(tstsetup)
      } else {
        prj_regul <- do.call(project, c(
          list(object = get_ref(args_prj_i$tstsetup_ref),
               regul = regul_tst[j]),
          excl_nonargs(args_prj_i)
        ))
        projection_tester(
          prj_regul,
          refmod_expected = get_ref(args_prj_i$tstsetup_ref),
          prd_trms_expected = args_prj_i$predictor_terms,
          nprjdraws_expected = ndr_ncl$nprjdraws,
          with_clusters = ndr_ncl$clust_used,
          info_str = paste(tstsetup, j, sep = "__")
        )
      }

      # Run as.matrix.projection():
      prjmat <- as.matrix(prj_regul, nm_scheme = "brms",
                          allow_nonconst_wdraws_prj = ndr_ncl$clust_used_gt1)

      # Reduce to only those columns which are necessary here:
      prjmat <- prjmat[, grep("^b_", colnames(prjmat)), drop = FALSE]

      # Posterior means:
      prjmat_mean <- colMeans(prjmat)

      # Calculate the Euclidean norm for intercept and coefficients:
      ssq_regul_alpha[j] <- prjmat_mean["b_Intercept"]^2
      coef_colnms <- setdiff(names(prjmat_mean), "b_Intercept")
      if (length(coef_colnms) > 0) {
        ssq_regul_beta[j] <- sum(prjmat_mean[coef_colnms]^2)
      }
    }

    # Checks:
    if (length(args_prj_i$predictor_terms) == 0) {
      # For an intercept-only model:
      expect_length(unique(ssq_regul_alpha), 1)
      stopifnot(all(is.na(ssq_regul_beta)))
    } else {
      # All other (i.e., not intercept-only) models (note: as discussed at issue
      # #169, the intercept is not tested here to stay the same):
      for (j in seq_along(ssq_regul_beta)[-1]) {
        expect_lt(ssq_regul_beta[!!j], ssq_regul_beta[j - 1])
      }
    }
  }
})

# formula() ---------------------------------------------------------------

test_that("formula() of a `projection` merges and drops terms as projpred", {
  fml_ref <- y ~ x1 + x2 + s(x1) + (x1 | g) + x1:x2
  formula_prj <- function(prd_trms) {
    formula(structure(
      list(predictor_terms = prd_trms, refmodel = list(formula = fml_ref)),
      class = "projection"
    ))
  }
  expect_equal(formula_prj(character()), y ~ 1)
  expect_equal(formula_prj("x1"), y ~ x1)
  expect_equal(formula_prj(c("x1", "(1 | g)", "(x1 | g)")), y ~ x1 + (x1 | g))
  expect_equal(formula_prj(c("(1 | g)", "x1")), y ~ x1 + (1 | g))
  expect_equal(formula_prj(c("x1", "s(x1)")), y ~ s(x1))
  expect_equal(formula_prj(c("x2", "x1:x2", "x1")), y ~ x2 + x1 + x2:x1)
  expect_identical(environment(formula_prj("x1")), environment(fml_ref))
})

test_that("formula() of a `projection` gives the formula of the submodel fits", {
  skip_if_not(run_prj)
  for (tstsetup in kept_tst("prj", names(args_prj))) {
    prj <- get_prj(tstsetup)
    fml <- formula(prj)
    expect_s3_class(fml, "formula")
    # the formula that proj_prepare_general() gives to the divergence minimizer
    # (the response `y` does not change its right-hand side)
    fml_divmin <- proj_prepare_general(
      prj$refmodel, terms_ = predictor_terms(prj), y = prj$refmodel$y,
      use_fast = FALSE
    )$fml_divmin
    expect_identical(fml[[3]], fml_divmin[[3]], info = tstsetup)
  }
})

test_that("formula() of a `vsel` uses the first `nterms` ranked terms", {
  fml_ref <- y ~ x1 + x2 + s(x1) + (x1 | g)
  vs <- structure(
    list(predictor_ranking = c("x1", "(1 | g)", "s(x1)", "(x1 | g)", "x2"),
         refmodel = list(formula = fml_ref)),
    class = "vsel"
  )
  expect_equal(formula(vs, nterms = 0), y ~ 1)
  expect_equal(formula(vs, nterms = 1), y ~ x1)
  expect_equal(formula(vs, nterms = 2L), y ~ x1 + (1 | g))
  expect_equal(formula(vs, nterms = 3), y ~ s(x1) + (1 | g))
  expect_equal(formula(vs, nterms = 5), y ~ x2 + s(x1) + (x1 | g))
  expect_identical(environment(formula(vs, nterms = 1)), environment(fml_ref))
  expect_error(formula(vs, nterms = 6), "larger than the number of terms")
  for (nterms_wrong in list(1:2, -1, 1.5, NA, NA_real_, Inf, "2")) {
    expect_error(formula(vs, nterms = nterms_wrong),
                 "single non-negative whole number",
                 info = deparse(nterms_wrong))
  }
  # `nterms = NULL`: the size of suggest_size(), at most the ranking length:
  with_mocked_bindings(
    expect_equal(formula(vs), formula(vs, nterms = 2)),
    suggest_size = function(...) 2
  )
  with_mocked_bindings(
    expect_equal(formula(vs), formula(vs, nterms = 5)),
    suggest_size = function(...) 9
  )
  with_mocked_bindings(
    expect_error(formula(vs), "Could not suggest a submodel size"),
    suggest_size = function(...) NA
  )
})

test_that(paste(
  "formula() of a `vsel` and of a `projection` drop the linear terms that a",
  "`by` smooth or a factor smooth covers"
), {
  fs_trm <- "s(x1, f, bs = \"fs\")"
  fml_ref <- as.formula(paste("y ~ x1 + f + s(x1, by = f) +", fs_trm))
  formula_both <- function(rk) {
    fml_vs <- formula(structure(
      list(predictor_ranking = rk, refmodel = list(formula = fml_ref)),
      class = "vsel"
    ), nterms = length(rk))
    fml_prj <- formula(structure(
      list(predictor_terms = rk, refmodel = list(formula = fml_ref)),
      class = "projection"
    ))
    expect_equal(fml_vs, fml_prj, info = paste(rk, collapse = ", "))
    return(fml_vs)
  }
  # A `by` smooth covers `x1`, not its factor `f`:
  expect_equal(formula_both(c("x1", "f", "s(x1, by = f)")),
               y ~ f + s(x1, by = f))
  # A factor smooth covers only its factor `f`:
  expect_equal(formula_both(c("x1", "f", fs_trm)),
               as.formula(paste("y ~ x1 +", fs_trm)))
})

# Checks that formula() of the `vsel` objects (getter `get_vsel`) gives the
# formulas of the projections of type `prj_type` (getter `get_prj_fun`, made
# by project() with the arguments `args_prj`):
expect_formula_vsel <- function(prj_type, args_prj, get_prj_fun, get_vsel) {
  for (tstsetup in kept_tst(prj_type, names(args_prj))) {
    nterms_crr <- args_prj[[tstsetup]]$nterms
    vs <- get_vsel(args_prj[[tstsetup]]$tstsetup_vsel)
    prj <- get_prj_fun(tstsetup)
    if (length(nterms_crr) <= 1) {
      # (`nterms = NULL`: the size of suggest_size(), as in project())
      expect_equal(formula(vs, nterms = nterms_crr), formula(prj),
                   info = tstsetup)
    } else {
      # A list of projections, one per element of `nterms`:
      for (i in seq_along(nterms_crr)) {
        expect_equal(formula(vs, nterms = nterms_crr[i]), formula(prj[[i]]),
                     info = tstsetup)
      }
    }
  }
}

test_that(paste(
  "formula() of a `vsel` from varsel() gives the formula of the projection",
  "of that size, without a projection"
), {
  skip_if_not(run_vs)
  expect_formula_vsel("prj_vs", args_prj_vs, get_prj_vs, get_vs)
})

test_that(paste(
  "formula() of a `vsel` from cv_varsel() gives the formula of the projection",
  "of that size, without a projection"
), {
  skip_if_not(run_cvvs)
  expect_formula_vsel("prj_cvvs", args_prj_cvvs, get_prj_cvvs, get_cvvs)
})
