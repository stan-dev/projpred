# A Gaussian reference model with simulated draws (no model fit is necessary).
# With `parts = TRUE`, the fit and the other arguments of init_refmodel().
refm_args <- function(S = 30, n = 40, seed = 4719, parts = FALSE) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dat$y <- dat$x1 + rnorm(n)
  fit <- list(beta = rbind(rnorm(S, sd = 0.1), 1 + rnorm(S, sd = 0.1),
                           rnorm(S, sd = 0.1)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    cbind(1, nd$x1, nd$x2) %*% fit$beta
  }
  args_ref <- list(data = dat, formula = y ~ x1 + x2, family = gaussian(),
                   ref_predfun = ref_predfun, dis = rep(1, S))
  if (parts) {
    return(list(fit = fit, args_ref = args_ref))
  }
  suppressWarnings(do.call(init_refmodel, c(list(fit), args_ref)))
}

# `ndraws` and `nclusters` ------------------------------------------------

# Expects the number `n` of projected draws or clusters (`clust = TRUE`) in the
# search (`part = "search"`) or in the evaluation (`part = "eval"`) of `vs`.
expect_nprj <- function(vs, part, n, clust) {
  expect_equal(vs[[paste0("nprjdraws_", part)]], n)
  expect_identical(vs[[paste0("clust_used_", part)]], clust)
}

test_that("varsel() and cv_varsel() use the one of `ndraws` and `nclusters`", {
  skip_on_cran()
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  S <- 30
  ref <- refm_args(S = S)
  warn_any <- "is ignored"
  funs <- list(
    varsel = function(object = ref, ...) varsel(object, ..., verbose = 0),
    cv_varsel = function(object = ref, ...) {
      cv_varsel(object, validate_search = FALSE, ..., verbose = 0)
    }
  )
  for (fun in funs) {
    # The defaults:
    expect_no_warning(vs <- fun(nterms_max = 1), message = warn_any)
    expect_nprj(vs, "search", 20, TRUE)
    expect_nprj(vs, "eval", S, FALSE)
    # Search:
    expect_no_warning(vs <- fun(nterms_max = 1, ndraws = 10),
                      message = warn_any)
    expect_nprj(vs, "search", 10, FALSE)
    # (a re-used search)
    expect_no_warning(vs <- fun(vs, nclusters_pred = 4), message = warn_any)
    expect_nprj(vs, "search", 10, FALSE)
    expect_nprj(vs, "eval", 4, TRUE)
    expect_no_warning(vs <- fun(nterms_max = 1, nclusters = 5),
                      message = warn_any)
    expect_nprj(vs, "search", 5, TRUE)
    expect_no_warning(vs <- fun(nterms_max = 1, ndraws = 10, nclusters = NULL),
                      message = warn_any)
    expect_nprj(vs, "search", 10, FALSE)
    expect_no_warning(vs <- fun(nterms_max = 1, nclusters = NULL),
                      message = warn_any)
    expect_nprj(vs, "search", S, FALSE)
    # Evaluation:
    expect_no_warning(vs <- fun(nterms_max = 1, ndraws_pred = 10),
                      message = warn_any)
    expect_nprj(vs, "eval", 10, FALSE)
    expect_no_warning(
      vs <- fun(nterms_max = 1, ndraws_pred = NULL, nclusters_pred = NULL),
      message = warn_any
    )
    expect_nprj(vs, "eval", S, FALSE)
    # Both set:
    expect_warning(
      vs <- fun(nterms_max = 1, ndraws = 10, nclusters = 5),
      "`ndraws` is ignored because argument `nclusters` is also set (here: 5)",
      fixed = TRUE
    )
    expect_nprj(vs, "search", 5, TRUE)
    # (also a re-used search of an object with both arguments, for example from
    # an older projpred version)
    expect_no_warning(vs <- fun(vs, refit_prj = FALSE), message = warn_any)
    expect_nprj(vs, "search", 5, TRUE)
    # `nclusters` above the number of draws: all draws are used:
    expect_warning(vs <- fun(nterms_max = 1, ndraws = 10, nclusters = 40),
                   "(here: 40)", fixed = TRUE)
    expect_nprj(vs, "search", S, FALSE)
    expect_warning(
      vs <- fun(nterms_max = 1, ndraws_pred = 10, nclusters_pred = 5),
      paste("`ndraws_pred` is ignored because argument `nclusters_pred` is",
            "also set (here: 5)"),
      fixed = TRUE
    )
    expect_nprj(vs, "eval", 5, TRUE)
    expect_no_warning(vs <- fun(nterms_max = 1, nclusters_pred = 40),
                      message = warn_any)
    expect_nprj(vs, "eval", S, FALSE)
    expect_no_warning(
      fun(nterms_max = 1, ndraws_pred = 10, nclusters_pred = 5,
          refit_prj = FALSE),
      message = warn_any
    )
    # L1 search:
    expect_warning(
      vs <- fun(method = "L1", ndraws = 10, nterms_max = 1),
      "`ndraws` is ignored because the L1 search"
    )
    expect_nprj(vs, "search", 1, TRUE)
    warns <- capture_warnings(
      fun(method = "L1", ndraws = 10, nclusters = 5, nterms_max = 1)
    )
    expect_length(grep(warn_any, warns), 1)
  }
  # New fold-wise searches of a `vsel` object with both arguments:
  vs <- suppressWarnings(funs$varsel(nterms_max = 1, ndraws = 10,
                                     nclusters = 5))
  expect_no_warning(
    cvvs <- cv_varsel(vs, validate_search = TRUE, nloo = 3, seed = 1,
                      verbose = 0),
    message = warn_any
  )
  expect_nprj(cvvs, "search", 5, TRUE)
})

test_that("clust_info() gives the number of draws or clusters", {
  info <- function(ndraws, nclusters) {
    unname(clust_info(ndraws, nclusters, S = 30))
  }
  expect_equal(info(400, NULL), list(FALSE, 30))
  expect_equal(info(10, NULL), list(FALSE, 10))
  expect_equal(info(NULL, NULL), list(FALSE, 30))
  expect_equal(info(NULL, 5), list(TRUE, 5))
  expect_equal(info(10, 5), list(TRUE, 5))
  expect_equal(info(NULL, 30), list(FALSE, 30))
  expect_equal(info(10, Inf), list(FALSE, 30))
})

test_that("a verbose K-fold CV works with all combinations of the arguments", {
  skip_on_cran()
  withr::local_options(projpred.mssg_ndraws = FALSE)
  S <- 30
  parts <- refm_args(S = S, parts = TRUE)
  # The "refits" are the full-data fit:
  ref <- suppressWarnings(do.call(init_refmodel, c(
    list(parts$fit), parts$args_ref,
    list(cvfun = function(folds) rep(list(parts$fit), max(folds)),
         cvrefbuilder = function(cvfit) {
           do.call(init_refmodel, c(
             list(cvfit[c("beta", "data")]), parts$args_ref
           ))
         })
  )))
  msgs <- function(...) {
    capture_messages(suppressWarnings(
      cv_varsel(ref, cv_method = "kfold", K = 2, nterms_max = 1, ...,
                verbose = 1)
    ))
  }
  expect_match(msgs(nclusters_pred = S), all = FALSE,
               "20 clusters and the performance evaluation with 30 draws")
  expect_match(msgs(nclusters = NULL, nclusters_pred = 5), all = FALSE,
               "30 draws and the performance evaluation with 5 clusters")
  expect_match(msgs(ndraws = 10, ndraws_pred = NULL), all = FALSE,
               "10 draws and the performance evaluation with 30 draws")
})

test_that("a `datafit` ignores `ndraws` without a message or a warning", {
  withr::local_options(projpred.mssg_ndraws = TRUE)
  dat <- refm_args(parts = TRUE)$args_ref$data
  dfit <- suppressWarnings(init_refmodel(
    NULL, data = dat, formula = y ~ x1 + x2, family = gaussian()
  ))
  expect_no_message(expect_no_warning(
    vs <- varsel(dfit, ndraws = 10, nterms_max = 1, verbose = 0),
    message = "is ignored"
  ), message = "number of draws")
  expect_equal(vs$nprjdraws_search, 1)
})

test_that("project() uses the one of `ndraws` and `nclusters` that is set", {
  withr::local_options(projpred.mssg_ndraws = FALSE)
  S <- 30
  parts <- refm_args(S = S, parts = TRUE)
  ref <- refm_args(S = S)
  prj <- function(object = ref, ...) {
    project(object, predictor_terms = "x1", ..., verbose = 0)
  }
  warn_any <- "is ignored"
  expect_no_warning(p <- prj(), message = warn_any)
  expect_length(p$wdraws_prj, S)
  expect_no_warning(p <- prj(nclusters = 5), message = warn_any)
  expect_length(p$wdraws_prj, 5)
  expect_no_warning(p <- prj(ndraws = 10), message = warn_any)
  expect_length(p$wdraws_prj, 10)
  expect_no_warning(p <- prj(ndraws = NULL), message = warn_any)
  expect_length(p$wdraws_prj, S)
  # One warning, also if project() calls itself for the reference model and if
  # proj_linpred() calls project():
  n_warn <- function(expr) {
    warns <- capture_warnings(expr)
    sum(grepl("`ndraws` is ignored because argument `nclusters` is also set",
              warns, fixed = TRUE))
  }
  expect_equal(n_warn(p <- prj(ndraws = 10, nclusters = 5)), 1)
  expect_length(p$wdraws_prj, 5)
  expect_equal(n_warn(
    p <- do.call(prj, c(list(parts$fit), parts$args_ref,
                        list(ndraws = 10, nclusters = 5)))
  ), 1)
  expect_length(p$wdraws_prj, 5)
  # `refit_prj = FALSE` ignores both arguments, except if project() changes it
  # to `TRUE`:
  vs <- varsel(ref, nterms_max = 1, verbose = 0)
  prj_vs <- function(predictor_terms) {
    project(vs, predictor_terms = predictor_terms, refit_prj = FALSE,
            ndraws = 10, nclusters = 5, verbose = 0)
  }
  expect_identical(vs$predictor_ranking, "x1")
  expect_equal(n_warn(prj_vs("x1")), 0)
  vs$predictor_ranking <- c("x2", "x1")
  expect_equal(n_warn(prj_vs("x1")), 1)
  expect_equal(n_warn(proj_linpred(
    ref, predictor_terms = "x1", ndraws = 10, nclusters = 5, verbose = 0,
    allow_nonconst_wdraws_prj = TRUE
  )), 1)
})

# Unused arguments in `...` -----------------------------------------------

test_that("close_arg() finds a misspelled argument name", {
  args <- c("object", "nterms_max", "stats", "K", "nclusters_pred")
  expect_identical(close_arg("nterm_max", args), "nterms_max")
  expect_identical(close_arg("sats", args), "stats")
  expect_identical(close_arg("nclusters_prd", args), "nclusters_pred")
  expect_identical(close_arg("Stats", args), "stats")
  # Short argument names: only a difference in the case:
  expect_identical(close_arg("k", args), "K")
  expect_identical(close_arg("x", args), NA_character_)
  expect_identical(close_arg("thresh_conv", args), NA_character_)
  # A swap of two adjacent letters:
  expect_identical(close_arg("nclsuters_pred", args), "nclusters_pred")
  expect_identical(close_arg("methdo", c("method", "K")), "method")
  expect_identical(close_arg("", args), NA_character_)
})

test_that("warn_unused_dots() and split_dots() warn about unused arguments", {
  f_args <- c("object", "nterms_max", "...")
  expect_no_warning(warn_unused_dots("f()", f_args))
  expect_warning(warn_unused_dots("f()", f_args, nterm_max = 2),
                 "f() ignores `nterm_max` (did you mean `nterms_max`?).",
                 fixed = TRUE)
  expect_warning(warn_unused_dots("f()", f_args, a = 1, 2),
                 "f() ignores these arguments: `a`, an unnamed argument.",
                 fixed = TRUE)
  expect_no_warning(warn_unused_dots("f()", f_args, B = 1, allowed = "B"))
  # `strict = FALSE`: only misspelled argument names:
  expect_no_warning(warn_unused_dots("f()", f_args, a = 1, strict = FALSE))
  expect_warning(
    warn_unused_dots("f()", f_args, a = 1, nterm_max = 2, strict = FALSE),
    paste("`nterm_max` (did you mean `nterms_max`?) is not an argument of",
          "f(). f() passes it to other functions, which can ignore it."),
    fixed = TRUE
  )
  # split_dots() matches prefixes as R does:
  arg_sets <- list(a = c("nterms_max"), b = c("cumulate"))
  expect_no_warning(
    dots <- split_dots("f()", list(nterms = 2, cumul = TRUE), arg_sets)
  )
  expect_identical(dots, list(a = list(nterms_max = 2),
                              b = list(cumulate = TRUE)))
  expect_warning(
    dots <- split_dots("f()", list(nterm_max = 2, cumulate = TRUE), arg_sets),
    "f() ignores `nterm_max` (did you mean `nterms_max`?).", fixed = TRUE
  )
  expect_length(dots$a, 0)
  expect_identical(dots$b, list(cumulate = TRUE))
  # Unnamed arguments go to the first function:
  expect_no_warning(dots <- split_dots("f()", list(2, cumulate = TRUE),
                                      arg_sets))
  expect_identical(unname(dots$a), list(2))
  expect_identical(dots$b, list(cumulate = TRUE))
  # An ambiguous prefix matches no argument:
  expect_warning(split_dots("f()", list(n = 1), list(a = c("na", "nb"))),
                 "f() ignores `n`.", fixed = TRUE)
})

test_that("the methods warn about unused or misspelled arguments", {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  ref <- refm_args()
  vs <- varsel(ref, nclusters = 2, nterms_max = 2, verbose = 0)
  prj <- project(vs, nterms = 1, verbose = 0)
  # Methods that ignore `...`:
  expect_warning(rk <- ranking(vs, nterm_max = 1),
                 "ranking() ignores `nterm_max` (did you mean `nterms_max`?)",
                 fixed = TRUE)
  expect_length(rk$fulldata, 2)
  expect_warning(formula(prj, nterms = 1), "formula() ignores `nterms`",
                 fixed = TRUE)
  expect_warning(formula(vs, nterms = 1, foo = 1), "formula() ignores `foo`",
                 fixed = TRUE)
  expect_warning(predictor_terms(prj, foo = 1),
                 "predictor_terms() ignores `foo`", fixed = TRUE)
  expect_warning(as.matrix(prj, nmscheme = "brms"),
                 "as.matrix() ignores `nmscheme` (did you mean `nm_scheme`?)",
                 fixed = TRUE)
  expect_warning(proj_linpred(prj, ndraws = 5),
                 "proj_linpred() ignores `ndraws`", fixed = TRUE)
  expect_warning(proj_predict(prj, ndraws = 5, .seed = 1),
                 "proj_predict() ignores `ndraws`", fixed = TRUE)
  # summary.vsel() and plot.vsel() use only `B` and `seed` of `...`:
  expect_warning(summary(vs, sats = "mlpd"),
                 "summary() ignores `sats` (did you mean `stats`?)",
                 fixed = TRUE)
  expect_warning(summary(vs, sed = 1),
                 "summary() ignores `sed` (did you mean `seed`?)", fixed = TRUE)
  expect_no_warning(summary(vs, B = 10, seed = 1), message = "ignores")
  # A prefix of an argument name is matched by R:
  expect_no_warning(smmry <- summary(vs, stat = "mlpd"))
  expect_true("mlpd" %in% names(smmry$perf_sub))
  expect_warning(plot(vs, foo = 1), "plot() ignores `foo`", fixed = TRUE)
  # Methods that pass their `...` to summary.vsel() name themselves:
  expect_warning(suggest_size(vs, foo = 1, warnings = FALSE),
                 "suggest_size() ignores `foo`", fixed = TRUE)
  expect_warning(capture.output(print(vs, foo = 1)),
                 "print() ignores `foo`", fixed = TRUE)
  expect_warning(performances(vs, foo = 1),
                 "performances() ignores `foo`", fixed = TRUE)
  expect_warning(performances(summary(vs), foo = 1),
                 "performances() ignores `foo`", fixed = TRUE)
  # Functions that pass `...` to other functions:
  expect_warning(
    varsel(ref, nclusters = 2, nclusters_prd = 5, nterms_max = 1, verbose = 0),
    paste("`nclusters_prd` (did you mean `nclusters_pred`?) is not an",
          "argument of varsel()."),
    fixed = TRUE
  )
  expect_warning(
    cv_varsel(ref, validate_search = FALSE, nclusters = 2, nterms_max = 1,
              k = 2, verbose = 0),
    "`k` (did you mean `K`?) is not an argument of cv_varsel()", fixed = TRUE
  )
  expect_warning(project(vs, nterms = 1, ndrws = 5, verbose = 0),
                 "`ndrws` (did you mean `ndraws`?)", fixed = TRUE)
  expect_warning(proj_linpred(vs, nterms = 1, ndrws = 5, verbose = 0),
                 "`ndrws` (did you mean `ndraws`?)", fixed = TRUE)
  # (The reference model has no `cvfun`, so run_cvfun() stops after the check.)
  expect_warning(expect_error(run_cvfun(ref, K = 2, sed = 1), "cvfun"),
                 "run_cvfun() ignores `sed` (did you mean `seed`?)",
                 fixed = TRUE)
  # An argument of the submodel fitter or of project() gives no warning:
  expect_no_warning(
    varsel(ref, nclusters = 2, nterms_max = 1, thresh_conv = 1e-8, verbose = 0)
  )
  expect_no_warning(proj_linpred(vs, nterms = 1, seed = 1, verbose = 0))
})

test_that("cv_proportions() and plot.ranking() split their `...`", {
  skip_on_cran()
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  ref <- refm_args()
  cvvs <- suppressWarnings(cv_varsel(
    ref, nclusters = 2, nclusters_pred = 2, nterms_max = 2, verbose = 0,
    seed = 5
  ))
  expect_no_warning(
    pr <- cv_proportions(cvvs, nterms_max = 1, cumulate = TRUE)
  )
  expect_identical(dim(pr), c(1L, 1L))
  expect_s3_class(pr, "cv_proportions_cumul")
  # Prefixes:
  expect_no_warning(pr <- cv_proportions(cvvs, nterms = 1, cumul = TRUE))
  expect_s3_class(pr, "cv_proportions_cumul")
  expect_warning(cv_proportions(cvvs, cumulat = TRUE, nterm_max = 1),
                 "cv_proportions() ignores `nterm_max`", fixed = TRUE)
  rk <- ranking(cvvs)
  expect_no_warning(plot(rk, cumulate = TRUE, text_angle = 30))
  expect_warning(plot(rk, cumulate = TRUE, txt_angle = 30),
                 "plot() ignores `txt_angle` (did you mean `text_angle`?)",
                 fixed = TRUE)
  expect_warning(plot(cv_proportions(rk), foo = 1), "plot() ignores `foo`",
                 fixed = TRUE)
})

test_that(paste(
  "varsel(), cv_varsel() and proj_linpred() work for a fit with the arguments",
  "of init_refmodel(), without a warning"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE,
                       projpred.warn_cvrefbuilder_NULL = FALSE)
  withr::local_seed(4720)
  S <- 20
  n <- 30
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dat$y <- dat$x1 + rnorm(n)
  fit <- list(beta = rbind(rnorm(S, sd = 0.1), 1 + rnorm(S, sd = 0.1),
                           rnorm(S, sd = 0.1)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    cbind(1, nd$x1, nd$x2) %*% fit$beta
  }
  # These arguments go through get_refmodel.default() to init_refmodel(). They
  # must not reach the submodel fitters, which have arguments `formula` and
  # `data` themselves:
  args_ref <- list(data = dat, formula = y ~ x1 + x2, family = gaussian(),
                   ref_predfun = ref_predfun, dis = rep(1, S))
  ref <- do.call(init_refmodel, c(list(fit), args_ref))
  vs <- NULL
  expect_no_warning(vs <- do.call(varsel, c(
    list(fit, nclusters = 2, nterms_max = 1, seed = 1, verbose = 0), args_ref
  )))
  vs_ref <- varsel(ref, nclusters = 2, nterms_max = 1, seed = 1, verbose = 0)
  expect_identical(ranking(vs)$fulldata, ranking(vs_ref)$fulldata)
  expect_equal(vs$summaries, vs_ref$summaries, tolerance = 1e-12)
  # (loo warns about the small number of draws.)
  expect_no_warning(cvvs <- withCallingHandlers(
    do.call(cv_varsel, c(
      list(fit, validate_search = FALSE, nclusters = 2, nterms_max = 1,
           verbose = 0), args_ref
    )),
    warning = function(w) {
      if (grepl("generalized Pareto", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  ))
  expect_s3_class(cvvs, "vsel")
  pl <- NULL
  expect_no_warning(pl <- do.call(proj_linpred, c(
    list(fit, predictor_terms = "x1", verbose = 0), args_ref
  )))
  pl_ref <- proj_linpred(ref, predictor_terms = "x1", verbose = 0)
  expect_equal(pl, pl_ref, tolerance = 1e-12)
  prj <- NULL
  expect_no_warning(prj <- do.call(project, c(
    list(fit, predictor_terms = c("x1", "x2"), verbose = 0), args_ref
  )))
  prj_ref <- project(ref, predictor_terms = c("x1", "x2"), verbose = 0)
  expect_equal(as.matrix(prj), as.matrix(prj_ref), tolerance = 1e-12)
  # A misspelled argument gives one warning, also when project() calls itself
  # without the arguments of init_refmodel():
  warns <- capture_warnings(do.call(project, c(
    list(fit, predictor_terms = "x1", ndrws = 5, verbose = 0), args_ref
  )))
  expect_length(warns, 1)
  expect_match(warns, "`ndrws` (did you mean `ndraws`?)", fixed = TRUE)
})

# Defunct functions, arguments and options --------------------------------

test_that("defunct functions, arguments and options give an error or warning", {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  ref <- refm_args()
  vs <- varsel(ref, nclusters = 2, nterms_max = 2, verbose = 0)
  prj <- project(vs, nterms = 1, verbose = 0)
  # Functions:
  expect_error(cvfolds(10, K = 2), "cvfolds\\(\\) is defunct",
               class = "defunctError")
  expect_error(solution_terms(vs), "ranking\\(\\)\\$fulldata",
               class = "defunctError")
  expect_error(solution_terms(prj), "predictor_terms\\(\\)",
               class = "defunctError")
  expect_error(solution_terms.vsel(vs), "ranking\\(object\\)\\$fulldata",
               class = "defunctError")
  # Arguments:
  for (arg in c("lambda_min_ratio", "nlambda", "thresh")) {
    expect_error(
      do.call(varsel, c(list(ref, verbose = 0), setNames(list(1), arg))),
      paste0("Argument `", arg, "` of varsel\\(\\) was removed. Use element `",
             arg, "` of argument `search_control` instead."),
      info = arg
    )
  }
  expect_error(cv_varsel(ref, nlambda = 10, verbose = 0),
               "Argument `nlambda` of cv_varsel\\(\\) was removed")
  # A prefix of a removed argument, as R matched it before:
  expect_error(varsel(ref, thr = 1e-4, verbose = 0),
               "Argument `thresh` of varsel\\(\\) was removed")
  expect_error(project(vs, solution = "x1", verbose = 0),
               "Argument `solution_terms` of project\\(\\) was removed")
  expect_error(project(vs, solution_terms = "x1", verbose = 0),
               "Use argument `predictor_terms` instead")
  expect_error(proj_linpred(vs, solution_terms = "x1", verbose = 0),
               "Argument `solution_terms` of project\\(\\) was removed")
  expect_error(as.matrix(prj, nm_scheme = "auto"),
               "Use `nm_scheme = NULL` instead")
  expect_error(
    cv_varsel(ref, cv_method = "kfold",
              cvfits = structure(list(fits = list(1, 2)), folds = c(1, 2)),
              verbose = 0),
    "Move the content of `cvfits\\$fits` one level up"
  )
  # Global options:
  withr::local_options(projpred.prll_cv = TRUE, projpred.check_conv = FALSE)
  warns <- capture_warnings(
    varsel(ref, nclusters = 2, nterms_max = 1, verbose = 0)
  )
  expect_identical(warns, c(
    paste("Global option `projpred.prll_cv` has no effect. Use global option",
          "`projpred.parallel_cv` instead."),
    paste("Global option `projpred.check_conv` has no effect. Use global",
          "option `projpred.check_convergence` instead.")
  ))  # One warning per option, also when project() calls itself without the
  # arguments of init_refmodel():
  p <- refm_args(parts = TRUE)
  warns <- capture_warnings(do.call(project, c(
    list(p$fit, predictor_terms = "x1", verbose = 0), p$args_ref
  )))
  expect_length(grep("has no effect", warns), 2)
})

test_that(paste(
  "ignored arguments and the name of the calling method do not reach the",
  "bootstrap of the AUC (through `...` of summary.vsel())"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  withr::local_seed(5193)
  S <- 30
  n <- 40
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dat$y <- rbinom(n, 1, plogis(dat$x1))
  fit <- list(beta = rbind(rnorm(S, sd = 0.1), 1 + rnorm(S, sd = 0.1),
                           rnorm(S, sd = 0.1)))
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) dat else newdata
    cbind(1, nd$x1, nd$x2) %*% fit$beta
  }
  ref <- suppressWarnings(init_refmodel(
    fit, data = dat, formula = y ~ x1 + x2, family = binomial(),
    ref_predfun = ref_predfun
  ))
  vs <- varsel(ref, nclusters = 2, nterms_max = 2, verbose = 0)
  expect_warning(
    sgg <- suggest_size(vs, stat = "auc", B = 20, foo = 1, warnings = FALSE),
    "suggest_size() ignores `foo`", fixed = TRUE
  )
  expect_true(is.numeric(sgg))
  expect_warning(
    capture.output(print(vs, stats = "auc", B = 20, foo = 1)),
    "print() ignores `foo`", fixed = TRUE
  )
})
