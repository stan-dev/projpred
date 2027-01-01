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

# Ignored `ndraws` --------------------------------------------------------

test_that("varsel() and cv_varsel() warn if they ignore `ndraws`", {
  skip_on_cran()
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  S <- 30
  ref <- refm_args(S = S)
  warn_any <- "`ndraws` is ignored"
  warn_ncl <- "`ndraws` is ignored because argument `nclusters` is not `NULL`"
  warn_l1 <- "`ndraws` is ignored because the L1 search"
  # The default `nclusters = 20` overrides `ndraws`:
  expect_warning(
    vs <- varsel(ref, ndraws = 10, nterms_max = 1, verbose = 0),
    paste0(warn_ncl, " \\(here: 20\\)")
  )
  expect_equal(vs$nprjdraws_search, 20)
  expect_true(vs$clust_used_search)
  # A re-used search gives no new warning:
  expect_no_warning(varsel(vs, refit_prj = FALSE, verbose = 0),
                    message = warn_any)
  # `nclusters` above the number of draws: all draws are used:
  expect_warning(
    vs <- varsel(ref, ndraws = 10, nclusters = 40, nterms_max = 1,
                 verbose = 0),
    "(here: 40)", fixed = TRUE
  )
  expect_equal(vs$nprjdraws_search, S)
  # With `nclusters = NULL`, `ndraws` takes effect:
  expect_no_warning(
    vs <- varsel(ref, ndraws = 10, nclusters = NULL, nterms_max = 1,
                 verbose = 0),
    message = warn_any
  )
  expect_equal(vs$nprjdraws_search, 10)
  expect_false(vs$clust_used_search)
  # Without `ndraws`, there is no warning:
  expect_no_warning(varsel(ref, nterms_max = 1, verbose = 0),
                    message = warn_any)
  # L1 search:
  expect_warning(
    varsel(ref, method = "L1", ndraws = 10, nclusters = NULL, nterms_max = 1,
           verbose = 0),
    warn_l1
  )
  # cv_varsel():
  expect_warning(
    cvvs <- cv_varsel(ref, validate_search = FALSE, ndraws = 10,
                      nterms_max = 1, verbose = 0),
    warn_ncl
  )
  expect_no_warning(cv_varsel(cvvs, validate_search = FALSE, verbose = 0),
                    message = warn_any)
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
    "varsel() ignores `nclusters_prd` (did you mean `nclusters_pred`?).",
    fixed = TRUE
  )
  # (`k` is the name of an argument of an internal function.)
  expect_error(
    cv_varsel(ref, validate_search = FALSE, nclusters = 2, nterms_max = 1,
              k = 2, verbose = 0),
    "cv_varsel() does not accept `k` in `...` (did you mean `K`?)",
    fixed = TRUE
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

# Names in `...` that no function uses ------------------------------------

# The warnings of `expr` about names in `...`.
dots_warns <- function(expr) {
  grep("ignore|is not an argument", capture_warnings(expr), value = TRUE)
}

# The warning of function `fun` (a string) for a misspelled `latent`.
msg_latnt <- function(fun) {
  paste0(fun, " ignores `latnt` (did you mean `latent`?).")
}

# The warning of function `fun` (a string) for the arguments `nms` of the
# functions that make the reference model, if the object has one already.
msg_has_ref <- function(fun, nms = "latent") {
  paste0(fun, " ignores ", paste0("`", nms, "`", collapse = ", "),
         ", because `object` has a reference model already. Use ",
         if (length(nms) > 1) "them" else "it", " in the call of ",
         "get_refmodel() or init_refmodel() that makes the reference model.")
}

test_that("fitter_args_all() has the arguments of the submodel fitters", {
  nms <- fitter_args_all()
  expect_false("..." %in% nms)
  expect_true(all(c("regul", "thresh_conv", "qa_updates_max", "control", "nAGQ",
                    "epsilon", "throw_warn_sdivmin", "do_check_conv") %in% nms))
  expect_false("print_msgs" %in% fitter_args("glm_ridge"))
  expect_error(fitter_args("foo"), "Unknown `fitter`")
  # The arguments that projpred sets itself are not known names:
  nms_set <- c("formula", "data", "family", "weights")
  expect_false(any(nms_set %in% nms))
  # fitter_args_all() has all fitters of the switch() in fitter_args():
  switch_call <- Filter(function(expr) {
    is.call(expr) && identical(expr[[1]], as.name("switch"))
  }, as.list(body(fitter_args)))[[1]]
  fitters <- setdiff(names(as.list(switch_call)), "")
  expect_gte(length(fitters), 12)
  nms_fitters <- unique(unlist(lapply(fitters, fitter_args)))
  expect_identical(setdiff(nms_fitters, c(nms, nms_set, "...")), character())
})

test_that("a name in `...` that no function uses gives one warning (fit)", {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE,
                       projpred.warn_cvrefbuilder_NULL = FALSE)
  p <- refm_args(parts = TRUE)
  # Calls function `fun` (a string) for the fit, with the arguments of
  # init_refmodel():
  with_fit <- function(fun, ...) {
    do.call(fun, c(list(p$fit, ...), p$args_ref))
  }
  # Functions that pass `...` to get_refmodel() and to the submodel fitters:
  vs <- NULL
  expect_identical(
    dots_warns(vs <- with_fit("varsel", latnt = TRUE, nclusters = 2,
                              nterms_max = 1, verbose = 0)),
    msg_latnt("varsel()")
  )
  expect_false(vs$refmodel$family$for_latent)
  expect_identical(
    dots_warns(with_fit("varsel", foo = 1, bar = 2, nclusters = 2,
                        nterms_max = 1, verbose = 0)),
    "varsel() ignores these arguments: `foo`, `bar`."
  )
  expect_identical(
    dots_warns(with_fit("cv_varsel", latnt = TRUE, validate_search = FALSE,
                        nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_latnt("cv_varsel()")
  )
  expect_identical(
    dots_warns(with_fit("project", latnt = TRUE, predictor_terms = "x1",
                        verbose = 0)),
    msg_latnt("project()")
  )
  expect_identical(
    dots_warns(with_fit("proj_linpred", latnt = TRUE, predictor_terms = "x1",
                        verbose = 0)),
    msg_latnt("proj_linpred()")
  )
  expect_identical(
    dots_warns(with_fit("proj_predict", latnt = TRUE, predictor_terms = "x1",
                        verbose = 0, .seed = 1)),
    msg_latnt("proj_predict()")
  )
  # run_cvfun() passes `...` only to get_refmodel(). (The reference model has
  # no `cvfun`, so run_cvfun() stops after the check.)
  expect_identical(
    dots_warns(try(with_fit("run_cvfun", latnt = TRUE, regul = 1, K = 2),
                   silent = TRUE)),
    paste("run_cvfun() ignores these arguments: `latnt` (did you mean",
          "`latent`?), `regul`.")
  )
  # Direct calls of the functions that make the reference model:
  expect_identical(dots_warns(with_fit("get_refmodel", latnt = TRUE)),
                   msg_latnt("get_refmodel()"))
  expect_identical(
    dots_warns(with_fit("get_refmodel", nterms_max = 1, regul = 1)),
    "get_refmodel() ignores these arguments: `nterms_max`, `regul`."
  )
  expect_identical(dots_warns(with_fit("init_refmodel", latnt = TRUE)),
                   msg_latnt("init_refmodel()"))
  expect_identical(dots_warns(extend_family(binomial(), latnt = TRUE)),
                   msg_latnt("extend_family()"))
  # A get_refmodel() or extend_family() call in an argument checks its own
  # `...`:
  expect_identical(
    dots_warns(varsel(with_fit("get_refmodel", latnt = TRUE), nclusters = 2,
                      nterms_max = 1, verbose = 0)),
    msg_latnt("get_refmodel()")
  )
  expect_identical(
    dots_warns(project(with_fit("get_refmodel", latnt = TRUE),
                       predictor_terms = "x1", verbose = 0)),
    msg_latnt("get_refmodel()")
  )
  args_no_fam <- p$args_ref[setdiff(names(p$args_ref), "family")]
  fam_foo <- quote(extend_family(gaussian(), foo = 1))
  expect_identical(
    dots_warns(do.call("init_refmodel",
                       c(list(p$fit, family = fam_foo), args_no_fam))),
    "extend_family() ignores `foo`."
  )
  expect_identical(
    dots_warns(do.call("varsel", c(
      list(p$fit, family = fam_foo, nclusters = 2, nterms_max = 1,
           verbose = 0),
      args_no_fam
    ))),
    "extend_family() ignores `foo`."
  )
  expect_identical(
    dots_warns(do.call("project", c(
      list(p$fit, family = fam_foo, predictor_terms = "x1", verbose = 0),
      args_no_fam
    ))),
    "extend_family() ignores `foo`."
  )
  # Names with the start "aug":
  expect_identical(
    dots_warns(with_fit("varsel", augmented = TRUE, nclusters = 2,
                        nterms_max = 1, verbose = 0)),
    paste0("varsel() ignores `augmented`. ", aug_hint())
  )
  # A prefix of several argument names: R stops after the warning.
  msg_augdat <- function(fun) {
    paste0("`augdat` is not an argument of ", fun, ", but the start of ",
           "these argument names: `augdat_y_unqs`, `augdat_link`, ",
           "`augdat_ilink`, `augdat_args_link`, `augdat_args_ilink`. R stops ",
           "if it cannot match `augdat` to one of them. ", aug_hint())
  }
  expect_identical(
    dots_warns(try(with_fit("varsel", augdat = TRUE, verbose = 0),
                   silent = TRUE)),
    msg_augdat("varsel()")
  )
  expect_error(
    suppressWarnings(with_fit("varsel", augdat = TRUE, verbose = 0)),
    "matches multiple formal arguments"
  )
  expect_identical(
    dots_warns(try(with_fit("get_refmodel", augdat = TRUE), silent = TRUE)),
    msg_augdat("get_refmodel()")
  )
  expect_identical(
    dots_warns(try(with_fit("get_refmodel", augdat_args = list()),
                   silent = TRUE)),
    paste("`augdat_args` is not an argument of get_refmodel(), but the start",
          "of these argument names: `augdat_args_link`, `augdat_args_ilink`.",
          "R stops if it cannot match `augdat_args` to one of them.")
  )
  # With the full names in the call, R does not match the prefix and does not
  # stop:
  refm <- NULL
  expect_identical(
    dots_warns(refm <- with_fit("get_refmodel", augdat_args = list(),
                                augdat_args_link = list(),
                                augdat_args_ilink = list())),
    paste0("get_refmodel() ignores `augdat_args`. ", aug_hint())
  )
  expect_s3_class(refm, "refmodel")
  # Arguments of the submodel fitters, of get_refmodel() and a prefix of an
  # argument give no warning:
  expect_identical(
    dots_warns(vs <- with_fit("varsel", regul = 1e-3, thresh_conv = 1e-8,
                              control = lme4::lmerControl(), latent = FALSE,
                              nclusters = 2, nterms = 1, verbose = 0)),
    character()
  )
  expect_length(ranking(vs)$fulldata, 1)
  expect_identical(
    dots_warns(do.call("varsel", c(
      list(p$fit, fam = gaussian(), nclusters = 2, nterms_max = 1,
           verbose = 0),
      args_no_fam
    ))),
    character()
  )
  # A prefix that R cannot match, because the call also has the full names:
  expect_identical(
    dots_warns(with_fit("varsel", d_t = NULL, d_test = NULL, nclusters = 2,
                        nterms_max = 1, verbose = 0)),
    "varsel() ignores `d_t`."
  )
  # A prefix of an argument of the fitter callbacks:
  expect_identical(
    dots_warns(with_fit("varsel", reg = 1e-3, nclusters = 2, nterms_max = 1,
                        verbose = 0)),
    "varsel() can ignore `reg`. Use the full argument name `regul`."
  )
  # A prefix of two of these arguments. (varsel() stops for `thr`, a prefix
  # of the removed argument `thresh`.)
  expect_identical(
    dots_warns(with_fit("project", thr = FALSE, predictor_terms = "x1",
                        verbose = 0)),
    paste("project() can ignore `thr`. Use one of the full argument names",
          "`thresh_conv`, `throw_warn_sdivmin`.")
  )
})

test_that(paste(
  "an argument of get_refmodel() gives a warning for an object that has a",
  "reference model"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  ref <- refm_args()
  vs <- varsel(ref, nclusters = 2, nterms_max = 2, verbose = 0)
  prj <- project(vs, nterms = 1, verbose = 0)
  expect_identical(
    dots_warns(varsel(ref, latent = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    msg_has_ref("varsel()")
  )
  expect_identical(
    dots_warns(varsel(vs, latent = TRUE, dis = NULL, refit_prj = FALSE,
                      verbose = 0)),
    msg_has_ref("varsel()", c("latent", "dis"))
  )
  expect_identical(
    dots_warns(varsel(prj, latent = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    msg_has_ref("varsel()")
  )
  expect_identical(
    dots_warns(cv_varsel(ref, latent = TRUE, validate_search = FALSE,
                         nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_has_ref("cv_varsel()")
  )
  expect_identical(
    dots_warns(cv_varsel(vs, latent = TRUE, validate_search = FALSE,
                         verbose = 0)),
    msg_has_ref("cv_varsel()")
  )
  expect_identical(
    dots_warns(project(ref, latent = TRUE, predictor_terms = "x1",
                       verbose = 0)),
    msg_has_ref("project()")
  )
  expect_identical(
    dots_warns(project(vs, latent = TRUE, nterms = 1, verbose = 0)),
    msg_has_ref("project()")
  )
  expect_identical(
    dots_warns(proj_linpred(ref, latent = TRUE, predictor_terms = "x1",
                            verbose = 0)),
    msg_has_ref("proj_linpred()")
  )
  expect_identical(
    dots_warns(proj_epred(ref, latent = TRUE, predictor_terms = "x1",
                          verbose = 0)),
    msg_has_ref("proj_epred()")
  )
  expect_identical(dots_warns(proj_epred(prj, foo = 1)),
                   "proj_epred() ignores `foo`.")
  expect_identical(dots_warns(try(run_cvfun(ref, latent = TRUE, K = 2),
                                  silent = TRUE)),
                   msg_has_ref("run_cvfun()"))
  for (obj in list(ref, vs, prj)) {
    expect_identical(dots_warns(get_refmodel(obj, latent = TRUE)),
                     msg_has_ref("get_refmodel()"))
  }
  # A name that no function knows:
  expect_identical(
    dots_warns(varsel(ref, latnt = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    "varsel() ignores `latnt`."
  )
  expect_identical(dots_warns(get_refmodel(ref, foo = 1)),
                   "get_refmodel() ignores `foo`.")
  expect_identical(
    dots_warns(varsel(ref, augmented = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    paste0("varsel() ignores `augmented`. ", aug_hint())
  )
  # (`augdat` is the start of argument names of extend_family().)
  expect_identical(
    dots_warns(varsel(ref, augdat = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    msg_has_ref("varsel()", "augdat")
  )
  # `cvfits` is an argument of init_refmodel() and of cv_varsel():
  expect_identical(
    dots_warns(cv_varsel(ref, cvfits = NULL, validate_search = FALSE,
                         nclusters = 2, nterms_max = 1, verbose = 0)),
    character()
  )
  # A prefix of an argument of get_refmodel():
  expect_identical(
    dots_warns(varsel(ref, lat = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    msg_has_ref("varsel()", "lat")
  )
  # Arguments that projpred sets itself for the submodel fitters:
  expect_identical(
    dots_warns(varsel(ref, family = binomial(), nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    msg_has_ref("varsel()", "family")
  )
  expect_identical(
    dots_warns(varsel(ref, weights = rep(1, 40), nclusters = 2,
                      nterms_max = 1, verbose = 0)),
    "varsel() ignores `weights`."
  )
  # A prefix that R matches, and one that it cannot match, because the call
  # also has the full names:
  expect_identical(
    dots_warns(vs1 <- varsel(ref, nclusters = 2, nterms = 1, verbose = 0)),
    character()
  )
  expect_length(ranking(vs1)$fulldata, 1)
  expect_identical(
    dots_warns(varsel(ref, d_t = NULL, d_test = NULL, nclusters = 2,
                      nterms_max = 1, verbose = 0)),
    "varsel() ignores `d_t`."
  )
  # Arguments of the submodel fitters through cv_varsel.vsel():
  expect_identical(
    dots_warns(cv_varsel(vs, regul = 1e-3, validate_search = FALSE,
                         verbose = 0)),
    character()
  )
  # A run_cvfun() call in an argument checks its own `...`:
  expect_identical(
    dots_warns(try(
      cv_varsel(ref, cv_method = "kfold",
                cvfits = run_cvfun(ref, K = 2, sed = 1), verbose = 0),
      silent = TRUE
    )),
    "run_cvfun() ignores `sed` (did you mean `seed`?)."
  )
})

test_that("the `cvrefbuilder` calls of K-fold CV give no warning", {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  p <- refm_args(parts = TRUE)
  S <- length(p$args_ref$dis)
  cvfun <- function(folds) {
    lapply(seq_len(max(folds)), function(k) {
      list(beta = p$fit$beta, data = p$fit$data[folds != k, , drop = FALSE])
    })
  }
  # As the default `cvrefbuilder` functions for rstanarm and brms fits, this
  # one passes names that are not for init_refmodel():
  cvrefbuilder <- function(cvfit) {
    init_refmodel(cvfit, data = cvfit$data, formula = y ~ x1 + x2,
                  family = gaussian(), ref_predfun = p$args_ref$ref_predfun,
                  dis = rep(1, S), nterms_max = 1, regul = 1e-3,
                  called_from_cvrefbuilder = TRUE)
  }
  ref <- suppressWarnings(do.call(init_refmodel, c(
    list(p$fit, cvfun = cvfun, cvrefbuilder = cvrefbuilder), p$args_ref
  )))
  cvvs <- NULL
  expect_identical(
    dots_warns(cvvs <- cv_varsel(ref, cv_method = "kfold", K = 2, nclusters = 2,
                                 nterms_max = 1, regul = 1e-3, verbose = 0,
                                 seed = 1)),
    character()
  )
  expect_s3_class(cvvs, "vsel")
})

test_that(paste(
  "an unknown name in `...` gives no warning with a custom divergence",
  "minimizer"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  p <- refm_args(parts = TRUE)
  divmin_cust <- function(...) divmin(...)
  ref_cust <- suppressWarnings(do.call(init_refmodel, c(
    list(p$fit, div_minimizer = divmin_cust), p$args_ref
  )))
  expect_identical(
    dots_warns(varsel(ref_cust, foo = 1, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    character()
  )
  expect_identical(
    dots_warns(do.call("varsel", c(
      list(p$fit, div_minimizer = divmin_cust, foo = 1, nclusters = 2,
           nterms_max = 1, verbose = 0),
      p$args_ref
    ))),
    character()
  )
  # A misspelled argument still gives a warning:
  expect_identical(
    dots_warns(varsel(ref_cust, nclusters_prd = 2, nclusters = 2,
                      nterms_max = 1, verbose = 0)),
    paste("`nclusters_prd` (did you mean `nclusters_pred`?) is not an",
          "argument of varsel(). varsel() passes it to other functions, which",
          "can ignore it.")
  )
  # An argument of get_refmodel() too:
  expect_identical(
    dots_warns(varsel(ref_cust, latent = TRUE, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    msg_has_ref("varsel()")
  )
  # projpred's alternative GLM fitter is not a custom one:
  withr::local_options(projpred.glm_fitter = "fit_glm_callback")
  ref <- refm_args()
  expect_identical(
    dots_warns(varsel(ref, foo = 1, singular.ok = TRUE, nclusters = 2,
                      nterms_max = 1, verbose = 0)),
    "varsel() ignores `foo`."
  )
  # A custom GLM fitter (divmin() finds it in the global environment):
  fit_glm_tst <- function(...) fit_glm_ridge_callback(...)
  assign("projpred_fit_glm_tst", fit_glm_tst, envir = globalenv())
  withr::defer(rm("projpred_fit_glm_tst", envir = globalenv()))
  withr::local_options(projpred.glm_fitter = "projpred_fit_glm_tst")
  expect_identical(
    dots_warns(varsel(ref, foo = 1, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    character()
  )
})

test_that("the names in `...` are checked for rstanarm and brms fits", {
  # (The fits come from `setup.R`.)
  skip_if_not(exists("args_fit"))
  tstsetups <- intersect(
    c("rstanarm.glm.brnll.stdformul.without_wobs.without_offs",
      "brms.glm.poiss.stdformul.with_wobs.with_offs"),
    names(args_fit)
  )
  skip_if(length(tstsetups) == 0)
  for (tstsetup in tstsetups) {
    is_brms <- startsWith(tstsetup, "brms.")
    fit <- get_fit(tstsetup)
    trm <- "xco.1"
    # A misspelled `latent`:
    refm <- NULL
    expect_identical(dots_warns(refm <- get_refmodel(fit, latnt = TRUE)),
                     msg_latnt("get_refmodel()"), info = tstsetup)
    expect_false(refm$family$for_latent, info = tstsetup)
    vs <- NULL
    expect_identical(
      dots_warns(vs <- varsel(fit, latnt = TRUE, nclusters = 2,
                              nclusters_pred = 2, nterms_max = 1, verbose = 0,
                              seed = seed_tst)),
      msg_latnt("varsel()"), info = tstsetup
    )
    expect_false(vs$refmodel$family$for_latent, info = tstsetup)
    expect_identical(
      dots_warns(project(fit, latnt = TRUE, predictor_terms = trm,
                         nclusters = 2, verbose = 0, seed = seed_tst)),
      msg_latnt("project()"), info = tstsetup
    )
    # Names with the start "aug":
    expect_identical(dots_warns(get_refmodel(fit, augmented = TRUE)),
                     paste0("get_refmodel() ignores `augmented`. ", aug_hint()),
                     info = tstsetup)
    # (R stops after the warning.)
    expect_match(
      dots_warns(try(get_refmodel(fit, augdat = TRUE), silent = TRUE)),
      "^`augdat` is not an argument of get_refmodel\\(\\), but the start of",
      info = tstsetup
    )
    expect_match(
      dots_warns(try(varsel(fit, augdat = TRUE, verbose = 0), silent = TRUE)),
      "^`augdat` is not an argument of varsel\\(\\), but the start of",
      info = tstsetup
    )
    expect_error(suppressWarnings(get_refmodel(fit, augdat = TRUE)),
                 "matches multiple formal arguments", info = tstsetup)
    # An argument of get_refmodel() for an object with a reference model:
    refm <- get_refmodel(fit)
    expect_identical(
      dots_warns(project(refm, latent = TRUE, predictor_terms = trm,
                         nclusters = 2, verbose = 0, seed = seed_tst)),
      msg_has_ref("project()"), info = tstsetup
    )
    # The arguments of the get_refmodel() method of the fit are known. (The
    # latent projection does not support the observation weights of the brms
    # fit.)
    expect_identical(
      dots_warns(refm <- get_refmodel(fit, latent = !is_brms, dis = NULL)),
      character(), info = tstsetup
    )
    expect_identical(refm$family$for_latent, !is_brms, info = tstsetup)
    expect_identical(
      dots_warns(vs <- varsel(fit, brms_seed = 1, regul = 1e-3, nclusters = 2,
                              nclusters_pred = 2, nterms_max = 1, verbose = 0,
                              seed = seed_tst)),
      if (is_brms) character() else "varsel() ignores `brms_seed`.",
      info = tstsetup
    )
    if (!is_brms) {
      # The arguments of the augmented-data projection for a binary response:
      expect_identical(
        dots_warns(refm <- get_refmodel(
          fit, augdat_y_unqs = c("0", "1"), augdat_link = augdat_link_binom,
          augdat_ilink = augdat_ilink_binom
        )),
        character(), info = tstsetup
      )
      expect_true(refm$family$for_augdat, info = tstsetup)
    }
  }
})

# Names in `...` that match arguments of internal functions ----------------

test_that("internal_dots_funs() has the internal functions that get `...`", {
  # Applies `visit` to each call in the body of function `fun`:
  walk_calls <- function(fun, visit) {
    walk <- function(expr) {
      if (!is.call(expr)) {
        return(invisible(NULL))
      }
      visit(expr)
      for (i in seq_along(expr)) {
        if (is.call(expr[[i]])) walk(expr[[i]])
      }
    }
    walk(body(fun))
  }
  # How function `fun` can pass `...` on: the functions that it calls with
  # `...` as an argument, the function arguments of lapply(), par_lapply() and
  # call_with_args() in such calls, and the targets of all do.call() and
  # do_call() calls (a list from `...` can reach them in a variable):
  dots_uses <- function(fun) {
    res <- character()
    walk_calls(fun, function(expr) {
      head <- paste(deparse(expr[[1]]), collapse = "")
      args <- as.character(expr)[-1]
      if (head %in% c("do.call", "do_call")) {
        res <<- c(res, paste0(head, "(", args[1], ")"))
      } else if ("..." %in% args) {
        res <<- c(res, head)
        if (head %in% c("lapply", "par_lapply", "call_with_args")) {
          nms <- names(expr)[-1] %||% rep("", length(args))
          funs_arg <- c(args[nms == ""][2],
                        args[nms %in% c("FUN", ".FUN", ".fun")])
          res <<- c(res, grep("^[A-Za-z._][A-Za-z0-9._]*$", funs_arg,
                              value = TRUE))
        }
      }
    })
    setdiff(unique(res), "...")
  }
  # The names of the arguments of the closure `nm` that `fun` defines:
  closure_args <- function(fun, nm) {
    res <- NULL
    walk_calls(fun, function(expr) {
      if (identical(expr[[1]], as.name("<-")) &&
          identical(expr[[2]], as.name(nm)) && is.call(expr[[3]]) &&
          identical(expr[[3]][[1]], as.name("function"))) {
        res <<- c(res, names(expr[[3]][[2]]))
      }
    })
    unique(res)
  }
  # Allowed next to internal_dots_funs(): closures of the internal functions
  # (their arguments are in internal_dots_args()); list() (`...` as one
  # list); get_refmodel() and the exported functions that a default method or
  # a prediction function calls with `...`; the function for one projection;
  # and the known do.call() and do_call() calls:
  ok <- c("fetch_submodl", "eval_fd", "one_obs", "one_fold", "list",
          "get_refmodel", "project", "proj_linpred", "onesub_fun",
          "do.call(varsel)", "do.call(cv_varsel)", "do.call(project)",
          "do.call(refmodel$div_minimizer)",
          "do.call(rbind)", "do.call(c)", "do_call(c)", "do_call(.fun)")
  starts <- list(
    varsel = c("varsel.default", "varsel.refmodel"),
    cv_varsel = c("cv_varsel.default", "cv_varsel.refmodel"),
    project = "project",
    proj_linpred = c("proj_linpred", "proj_epred", "project"),
    proj_predict = c("proj_predict", "project")
  )
  for (path in names(starts)) {
    funs <- internal_dots_funs(path)
    uses <- unique(unlist(lapply(c(starts[[path]], funs), function(nm) {
      dots_uses(get(nm, mode = "function"))
    })))
    expect_identical(setdiff(uses, c(funs, ok)), character(), info = path)
    args_int <- internal_dots_args(path)
    expect_true(all(c("nterms", "reweighting_args", "search_control",
                      "size_j", "projpred_var") %in% args_int$before),
                info = path)
    # Arguments that `...` can set:
    expect_false(any(c("...", "throw_warn_sdivmin", "do_check_conv", "regul",
                       "weights") %in% unlist(args_int)), info = path)
    expect_identical(intersect(args_int$before, args_int$after), character(),
                     info = path)
  }
  # R matches an argument after `...` only by its exact name:
  expect_true("call" %in% internal_dots_args("varsel")$after)
  expect_true(".backend" %in% internal_dots_args("cv_varsel")$after)
  # The arguments of the closures that get `...`:
  expect_identical(closure_args(perf_eval, "fetch_submodl"), c("size_j", "..."))
  args_obs <- closure_args(loo_varsel, "one_obs")
  expect_identical(args_obs,
                   c("run_index", "lw_i", "rk", "verbose_obs", "..."))
  args_fold <- closure_args(kfold_varsel, "one_fold")
  expect_identical(args_fold, c("fold", "rk", "k", "verbose_fold", "..."))
  expect_identical(closure_args(loo_varsel, "eval_fd"), "...")
  expect_true(all(setdiff(c(args_obs, args_fold), "...") %in%
                    internal_dots_args("cv_varsel")$before))
  # The arguments of .select() are not on the path of project():
  expect_false("method" %in% unlist(internal_dots_args("project")))
  # The functions of proj_helper():
  expect_true(all(c("onesub_fun", "proj", "extract_y_ind") %in%
                    internal_dots_args("proj_linpred")$before))
  expect_true("nresample_clusters" %in%
                internal_dots_args("proj_predict")$before)
})

test_that(paste(
  "a name in `...` that matches an argument of an internal function gives",
  "an error"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE)
  p <- refm_args(parts = TRUE)
  ref <- refm_args()
  vs <- varsel(ref, nclusters = 2, nterms_max = 2, verbose = 0)
  prj <- project(vs, nterms = 1, verbose = 0)
  with_fit <- function(fun, ...) {
    do.call(fun, c(list(p$fit, ...), p$args_ref))
  }
  # The message of the error of `expr`:
  err_msg <- function(expr) {
    gsub("[[:space:]]+", " ",
         conditionMessage(tryCatch(expr, error = identity)))
  }
  msg_int <- function(fun, nm, args = nm) {
    paste0(fun, " does not accept `", nm, "` in `...`, because the name ",
           "matches the argument", if (length(args) > 1) "s", " ",
           paste0("`", args, "`", collapse = ", "),
           " of an internal function of projpred.")
  }
  # R cannot match `nterms` to `nterms_max`, because the call has
  # `nterms_max`. Without the error, perf_eval() takes `nterms`:
  expect_identical(
    err_msg(varsel(ref, nterms_max = 1, nterms = 2, nclusters = 2,
                   verbose = 0)),
    msg_int("varsel()", "nterms")
  )
  expect_identical(
    err_msg(with_fit("varsel", nterms_max = 1, nterms = 2, nclusters = 2,
                     verbose = 0)),
    msg_int("varsel()", "nterms")
  )
  expect_identical(
    err_msg(cv_varsel(ref, reweighting_args = list(), validate_search = FALSE,
                      nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_int("cv_varsel()", "reweighting_args")
  )
  expect_identical(
    err_msg(with_fit("cv_varsel", reweighting_args = list(),
                     validate_search = FALSE, nclusters = 2, nterms_max = 1,
                     verbose = 0)),
    msg_int("cv_varsel()", "reweighting_args")
  )
  # A prefix of an argument of an internal function:
  expect_identical(
    err_msg(cv_varsel(ref, y_t = 1, validate_search = FALSE, nclusters = 2,
                      nterms_max = 1, verbose = 0)),
    msg_int("cv_varsel()", "y_t", "y_test")
  )
  expect_identical(
    err_msg(varsel(ref, nclust = 5, nclusters = 2, nclusters_pred = 2,
                   nterms_max = 1, verbose = 0)),
    msg_int("varsel()", "nclust", "nclusters")
  )
  expect_identical(
    err_msg(cv_varsel(ref, nclust = 5, nclusters = 2, nclusters_pred = 2,
                      validate_search = FALSE, nterms_max = 1, verbose = 0)),
    msg_int("cv_varsel()", "nclust", c("nclusters", "nclusters_pred"))
  )
  # An argument that proj_to_submodl() sets for the divergence minimizer:
  expect_identical(
    err_msg(varsel(ref, projpred_var = 1, nclusters = 2, nterms_max = 1,
                   verbose = 0)),
    msg_int("varsel()", "projpred_var")
  )
  # project() and the prediction functions:
  expect_identical(
    err_msg(project(ref, return_preds = TRUE, predictor_terms = "x1",
                    verbose = 0)),
    msg_int("project()", "return_preds")
  )
  expect_identical(
    err_msg(with_fit("project", return_preds = TRUE, predictor_terms = "x1",
                     verbose = 0)),
    msg_int("project()", "return_preds")
  )
  expect_identical(
    err_msg(proj_linpred(ref, return_preds = TRUE, predictor_terms = "x1",
                         verbose = 0)),
    msg_int("proj_linpred()", "return_preds")
  )
  expect_identical(
    err_msg(proj_predict(vs, return_preds = TRUE, nterms = 1, verbose = 0,
                         .seed = 1)),
    msg_int("proj_predict()", "return_preds")
  )
  # The arguments of .select() are not on the path of project(), so a fitter
  # argument with the name of one of them gives no error and no warning:
  expect_identical(
    dots_warns(project(ref, method = "x", predictor_terms = "x1",
                       verbose = 0)),
    character()
  )
  # Arguments of submodel fitters that are prefixes of arguments of internal
  # functions (`fit` of mgcv::gam() and `fit_idx`, `offset` and
  # `offset_test`):
  expect_identical(
    err_msg(varsel(ref, fit = TRUE, nclusters = 2, nterms_max = 1,
                   verbose = 0)),
    msg_int("varsel()", "fit", "fit_idx")
  )
  expect_identical(
    err_msg(cv_varsel(ref, offset = rep(0, 40), validate_search = FALSE,
                      nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_int("cv_varsel()", "offset", "offset_test")
  )
  # Arguments of lapply(), of a closure and of par_lapply():
  expect_identical(
    err_msg(varsel(ref, FUN = 1, nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_int("varsel()", "FUN")
  )
  expect_identical(
    err_msg(cv_varsel(ref, verbose_obs = 1, validate_search = FALSE,
                      nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_int("cv_varsel()", "verbose_obs")
  )
  expect_identical(
    err_msg(cv_varsel(ref, .backend = 1, validate_search = FALSE,
                      nclusters = 2, nterms_max = 1, verbose = 0)),
    msg_int("cv_varsel()", ".backend")
  )
  # R does not match a prefix of an argument after `...` (`.backend` of
  # par_lapply()), so it gives the warning for an unknown name:
  expect_identical(
    dots_warns(cv_varsel(ref, .ba = 1, validate_search = FALSE, nclusters = 2,
                         nterms_max = 1, verbose = 0)),
    "cv_varsel() ignores `.ba`."
  )
  # Arguments of proj_helper() and of the functions for one projection:
  expect_identical(
    err_msg(proj_linpred(vs, onesub_fun = 1, nterms = 1, verbose = 0)),
    msg_int("proj_linpred()", "onesub_fun")
  )
  expect_identical(
    err_msg(proj_predict(vs, proj = 1, nterms = 1, verbose = 0, .seed = 1)),
    msg_int("proj_predict()", "proj")
  )
  # The functions that check `...` do not match a name to their own
  # arguments (`fun`):
  expect_identical(
    dots_warns(varsel(ref, fun = 1, nclusters = 2, nterms_max = 1,
                      verbose = 0)),
    "varsel() ignores `fun`."
  )
  expect_identical(
    dots_warns(do.call("cv_varsel", c(
      list(p$fit, fun = 1, validate_search = FALSE, nclusters = 2,
           nterms_max = 1, verbose = 0),
      p$args_ref
    ))),
    "cv_varsel() ignores `fun`."
  )
  expect_identical(
    dots_warns(proj_linpred(vs, fun = 1, nterms = 1, verbose = 0)),
    "proj_linpred() ignores `fun`."
  )
  expect_identical(dots_warns(proj_linpred(prj, fun = 1)),
                   "proj_linpred() ignores `fun`.")
  # With such a name, the check for the removed arguments still runs:
  expect_error(
    suppressWarnings(varsel(ref, fun = 1, nlambda = 5, verbose = 0)),
    "Argument `nlambda` of varsel\\(\\) was removed"
  )
})

test_that(paste(
  "the arguments of a get_refmodel() method do not reach the internal",
  "functions"
), {
  withr::local_options(projpred.mssg_ndraws = FALSE, projpred.warn_psis = FALSE,
                       projpred.warn_cvrefbuilder_NULL = FALSE)
  p <- refm_args(parts = TRUE)
  # A fit with a get_refmodel() method that has an argument `newdata` (as
  # brms::get_refmodel.brmsfit()). `newdata` is a prefix of the argument
  # `newdata_test` of perf_eval():
  fit_cls <- structure(p$fit, class = "projpred_tst_dots")
  registerS3method(
    "get_refmodel", "projpred_tst_dots",
    function(object, newdata = NULL, ...) init_refmodel(unclass(object), ...),
    envir = asNamespace("projpred")
  )
  withr::defer(rm(
    "get_refmodel.projpred_tst_dots",
    envir = asNamespace("projpred")[[".__S3MethodsTable__."]]
  ))
  run <- function(fun, ...) {
    do.call(fun, c(list(fit_cls, nclusters = 2, nterms_max = 1, verbose = 0,
                        seed = 1, ...), p$args_ref))
  }
  newdata <- p$fit$data[1:5, ]
  vs <- NULL
  expect_identical(dots_warns(vs <- run("varsel", newdata = newdata)),
                   character())
  expect_equal(vs$summaries, run("varsel")$summaries)
  # (With the LOO validated search, perf_eval() uses `newdata_test`.)
  cvvs <- NULL
  expect_identical(dots_warns(cvvs <- run("cv_varsel", newdata = newdata)),
                   character())
  cvvs_ref <- suppressWarnings(run("cv_varsel"))
  expect_equal(cvvs$summaries, cvvs_ref$summaries)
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
