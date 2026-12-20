# Errors about user input name the function that the user called (in the
# format of rlang::abort()), not an internal helper.

# A Gaussian reference model with simulated draws (no model fit is necessary).
# `x1` has a large effect, the other variables have none. With `mo = TRUE`,
# the formula also has the term `mo(xo)`. `fml` replaces the formula, and `...`
# goes to init_refmodel().
err_refm <- function(S = 30, n = 40, seed = 4719, mo = FALSE, fml = NULL,
                     ...) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                    xo = rep(0:3, length.out = n))
  dat$y <- 2 * dat$x1 + rnorm(n)
  dat$t <- rnorm(n)
  dat$o <- 0
  fit <- list(beta = rbind(rnorm(S, sd = 0.1), 2 + rnorm(S, sd = 0.1)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    cbind(1, nd$x1) %*% fit$beta
  }
  if (is.null(fml)) {
    fml <- if (mo) y ~ x1 + x2 + mo(xo) else y ~ x1 + x2 + x3
  }
  suppressWarnings(init_refmodel(fit, data = dat, formula = fml,
                                 family = gaussian(),
                                 ref_predfun = ref_predfun, dis = rep(1, S),
                                 ...))
}

# Expects an error of rlang::abort() with a message that matches `regexp` and
# with a call of the function `fun` (a name or a call such as
# `quote(posterior::as_draws_matrix)`).
expect_err_call <- function(object, regexp, fun) {
  e <- expect_error(object, regexp, class = "rlang_error")
  expect_identical(conditionCall(e)[[1]], fun)
  return(invisible(e))
}

local_err_opts <- function(.local_envir = parent.frame()) {
  withr::local_options(projpred.verbose = 0, projpred.mssg_ndraws = FALSE,
                       projpred.mssg_cut_search = FALSE,
                       projpred.warn_psis = FALSE,
                       .local_envir = .local_envir)
}

# The five cases of the API review -----------------------------------------

test_that("an invalid `method` names varsel() or cv_varsel()", {
  local_err_opts()
  ref <- err_refm()
  msg <- "^`method` must be one of \"forward\" or \"L1\", not \"lasso\"\\.$"
  expect_err_call(varsel(ref, method = "lasso"), msg, as.name("varsel"))
  expect_err_call(cv_varsel(ref, method = "lasso"), msg, as.name("cv_varsel"))
  expect_err_call(varsel(ref, method = c("forward", "L1")),
                  "not c\\(\"forward\", \"L1\"\\)\\.$", as.name("varsel"))
  # The lower-case "l1" still works:
  vs <- varsel(ref, method = "l1", nterms_max = 1)
  expect_identical(vs$method, "L1")
})

test_that("an invalid statistic names the function that the user called", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  msg <- "^Statistic 'MLPD' not recognized\\.$"
  expect_err_call(summary(vs, stats = "MLPD"), msg, as.name("summary"))
  expect_err_call(plot(vs, stats = "MLPD"), msg, as.name("plot"))
  # (methods that call summary.vsel() internally)
  expect_err_call(suggest_size(vs, stat = "MLPD"), msg,
                  as.name("suggest_size"))
  expect_err_call(print(vs, stats = "MLPD"), msg, as.name("print"))
  expect_err_call(performances(vs, stats = "MLPD"), msg,
                  as.name("performances"))
})

test_that("an invalid `baseline` names plot() or summary()", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  msg <- "^Argument 'baseline' must be either 'ref' or 'best'\\.$"
  expect_err_call(plot(vs, baseline = "x"), msg, as.name("plot"))
  expect_err_call(summary(vs, baseline = "x"), msg, as.name("summary"))
})

test_that("`deltas = \"uncertainty\"` names summary() or its callers", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  msg <- "^`deltas = \"uncertainty\"` is only available in plot\\.vsel\\(\\)\\."
  expect_err_call(summary(vs, deltas = "uncertainty"), msg,
                  as.name("summary"))
  expect_err_call(print(vs, deltas = "uncertainty"), msg, as.name("print"))
  expect_err_call(performances(vs, deltas = "uncertainty"), msg,
                  as.name("performances"))
})

test_that("suggest_size() checks `type`", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  expect_err_call(
    suggest_size(vs, type = "mean"),
    "^`type` must be one of \"upper\" or \"lower\", not \"mean\"\\.$",
    as.name("suggest_size")
  )
  expect_err_call(suggest_size(vs, type = NA),
                  "or \"lower\", not NA\\.$", as.name("suggest_size"))
  expect_true(suggest_size(vs, type = "lower", warnings = FALSE) %in% 0:2)
})

test_that("`newdata` without a variable of the submodel stops early", {
  local_err_opts()
  ref <- err_refm()
  prj <- project(ref, predictor_terms = c("x1", "x3"))
  msg <- paste0("^`newdata` lacks the variable\\(s\\) `x3`, which the ",
                "submodel needs\\.$")
  nd <- data.frame(x1 = 1)
  expect_err_call(proj_linpred(prj, newdata = nd), msg,
                  as.name("proj_linpred"))
  expect_err_call(proj_epred(prj, newdata = nd), msg, as.name("proj_epred"))
  expect_err_call(proj_predict(prj, newdata = nd), msg,
                  as.name("proj_predict"))
  expect_err_call(
    proj_linpred(prj, newdata = data.frame(x2 = 1)),
    "lacks the variable\\(s\\) `x1`, `x3`, which the submodel needs\\.$",
    as.name("proj_linpred")
  )
  # A list of projections:
  prjs <- project(varsel(ref, nterms_max = 2), nterms = 1:2)
  expect_err_call(proj_linpred(prjs, newdata = data.frame(x2 = 1)),
                  "`x1`.*, which the submodels need\\.$",
                  as.name("proj_linpred"))
  # The response is not needed:
  expect_no_error(proj_linpred(prj, newdata = data.frame(x1 = 1, x3 = 2)))
  pl <- proj_linpred(prj, newdata = data.frame(x1 = 1:2, x3 = 2, y = 0))
  expect_identical(dim(pl$lpd), c(nrow(pl$pred), 2L))
  # A projection with the draws of the reference model (submodel with all
  # terms) is not checked: its predictions come from `ref_predfun`, which
  # needs only `x1` here:
  prj_full <- suppressWarnings(project(varsel(ref, nterms_max = 3),
                                       nterms = 3))
  expect_no_error(proj_linpred(prj_full, newdata = data.frame(x1 = 1,
                                                              x2 = 1)))
})

test_that("check of `newdata`: formula environment, functions, offsets", {
  local_err_opts()
  # `cc` is only in the formula environment; `t` is a column of the data and
  # also a function of base R:
  cc <- 2
  ref <- err_refm(fml = y ~ x1 + I(x2 * cc) + t)
  prj <- project(ref, predictor_terms = c("x1", "I(x2 * cc)", "t"))
  expect_no_error(proj_linpred(prj, newdata = data.frame(x1 = 1, x2 = 1,
                                                         t = 1)))
  expect_err_call(proj_linpred(prj, newdata = data.frame(x1 = 1, x2 = 1)),
                  "^`newdata` lacks the variable\\(s\\) `t`, which",
                  as.name("proj_linpred"))
  # `x3` is a column of the data and also an object of the formula
  # environment (as a workspace object for a model of the global environment):
  # `newdata` must have it:
  x3 <- rep(100, 40)
  ref_x3 <- err_refm(fml = y ~ x1 + x3)
  prj_x3 <- project(ref_x3, predictor_terms = c("x1", "x3"))
  expect_err_call(proj_linpred(prj_x3, newdata = data.frame(x1 = 1)),
                  "^`newdata` lacks the variable\\(s\\) `x3`, which",
                  as.name("proj_linpred"))
  # An offset term: `offsetnew` gives the offsets, so `newdata` needs no
  # column `o`:
  ref_o <- err_refm(fml = y ~ x1 + x3 + offset(o))
  prj_o <- project(ref_o, predictor_terms = c("x1", "x3"))
  nd <- data.frame(x1 = 1:2, x3 = 0)
  pl_0 <- proj_linpred(prj_o, newdata = nd, offsetnew = rep(0, 2))
  pl_off <- proj_linpred(prj_o, newdata = nd, offsetnew = rep(0.5, 2))
  expect_equal(pl_off$pred - pl_0$pred, pl_0$pred * 0 + 0.5)
  # A custom `proj_predfun`: no check (this one needs no variables):
  ref_pf <- err_refm(proj_predfun = function(fits, newdata) {
    matrix(0, nrow(newdata), length(fits))
  })
  prj_pf <- project(ref_pf, predictor_terms = c("x1", "x3"))
  expect_no_error(proj_linpred(prj_pf, newdata = data.frame(x1 = 1)))
})

test_that("errors of the reference model functions name the user's call", {
  local_err_opts()
  # An `extract_model_data` function that gives weights of the wrong length
  # for new data:
  emd <- function(object, newdata, wrhs = NULL, orhs = NULL,
                  extract_y = TRUE) {
    out <- y_wobs_offs(newdata = newdata, wrhs = wrhs, orhs = orhs,
                       resp_form = if (extract_y) ~ y)
    if (nrow(newdata) != 40) {
      out$weights <- c(out$weights, 1)
    }
    return(out)
  }
  ref <- err_refm(extract_model_data = emd)
  prj <- project(ref, predictor_terms = c("x1", "x3"))
  msg <- "needs to return an element `weights` with length equal"
  e <- expect_err_call(proj_linpred(prj, newdata = data.frame(x1 = 1, x3 = 1)),
                       msg, as.name("proj_linpred"))
  # (with_error_call() keeps the class)
  expect_s3_class(e, "projpred_no_call")
  expect_err_call(predict(ref, newdata = data.frame(x1 = 1, x2 = 1, x3 = 1)),
                  msg, as.name("predict"))
  # In init_refmodel(), for the training data:
  emd_bad <- function(object, newdata, wrhs = NULL, orhs = NULL,
                      extract_y = TRUE) {
    list(y = newdata$y, weights = 1:2, offset = rep(0, nrow(newdata)))
  }
  expect_err_call(err_refm(extract_model_data = emd_bad), msg,
                  as.name("init_refmodel"))
  # The default `extract_model_data` with a 2-column binomial response:
  withr::local_seed(2741)
  n <- 30
  dat <- data.frame(x1 = rnorm(n), x3 = rnorm(n))
  dat$s <- rbinom(n, 5, plogis(dat$x1))
  dat$f <- 5 - dat$s
  fit <- list(beta = rbind(rnorm(20, sd = 0.1), 1 + rnorm(20, sd = 0.1)))
  # (suppressWarnings(): the warning about the default `cvrefbuilder`)
  ref_b <- suppressWarnings(init_refmodel(
    fit, data = dat, formula = cbind(s, f) ~ x1 + x3, family = binomial(),
    ref_predfun = function(fit, newdata = NULL) {
      cbind(1, (newdata %||% dat)$x1) %*% fit$beta
    }
  ))
  prj_b <- project(ref_b, predictor_terms = c("x1", "x3"))
  expect_err_call(proj_linpred(prj_b, newdata = data.frame(x1 = 1, x3 = 1)),
                  "^For a reference model with a 2-column response",
                  as.name("proj_linpred"))
})

test_that(paste(
  "the errors about the numbers of trials of the latent binomial projection",
  "name extend_family() or init_refmodel()"
), {
  withr::local_seed(2742)
  dat <- data.frame(x1 = rnorm(10), ntr = 3)
  dat$y <- rbinom(10, 3, 0.5)
  dat$f <- 3 - dat$y
  init_lat <- function(fml, dat, ...) {
    suppressWarnings(init_refmodel(
      list(beta = matrix(0, 2, 5)), data = dat, formula = fml,
      family = binomial(), latent = TRUE, dis = rep(1, 5),
      ref_predfun = function(fit, newdata = NULL) {
        cbind(1, (newdata %||% dat)$x1) %*% fit$beta
      }, ...
    ))
  }
  msg_one <- "`latent_oscale_vars`, which then needs exactly one variable"
  expect_err_call(extend_family(binomial(), latent = TRUE,
                                latent_oscale_vars = ~ ntr + x1),
                  msg_one, as.name("extend_family"))
  expect_err_call(init_lat(y ~ x1, dat, latent_oscale_vars = ~ ntr + x1),
                  msg_one, as.name("init_refmodel"))
  expect_err_call(init_lat(cbind(y, f) ~ x1, dat, latent_oscale_vars = ~ ntr),
                  "Do not supply argument `latent_oscale_vars`",
                  as.name("init_refmodel"))
  dat_neg <- dat
  dat_neg$ntr[2] <- -1
  expect_err_call(init_lat(y ~ x1, dat_neg, latent_oscale_vars = ~ ntr),
                  "must be non-negative whole numbers",
                  as.name("init_refmodel"))
  dat_big <- dat
  dat_big$y[2] <- 4
  expect_err_call(init_lat(y ~ x1, dat_big, latent_oscale_vars = ~ ntr),
                  "must be numbers of successes between 0 and the numbers",
                  as.name("init_refmodel"))
})

# brms builds the reference model with do_call(projpred::init_refmodel, args),
# so the call of init_refmodel() is `.fun()`, and its K-fold CV calls
# `projpred::get_refmodel()`. These methods for test classes do the same.
registerS3method("get_refmodel", "errtst_dc", function(object, ...) {
  do_call(init_refmodel, object$args)
}, envir = asNamespace("projpred"))
registerS3method("get_refmodel", "errtst_ns", function(object, ...) {
  projpred::get_refmodel(object$inner)
}, envir = asNamespace("projpred"))

test_that("errors of init_refmodel() through do_call() name the user's call", {
  local_err_opts()
  dat <- data.frame(y = rnorm(10), x1 = rnorm(10), x2 = rnorm(10))
  obj <- structure(list(args = list(
    object = list(), data = dat, formula = y ~ s(x1, m = 2),
    family = gaussian(), ref_predfun = function(fit, newdata = NULL) NULL,
    dis = rep(1, 2)
  )), class = "errtst_dc")
  msg <- "only the arguments `k`, `bs` and `by` are allowed"
  expect_err_call(varsel(obj), msg, as.name("varsel"))
  expect_err_call(cv_varsel(obj), msg, as.name("cv_varsel"))
  expect_err_call(project(obj, predictor_terms = "x1"), msg,
                  as.name("project"))
  expect_err_call(get_refmodel(obj), msg, as.name("get_refmodel"))
  # A call of `projpred::get_refmodel()`:
  obj_ns <- structure(list(inner = obj), class = "errtst_ns")
  expect_err_call(projpred::get_refmodel(obj_ns), msg,
                  quote(projpred::get_refmodel))
  expect_err_call(varsel(obj_ns), msg, as.name("varsel"))
})

# Other user-input checks --------------------------------------------------

test_that("the checks of varsel() and cv_varsel() name these functions", {
  local_err_opts()
  ref <- err_refm()
  expect_err_call(varsel(ref, search_screen = -1),
                  "^Argument `search_screen` must be `NULL`",
                  as.name("varsel"))
  expect_err_call(varsel(ref, search_terms = force_search_terms("x9")),
                  "^The forced term\\(s\\) x9 are not terms",
                  as.name("varsel"))
  expect_err_call(varsel(ref, method = "L1", nterms_max = 0),
                  "^L1 search cannot be used for an empty",
                  as.name("varsel"))
  expect_err_call(cv_varsel(ref, cv_method = "foo"),
                  "^Unknown `cv_method`\\.$", as.name("cv_varsel"))
  expect_err_call(cv_varsel(ref, cv_method = "kfold", K = 1),
                  "^`K` must be at least 2\\.$", as.name("cv_varsel"))
  expect_err_call(cv_varsel(ref, cv_method = "kfold", K = 2, nterms_max = 1),
                  "either `cvfits` or `cvfun` needs to be provided",
                  as.name("cv_varsel"))
  expect_err_call(cv_varsel(ref, fulldata_path = NA),
                  "^Argument `fulldata_path` must be `TRUE` or `FALSE`\\.$",
                  as.name("cv_varsel"))
  vs <- varsel(ref, nterms_max = 2)
  expect_err_call(varsel(vs, method = "L1"),
                  "^Argument `method` cannot be specified",
                  as.name("varsel"))
  # cv_varsel.vsel() calls cv_varsel() for the reference model:
  expect_err_call(cv_varsel(vs, cv_method = "foo"),
                  "^Unknown `cv_method`\\.$", as.name("cv_varsel"))
  withr::local_options(projpred.proj_cache_mb = -1)
  expect_err_call(varsel(ref, nterms_max = 1),
                  "^Global option `projpred.proj_cache_mb`",
                  as.name("varsel"))
})

test_that("the checks of the methods for `vsel` objects name the method", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  expect_err_call(summary(vs, stats = list(1)),
                  "^Each element of a list `stats` must be",
                  as.name("summary"))
  expect_err_call(summary(vs, fulldata_path = TRUE),
                  "^summary.vsel\\(\\) has no argument `fulldata_path`",
                  as.name("summary"))
  cstat <- custom_stat(function(y, mu, wobs) 1, name = "one")
  expect_err_call(summary(vs, stats = cstat),
                  "must return a numeric vector of length 40",
                  as.name("summary"))
  expect_err_call(plot(vs, show_fulldata_path = NA),
                  "^Argument `show_fulldata_path` must be",
                  as.name("plot"))
  expect_err_call(suggest_size(vs, stat = c("elpd", "mlpd")),
                  "^Only one statistic", as.name("suggest_size"))
  expect_err_call(project(vs, nterms = -1),
                  "^Argument `nterms` must contain non-negative whole",
                  as.name("project"))
  expect_err_call(formula(vs, nterms = 1.5),
                  "^Argument `nterms` must be a single non-negative",
                  as.name("formula"))
  # proj_linpred() calls project():
  expect_err_call(proj_linpred(vs, nterms = 9),
                  "^Argument `nterms` \\(9\\) is larger than",
                  as.name("proj_linpred"))
  expect_err_call(cv_proportions(ranking(vs)),
                  "^Could not find fold-wise predictor rankings",
                  as.name("cv_proportions"))
  expect_err_call(plot(ranking(vs)),
                  "^Could not find fold-wise predictor rankings",
                  as.name("plot"))
})

test_that("the checks of the projection functions name these functions", {
  local_err_opts()
  ref <- err_refm()
  prj <- project(ref, predictor_terms = c("x1", "x3"))
  expect_err_call(proj_linpred(prj, filter_nterms = 5),
                  "^Invalid `filter_nterms`\\.$", as.name("proj_linpred"))
  expect_err_call(proj_linpred(prj, newdata = 1),
                  "^newdata must be a data.frame or a matrix$",
                  as.name("proj_linpred"))
  expect_err_call(proj_predict(prj, resp_oscale = FALSE),
                  "^`resp_oscale = FALSE` can only be used",
                  as.name("proj_predict"))
  # (from get_standard_y(), for each projection)
  nd <- data.frame(x1 = 1:2, x3 = 2, y = factor(c("a", "b")))
  expect_err_call(proj_linpred(prj, newdata = nd),
                  "^y cannot be a factor for models other than the binomial",
                  as.name("proj_linpred"))
  expect_err_call(predict(ref, type = "x"),
                  "^type should be one of", as.name("predict"))
  prj_full <- suppressWarnings(project(varsel(ref, nterms_max = 3),
                                       nterms = 3))
  msg_full <- "cannot be used for this `projection` object: it holds draws"
  expect_err_call(as.matrix(prj_full), msg_full, as.name("as.matrix"))
  expect_err_call(posterior::as_draws_matrix(prj_full), msg_full,
                  quote(posterior::as_draws_matrix))
  expect_err_call(mo_effects(prj_full), msg_full, as.name("mo_effects"))
  expect_err_call(mo_effects(list(prj_full)), msg_full,
                  as.name("mo_effects"))
})

test_that("the formula checks of init_refmodel() name init_refmodel()", {
  local_err_opts()
  dat <- data.frame(y = rnorm(10), x1 = rnorm(10), x2 = rnorm(10),
                    g = gl(2, 5), xo = rep(0:1, 5))
  init_fml <- function(fml) {
    init_refmodel(list(), data = dat, formula = fml, family = gaussian(),
                  ref_predfun = function(fit, newdata = NULL) NULL,
                  dis = rep(1, 2))
  }
  expect_err_call(init_fml(y ~ s(x1, m = 2)),
                  "only the arguments `k`, `bs` and `by` are allowed",
                  as.name("init_refmodel"))
  expect_err_call(init_fml(y ~ te(x1, x2)),
                  "^te\\(\\) and ti\\(\\) terms are not supported",
                  as.name("init_refmodel"))
  expect_err_call(init_fml(y ~ x1 + (1 + x2 | g) + (0 + x1 || g)),
                  "^projpred does not support group terms with `\\|` and",
                  as.name("init_refmodel"))
  expect_err_call(init_fml(y ~ x1 + (0 || g)),
                  "^The group term `\\(0 \\|\\| g\\)` has no group-level ",
                  as.name("init_refmodel"))
  # (for a brms reference model; init_refmodel() needs only the class here)
  dat$fo <- factor(rep(1:3, length.out = 10), ordered = TRUE)
  expect_err_call(
    init_refmodel(structure(list(), class = "brmsfit"), data = dat,
                  formula = y ~ x1 + (1 + fo || g), family = gaussian(),
                  ref_predfun = function(fit, newdata = NULL) NULL,
                  dis = rep(1, 2)),
    "the term `fo` has more than one coefficient", as.name("init_refmodel")
  )
  expect_err_call(init_fml(y ~ s(x1, by = x2)),
                  "must be an unordered factor", as.name("init_refmodel"))
  expect_err_call(init_fml(y ~ x1 + (mo(xo) | g)),
                  "^mo\\(\\) terms are not supported in group-level terms",
                  as.name("init_refmodel"))
  # (an error of extend_family(), which init_refmodel() calls)
  expect_err_call(
    init_refmodel(list(), data = dat, formula = y ~ x1, family = gaussian(),
                  ref_predfun = function(fit, newdata = NULL) NULL,
                  dis = rep(1, 2), latent_oscale_vars = ~ x2),
    "^Argument `latent_oscale_vars` can only be used for the latent",
    as.name("init_refmodel")
  )
})

test_that("the checks of other exported functions name these functions", {
  local_err_opts()
  expect_err_call(extend_family(gaussian(), latent_oscale_vars = ~ x),
                  "^Argument `latent_oscale_vars` can only be used",
                  as.name("extend_family"))
  expect_err_call(custom_stat(1, name = "a"),
                  "^Argument `fun` must be a function\\.$",
                  as.name("custom_stat"))
  expect_err_call(c(force_search_terms("x1"), force_search_terms("x2")),
                  "^Give all forced terms in one call", as.name("c"))
  expect_err_call(cv_folds(10, K = 1),
                  "^Number of folds must be at least 2\\.$",
                  as.name("cv_folds"))
  expect_err_call(cv_ids(10, K = 20), "^Number of folds cannot exceed n\\.$",
                  as.name("cv_ids"))
  expect_err_call(y_wobs_offs(NULL, resp_form = NULL),
                  "^y_wobs_offs\\(\\) needs non-NULL `newdata`",
                  as.name("y_wobs_offs"))
  expect_err_call(as_glmerMod(1), "^`object` must be of class",
                  as.name("as_glmerMod"))
  expect_err_call(suppressWarnings(Student_t(link = "logit")),
                  "^Non-supported link: logit$", as.name("Student_t"))
  expect_err_call(do_call(mean, 1), "^'args' must be a list\\.$",
                  as.name("do_call"))
})

test_that("the checks of mo() terms in varsel() name varsel()", {
  local_err_opts()
  ref <- err_refm(mo = TRUE)
  expect_err_call(varsel(ref, method = "L1"),
                  "^Monotonic projections of mo\\(\\) terms do not support L1",
                  as.name("varsel"))
  withr::local_options(projpred.mo_monotone = "x")
  expect_err_call(varsel(ref, nterms_max = 1),
                  "^Global option `projpred.mo_monotone` must be",
                  as.name("varsel"))
})

test_that("the errors for removed arguments and values name the user's call", {
  local_err_opts()
  ref <- err_refm()
  vs <- varsel(ref, nclusters = 2, nterms_max = 2)
  prj <- project(vs, nterms = 1)
  expect_err_call(varsel(ref, nlambda = 10),
                  "Argument `nlambda` of varsel\\(\\) was removed",
                  as.name("varsel"))
  expect_err_call(cv_varsel(ref, thr = 1e-4),
                  "Argument `thresh` of cv_varsel\\(\\) was removed",
                  as.name("cv_varsel"))
  expect_err_call(project(vs, nterms = 1, solution_terms = "x1"),
                  "Argument `solution_terms` of project\\(\\) was removed",
                  as.name("project"))
  expect_err_call(as.matrix(prj, nm_scheme = "auto"),
                  "`nm_scheme = \"auto\"` is no longer supported",
                  as.name("as.matrix"))
  expect_err_call(
    cv_varsel(ref, cv_method = "kfold",
              cvfits = structure(list(fits = list(1, 2)), folds = c(1, 2))),
    "Move the content of `cvfits\\$fits` one level up",
    as.name("cv_varsel")
  )
  # cv_proportions() for a `vsel` object calls ranking() and
  # cv_proportions.ranking() with do.call():
  cvvs <- suppressWarnings(cv_varsel(ref, nclusters = 2, nterms_max = 2,
                                     nloo = 5, seed = 3))
  expect_err_call(cv_proportions(cvvs, nterms_max = 0),
                  "Needing `nterms_max >= 1`", as.name("cv_proportions"))
})

test_that(paste("`||` with the brms::categorical() family names",
                "init_refmodel(), varsel() or cv_varsel()"), {
  local_err_opts()
  withr::local_seed(5126)
  S <- 4
  dat <- data.frame(x = rnorm(40), g = gl(4, 10),
                    xo = factor(rep(1:3, length.out = 40), ordered = TRUE),
                    y = factor(sample(c("a", "b", "c"), 40, replace = TRUE)))
  # The link of the categorical family with the first category as reference
  # (S x N x C arrays of probabilities, S x N x (C - 1) arrays of linear
  # predictors):
  lnk_categ <- function(prb_arr) {
    log(sweep(prb_arr[, , -1, drop = FALSE], c(1, 2), prb_arr[, , 1], "/"))
  }
  ilnk_categ <- function(eta_arr) {
    d <- dim(eta_arr)
    prbs <- array(1, dim = c(d[1:2], d[3] + 1))
    prbs[, , -1] <- exp(eta_arr)
    sweep(prbs, c(1, 2), apply(prbs, c(1, 2), sum), "/")
  }
  # `fit`: the class "brmsfit" lets init_refmodel() handle `||` terms as for a
  # brms reference model (no other part of the fit is needed here).
  init_categ <- function(fml, fit = list()) {
    init_refmodel(fit, data = dat, formula = fml,
                  family = structure(list(family = "categorical",
                                          link = "logit"), class = "family"),
                  ref_predfun = function(fit, newdata = NULL) {
                    nd <- if (is.null(newdata)) dat else newdata
                    array(0, dim = c(S, nrow(nd), 2))
                  },
                  augdat_y_unqs = c("a", "b", "c"),
                  augdat_link = lnk_categ, augdat_ilink = ilnk_categ)
  }
  msg_categ <- paste0("^projpred does not support group terms with `\\|\\|` ",
                      "\\(uncorrelated group-level effects\\) for the ",
                      "brms::categorical\\(\\) family\\.$")
  expect_err_call(init_categ(y ~ x + (1 + x || g)), msg_categ,
                  as.name("init_refmodel"))
  # A `||` term that stops also for other reasons gives this message first
  # (the ordered factor `xo` has more than one coefficient):
  expect_err_call(
    init_categ(y ~ x + (1 + xo || g),
               fit = structure(list(), class = "brmsfit")),
    msg_categ, as.name("init_refmodel")
  )
  # Without `||`, the group terms of one grouping factor are merged with a
  # warning, as before `||` terms were supported:
  withr::local_options(projpred.warn_instable_projections = FALSE,
                       projpred.warn_cvrefbuilder_NULL = FALSE)
  expect_warning(
    refm <- init_categ(y ~ x + (1 | g) + (0 + x | g)),
    paste0("^The reference model formula has more than one group term for ",
           "the grouping factor\\(s\\) `g` \\(brms::categorical\\(\\) ",
           "family: projpred does not use them as one `\\|\\|` term\\)\\. ",
           "The submodels merge")
  )
  expect_identical(extract_terms_response(refm$formula)$group_terms,
                   c("1 | g", "0 + x | g"))
  # `||` in `search_terms` (it stops before the search):
  msg_st <- paste0("^projpred does not support group terms with `\\|\\|` .* ",
                   "\\(argument `search_terms`\\)\\.$")
  expect_err_call(varsel(refm, search_terms = c("x", "(1 + x || g)")),
                  msg_st, as.name("varsel"))
  expect_err_call(cv_varsel(refm, search_terms = c("x", "(1 + x || g)")),
                  msg_st, as.name("cv_varsel"))
})
