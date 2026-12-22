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
# `quote(posterior::as_draws_matrix)`). `info` goes to the expectations. The
# message is compared with each run of white space replaced by one space,
# because rlang (with cli) wraps long messages to the console width.
expect_err_call <- function(object, regexp, fun, info = NULL) {
  e <- expect_error(object, class = "rlang_error", info = info)
  expect_match(gsub("\\s+", " ", conditionMessage(e)), regexp, info = info)
  expect_identical(conditionCall(e)[[1]], fun, info = info)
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
  msg <- "^`method` must be one of \"forward\" or \"L1\", not \"lasso\"\\."
  expect_err_call(varsel(ref, method = "lasso"), msg, as.name("varsel"))
  expect_err_call(cv_varsel(ref, method = "lasso"), msg, as.name("cv_varsel"))
  expect_err_call(varsel(ref, method = c("forward", "L1")),
                  "^`method` must be a single string, not a character vector",
                  as.name("varsel"))
  # The lower-case "l1" still works:
  vs <- varsel(ref, method = "l1", nterms_max = 1)
  expect_identical(vs$method, "L1")
})

test_that("an invalid statistic names the function that the user called", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  allowed <- paste0("must be one of \"elpd\", \"mlpd\", \"gmpd\", \"mse\", ",
                    "\"rmse\", \"R2\", \"acc\", \"pctcorr\", or \"auc\", ",
                    "not \"MLPD\"\\. .* Did you mean \"mlpd\"\\?$")
  msg <- paste0("^`stats` ", allowed)
  expect_err_call(summary(vs, stats = "MLPD"), msg, as.name("summary"))
  expect_err_call(plot(vs, stats = "MLPD"), msg, as.name("plot"))
  # (methods that call summary.vsel() internally)
  expect_err_call(suggest_size(vs, stat = "MLPD"), paste0("^`stat` ", allowed),
                  as.name("suggest_size"))
  expect_err_call(print(vs, stats = "MLPD"), msg, as.name("print"))
  expect_err_call(performances(vs, stats = "MLPD"), msg,
                  as.name("performances"))
  # The second invalid name of a vector:
  expect_err_call(summary(vs, stats = c("elpd", "rsme")),
                  "^`stats` must be one of .*, not \"rsme\"\\.",
                  as.name("summary"))
  # The allowed names include the names of the custom statistics:
  my_stat <- custom_stat(function(y, mu, wobs) mean(mu), name = "my_stat")
  expect_err_call(summary(vs, stats = list(my_stat, "my_stats")),
                  paste0("^`stats` must be one of .*\"auc\", or \"my_stat\", ",
                         "not \"my_stats\"\\."),
                  as.name("summary"))
  expect_err_call(summary(vs, stats = NA),
                  paste0("^`stats` must be a character vector, an object ",
                         "created by custom_stat\\(\\), or a list, ",
                         "not `NA`\\.$"),
                  as.name("summary"))
  expect_err_call(performances(vs, stats = NA),
                  "^`stats` must be a character vector, .*, not `NA`\\.$",
                  as.name("performances"))
  expect_err_call(summary(vs, stats = NULL),
                  "^`stats` must be a character vector, .*, not `NULL`\\.$",
                  as.name("summary"))
  expect_err_call(summary(vs, stats = c("elpd", NA)),
                  "^`stats` must not contain `NA`\\.$", as.name("summary"))
  expect_err_call(summary(vs, stats = list("elpd", NA_character_)),
                  "^`stats` must not contain `NA`\\.$", as.name("summary"))
  expect_err_call(summary(vs, stats = character(0)),
                  "^`stats` must contain at least one statistic\\.$",
                  as.name("summary"))
  expect_err_call(plot(vs, stats = list()),
                  "^`stats` must contain at least one statistic\\.$",
                  as.name("plot"))
  expect_err_call(suggest_size(vs, stat = character(0)),
                  "^`stat` must contain at least one statistic\\.$",
                  as.name("suggest_size"))
  expect_err_call(suggest_size(vs, stat = 1),
                  paste0("^`stat` must be a character vector, .*, ",
                         "not the number 1\\.$"),
                  as.name("suggest_size"))
  # A factor still works:
  expect_no_error(summary(vs, stats = factor("mlpd")))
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
    "^`type` must be one of \"upper\" or \"lower\", not \"mean\"\\.",
    as.name("suggest_size")
  )
  expect_err_call(suggest_size(vs, type = NA),
                  "^`type` must be a single string, not `NA`\\.$",
                  as.name("suggest_size"))
  expect_err_call(suggest_size(vs, type = c("upper", "lower")),
                  "^`type` must be a single string, not ",
                  as.name("suggest_size"))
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
                  "^`search_screen` must be a whole number between 1 and ",
                  as.name("varsel"))
  expect_err_call(varsel(ref, search_terms = force_search_terms("x9")),
                  "^The forced term\\(s\\) x9 are not terms",
                  as.name("varsel"))
  expect_err_call(varsel(ref, method = "L1", nterms_max = 0),
                  "^L1 search cannot be used for an empty",
                  as.name("varsel"))
  msg_cvm <- paste0("^`cv_method` must be one of \"LOO\" or \"kfold\", not ",
                    "\"foo\"\\.")
  expect_err_call(cv_varsel(ref, cv_method = "foo"), msg_cvm,
                  as.name("cv_varsel"))
  expect_err_call(
    cv_varsel(ref, cv_method = "kfold", K = 1),
    "^`K` must be a whole number larger than or equal to 2, not the number 1",
    as.name("cv_varsel")
  )
  expect_err_call(cv_varsel(ref, cv_method = "kfold", K = 2, nterms_max = 1),
                  "either `cvfits` or `cvfun` needs to be provided",
                  as.name("cv_varsel"))
  expect_err_call(cv_varsel(ref, fulldata_path = NA),
                  "^`fulldata_path` must be `TRUE` or `FALSE`, not `NA`\\.$",
                  as.name("cv_varsel"))
  vs <- varsel(ref, nterms_max = 2)
  expect_err_call(varsel(vs, method = "L1"),
                  "^Argument `method` cannot be specified",
                  as.name("varsel"))
  # cv_varsel.vsel() calls cv_varsel() for the reference model:
  expect_err_call(cv_varsel(vs, cv_method = "foo"), msg_cvm,
                  as.name("cv_varsel"))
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
                  "^`show_fulldata_path` must be `TRUE` or `FALSE`, not `NA`",
                  as.name("plot"))
  expect_err_call(suggest_size(vs, stat = c("elpd", "mlpd")),
                  "^`stat` must be one statistic, not 2\\.$",
                  as.name("suggest_size"))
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
                  paste0("^`newdata` must be a data frame, a matrix, or ",
                         "`NULL`, not the number 1\\.$"),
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
                  "^`type` must be one of \"response\" or \"link\"",
                  as.name("predict"))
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
                  paste0("^`K` must be a whole number larger than or ",
                         "equal to 2, not the number 1\\.$"),
                  as.name("cv_folds"))
  expect_err_call(cv_ids(10, K = 20),
                  paste0("^The number of folds `K` \\(20\\) cannot ",
                         "exceed the number of observations `n` ",
                         "\\(10\\)\\.$"),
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

# Arguments of the methods for `vsel` objects -------------------------------

test_that("an invalid `alpha` stops summary(), plot() and their callers", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  msg_range <- paste0("^`alpha` must be a number larger than 0 and smaller ",
                      "than 1, not the number ")
  for (alpha in list(1.5, 0, 1, -0.1, Inf)) {
    info <- paste("alpha:", deparse(alpha))
    expect_err_call(summary(vs, alpha = alpha), msg_range, as.name("summary"),
                    info = info)
    expect_err_call(plot(vs, alpha = alpha), msg_range, as.name("plot"),
                    info = info)
  }
  for (alpha in list(NA, c(0.1, 0.2), "a")) {
    info <- paste("alpha:", deparse(alpha))
    expect_err_call(summary(vs, alpha = alpha), "^`alpha` must be a number, ",
                    as.name("summary"), info = info)
    expect_err_call(plot(vs, alpha = alpha), "^`alpha` must be a number, ",
                    as.name("plot"), info = info)
  }
  expect_err_call(suggest_size(vs, alpha = 1.5), paste0(msg_range, "1\\.5"),
                  as.name("suggest_size"))
  expect_err_call(performances(vs, alpha = 0), paste0(msg_range, "0\\.$"),
                  as.name("performances"))
  expect_err_call(print(vs, alpha = 0), paste0(msg_range, "0\\.$"),
                  as.name("print"))
  # A value near a limit is shown with enough digits:
  expect_err_call(summary(vs, alpha = 1 + 1e-9),
                  paste0(msg_range, "1\\.000000001\\.$"), as.name("summary"))
  # (valid input) The interval bounds are in the right order:
  smmry <- summary(vs, alpha = 0.1, type = c("mean", "lower", "upper"))
  expect_true(all(smmry$perf_sub$elpd.lower < smmry$perf_sub$elpd))
  expect_true(all(smmry$perf_sub$elpd < smmry$perf_sub$elpd.upper))
})

test_that(paste("summary() checks `type`, `nterms_max`, `deltas` and the",
                "logical arguments"), {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  msg_type <- "^`type` must be one of \"mean\", \"se\", .* not "
  expect_err_call(summary(vs, type = "foo"), paste0(msg_type, "\"foo\"\\."),
                  as.name("summary"))
  expect_err_call(summary(vs, type = c("mean", "lowr")),
                  paste0(msg_type,
                         "\"lowr\"\\.( .*Did you mean \"lower\"\\?)?$"),
                  as.name("summary"))
  expect_err_call(summary(vs, type = NULL),
                  "^`type` must be a character vector, not `NULL`\\.$",
                  as.name("summary"))
  expect_err_call(summary(vs, type = 1),
                  "^`type` must be a character vector, not the number 1\\.$",
                  as.name("summary"))
  expect_err_call(summary(vs, type = c("mean", NA)),
                  "^`type` must not contain `NA`\\.$", as.name("summary"))
  expect_err_call(summary(vs, type = character()),
                  "^`type` must contain at least one element\\.$",
                  as.name("summary"))
  msg_nt <- paste0("^`nterms_max` must be a whole number larger than or ",
                   "equal to 0 or `NULL`, not ")
  expect_err_call(summary(vs, nterms_max = -1),
                  paste0(msg_nt, "the number -1\\.$"), as.name("summary"))
  expect_err_call(
    summary(vs, nterms_max = 1.5),
    "^`nterms_max` must be a whole number or `NULL`, not the number 1\\.5\\.$",
    as.name("summary")
  )
  expect_err_call(summary(vs, nterms_max = "a"), "^`nterms_max` must be a ",
                  as.name("summary"))
  expect_err_call(summary(vs, nterms_max = c(1, 2)), "^`nterms_max` must be ",
                  as.name("summary"))
  for (arg in c("resp_oscale", "cumulate")) {
    for (val in list(NA, "a", c(TRUE, FALSE))) {
      expect_err_call(
        do.call("summary", stats::setNames(list(vs, val), c("object", arg))),
        paste0("^`", arg, "` must be `TRUE` or `FALSE`, not "),
        as.name("summary"), info = paste(arg, deparse(val))
      )
    }
  }
  for (val in list(NA, "a", c(TRUE, FALSE), c("none", "all"))) {
    expect_err_call(summary(vs, deltas = val),
                    "^`deltas` must be \"none\" or \"all\", not ",
                    as.name("summary"), info = deparse(val))
  }
  # All valid values of `type` work:
  type_all <- c("mean", "se", "lower", "upper", "diff", "diff.lower",
                "diff.upper", "diff.se")
  smmry <- summary(vs, type = type_all)
  expect_true(all(c("elpd.lower", "elpd.diff.upper") %in%
                    names(smmry$perf_sub)))
  expect_identical(nrow(summary(vs, nterms_max = 0)$perf_sub), 1L)
  expect_identical(nrow(summary(vs, nterms_max = 99)$perf_sub), 3L)
  expect_identical(nrow(summary(vs, nterms_max = Inf)$perf_sub), 3L)
})

test_that("plot() checks its arguments", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  expect_plot_err <- function(regexp, ...) {
    expect_err_call(plot(vs, ...), regexp, as.name("plot"))
  }
  expect_plot_err("^`nterms_max` must be a whole number", nterms_max = "a")
  expect_plot_err(paste0("^`nterms_max` must be a whole number larger than ",
                         "or equal to 1 or `NULL`, not the number 0\\.$"),
                  nterms_max = 0)
  expect_plot_err(
    "^`nterms_max` must be a whole number or `NULL`, not the number 1\\.5\\.$",
    nterms_max = 1.5
  )
  expect_plot_err(
    "^`deltas` must be \"none\", \"all\", or \"uncertainty\", not `NA`\\.$",
    deltas = NA
  )
  for (val in list("a", c(TRUE, FALSE), c("none", "all"))) {
    expect_plot_err(
      "^`deltas` must be \"none\", \"all\", or \"uncertainty\", not ",
      deltas = val
    )
  }
  expect_plot_err(
    "^`thres_elpd` must be a number or `NA`, not the string \"a\"\\.$",
    thres_elpd = "a"
  )
  expect_plot_err("^`resp_oscale` must be `TRUE` or `FALSE`",
                  resp_oscale = "a")
  msg_pos <- "must be a number larger than 0 or `NULL`, not "
  expect_plot_err(paste0("^`point_size` ", msg_pos, "the number -1\\.$"),
                  point_size = -1)
  expect_plot_err(paste0("^`point_size` ", msg_pos, "the number 0\\.$"),
                  point_size = 0)
  expect_plot_err(paste0("^`point_size` ", msg_pos, "`Inf`\\.$"),
                  point_size = Inf)
  expect_plot_err(paste0("^`bar_thickness` ", msg_pos, "the string \"a\"\\.$"),
                  bar_thickness = "a")
  expect_plot_err("^`show_subtitle` must be `TRUE` or `FALSE`, not `NA`\\.$",
                  show_subtitle = NA)
  expect_plot_err(
    paste0("^`ranking_nterms_max` must be a whole number larger than or ",
           "equal to 0, `NA`, or `NULL`, not the number -1\\.$"),
    ranking_nterms_max = -1
  )
  expect_plot_err("^`ranking_abbreviate` must be `TRUE` or `FALSE`",
                  ranking_abbreviate = "a")
  msg_args <- "must be a list, an atomic vector, or `NULL`, not "
  expect_plot_err(paste0("^`ranking_abbreviate_args` ", msg_args),
                  ranking_abbreviate_args = sum)
  expect_plot_err("^`ranking_repel` must be one of \"text\" or \"label\"",
                  ranking_repel = "x")
  expect_plot_err("^`ranking_repel` must be a single string or `NULL`, not ",
                  ranking_repel = c("text", "label"))
  expect_plot_err(paste0("^`ranking_repel_args` ", msg_args),
                  ranking_repel_args = sum)
  expect_plot_err("^`ranking_colored` must be `TRUE` or `FALSE`",
                  ranking_colored = "a")
  expect_plot_err("^`show_cv_proportions` must be `TRUE` or `FALSE`",
                  show_cv_proportions = "a")
  expect_plot_err("^`cumulate` must be `TRUE` or `FALSE`", cumulate = NA)
  expect_plot_err(
    "^`text_angle` must be a number or `NULL`, not the string \"a\"\\.$",
    text_angle = "a"
  )
  expect_plot_err("^`size_position` must be one of \"primary_x_bottom\"",
                  size_position = "x")
  expect_plot_err("^`size_position` must be a single string, not ",
                  size_position = c("primary_x_bottom", "primary_x_top",
                                    "secondary_x"))
  # The special values that worked before the checks still work:
  expect_s3_class(plot(vs, nterms_max = NULL, thres_elpd = NA,
                       ranking_repel = NULL, text_angle = NULL,
                       ranking_nterms_max = NA,
                       size_position = "primary_x_bottom"),
                  "ggplot")
  expect_s3_class(plot(vs, deltas = "mixed", thres_elpd = 2), "ggplot")
  expect_s3_class(plot(vs, deltas = "uncertainty", point_size = NULL,
                       bar_thickness = NULL, show_subtitle = FALSE),
                  "ggplot")
  expect_s3_class(plot(vs, nterms_max = Inf, ranking_nterms_max = Inf),
                  "ggplot")
  expect_s3_class(plot(vs, ranking_nterms_max = 0), "ggplot")
  expect_s3_class(plot(vs, ranking_abbreviate = TRUE,
                       ranking_abbreviate_args = NULL),
                  "ggplot")
  expect_s3_class(plot(vs, ranking_abbreviate = TRUE,
                       ranking_abbreviate_args = c(minlength = 3)),
                  "ggplot")
  expect_s3_class(plot(vs, ranking_abbreviate = TRUE,
                       ranking_abbreviate_args = 3),
                  "ggplot")
})

test_that("suggest_size() checks its arguments", {
  local_err_opts()
  vs <- varsel(err_refm(), nterms_max = 2)
  expect_err_call(suggest_size(vs, pct = "a"),
                  "^`pct` must be a number, not the string \"a\"\\.$",
                  as.name("suggest_size"))
  expect_err_call(suggest_size(vs, pct = NA),
                  "^`pct` must be a number, not `NA`\\.$",
                  as.name("suggest_size"))
  expect_err_call(suggest_size(vs, pct = Inf),
                  "^`pct` must be a number, not `Inf`\\.$",
                  as.name("suggest_size"))
  expect_err_call(suggest_size(vs, thres_elpd = c(1, 2)),
                  "^`thres_elpd` must be a number or `NA`",
                  as.name("suggest_size"))
  expect_err_call(suggest_size(vs, warnings = "a"),
                  "^`warnings` must be `TRUE` or `FALSE`",
                  as.name("suggest_size"))
  expect_err_call(
    suggest_size(vs, deltas = FALSE),
    paste0("^suggest_size\\(\\) sets the summary\\.vsel\\(\\) argument ",
           "`deltas` itself\\. Remove it from the call\\.$"),
    as.name("suggest_size")
  )
  expect_err_call(
    suggest_size(vs, stats = "mse", deltas = FALSE),
    paste0("arguments `stats` and `deltas` itself\\. Remove them from the ",
           "call\\. Use `stat` for the statistic\\.$"),
    as.name("suggest_size")
  )
  expect_identical(suggest_size(vs, thres_elpd = NA, warnings = FALSE),
                   suggest_size(vs, warnings = FALSE))
})

# Arguments of project() and the proj_*() functions -------------------------

test_that("project() checks its arguments", {
  local_err_opts()
  ref <- err_refm()
  vs <- varsel(ref, nterms_max = 2)
  expect_prj_err <- function(regexp, ...) {
    expect_err_call(project(vs, nterms = 1, ...), regexp, as.name("project"))
  }
  expect_prj_err("^`refit_prj` must be `TRUE` or `FALSE`, not `NA`\\.$",
                 refit_prj = NA)
  msg_nd <- paste0("must be a whole number larger than or equal to 1 or ",
                   "`NULL`, not the number 0\\.$")
  expect_prj_err(paste0("^`ndraws` ", msg_nd), ndraws = 0)
  expect_prj_err(paste0("^`nclusters` ", msg_nd), nclusters = 0)
  expect_prj_err("^`ndraws` must be a whole number or `NULL`, not ",
                 ndraws = c(10, 20))
  expect_prj_err(
    "^`nclusters` must be a whole number or `NULL`, not the number 2\\.5\\.$",
    nclusters = 2.5
  )
  expect_prj_err("^`seed` must be a number .*or `NA`, not the string \"a\"",
                 seed = "a")
  expect_prj_err("^`seed` must be a number .*or `NA`, not a double vector",
                 seed = c(1, 2))
  expect_prj_err("^`seed` must be a number between -2147483647 and ",
                 seed = 1e10)
  msg_verbose <- paste0("^`verbose` must be `TRUE`, `FALSE`, or a whole ",
                        "number larger than or equal to 0, not ")
  for (verbose in list("a", -1, 1.5, Inf, NA, c(1, 2))) {
    expect_err_call(project(vs, nterms = 1, verbose = verbose), msg_verbose,
                    as.name("project"), info = deparse(verbose))
  }
  expect_err_call(project(ref, predictor_terms = 1),
                  paste0("^`predictor_terms` must be a character vector or ",
                         "`NULL`, not the number 1\\.$"),
                  as.name("project"))
  expect_err_call(project(ref, predictor_terms = c("x1", NA)),
                  "^`predictor_terms` must not contain `NA`\\.$",
                  as.name("project"))
  # proj_linpred() calls project():
  expect_err_call(proj_linpred(vs, nterms = 1, ndraws = -1),
                  "^`ndraws` must be a whole number", as.name("proj_linpred"))
  # Values that worked before the checks still work:
  expect_equal(project(vs, nterms = 1, ndraws = Inf, verbose = FALSE)$nprjdraws,
               30)
  expect_equal(project(vs, nterms = 1, nclusters = 1e6)$nprjdraws, 30)
  expect_s3_class(project(vs, nterms = 1, seed = 1.5, verbose = 0L),
                  "projection")
})

test_that("the proj_*() functions check their arguments", {
  local_err_opts()
  ref <- err_refm()
  prj <- project(ref, predictor_terms = c("x1", "x3"))
  for (fun_nm in c("proj_linpred", "proj_epred", "proj_predict")) {
    # (do.call() with the name, so that the call has the name of the function)
    fun <- function(...) do.call(fun_nm, list(...))
    expect_err_call(fun(prj, filter_nterms = "a"),
                    paste0("^`filter_nterms` must be a vector of whole ",
                           "numbers larger than or equal to 0 or `NULL`, not "),
                    as.name(fun_nm), info = fun_nm)
    for (fnt in list(1.5, -1, c(1, NA))) {
      expect_err_call(fun(prj, filter_nterms = fnt),
                      "^`filter_nterms` must be a vector of whole numbers",
                      as.name(fun_nm), info = paste(fun_nm, deparse(fnt)))
    }
    expect_err_call(fun(prj, return_draws_matrix = NA),
                    "^`return_draws_matrix` must be `TRUE` or `FALSE`",
                    as.name(fun_nm), info = fun_nm)
    expect_err_call(fun(prj, .seed = "a"),
                    "^`\\.seed` must be a number .*or `NA`, not the string ",
                    as.name(fun_nm), info = fun_nm)
    expect_err_call(fun(prj, newdata = list(x1 = 1)),
                    "^`newdata` must be a data frame, a matrix, or `NULL`",
                    as.name(fun_nm), info = fun_nm)
    expect_err_call(
      fun(prj, newdata = data.frame(x1 = c(1, NA), x3 = 1)),
      "^`newdata` must not contain missing values\\.$",
      as.name(fun_nm), info = fun_nm
    )
  }
  for (fun_nm in c("proj_linpred", "proj_epred")) {
    # (do.call() with the name, so that the call has the name of the function)
    fun <- function(...) do.call(fun_nm, list(...))
    expect_err_call(fun(prj, integrated = "a"),
                    "^`integrated` must be `TRUE` or `FALSE`",
                    as.name(fun_nm), info = fun_nm)
    expect_err_call(fun(prj, allow_nonconst_wdraws_prj = NA),
                    "^`allow_nonconst_wdraws_prj` must be `TRUE` or `FALSE`",
                    as.name(fun_nm), info = fun_nm)
  }
  expect_err_call(proj_linpred(prj, transform = c(TRUE, FALSE)),
                  "^`transform` must be `TRUE` or `FALSE`, not a logical ",
                  as.name("proj_linpred"))
  expect_err_call(proj_predict(prj, nresample_clusters = 0),
                  paste0("^`nresample_clusters` must be a whole number ",
                         "larger than or equal to 1, not the number 0\\.$"),
                  as.name("proj_predict"))
  expect_err_call(proj_predict(prj, resp_oscale = NA),
                  "^`resp_oscale` must be `TRUE` or `FALSE`, not `NA`\\.$",
                  as.name("proj_predict"))
  # `offsetnew` and `weightsnew` (checked after extract_model_data()):
  expect_err_call(proj_linpred(prj, offsetnew = 1:2),
                  paste0("^`offsetnew` must give one offset per observation ",
                         "\\(40\\), not 2\\.$"),
                  as.name("proj_linpred"))
  expect_err_call(proj_epred(prj, weightsnew = "a"),
                  paste0("^`weightsnew` must give one weight per observation ",
                         "\\(40\\), not 1\\.$"),
                  as.name("proj_epred"))
  msg_wnew <- paste0("^`weightsnew` must give numeric, finite weights that ",
                     "are not negative\\.$")
  for (wnew in list(rep(-1, 40), rep(Inf, 40), rep("a", 40))) {
    expect_err_call(proj_predict(prj, weightsnew = wnew), msg_wnew,
                    as.name("proj_predict"), info = deparse(wnew[1]))
  }
  msg_onew <- "^`offsetnew` must give numeric offsets without `NA`\\.$"
  for (onew in list(rep(NA_real_, 40), rep("a", 40))) {
    expect_err_call(proj_linpred(prj, offsetnew = onew), msg_onew,
                    as.name("proj_linpred"), info = deparse(onew[1]))
  }
  expect_err_call(predict(ref, weightsnew = 1:2),
                  "^`weightsnew` must give one weight per observation",
                  as.name("predict"))
  # Valid values still work:
  expect_type(proj_linpred(prj, offsetnew = ~o, weightsnew = rep(2, 40)),
              "list")
  # (an offset of -Inf, from an exposure of 0)
  expect_type(proj_linpred(prj, offsetnew = c(-Inf, rep(0, 39))), "list")
  expect_type(proj_linpred(prj, filter_nterms = 2, .seed = 1), "list")
  expect_true(is.matrix(proj_predict(prj, nresample_clusters = 10,
                                     .seed = 1.5)))
})

# Arguments of varsel() and cv_varsel() -------------------------------------

test_that("varsel() and cv_varsel() check their shared arguments", {
  local_err_opts()
  ref <- err_refm()
  msg_nd <- "must be a whole number larger than or equal to 1 or `NULL`, not "
  for (fun_nm in c("varsel", "cv_varsel")) {
    # (do.call() with the name, so that the call has the name of the function)
    fun <- function(...) {
      do.call(fun_nm, c(list(ref), list(...),
                        if (fun_nm == "cv_varsel") list(nloo = 2)))
    }
    expect_fun_err <- function(regexp, ...) {
      expect_err_call(fun(...), regexp, as.name(fun_nm), info = fun_nm)
    }
    expect_fun_err(paste0("^`ndraws` ", msg_nd, "the number 0\\.$"),
                   ndraws = 0, nclusters = NULL)
    expect_fun_err("^`nclusters` must be a whole number or `NULL`, not ",
                   nclusters = 2.5)
    expect_fun_err("^`ndraws_pred` must be a whole number or `NULL`, not ",
                   ndraws_pred = "a")
    expect_fun_err(paste0("^`nclusters_pred` ", msg_nd, "the number 0\\.$"),
                   nclusters_pred = 0)
    expect_fun_err("^`refit_prj` must be `TRUE` or `FALSE`, not `NA`\\.$",
                   refit_prj = NA)
    expect_fun_err(paste0("^`nterms_max` must be a whole number larger than ",
                          "or equal to 0 or `NULL`, not the number -1\\.$"),
                   nterms_max = -1)
    expect_fun_err("^`nterms_max` must be a whole number or `NULL`, not ",
                   nterms_max = 1.5)
    expect_fun_err("^`verbose` must be `TRUE`, `FALSE`, or a whole number",
                   verbose = "a")
    expect_fun_err("^`seed` must be a number .*or `NA`, not the string ",
                   seed = "a")
    expect_fun_err(paste0("^`search_terms` must be a character vector or ",
                          "`NULL`, not the number 1\\.$"),
                   search_terms = 1)
    expect_fun_err("^`search_terms` must not contain `NA`\\.$",
                   search_terms = c("x1", NA))
    expect_fun_err("^`search_control` must be a list or `NULL`, not ",
                   search_control = "a")
    expect_fun_err("^`penalty` must be a numeric vector or `NULL`, not ",
                   method = "L1", penalty = "a")
    expect_fun_err("^`penalty` must not contain `NA` or negative values\\.$",
                   method = "L1", penalty = c(1, -1, 1))
    expect_fun_err("^`method` must be a single string, not `NULL`\\.$",
                   method = NULL)
  }
  # Values that worked before the checks still work:
  vs <- varsel(ref, nterms_max = Inf, nclusters = 1e6, ndraws_pred = Inf)
  expect_equal(vs$nterms_max, 3)
  expect_s3_class(varsel(ref, nterms_max = 0), "vsel")
})

test_that("varsel() checks `d_test`", {
  local_err_opts()
  ref <- err_refm()
  dat_test <- data.frame(x1 = rnorm(5), x2 = rnorm(5), x3 = rnorm(5))
  d_test <- list(data = dat_test, offset = rep(0, 5), weights = rep(1, 5),
                 y = rnorm(5))
  expect_err_call(varsel(ref, d_test = "a"),
                  "^`d_test` must be a list or `NULL`, not the string ",
                  as.name("varsel"))
  expect_err_call(varsel(ref, d_test = d_test[c("data", "y")]),
                  paste0("^`d_test` lacks the element\\(s\\) `offset`, ",
                         "`weights`\\. See section"),
                  as.name("varsel"))
  expect_err_call(varsel(ref, d_test = c(list(data = 1), d_test[-1])),
                  "^`d_test\\$data` must be a data frame, not the number 1",
                  as.name("varsel"))
  expect_s3_class(varsel(ref, d_test = d_test, nterms_max = 1), "vsel")
  # The latent projection also needs `y_oscale`:
  ref_lat <- suppressMessages(err_refm(latent = TRUE))
  expect_err_call(varsel(ref_lat, d_test = d_test),
                  "^`d_test` lacks the element\\(s\\) `y_oscale`\\.",
                  as.name("varsel"))
})

test_that("cv_varsel() checks its own arguments", {
  local_err_opts()
  ref <- err_refm()
  expect_cv_err <- function(regexp, ...) {
    expect_err_call(cv_varsel(ref, ...), regexp, as.name("cv_varsel"))
  }
  expect_cv_err("^`validate_search` must be `TRUE` or `FALSE`, not `NA`",
                validate_search = NA)
  expect_cv_err("^`parallel` must be `TRUE` or `FALSE`, not the string ",
                parallel = "a")
  expect_cv_err(paste0("^`loo_perturb_alpha` must be a number larger than 0 ",
                       "\\(or `Inf`\\), not the number 0\\.$"),
                loo_perturb_alpha = 0)
  expect_cv_err("^`loo_perturb_alpha` must be a number, not `NA`\\.$",
                loo_perturb_alpha = NA)
  expect_cv_err(paste0("^`nloo` must be a whole number larger than or equal ",
                       "to 1 or `NULL`, not the number 0\\.$"),
                nloo = 0)
  expect_cv_err(
    "^`nloo` must be a whole number or `NULL`, not the number 2\\.5",
    nloo = 2.5
  )
  expect_cv_err(
    "^`cv_method` must be a single string, not a character vector",
    cv_method = c("LOO", "kfold")
  )
  expect_cv_err("^`cvfits` must be a list or `NULL`, not the string \"a\"",
                cv_method = "kfold", cvfits = "a")
  # cv_varsel.vsel():
  vs <- varsel(ref, nterms_max = 1)
  expect_err_call(cv_varsel(vs, validate_search = "a"),
                  "^`validate_search` must be `TRUE` or `FALSE`",
                  as.name("cv_varsel"))
  # Values that worked before the checks still work:
  cvvs <- cv_varsel(ref, nterms_max = 1, validate_search = FALSE, nloo = NULL)
  expect_equal(cvvs$nloo, 40)
  cvvs_loo <- cv_varsel(ref, cv_method = "loo", nterms_max = 1, nloo = Inf,
                        validate_search = FALSE)
  expect_identical(cvvs_loo$cv_method, "LOO")
  expect_equal(cvvs_loo$nloo, 40)
  # (the default `nloo` with `cv_method = "loo"`)
  cvvs_loo2 <- cv_varsel(ref, cv_method = "loo", nterms_max = 1,
                         validate_search = FALSE)
  expect_equal(cvvs_loo2$nloo, 40)
})

# Arguments of the other methods and exported functions --------------------

test_that("ranking(), cv_proportions() and their plots check arguments", {
  local_err_opts()
  ref <- err_refm()
  cvvs <- suppressWarnings(cv_varsel(ref, nclusters = 2, nterms_max = 2,
                                     nloo = 5, seed = 3))
  expect_err_call(
    ranking(cvvs, nterms_max = -1),
    paste0("^`nterms_max` must be a whole number larger than or equal to 0 ",
           "or `NULL`, not the number -1\\.$"),
    as.name("ranking")
  )
  expect_err_call(ranking(cvvs, nterms_max = 1.5),
                  "^`nterms_max` must be a whole number or `NULL`, not ",
                  as.name("ranking"))
  # A larger `nterms_max` than the length of the ranking:
  rk_99 <- ranking(cvvs, nterms_max = 99)
  expect_identical(rk_99, ranking(cvvs))
  rk <- ranking(cvvs)
  expect_err_call(cv_proportions(rk, cumulate = NA),
                  "^`cumulate` must be `TRUE` or `FALSE`, not `NA`\\.$",
                  as.name("cv_proportions"))
  expect_err_call(cv_proportions(cvvs, cumulate = "a"),
                  "^`cumulate` must be `TRUE` or `FALSE`",
                  as.name("cv_proportions"))
  expect_err_call(plot(cv_proportions(rk), text_angle = "a"),
                  "^`text_angle` must be a number or `NULL`, not the string ",
                  as.name("plot"))
  expect_err_call(plot(rk, cumulate = "a"),
                  "^`cumulate` must be `TRUE` or `FALSE`", as.name("plot"))
  for (digits in c(-1, 0, 23)) {
    expect_err_call(print(cvvs, digits = digits),
                    paste0("^`digits` must be a whole number between 1 and ",
                           "22, not the number ", digits, "\\.$"),
                    as.name("print"), info = paste("digits:", digits))
  }
})

test_that("as.matrix() and predict() of a reference model check arguments", {
  local_err_opts()
  ref <- err_refm()
  prj <- project(ref, predictor_terms = c("x1", "x3"))
  expect_err_call(as.matrix(prj, nm_scheme = "x"),
                  "^`nm_scheme` must be one of \"rstanarm\" or \"brms\"",
                  as.name("as.matrix"))
  expect_err_call(as.matrix(prj, nm_scheme = 1),
                  "^`nm_scheme` must be a single string or `NULL`, not ",
                  as.name("as.matrix"))
  expect_err_call(as.matrix(prj, allow_nonconst_wdraws_prj = NA),
                  "^`allow_nonconst_wdraws_prj` must be `TRUE` or `FALSE`",
                  as.name("as.matrix"))
  expect_err_call(predict(ref, type = c("response", "link")),
                  "^`type` must be a single string, not ",
                  as.name("predict"))
  expect_err_call(predict(ref, newdata = list(x1 = 1)),
                  "^`newdata` must be a data frame, a matrix, or `NULL`",
                  as.name("predict"))
  expect_err_call(predict(ref, newdata = data.frame(x1 = c(1, NA))),
                  "^`newdata` must not contain missing values\\.$",
                  as.name("predict"))
  expect_err_call(predict(ref, newdata = data.frame(x1 = 1:3), ynew = 1:2),
                  "^`ynew` must have one value per observation \\(3\\), not 2",
                  as.name("predict"))
  expect_length(predict(ref, newdata = data.frame(x1 = 1:3), ynew = 1:3), 3)
})

test_that("cv_folds(), cv_ids() and run_cvfun() check their arguments", {
  local_err_opts()
  expect_err_call(
    cv_folds(-1, K = 2),
    "^`n` must be a whole number larger than or equal to 1, not the number -1",
    as.name("cv_folds")
  )
  expect_err_call(cv_folds(10, K = 2.5),
                  "^`K` must be a whole number, not the number 2\\.5\\.$",
                  as.name("cv_folds"))
  expect_err_call(cv_folds(10, K = 2, seed = "a"),
                  "^`seed` must be a number .*or `NA`, not the string ",
                  as.name("cv_folds"))
  expect_err_call(cv_ids(10, K = 2, out = "x"),
                  "^`out` must be one of \"foldwise\" or \"indices\"",
                  as.name("cv_ids"))
  ref <- err_refm()
  expect_err_call(run_cvfun(ref),
                  "^The reference model has no `cvfun`",
                  as.name("run_cvfun"))
  ref_cvf <- err_refm(cvfun = function(folds) list())
  expect_err_call(run_cvfun(ref_cvf, K = 1),
                  "^`K` must be a whole number larger than or equal to 2",
                  as.name("run_cvfun"))
  expect_err_call(run_cvfun(ref_cvf, folds = 1:3),
                  "^`folds` must be `NULL` or a vector of 40 fold indices",
                  as.name("run_cvfun"))
  expect_err_call(run_cvfun(ref_cvf, folds = rep(c(1, 0), 20)),
                  "^`folds` must be `NULL` or a vector of 40 fold indices",
                  as.name("run_cvfun"))
  expect_err_call(run_cvfun(ref_cvf, seed = c(1, 2)),
                  "^`seed` must be a number .*or `NA`, not a double vector",
                  as.name("run_cvfun"))
})

test_that("force_search_terms() and break_up_matrix_term() check arguments", {
  expect_err_call(force_search_terms(1),
                  "^`forced_terms` must be a character vector",
                  as.name("force_search_terms"))
  expect_err_call(force_search_terms("x1", optional_terms = 1),
                  "^`optional_terms` must be `NULL` or a character vector",
                  as.name("force_search_terms"))
  expect_err_call(break_up_matrix_term("y ~ x", data.frame(x = 1)),
                  "^`formula` must be a formula, not the string ",
                  as.name("break_up_matrix_term"))
  expect_err_call(break_up_matrix_term(y ~ x, list(x = 1)),
                  "^`data` must be a data frame, not a list\\.$",
                  as.name("break_up_matrix_term"))
})

test_that("init_refmodel() and extend_family() check their arguments", {
  local_err_opts()
  withr::local_seed(4719)
  n <- 40
  S <- 30
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dat$y <- 2 * dat$x1 + rnorm(n)
  fit <- list(beta = rbind(rnorm(S, sd = 0.1), 2 + rnorm(S, sd = 0.1)),
              data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    cbind(1, nd$x1) %*% fit$beta
  }
  init_ref <- function(...) {
    args <- utils::modifyList(
      list(object = fit, data = dat, formula = y ~ x1 + x2,
           family = gaussian(), ref_predfun = ref_predfun, dis = rep(1, S)),
      list(...)
    )
    suppressWarnings(do.call("init_refmodel", args))
  }
  expect_init_err <- function(regexp, ...) {
    expect_err_call(init_ref(...), regexp, as.name("init_refmodel"))
  }
  expect_init_err("^`data` must be a data frame, not the string \"a\"\\.$",
                  data = "a")
  dat_na <- dat
  dat_na$x2[1] <- NA
  expect_init_err("^`data` must not contain missing values\\.$",
                  data = dat_na)
  expect_init_err("^`formula` must be a formula, not the string ",
                  formula = "y ~ x1 + x2")
  expect_init_err(paste0("^`family` must be a family object \\(for example ",
                         "from `gaussian\\(\\)`\\), not the string \"a\"\\.$"),
                  family = "a")
  expect_init_err("^`ref_predfun` must be a function or `NULL`, not the ",
                  ref_predfun = "a")
  expect_init_err("^`cvfun` must be a function or `NULL`, not the number 1",
                  cvfun = 1)
  expect_init_err("^`cvfits` must be a list or `NULL`, not the string ",
                  cvfits = "a")
  expect_init_err(paste0("^`dis` must have one value per draw of the ",
                         "reference model \\(30\\), not 2\\.$"),
                  dis = c(1, 1))
  expect_init_err("^`dis` must be a numeric vector or `NULL`, not ",
                  dis = rep("a", S))
  # (extend_family() through init_refmodel())
  expect_init_err("^`latent` must be `TRUE` or `FALSE`, not the string ",
                  latent = "a")
  # extend_family() itself:
  expect_err_call(extend_family("a"), "^`family` must be a family object",
                  as.name("extend_family"))
  expect_err_call(extend_family(gaussian(), latent = NA),
                  "^`latent` must be `TRUE` or `FALSE`, not `NA`\\.$",
                  as.name("extend_family"))
  expect_err_call(extend_family(gaussian(), latent = TRUE, latent_ilink = 1),
                  "^`latent_ilink` must be a function or `NULL`, not ",
                  as.name("extend_family"))
  expect_err_call(
    extend_family(binomial(), augdat_args_link = 1),
    "^`augdat_args_link` must be a list or `NULL`, not the number 1",
    as.name("extend_family")
  )
  # Valid values still work (`dis` of `NA`s for a family without dispersion):
  expect_s3_class(init_ref(family = poisson(), dis = rep(NA, S)), "refmodel")
})
