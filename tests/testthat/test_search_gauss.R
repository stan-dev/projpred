# A Gaussian reference model with simulated draws of the coefficients (no model
# fit is necessary). `fml` gives the predictor terms.
refm_search_gauss <- function(fml, n = 80, ndraws = 200, seed = 6283,
                              weighted = FALSE) {
  set.seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                    x4 = rnorm(n),
                    f = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  # A column that is collinear with `x1` and `x2`:
  dat$x5 <- dat$x1 + dat$x2
  dat$y <- 0.8 * dat$x1 - 0.4 * dat$x2 + 0.3 * dat$x1 * dat$x2 +
    c(a = 0, b = 0.5, c = -0.5)[as.character(dat$f)] + rnorm(n)
  extract_model_data <- NULL
  if (weighted) {
    # Observation weights from the column `w`:
    dat$w <- runif(n, 0.5, 2)
    extract_model_data <- function(object, newdata, wrhs = NULL, orhs = NULL,
                                   extract_y = TRUE) {
      y_wobs_offs(newdata = newdata, wrhs = wrhs %||% ~ w, orhs = orhs,
                  resp_form = if (extract_y) ~ y else NULL)
    }
  }
  mm <- model.matrix(fml, dat)
  beta_hat <- drop(solve(crossprod(mm) + diag(1e-6, ncol(mm)),
                         crossprod(mm, dat$y)))
  beta <- beta_hat + matrix(rnorm(ncol(mm) * ndraws, sd = 0.05), ncol(mm))
  fit <- list(beta = beta, data = dat, fml = fml)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    model.matrix(delete.response(terms(fit$fml)), nd) %*% fit$beta
  }
  suppressWarnings(init_refmodel(fit, data = dat, formula = fml,
                                 family = gaussian(), ref_predfun = ref_predfun,
                                 extract_model_data = extract_model_data,
                                 dis = rep(1, ndraws)))
}

fml_search_gauss <- y ~ x1 + x2 + x3 + x4 + f + x1:x2 + poly(x3, 2)

# Evaluates `expr` and counts the calls of search_forward_gauss() that returned
# a search result (not `NULL`). Returns the value of `expr` and the count.
with_gauss_search_count <- function(expr) {
  calls <- new.env()
  calls$n <- 0L
  ns <- asNamespace("projpred")
  suppressMessages(trace(
    "search_forward_gauss", where = ns, print = FALSE,
    exit = bquote(if (!is.null(returnValue(NULL))) {
      assign("n", get("n", envir = .(calls)) + 1L, envir = .(calls))
    })
  ))
  on.exit(suppressMessages(untrace("search_forward_gauss", where = ns)),
          add = TRUE)
  value <- expr
  return(list(value = value, n = calls$n))
}

test_that(paste(
  "the cross-product search gives the same results as the search with",
  "draw-wise projections"
), {
  skip_on_cran()
  for (weighted in c(FALSE, TRUE)) {
    refm <- refm_search_gauss(fml_search_gauss, weighted = weighted)
    expect_identical(all(refm$wobs == 1), !weighted)
    for (nclusters_crr in c(1, 5)) {
      info_crr <- paste("weighted:", weighted, "nclusters:", nclusters_crr)
      res_crossprod <- with_gauss_search_count(suppressWarnings(varsel(
        refm, nclusters = nclusters_crr, nclusters_pred = 7, nterms_max = 6,
        seed = 3317, verbose = FALSE
      )))
      expect_identical(res_crossprod$n, 1L, info = info_crr)
      vs_crossprod <- res_crossprod$value
      opts_old <- options(projpred.search_gauss_crossprod = FALSE)
      on.exit(options(opts_old), add = TRUE)
      # The draw-wise reference fits each draw with glm_ridge(), not with the
      # joint Gaussian solve:
      vs_drawwise <- with_mocked_bindings(
        suppressWarnings(varsel(
          refm, nclusters = nclusters_crr, nclusters_pred = 7, nterms_max = 6,
          seed = 3317, verbose = FALSE
        )),
        glm_ridge_gauss_multi = function(...) NULL
      )
      options(opts_old)
      expect_identical(ranking(vs_crossprod)$fulldata,
                       ranking(vs_drawwise)$fulldata, info = info_crr)
      expect_equal(performances(vs_crossprod, deltas = FALSE),
                   performances(vs_drawwise, deltas = FALSE),
                   info = info_crr)
      expect_equal(vs_crossprod$search_path$outdmins,
                   vs_drawwise$search_path$outdmins, info = info_crr)
    }
  }
})

test_that(paste(
  "the cross-product search gives the same results as the search with",
  "draw-wise projections for custom search terms"
), {
  refm <- refm_search_gauss(fml_search_gauss)
  search_terms <- force_search_terms(forced_terms = c("x1", "x2"),
                                     optional_terms = c("x3", "x4", "f"))
  args_vs <- list(refm, search_terms = search_terms, nclusters = 5,
                  nclusters_pred = 7, nterms_max = 4, seed = 3317,
                  verbose = FALSE)
  res_crossprod <- with_gauss_search_count(
    suppressWarnings(do.call(varsel, args_vs))
  )
  expect_identical(res_crossprod$n, 1L)
  vs_crossprod <- res_crossprod$value
  opts_old <- options(projpred.search_gauss_crossprod = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs_drawwise <- with_mocked_bindings(
    suppressWarnings(do.call(varsel, args_vs)),
    glm_ridge_gauss_multi = function(...) NULL
  )
  options(opts_old)
  expect_identical(ranking(vs_crossprod)$fulldata,
                   ranking(vs_drawwise)$fulldata)
  expect_equal(performances(vs_crossprod, deltas = FALSE),
               performances(vs_drawwise, deltas = FALSE))
  expect_equal(vs_crossprod$search_path$outdmins,
               vs_drawwise$search_path$outdmins)
})

test_that(paste(
  "force_search_terms() without `optional_terms` gives the search with the",
  "optional terms from the reference model"
), {
  skip_on_cran()
  refm <- refm_search_gauss(fml_search_gauss)
  st_expl <- force_search_terms(
    "x1", c("x2 + x1:x2", "x2", "x3", "x4", "f", "poly(x3, 2)")
  )
  args_vs <- list(refm, nclusters = 5, nclusters_pred = 7, nterms_max = 4,
                  seed = 3317, verbose = FALSE)
  vs_frc <- suppressWarnings(do.call(varsel, c(
    args_vs, list(search_terms = force_search_terms("x1"))
  )))
  vs_expl <- suppressWarnings(do.call(varsel, c(
    args_vs, list(search_terms = st_expl)
  )))
  expect_identical(vs_frc$args_search$search_terms, union("1", st_expl))
  expect_identical(ranking(vs_frc)$fulldata, ranking(vs_expl)$fulldata)
  expect_identical(ranking(vs_frc)$fulldata[1], "x1")
  expect_equal(performances(vs_frc, deltas = FALSE),
               performances(vs_expl, deltas = FALSE))
  # cv_varsel() with a validated search: the folds use the same search terms
  args_cvvs <- c(args_vs, list(cv_method = "LOO", nloo = 4,
                               validate_search = TRUE))
  cvvs_frc <- suppressWarnings(do.call(cv_varsel, c(
    args_cvvs, list(search_terms = force_search_terms("x1"))
  )))
  cvvs_expl <- suppressWarnings(do.call(cv_varsel, c(
    args_cvvs, list(search_terms = st_expl)
  )))
  expect_identical(ranking(cvvs_frc)$foldwise, ranking(cvvs_expl)$foldwise)
  expect_equal(performances(cvvs_frc, deltas = FALSE),
               performances(cvvs_expl, deltas = FALSE))
  # cv_varsel() of the vsel object uses the stored search terms
  cvvs_re <- suppressWarnings(cv_varsel(
    vs_frc, cv_method = "LOO", nloo = 4, validate_search = TRUE,
    nclusters_pred = 7, seed = 3317, verbose = FALSE
  ))
  expect_identical(cvvs_re$args_search$search_terms,
                   vs_frc$args_search$search_terms)
  # (NA rows for the observations outside the subsample)
  rk_fw <- ranking(cvvs_re)$foldwise[, 1]
  expect_identical(unique(rk_fw[!is.na(rk_fw)]), "x1")
})

test_that(paste(
  "the LOO CV with validated search gives the same results with and without",
  "the cross-product computations"
), {
  skip_on_cran()
  refm <- refm_search_gauss(fml_search_gauss, n = 40)
  # glm_ridge() stops before its first step if the start values are already
  # close to the solution (relative to `thresh_conv`), for example for an
  # intercept close to 0. With a small `thresh_conv`, its fits are exact and
  # match the cross-product computations:
  args_cv <- list(refm, cv_method = "LOO", validate_search = TRUE, nloo = 10,
                  nclusters = 3, ndraws_pred = 20, nterms_max = 4, seed = 5821,
                  thresh_conv = 1e-15, verbose = FALSE)
  cv_crossprod <- suppressWarnings(do.call(cv_varsel, args_cv))
  opts_old <- options(projpred.search_gauss_crossprod = FALSE)
  on.exit(options(opts_old), add = TRUE)
  cv_drawwise <- with_mocked_bindings(
    suppressWarnings(do.call(cv_varsel, args_cv)),
    glm_ridge_gauss_multi = function(...) NULL
  )
  options(opts_old)
  expect_identical(ranking(cv_crossprod), ranking(cv_drawwise))
  expect_equal(cv_crossprod$summaries$sub, cv_drawwise$summaries$sub,
               tolerance = 1e-10)
  expect_equal(performances(cv_crossprod, deltas = FALSE),
               performances(cv_drawwise, deltas = FALSE), tolerance = 1e-10)
})

test_that("perf_eval_gauss() applies in the LOO CV with validated search", {
  refm <- refm_search_gauss(fml_search_gauss, n = 40)
  n_used <- 0L
  trace("perf_eval_gauss", exit = function() {
    if (!is.null(returnValue())) n_used <<- n_used + 1L
  }, print = FALSE, where = asNamespace("projpred"))
  on.exit(untrace("perf_eval_gauss", where = asNamespace("projpred")))
  cv <- suppressWarnings(cv_varsel(
    refm, cv_method = "LOO", validate_search = TRUE, nloo = 5, nclusters = 3,
    ndraws_pred = 20, nterms_max = 3, seed = 5821, verbose = FALSE
  ))
  expect_identical(n_used, 5L)
})

test_that(paste(
  "the LOO CV with validated search uses the reweighted reference",
  "distribution without draw matrices and falls back to the full one"
), {
  skip_on_cran()
  ns <- asNamespace("projpred")
  n_light <- 0L
  count_light <- function() {
    trace("get_p_clust", exit = function() {
      if (isTRUE(returnValue()$moments_only)) n_light <<- n_light + 1L
    }, print = FALSE, where = ns)
  }
  on.exit(untrace("get_p_clust", where = ns))
  n_gauss <- 0L
  trace("perf_eval_gauss", exit = function() {
    if (!is.null(returnValue())) n_gauss <<- n_gauss + 1L
  }, print = FALSE, where = ns)
  on.exit(untrace("perf_eval_gauss", where = ns), add = TRUE)
  # `x1:f` (a factor in an interaction): perf_eval_gauss() gives `NULL` if the
  # ranking contains `x1:f` (all 4 terms), so perf_eval() falls back to the
  # full reference distribution.
  fmls <- list(y ~ x1 + x2 + x3 + x4 + f + x1:x2, y ~ x1 + x2 + f + x1:f)
  nterms_max_fml <- c(3L, 4L)
  n_gauss_exp <- c(4L, 0L)
  for (k in seq_along(fmls)) {
    fml <- fmls[[k]]
    refm <- refm_search_gauss(fml, n = 40)
    # Thinned draws and all draws:
    for (ndraws_pred_crr in c(20, 200)) {
      info_crr <- paste(deparse(fml), ndraws_pred_crr)
      args_cv <- list(refm, cv_method = "LOO", validate_search = TRUE,
                      nloo = 4, nclusters = 3, ndraws_pred = ndraws_pred_crr,
                      nterms_max = nterms_max_fml[k], seed = 5821,
                      verbose = FALSE)
      count_light()
      n_light <- 0L
      n_gauss <- 0L
      cv_light <- suppressWarnings(do.call(cv_varsel, args_cv))
      expect_identical(n_light, 4L, info = info_crr)
      expect_identical(n_gauss, n_gauss_exp[k], info = info_crr)
      # The same computations with the full reference distribution:
      trace("get_p_clust", tracer = quote(as_moments <- FALSE), print = FALSE,
            where = ns)
      cv_full <- suppressWarnings(do.call(cv_varsel, args_cv))
      expect_identical(ranking(cv_light), ranking(cv_full), info = info_crr)
      expect_equal(cv_light$summaries$sub, cv_full$summaries$sub,
                   tolerance = 1e-12, info = info_crr)
    }
  }
})

test_that(paste(
  "perf_eval() with non-finite projected draws gives the results of the full",
  "reweighted reference distribution"
), {
  ns <- asNamespace("projpred")
  refm <- refm_search_gauss(y ~ x1 + x2 + x3, n = 40, ndraws = 30)
  S <- ncol(refm$mu)
  set.seed(7702)
  wdraws <- exp(rnorm(S))
  # As in a LOO fold, the test observation has the weight 0:
  refm_fold <- refm
  refm_fold$wobs[3] <- 0
  # A NaN for an observation with a weight, and an infinite value for the
  # observation with the weight 0 (0 * Inf gives NaN in the weighted sums):
  for (el in c("eta", "mu", "mu_offs")) {
    refm_fold[[el]][5, 2] <- NaN
    refm_fold[[el]][3, 4] <- Inf
  }
  run_eval <- function() {
    perf_eval(
      search_path = list(predictor_ranking = c("x2", "x1")),
      refmodel = refm_fold, refit_prj = TRUE, ndraws = S, nclusters = NULL,
      reweighting_args = list(cl_ref = seq_len(S), wdraws_ref = wdraws),
      return_dis_sub = TRUE, refmodel_fulldata = refm, indices_test = 3L
    )
  }
  n_light <- 0L
  n_full <- 0L
  trace("get_p_clust", exit = function() {
    if (isTRUE(returnValue()$moments_only)) {
      n_light <<- n_light + 1L
    } else {
      n_full <<- n_full + 1L
    }
  }, print = FALSE, where = ns)
  on.exit(untrace("get_p_clust", where = ns))
  n_gauss <- 0L
  trace("perf_eval_gauss", exit = function() {
    if (!is.null(returnValue())) n_gauss <<- n_gauss + 1L
  }, print = FALSE, where = ns)
  on.exit(untrace("perf_eval_gauss", where = ns), add = TRUE)
  out_light <- run_eval()
  # perf_eval_gauss() got the reference distribution without draw matrices,
  # then the full one, and gave the results. The counts check this path; the
  # results below do not depend on it.
  expect_identical(c(n_light, n_full, n_gauss), c(1L, 1L, 1L))
  for (dis_sub in out_light$dis_sub) {
    expect_identical(which(is.na(dis_sub)), c(2L, 4L))
  }
  # The same computations with the full reference distribution from the start:
  trace("get_p_clust", tracer = quote(as_moments <- FALSE), print = FALSE,
        where = ns)
  out_full <- run_eval()
  expect_identical(n_gauss, 2L)
  expect_identical(out_light, out_full)
})

test_that("search_forward_gauss() applies to Gaussian GLM-type submodels", {
  refm <- refm_search_gauss(fml_search_gauss)
  p_ref <- get_refdist(refm, nclusters = 3)
  search_terms <- union("1", split_formula(refm$formula,
                                           data = refm$fetch_data()))
  out <- search_forward_gauss(p_ref = p_ref, refmodel = refm, nterms_max = 4,
                              verbose = FALSE, search_terms = search_terms)
  expect_false(is.null(out))
  expect_length(out$predictor_ranking, 4)
  expect_length(out$outdmins, 5)
})

test_that(paste(
  "search_forward_gauss() with `return_outdmins = FALSE` gives the same",
  "ranking and no submodel fits"
), {
  refm <- refm_search_gauss(fml_search_gauss)
  p_ref <- get_refdist(refm, nclusters = 3)
  search_terms <- union("1", split_formula(refm$formula,
                                           data = refm$fetch_data()))
  out <- search_forward_gauss(p_ref = p_ref, refmodel = refm, nterms_max = 4,
                              verbose = FALSE, search_terms = search_terms)
  out_nofits <- search_forward_gauss(p_ref = p_ref, refmodel = refm,
                                     nterms_max = 4, verbose = FALSE,
                                     search_terms = search_terms,
                                     return_outdmins = FALSE)
  expect_identical(out_nofits$predictor_ranking, out$predictor_ranking)
  expect_null(out_nofits$outdmins)
})

test_that(paste(
  "the search of each left-out observation in the LOO CV with validated",
  "search does not compute the submodel fits along the ranking"
), {
  refm <- refm_search_gauss(y ~ x1 + x2 + x3 + x4 + f + x1:x2, n = 40)
  calls <- new.env()
  calls$n_nofits <- 0L
  ns <- asNamespace("projpred")
  suppressMessages(trace(
    "search_forward_gauss", where = ns, print = FALSE,
    tracer = bquote(if (!return_outdmins) {
      assign("n_nofits", get("n_nofits", envir = .(calls)) + 1L,
             envir = .(calls))
    })
  ))
  on.exit(suppressMessages(untrace("search_forward_gauss", where = ns)),
          add = TRUE)
  cv <- suppressWarnings(cv_varsel(
    refm, cv_method = "LOO", validate_search = TRUE, nloo = 5, nclusters = 3,
    ndraws_pred = 20, nterms_max = 3, seed = 5821, verbose = FALSE
  ))
  # One search per left-out observation; the search on the full data keeps
  # its submodel fits:
  expect_identical(calls$n_nofits, 5L)
})

test_that(paste(
  "the cross-product search and evaluation apply to the latent projection",
  "and give the same results as the draw-wise projections"
), {
  skip_on_cran()
  set.seed(7391)
  n <- 50
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                    x4 = rnorm(n))
  eta <- 0.9 * dat$x1 - 0.6 * dat$x2
  dat$y <- rbinom(n, 1, plogis(eta))
  ndraws <- 100
  mm <- model.matrix(~ x1 + x2 + x3 + x4, dat)
  beta <- c(0, 0.9, -0.6, 0, 0) +
    matrix(rnorm(ncol(mm) * ndraws, sd = 0.1), ncol(mm))
  fit <- list(beta = beta, data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    model.matrix(~ x1 + x2 + x3 + x4, nd) %*% fit$beta
  }
  refm <- suppressWarnings(init_refmodel(
    fit, data = dat, formula = y ~ x1 + x2 + x3 + x4, family = binomial(),
    ref_predfun = ref_predfun, dis = rep(1, ndraws), latent = TRUE
  ))
  expect_true(refm$family$for_latent)
  calls <- new.env()
  calls$n <- 0L
  suppressMessages(trace(
    "search_forward_gauss", where = asNamespace("projpred"), print = FALSE,
    exit = bquote(if (!is.null(returnValue(NULL))) {
      assign("n", get("n", envir = .(calls)) + 1L, envir = .(calls))
    })
  ))
  on.exit(suppressMessages(untrace("search_forward_gauss",
                                   where = asNamespace("projpred"))),
          add = TRUE)
  args_vs <- list(refm, nclusters = 3, nclusters_pred = 5, nterms_max = 3,
                  seed = 4410, verbose = FALSE)
  args_cv <- c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                             nloo = 5))
  vs_crossprod <- suppressWarnings(do.call(varsel, args_vs))
  cv_crossprod <- suppressWarnings(do.call(cv_varsel, args_cv))
  opts_old <- options(projpred.search_gauss_crossprod = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs_drawwise <- suppressWarnings(do.call(varsel, args_vs))
  cv_drawwise <- suppressWarnings(do.call(cv_varsel, args_cv))
  options(opts_old)
  expect_identical(ranking(vs_crossprod)$fulldata,
                   ranking(vs_drawwise)$fulldata)
  expect_equal(performances(vs_crossprod, deltas = FALSE),
               performances(vs_drawwise, deltas = FALSE))
  expect_identical(ranking(cv_crossprod), ranking(cv_drawwise))
  expect_equal(performances(cv_crossprod, deltas = FALSE),
               performances(cv_drawwise, deltas = FALSE), tolerance = 1e-10)
  # The cross-product search ran: once in varsel(), once for the full data in
  # cv_varsel() and once per left-out observation:
  expect_identical(calls$n, 7L)
  # Thinned draws (one draw per cluster): the evaluation uses the reference
  # distribution without draw matrices:
  args_thin <- list(refm, nclusters = 3, ndraws_pred = 20, nterms_max = 3,
                    seed = 4410, verbose = FALSE, cv_method = "LOO",
                    validate_search = TRUE, nloo = 5)
  n_light <- 0L
  suppressMessages(trace(
    "get_p_clust", where = asNamespace("projpred"), print = FALSE,
    exit = function() {
      if (isTRUE(returnValue()$moments_only)) n_light <<- n_light + 1L
    }
  ))
  cv_thin_crossprod <- suppressWarnings(do.call(cv_varsel, args_thin))
  suppressMessages(untrace("get_p_clust", where = asNamespace("projpred")))
  expect_identical(n_light, 5L)
  options(projpred.search_gauss_crossprod = FALSE)
  cv_thin_drawwise <- suppressWarnings(do.call(cv_varsel, args_thin))
  options(opts_old)
  expect_identical(ranking(cv_thin_crossprod), ranking(cv_thin_drawwise))
  expect_equal(performances(cv_thin_crossprod, deltas = FALSE),
               performances(cv_thin_drawwise, deltas = FALSE),
               tolerance = 1e-10)
})

test_that(paste(
  "search_forward_gauss() returns `NULL` for a factor in an interaction term"
), {
  refm <- refm_search_gauss(y ~ x1 + x2 + f + x1:f)
  p_ref <- get_refdist(refm, nclusters = 3)
  search_terms <- union("1", split_formula(refm$formula,
                                           data = refm$fetch_data()))
  out <- search_forward_gauss(p_ref = p_ref, refmodel = refm, nterms_max = 3,
                              verbose = FALSE, search_terms = search_terms)
  expect_null(out)
})

test_that("gauss_crossprod_regul() requires a positive `regul`", {
  refm <- refm_search_gauss(y ~ x1 + x2)
  expect_identical(gauss_crossprod_regul(refm, list()), 1e-4)
  expect_identical(gauss_crossprod_regul(refm, list(regul = 0.5)), 0.5)
  for (regul_crr in list(0, -1e-3, NA_real_)) {
    expect_null(gauss_crossprod_regul(refm, list(regul = regul_crr)),
                info = paste("regul:", regul_crr))
  }
})

test_that(paste(
  "a `regul` of zero or below zero uses the draw-wise path for collinear",
  "columns"
), {
  skip_on_cran()
  # With a `regul` of zero or below zero, both arms below use the same
  # draw-wise code. The test checks that the cross-product search does not run
  # and that no error occurs.
  refm <- refm_search_gauss(y ~ x1 + x2 + x3 + x5, n = 40)
  for (regul_crr in c(0, -1e-3)) {
    info_crr <- paste("regul:", regul_crr)
    args_vs <- list(refm, regul = regul_crr, nclusters = 3, nclusters_pred = 5,
                    nterms_max = 4, seed = 3317, verbose = FALSE)
    args_cv <- c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                               nloo = 5))
    res_vs <- with_gauss_search_count(
      suppressWarnings(do.call(varsel, args_vs))
    )
    expect_identical(res_vs$n, 0L, info = info_crr)
    vs_crossprod <- res_vs$value
    cv_crossprod <- suppressWarnings(do.call(cv_varsel, args_cv))
    opts_old <- options(projpred.search_gauss_crossprod = FALSE)
    on.exit(options(opts_old), add = TRUE)
    vs_drawwise <- suppressWarnings(do.call(varsel, args_vs))
    cv_drawwise <- suppressWarnings(do.call(cv_varsel, args_cv))
    options(opts_old)
    expect_identical(ranking(vs_crossprod)$fulldata,
                     ranking(vs_drawwise)$fulldata, info = info_crr)
    expect_equal(performances(vs_crossprod, deltas = FALSE),
                 performances(vs_drawwise, deltas = FALSE), info = info_crr)
    expect_identical(ranking(cv_crossprod), ranking(cv_drawwise),
                     info = info_crr)
    expect_equal(performances(cv_crossprod, deltas = FALSE),
                 performances(cv_drawwise, deltas = FALSE), info = info_crr)
  }
})

test_that(paste(
  "the cross-product search and evaluation return `NULL` for a matrix that",
  "is not positive definite"
), {
  skip_on_cran()
  # With `x5 = x1 + x2` and a negative `regul`, the matrix of the columns x1,
  # x2 and x5 is not positive definite. The evaluation below has this matrix
  # only if it projects onto the submodel with all terms:
  withr::local_options(projpred.full_size_ref = FALSE)
  refm <- refm_search_gauss(y ~ x1 + x2 + x3 + x5, n = 40)
  p_ref <- get_refdist(refm, nclusters = 3)
  calls <- new.env()
  calls$n_all <- 0L
  calls$n_used <- 0L
  ns <- asNamespace("projpred")
  suppressMessages(trace(
    "perf_eval_gauss", where = ns, print = FALSE,
    exit = bquote({
      assign("n_all", get("n_all", envir = .(calls)) + 1L, envir = .(calls))
      if (!is.null(returnValue(NULL))) {
        assign("n_used", get("n_used", envir = .(calls)) + 1L,
               envir = .(calls))
      }
    })
  ))
  on.exit(suppressMessages(untrace("perf_eval_gauss", where = ns)),
          add = TRUE)
  local_mocked_bindings(gauss_crossprod_regul = function(...) -1)
  # Candidates with one column (crit_single()):
  search_terms <- union("1", split_formula(refm$formula,
                                           data = refm$fetch_data()))
  expect_null(search_forward_gauss(
    p_ref = p_ref, refmodel = refm, nterms_max = 4, verbose = FALSE,
    search_terms = search_terms
  ))
  # A candidate with several columns (crit_cand()):
  expect_null(search_forward_gauss(
    p_ref = p_ref, refmodel = refm, nterms_max = 4, verbose = FALSE,
    search_terms = c("1", "x3", "x1 + x2 + x5")
  ))
  cv <- suppressWarnings(cv_varsel(
    refm, cv_method = "LOO", validate_search = TRUE, nloo = 3, nclusters = 3,
    ndraws_pred = 20, nterms_max = 4, seed = 5821, verbose = FALSE
  ))
  expect_s3_class(cv, "vsel")
  # One evaluation per left-out observation, each on the draw-wise path:
  expect_identical(calls$n_all, 3L)
  expect_identical(calls$n_used, 0L)
})

test_that(paste(
  "terms with `+` inside a call work in the search and the evaluation, with",
  "and without the cross-product computations"
), {
  skip_on_cran()
  # A split of the term strings at each `+` gives the part "x3)" twice:
  refm <- refm_search_gauss(y ~ I(x1 + x3) + I(x2 + x3) + x4, n = 40)
  args_vs <- list(refm, nclusters = 3, nclusters_pred = 5, seed = 3317,
                  verbose = FALSE)
  args_cv <- c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                             nloo = 5))
  n_used <- 0L
  trace("perf_eval_gauss", exit = function() {
    if (!is.null(returnValue())) n_used <<- n_used + 1L
  }, print = FALSE, where = asNamespace("projpred"))
  on.exit(untrace("perf_eval_gauss", where = asNamespace("projpred")),
          add = TRUE)
  res_vs <- with_gauss_search_count(suppressWarnings(do.call(varsel, args_vs)))
  expect_identical(res_vs$n, 1L)
  expect_setequal(ranking(res_vs$value)$fulldata,
                  c("I(x1 + x3)", "I(x2 + x3)", "x4"))
  cv_crossprod <- suppressWarnings(do.call(cv_varsel, args_cv))
  expect_identical(n_used, 5L)
  opts_old <- options(projpred.search_gauss_crossprod = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs_drawwise <- suppressWarnings(do.call(varsel, args_vs))
  cv_drawwise <- suppressWarnings(do.call(cv_varsel, args_cv))
  options(opts_old)
  expect_identical(ranking(res_vs$value)$fulldata,
                   ranking(vs_drawwise)$fulldata)
  expect_equal(performances(res_vs$value, deltas = FALSE),
               performances(vs_drawwise, deltas = FALSE))
  expect_identical(ranking(cv_crossprod), ranking(cv_drawwise))
  expect_equal(performances(cv_crossprod, deltas = FALSE),
               performances(cv_drawwise, deltas = FALSE), tolerance = 1e-10)
})

test_that(paste(
  "the cross-product search works for a term above 500 characters, and the",
  "ranking keeps its text"
), {
  # Deparsed code and terms() labels break this term into lines:
  long_term <- paste0("I(x1", strrep(" + 0", 200), ")")
  refm <- refm_search_gauss(as.formula(paste("y ~ x2 +", long_term)), n = 40)
  res_vs <- with_gauss_search_count(suppressWarnings(varsel(
    refm, nclusters = 3, nclusters_pred = 5, seed = 3317, verbose = FALSE
  )))
  expect_identical(res_vs$n, 1L)
  expect_identical(ranking(res_vs$value)$fulldata, c(long_term, "x2"))
})

test_that("the L1 search gives the text of a term above 500 characters", {
  # A term with one column, and a poly() term (the L1 search ranks its columns
  # and then replaces them by the term):
  long_terms <- c(paste0("I(x1", strrep(" + 0", 200), ")"),
                  paste0("poly(x3", strrep(" + 0", 200), ", 2)"))
  for (long_term in long_terms) {
    refm <- refm_search_gauss(as.formula(paste("y ~ x2 +", long_term)), n = 40)
    vs <- suppressWarnings(varsel(
      refm, method = "L1", nclusters_pred = 5, seed = 3317, verbose = FALSE
    ))
    rk <- ranking(vs)$fulldata
    expect_length(rk, 2L)
    expect_setequal(rk, c(long_term, "x2"))
    # The largest submodel of the search has the columns of both terms:
    x_all <- model.matrix(refm$formula, refm$fetch_data())
    expect_identical(ncol(vs$search_path$outdmins[[3]][[1]]$x),
                     ncol(x_all) - 1L)
  }
})

test_that(paste(
  "search_forward_gauss() and varsel() work with a candidate string of more",
  "than 10000 bytes (the limit of an environment key)"
), {
  skip_on_cran()
  set.seed(5307)
  n <- 30
  # The smallest `p` with more than 10000 bytes in `block` (8 bytes per term).
  # With n < p, the search needs the default `regul`:
  p <- 1251
  dat <- as.data.frame(matrix(rnorm(n * p), n, p,
                              dimnames = list(NULL, sprintf("v%04d", seq_len(p)))))
  dat$y <- dat$v0001 + rnorm(n)
  ndraws <- 20
  beta <- matrix(rnorm(2 * ndraws, mean = c(0, 1), sd = 0.05), 2)
  fit <- list(beta = beta, data = dat)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    cbind(1, nd$v0001) %*% fit$beta
  }
  block <- paste(sprintf("v%04d", seq_len(p)), collapse = " + ")
  expect_gt(nchar(block, type = "bytes"), 10000)
  refm <- suppressWarnings(init_refmodel(
    fit, data = dat, formula = as.formula(paste("y ~", block)),
    family = gaussian(), ref_predfun = ref_predfun, dis = rep(1, ndraws)
  ))
  p_ref <- get_refdist(refm, nclusters = 2)
  out <- search_forward_gauss(p_ref = p_ref, refmodel = refm, nterms_max = p,
                              verbose = FALSE, search_terms = c("1", block),
                              return_outdmins = FALSE)
  expect_false(is.null(out))
  expect_length(out$predictor_ranking, 1)
  expect_identical(split_plus(out$predictor_ranking), split_plus(block))
  # The whole path, with the projections and their cache:
  vs <- varsel(refm, search_terms = c("1", block), nterms_max = p,
               verbose = FALSE)
  expect_identical(split_plus(ranking(vs)$fulldata), split_plus(block))
  expect_s3_class(summary(vs), "vselsummary")
})

test_that(paste(
  "the cross-product search and evaluation find functions from the",
  "environment of the reference model formula"
), {
  skip_on_cran()
  # `sq_local()` exists only in the environment of the formula:
  make_refm_local <- function() {
    sq_local <- function(x) x^2
    refm_search_gauss(y ~ x1 + sq_local(x2) + x3 + x4, n = 40)
  }
  refm <- make_refm_local()
  expect_false(exists("sq_local"))
  args_vs <- list(refm, nclusters = 3, nclusters_pred = 5, nterms_max = 4,
                  seed = 3317, verbose = FALSE)
  args_cv <- c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                             nloo = 5))
  n_used <- 0L
  trace("perf_eval_gauss", exit = function() {
    if (!is.null(returnValue())) n_used <<- n_used + 1L
  }, print = FALSE, where = asNamespace("projpred"))
  on.exit(untrace("perf_eval_gauss", where = asNamespace("projpred")),
          add = TRUE)
  res_vs <- with_gauss_search_count(suppressWarnings(do.call(varsel, args_vs)))
  expect_identical(res_vs$n, 1L)
  cv_crossprod <- suppressWarnings(do.call(cv_varsel, args_cv))
  expect_identical(n_used, 5L)
  opts_old <- options(projpred.search_gauss_crossprod = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs_drawwise <- suppressWarnings(do.call(varsel, args_vs))
  cv_drawwise <- suppressWarnings(do.call(cv_varsel, args_cv))
  options(opts_old)
  expect_identical(ranking(res_vs$value)$fulldata,
                   ranking(vs_drawwise)$fulldata)
  expect_equal(performances(res_vs$value, deltas = FALSE),
               performances(vs_drawwise, deltas = FALSE))
  expect_identical(ranking(cv_crossprod), ranking(cv_drawwise))
  expect_equal(performances(cv_crossprod, deltas = FALSE),
               performances(cv_drawwise, deltas = FALSE), tolerance = 1e-10)
})

test_that(paste(
  "cands_single_label() gives the candidates of",
  "select_possible_terms_size() and the indices of their search terms"
), {
  search_terms <- c("1", "x1", "x2", "x3", "f", "poly(x3, 2)", "x2:x1")
  term_info <- search_term_info(search_terms)
  single <- single_label_info(term_info)
  expect_false(is.null(single))
  expect_identical(single$lab, c(NA, "x1", "x2", "x3", "f", "poly(x3, 2)",
                                 "x1:x2"))
  chosen_list <- list(character(0), "1", c("1", "x2"), c("1", "f", "x1"),
                      c("1", "x2:x1", "poly(x3, 2)", "x3"))
  for (chosen in chosen_list) {
    labels_chosen <- unique(unlist(lapply(chosen, labels_gauss)))
    for (size in 1:5) {
      ref <- select_possible_terms_size(chosen, search_terms, size = size,
                                        use_term_info = TRUE)
      step <- cands_single_label(single, labels_chosen, size)
      info <- paste(c(chosen, size), collapse = ",")
      if (is.null(step)) {
        # Only for sizes that the search does not use (a term with a chosen
        # label is a candidate):
        expect_identical(size, length(labels_chosen) + 1L, info = info)
        next
      }
      expect_identical(step$cands, ref, info = info)
      if (is.null(ref)) {
        expect_null(step$idx, info = info)
        next
      }
      expect_identical(single$out[step$idx], step$cands, info = info)
      # The new labels of the candidates, from the index of their search term:
      labels_new <- lapply(single$lab[step$idx], function(l) {
        if (is.na(l)) character(0) else l
      })
      expect_identical(labels_new, lapply(ref, function(cand) {
        setdiff(labels_gauss(cand), labels_chosen)
      }), info = info)
    }
  }
  # A term with a chosen label as a candidate: select_possible_terms_size()
  # builds a formula for it, so cands_single_label() gives `NULL`.
  expect_null(cands_single_label(single, "x1", size = 2))
  # Terms with several labels, no term information:
  expect_null(single_label_info(search_term_info(c("1", "x1 + x2", "x3"))))
  # A `+` inside a call does not split the label:
  expect_identical(
    single_label_info(search_term_info(c("1", "I(x1 + x2)")))$lab,
    c(NA, "I(x1 + x2)")
  )
  expect_null(single_label_info(NULL))
})

test_that(paste(
  "search_forward_gauss() gives the same results with and without the",
  "candidates from cands_single_label()"
), {
  refm <- refm_search_gauss(y ~ x1 + x2 + x3 + x4 + f + x1:x2)
  p_ref <- get_refdist(refm, nclusters = 3)
  ns <- asNamespace("projpred")
  calls <- new.env()
  suppressMessages(trace(
    "cands_single_label", where = ns, print = FALSE,
    exit = bquote(if (!is.null(returnValue(NULL))) {
      assign("n", get("n", envir = .(calls)) + 1L, envir = .(calls))
    })
  ))
  on.exit(suppressMessages(untrace("cands_single_label", where = ns)),
          add = TRUE)
  # The search terms: with "1"; without "1"; with a duplicated term; with the
  # same interaction in two orders.
  terms_list <- list(
    c("1", "x1", "x2", "x3", "x4", "f", "x1:x2"),
    c("x1", "x2", "x3", "x4", "f"),
    c("1", "x1", "x1", "x2", "x3", "f"),
    c("1", "x1", "x2", "x3", "x1:x2", "x2:x1")
  )
  for (search_terms in terms_list) {
    info <- paste(search_terms, collapse = ",")
    calls$n <- 0L
    out <- search_forward_gauss(p_ref = p_ref, refmodel = refm,
                                nterms_max = 4, verbose = FALSE,
                                search_terms = search_terms)
    expect_false(is.null(out), info = info)
    expect_identical(calls$n, 5L, info = info)
    out_formula <- with_mocked_bindings(
      search_forward_gauss(p_ref = p_ref, refmodel = refm, nterms_max = 4,
                           verbose = FALSE, search_terms = search_terms),
      single_label_info = function(term_info) NULL
    )
    expect_identical(out$predictor_ranking, out_formula$predictor_ranking,
                     info = info)
    expect_identical(out$outdmins, out_formula$outdmins, info = info)
  }
})

test_that(paste(
  "search_forward_gauss() handles a step without the candidates from",
  "cands_single_label() and a label without model-matrix columns"
), {
  refm <- refm_search_gauss(y ~ x1 + x2 + x3 + x4 + f + x1:x2)
  p_ref <- get_refdist(refm, nclusters = 3)
  search_terms <- c("1", "x1", "x2", "x3", "x4", "f", "x1:x2")
  run_search <- function() {
    search_forward_gauss(p_ref = p_ref, refmodel = refm, nterms_max = 4,
                         verbose = FALSE, search_terms = search_terms)
  }
  out <- run_search()
  expect_false(is.null(out))
  # In the step of size 3, the candidates come from
  # select_possible_terms_size(); in the other steps from
  # cands_single_label():
  cands_orig <- cands_single_label
  sizes <- integer(0)
  out_mixed <- with_mocked_bindings(
    run_search(),
    cands_single_label = function(single, labels_chosen, size) {
      sizes <<- c(sizes, size)
      if (size == 3L) {
        return(NULL)
      }
      cands_orig(single, labels_chosen, size)
    }
  )
  expect_identical(sizes, 1:5)
  expect_identical(out_mixed, out)
  # Without model-matrix columns for the label `x3`, the search gives `NULL`
  # (then search_forward() runs its own search), with and without the
  # candidates from cands_single_label():
  design_orig <- gauss_crossprod_design
  design_no_x3 <- function(...) {
    des <- design_orig(...)
    des$cols_by_term <- des$cols_by_term[setdiff(names(des$cols_by_term), "x3")]
    des
  }
  expect_null(with_mocked_bindings(run_search(),
                                   gauss_crossprod_design = design_no_x3))
  expect_null(with_mocked_bindings(
    run_search(),
    gauss_crossprod_design = design_no_x3,
    single_label_info = function(term_info) NULL
  ))
})

# A reference model with the numeric predictors `x1` to `x4` and the predictors
# in the data frame `extra` (a numeric one has no effect in the reference model;
# a factor has an effect of its level "b"). The draws are simulated (no model
# fit is necessary). `latent = TRUE` gives a Bernoulli model for the latent
# projection. The fold fits of K-fold CV use the data of the fold.
refm_const_col <- function(extra, family = gaussian(), latent = FALSE,
                           weighted = FALSE, ndraws = 60, seed = 6285) {
  n <- nrow(extra)
  set.seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n), x4 = rnorm(n))
  eta <- 1 + dat$x1 - 0.6 * dat$x2 + 0.3 * dat$x3
  for (nm in names(Filter(is.factor, extra))) {
    eta <- eta + 1.5 * (extra[[nm]] == "b")
  }
  dat$y <- if (family$family == "binomial") {
    rbinom(n, 1, plogis(eta))
  } else {
    eta + rnorm(n)
  }
  dat$w <- if (weighted) round(runif(n, 0.5, 1.5), 2) else 1
  dat <- cbind(dat, extra)
  noise <- matrix(rnorm(20 * ndraws, sd = 0.1), 20)
  fml <- stats::reformulate(c(paste0("x", 1:4), names(extra)), "y")
  is_num <- names(Filter(is.numeric, extra))
  mm_of <- function(d) model.matrix(delete.response(terms(fml)), d)
  draws_of <- function(d) {
    mm <- mm_of(d)
    has_effect <- !colnames(mm) %in% is_num
    x <- mm[, has_effect, drop = FALSE]
    y <- if (family$family == "binomial") 4 * d$y - 2 else d$y
    beta <- matrix(0, ncol(mm), ndraws)
    beta[has_effect, ] <- noise[seq_len(ncol(x)), ] +
      drop(solve(crossprod(x, d$w * x) + diag(0.1, ncol(x)),
                 crossprod(x, d$w * y)))
    list(beta = beta, data = d)
  }
  init_const <- function(fit) {
    suppressWarnings(init_refmodel(
      fit, data = fit$data, formula = fml, family = family, latent = latent,
      ref_predfun = function(fit, newdata = NULL) {
        mm_of(if (is.null(newdata)) fit$data else newdata) %*% fit$beta
      },
      extract_model_data = function(object, newdata, wrhs = NULL, orhs = NULL,
                                    extract_y = TRUE) {
        y_wobs_offs(newdata = newdata, wrhs = wrhs %||% ~ w, orhs = orhs,
                    resp_form = if (extract_y) ~ y else NULL)
      },
      dis = if (latent || family$family == "gaussian") rep(1, ndraws),
      cvfun = function(folds) {
        lapply(seq_len(max(folds)), function(k) draws_of(dat[folds != k, ]))
      },
      cvrefbuilder = init_const
    ))
  }
  init_const(draws_of(dat))
}

# A numeric vector of length `n` that is `value` except for observation 3:
const_but_3 <- function(value, n = 30) {
  replace(rep(value, n), 3, value + 1)
}

# A factor with the levels "a" and "b", and level "c" only for observation 3:
factor_c_3 <- function(n = 30) {
  factor(replace(rep_len(c("a", "b"), n), 3, "c"))
}

# Expects that `vs_fun()` (a call of varsel() or cv_varsel()) uses the
# cross-product search `n_search` times and gives the results of the search
# with draw-wise projections. Returns the result of `vs_fun()`.
expect_const_col_drawwise <- function(vs_fun, n_search, info) {
  res <- with_gauss_search_count(suppressWarnings(vs_fun()))
  expect_identical(res$n, n_search, info = info)
  opts_old <- options(projpred.search_gauss_crossprod = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs_drawwise <- with_mocked_bindings(
    suppressWarnings(vs_fun()),
    glm_ridge_gauss_multi = function(...) NULL
  )
  expect_identical(ranking(res$value), ranking(vs_drawwise), info = info)
  expect_equal(res$value$ce, vs_drawwise$ce, info = info)
  expect_equal(res$value$summaries$sub, vs_drawwise$summaries$sub, info = info)
  return(invisible(res$value))
}

test_that(paste(
  "the cross-product search in the LOO CV handles a predictor that is constant",
  "without the left-out observation"
), {
  skip_on_cran()
  extras <- list(
    `0` = data.frame(x5 = const_but_3(0)),
    `0.1` = data.frame(x5 = const_but_3(0.1)),
    `1/3` = data.frame(x5 = const_but_3(1 / 3)),
    `10000.1` = data.frame(x5 = const_but_3(10000.1)),
    factor = data.frame(x5 = factor_c_3())
  )
  for (nm in names(extras)) {
    refm <- refm_const_col(extras[[nm]])
    # One search for each fold and one for the full data:
    cv <- expect_const_col_drawwise(function() {
      cv_varsel(refm, nclusters = 5, nclusters_pred = 10, nterms_max = 4,
                seed = 5821, verbose = FALSE)
    }, n_search = 31L, info = nm)
    if (nm != "factor") {
      expect_false("x5" %in% ranking(cv)$foldwise[3, ], info = nm)
    }
  }
})

test_that(paste(
  "the LOO CV with observation weights evaluates submodels with a predictor",
  "that is constant without the left-out observation"
), {
  skip_on_cran()
  n_eval <- 0L
  ns <- asNamespace("projpred")
  for (value in c(0.7, 7.7, 14.68)) {
    # With two such predictors and `nterms_max = 5`, the last size of fold 3
    # has one of them:
    refm <- refm_const_col(data.frame(x5 = const_but_3(value),
                                      x6 = const_but_3(value)),
                           weighted = TRUE)
    for (nterms_max in 4:5) {
      cv <- expect_const_col_drawwise(function() {
        cv_varsel(refm, nclusters = 5, nclusters_pred = 10,
                  nterms_max = nterms_max, seed = 5821, verbose = FALSE)
      }, n_search = 31L, info = paste(value, nterms_max))
      expect_identical("x5" %in% ranking(cv)$foldwise[3, ], nterms_max == 5,
                       info = paste(value, nterms_max))
      expect_gt(min(unlist(lapply(cv$summaries$sub, `[[`, "lppd"))), -20)
    }
  }
  # The evaluation uses the cross-products in all folds:
  suppressMessages(trace("perf_eval_gauss", exit = function() {
    if (!is.null(returnValue())) n_eval <<- n_eval + 1L
  }, print = FALSE, where = ns))
  on.exit(suppressMessages(untrace("perf_eval_gauss", where = ns)))
  cv <- suppressWarnings(cv_varsel(
    refm, nclusters = 5, nclusters_pred = 10, nterms_max = 5, seed = 5821,
    verbose = FALSE
  ))
  expect_identical(n_eval, 30L)
})

test_that(paste(
  "the cross-product search in the K-fold CV handles a predictor that is",
  "constant in the training data of a fold"
), {
  skip_on_cran()
  for (value in c(0, 0.1, 0.7, 12.7)) {
    refm <- refm_const_col(data.frame(x5 = const_but_3(value)))
    expect_const_col_drawwise(function() {
      cv_varsel(refm, cv_method = "kfold", K = 5, nclusters = 5,
                nclusters_pred = 10, nterms_max = 4, seed = 5821,
                verbose = FALSE)
    }, n_search = 6L, info = as.character(value))
  }
})

test_that(paste(
  "the cross-product search handles predictors that are constant in all",
  "observations"
), {
  for (weighted in c(FALSE, TRUE)) {
    refm <- refm_const_col(data.frame(x5 = rep(0.1, 30), x6 = rep(2, 30)),
                           weighted = weighted)
    # The ranking has all terms, also the two constant ones:
    for (nterms_max in c(4, 6)) {
      vs <- expect_const_col_drawwise(function() {
        varsel(refm, nclusters = 5, nclusters_pred = 10,
               nterms_max = nterms_max, seed = 3317, verbose = FALSE)
      }, n_search = 1L, info = paste(weighted, nterms_max))
      expect_setequal(ranking(vs)$fulldata,
                      paste0("x", seq_len(nterms_max)))
    }
  }
})

test_that(paste(
  "the cross-product search handles constant predictors in custom search terms"
), {
  skip_on_cran()
  refm <- refm_const_col(data.frame(x5 = rep(0.1, 30), x6 = rep(2, 30),
                                    x7 = const_but_3(0.3)), weighted = TRUE)
  refm$wobs[3] <- 0
  terms_list <- list(
    c("x1 + x5", "x2", "x6", "x3 + x7", "x4"),
    c("x1", "x2", "x5", "x1:x5", "x3", "x5:x6", "x7")
  )
  for (search_terms in terms_list) {
    vs <- expect_const_col_drawwise(function() {
      varsel(refm, search_terms = search_terms, nclusters = 5,
             nclusters_pred = 10, seed = 3317, verbose = FALSE)
    }, n_search = 1L, info = paste(search_terms, collapse = ", "))
    expect_setequal(ranking(vs)$fulldata, search_terms)
  }
})

test_that(paste(
  "the cross-product search in the latent projection handles a predictor that",
  "is constant without the left-out observation"
), {
  skip_on_cran()
  refm <- refm_const_col(data.frame(x5 = const_but_3(0.1), f = factor_c_3()),
                         family = binomial(), latent = TRUE)
  expect_const_col_drawwise(function() {
    cv_varsel(refm, nclusters = 5, nclusters_pred = 10, nterms_max = 4,
              seed = 5821, verbose = FALSE)
  }, n_search = 31L, info = "latent")
})

test_that(paste(
  "`search_screen` handles a predictor that is constant without the left-out",
  "observation"
), {
  skip_on_cran()
  refm <- refm_const_col(data.frame(x5 = const_but_3(0.1, 60),
                                    x6 = const_but_3(2, 60),
                                    f = factor_c_3(60)),
                         family = binomial())
  refm$wobs[3] <- 0
  search_terms <- c("1", paste0("x", 1:6), "f")
  p_ref <- get_refdist(refm, nclusters = 5)
  # With all search terms, the last steps have only constant predictors:
  for (nterms_max in c(4, 7)) {
    out_screen <- search_forward_screen(
      p_ref = p_ref, refmodel = refm, nterms_max = nterms_max, verbose = FALSE,
      search_terms = search_terms, screen_m = 3L
    )
    out_fwd <- search_forward(
      p_ref = p_ref, refmodel = refm, nterms_max = nterms_max, verbose = FALSE,
      search_terms = search_terms
    )
    expect_false(is.null(out_screen), info = as.character(nterms_max))
    expect_identical(out_screen$predictor_ranking, out_fwd$predictor_ranking,
                     info = as.character(nterms_max))
  }
})

test_that("gauss_crossprod_design() gives a constant column to no term", {
  refm <- refm_const_col(data.frame(x5 = const_but_3(0.1), f = factor_c_3()))
  search_terms <- c("1", paste0("x", 1:5), "f")
  des_full <- gauss_crossprod_design(refm, search_terms, regul = 1e-4)
  expect_identical(unname(lengths(des_full$cols_by_term[c("x1", "x5", "f")])),
                   c(1L, 1L, 2L))
  refm$wobs[3] <- 0
  des <- gauss_crossprod_design(refm, search_terms, regul = 1e-4)
  # The terms keep their names and the columns their indices:
  expect_identical(names(des$cols_by_term), names(des_full$cols_by_term))
  expect_identical(des$cols_by_term$x5, integer(0))
  expect_identical(des$cols_by_term$f, des_full$cols_by_term$f[1])
  expect_identical(des$cols_by_term[paste0("x", 1:4)],
                   des_full$cols_by_term[paste0("x", 1:4)])
  # Without a positive weight, there is no design:
  refm$wobs[] <- 0
  expect_null(gauss_crossprod_design(refm, search_terms, regul = 1e-4))
})

# Data with a column of each type that main_effects_x() supports:
dat_main_effects <- function(n = 30) {
  set.seed(6286)
  data.frame(
    x1 = rnorm(n), f = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
    i = sample(1:4, n, replace = TRUE), l = rnorm(n) > 0,
    ch = sample(c("u", "v"), n, replace = TRUE),
    o = factor(sample(1:3, n, replace = TRUE), ordered = TRUE),
    `x 2` = rnorm(n), check.names = FALSE
  )
}

test_that("main_effects_x() gives the model matrix of model.matrix()", {
  dat <- dat_main_effects()
  contrasts(dat$f) <- contr.sum(3)
  # An unused level, and other row names than 1, 2, ...:
  dat$f2 <- factor(dat$ch, levels = c("w", "v", "u"))
  rownames(dat) <- paste0("r", seq_len(nrow(dat)))
  lbls_list <- list(c("x1", "f", "i", "l", "ch", "o", "`x 2`", "f2"),
                    c("i", "x1"), "f", "x1")
  for (lbls in lbls_list) {
    info <- paste(lbls, collapse = ", ")
    fr <- model.frame(stats::reformulate(lbls), dat, drop.unused.levels = TRUE)
    mm <- model.matrix(attr(fr, "terms"), fr)
    des <- main_effects_x(lbls, dat)
    expect_identical(des$x, mm[, -1, drop = FALSE], info = info)
    expect_identical(des$assign, attr(mm, "assign")[-1], info = info)
    expect_identical(des$contrasts, attr(mm, "contrasts"), info = info)
    expect_identical(des$classes, attr(attr(fr, "terms"), "dataClasses"),
                     info = info)
  }
  # The cases without a result:
  dat$m <- matrix(0, nrow(dat), 2)
  dat$d <- as.Date("2026-01-01") + seq_len(nrow(dat))
  dat$na <- replace(dat$x1, 2, NA)
  dat$f1 <- factor("a")
  for (lbl in c("m", "d", "na", "f1", "not_there")) {
    expect_null(main_effects_x(c("x1", lbl), dat), info = lbl)
  }
})

test_that("design_main_effects() gives the same result with main_effects_x()", {
  dat <- dat_main_effects()[c("x1", "f", "i", "l", "ch", "o")]
  dat$y <- 0
  for (fml in list(y ~ x1 + f + i + l + ch + o, y ~ x1 + i)) {
    des <- design_main_effects(fml, dat)
    des_general <- with_mocked_bindings(
      design_main_effects(fml, dat),
      main_effects_x = function(labels, data) NULL
    )
    expect_identical(des, des_general)
  }
})

test_that(paste(
  "gauss_crossprod_design() gives the same design for a search as for an",
  "evaluation"
), {
  for (fml in list(y ~ x1 + x2 + x3 + f, fml_search_gauss)) {
    refm <- refm_search_gauss(fml, weighted = TRUE)
    refm$wobs[2] <- 0
    search_terms <- split_formula(refm$formula, data = refm$fetch_data())
    des <- gauss_crossprod_design(refm, search_terms, regul = 1e-4)
    des_search <- gauss_crossprod_design(refm, search_terms, regul = 1e-4,
                                         for_search = TRUE)
    expect_null(des_search$a_full)
    expect_null(des_search$g_mat)
    nms <- c("x_c", "x_cw", "x_means", "cols_by_term", "a_diag", "lambda_x",
             "sd_x", "contrasts")
    expect_equal(des_search[nms], des[nms], tolerance = 1e-14)
    # (`g_mat` comes from another matrix product than `a_diag`)
    expect_equal(unname(des$a_diag), unname(diag(des$g_mat) + des$lambda_x),
                 tolerance = 1e-14)
  }
})

test_that("the folds of the LOO CV share the model matrix of the search", {
  # `poly()`: with model.frame() and model.matrix(), not main_effects_x():
  for (fml in list(y ~ x1 + x2 + x3 + f, y ~ x1 + poly(x2, 2) + x3 + f)) {
    refm <- refm_search_gauss(fml, n = 40)
    n_search <- 0L
    fun_orig <- gauss_model_matrix
    run_cv <- function(...) {
      with_gauss_search_count(suppressWarnings(cv_varsel(
        refm, nloo = 4, nclusters = 3, nclusters_pred = 5, nterms_max = 3,
        seed = 5821, verbose = FALSE
      )))
    }
    res <- with_mocked_bindings(
      run_cv(),
      gauss_model_matrix = function(..., for_newdata = TRUE) {
        n_search <<- n_search + !for_newdata
        fun_orig(..., for_newdata = for_newdata)
      }
    )
    # The search with the full data and the searches of 4 folds:
    expect_identical(res$n, 5L)
    expect_identical(n_search, 1L)
    # Without the cache, each search makes its matrix:
    res_nocache <- withr::with_options(list(projpred.proj_cache = FALSE),
                                       run_cv())
    expect_identical(ranking(res$value), ranking(res_nocache$value))
    expect_equal(res$value$summaries$sub, res_nocache$value$summaries$sub,
                 tolerance = 1e-12)
  }
})

test_that(paste(
  "the L1 search gives the same results with the model matrix from",
  "main_effects_x() and from model.matrix()"
), {
  for (weighted in c(FALSE, TRUE)) {
    refm <- refm_search_gauss(y ~ x1 + f + x2 + x3 + x4 + x5,
                              weighted = weighted)
    p_ref <- get_refdist(refm, nclusters = 1)
    run <- function(nterms_max) {
      search_L1(p_ref, refm, nterms_max = nterms_max, penalty = NULL,
                search_control = NULL)
    }
    for (nterms_max in c(3, 6)) {
      out <- run(nterms_max)
      out_general <- with_mocked_bindings(
        run(nterms_max),
        main_effects_x = function(labels, data) NULL
      )
      expect_length(out$predictor_ranking, nterms_max)
      expect_identical(out$predictor_ranking, out_general$predictor_ranking)
      newdata <- utils::head(refm$fetch_data(), 5)
      for (j in seq_along(out$outdmins)) {
        fit <- out$outdmins[[j]][[1]]
        fit_general <- out_general$outdmins[[j]][[1]]
        nms <- setdiff(names(fit), "terms")
        expect_equal(fit[nms], fit_general[nms], tolerance = 1e-14,
                     ignore_formula_env = TRUE)
        expect_equal(predict(fit, newdata), predict(fit_general, newdata),
                     tolerance = 1e-14)
      }
    }
  }
})

test_that("the submodels of the L1 search are points of the L1 path", {
  refm <- refm_search_gauss(y ~ x1 + f + x2 + x3 + x4)
  p_ref <- get_refdist(refm, nclusters = 1)
  # The columns: x1, fb, fc, x2, x3, x4. With a penalty of 0, a predictor is in
  # the model at all points; the ranking then has no point for size 1 if two
  # predictors have a penalty of 0:
  first_point <- FALSE
  apart <- FALSE
  for (penalty in list(rep(1, 6), c(1, 1, 1, 0, 0, 1), c(1, 0, 5, 1, 1, 1))) {
    path <- NULL
    surrogate_orig <- search_L1_surrogate
    out <- with_mocked_bindings(
      search_L1(p_ref, refm, nterms_max = 5, penalty = penalty,
                search_control = NULL),
      search_L1_surrogate = function(...) path <<- surrogate_orig(...)
    )
    rk <- path$predictor_ranking
    expect_setequal(rk, 1:6)
    apart <- apart || abs(diff(match(2:3, rk))) > 1
    x_cols <- colnames(search_L1_design(refm)$x)
    # The last point where only the first k columns of the ranking have nonzero
    # coefficients (the first point if there is none, and for k = 0):
    point <- function(k) {
      others <- path$beta[utils::tail(rk, 6 - k), , drop = FALSE]
      j <- if (k == 0) integer() else which(colSums(others != 0) == 0)
      first_point <<- first_point || (k > 0 && length(j) == 0)
      if (length(j) == 0) 1L else max(j)
    }
    expect_identical(path$step, vapply(0:6, point, integer(1)))
    for (size in 0:5) {
      fit <- out$outdmins[[size + 1]][[1]]
      info <- paste(size, toString(penalty))
      expect_identical(fit$alpha, path$beta0[point(size)], info = info)
      expect_identical(fit$w, path$w[, point(size)], info = info)
      cols <- match(colnames(fit$x), x_cols)
      if (size > 0) {
        expect_equal(unname(drop(fit$beta)),
                     unname(path$beta[cols, point(max(match(cols, rk)))]),
                     info = info)
      }
    }
  }
  # The cases above contain a size without a point and a factor whose dummy
  # columns are not next to each other in the ranking:
  expect_true(first_point)
  expect_true(apart)
})

test_that(paste(
  "the submodels of the L1 search predict new data that has only the selected",
  "variables"
), {
  # (`poly()` has a basis that depends on the data of the fit.)
  for (fml in list(y ~ x1 + f + x2 + x3 + x4, y ~ x1 + f + poly(x3, 2) + x4)) {
    refm <- refm_search_gauss(fml)
    vs <- suppressWarnings(varsel(refm, method = "L1", refit_prj = FALSE,
                                  seed = 5821, verbose = FALSE))
    rk <- ranking(vs)$fulldata
    # (The rows and the columns have another order than in the fit.)
    newdata <- refm$fetch_data()[c(9, 4, 17, 2, 30), ]
    for (size in seq_len(length(rk) - 1)) {
      prj <- project(vs, nterms = size, refit_prj = FALSE, verbose = FALSE)
      fml_sub <- reformulate(rk[seq_len(size)])
      lp <- proj_linpred(prj, newdata = newdata[c("y", rev(all.vars(fml_sub)))])
      # The predictions from the coefficients of the submodel:
      fit <- prj$outdmin[[1]]
      mm <- model.matrix(fml_sub, refm$fetch_data())
      mm <- mm[rownames(newdata), colnames(fit$x), drop = FALSE]
      expect_equal(unname(drop(lp$pred)),
                   unname(drop(fit$alpha + mm %*% fit$beta)),
                   tolerance = 1e-12, info = toString(rk[seq_len(size)]))
    }
  }
})

test_that(paste(
  "the K-fold CV gives the same results with and without the cached model",
  "matrix of the search"
), {
  skip_on_cran()
  refm <- refm_const_col(data.frame(x5 = const_but_3(0.1),
                                    f = factor(rep(c("a", "b"), 15))))
  run_cv <- function() {
    suppressWarnings(cv_varsel(
      refm, cv_method = "kfold", K = 3, nclusters = 3, nclusters_pred = 5,
      nterms_max = 4, seed = 5821, verbose = FALSE
    ))
  }
  cv <- run_cv()
  expect_null(proj_cache$search_x)
  cv_nocache <- withr::with_options(list(projpred.proj_cache = FALSE),
                                    run_cv())
  expect_identical(ranking(cv), ranking(cv_nocache))
  expect_equal(cv$summaries, cv_nocache$summaries, tolerance = 1e-12)
})

# A reference model with smooth terms. The draws come from the approximate
# posterior of a mgcv::gam() fit (no Stan fit is necessary). `latent = TRUE`
# gives a Bernoulli model for the latent projection.
refm_search_smooth <- function(fml = y ~ s(x1) + s(x2) + x3 + f, n = 60,
                               ndraws = 50, seed = 6284, latent = FALSE) {
  set.seed(seed)
  dat <- data.frame(x1 = runif(n), x2 = runif(n), x3 = rnorm(n),
                    f = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  eta <- sin(2 * pi * dat$x1) + 2 * (dat$x2 - 0.5)^2 + 0.3 * dat$x3 +
    c(a = 0, b = 0.5, c = -0.5)[as.character(dat$f)]
  if (latent) {
    dat$y <- rbinom(n, 1, plogis(2 * eta))
    fam <- binomial()
  } else {
    dat$y <- eta + rnorm(n, sd = 0.3)
    fam <- gaussian()
  }
  # The fit only gives the draws, so its warnings are not relevant:
  fit <- suppressWarnings(mgcv::gam(fml, data = dat, family = fam,
                                    method = "REML"))
  beta <- t(mgcv::rmvn(ndraws, coef(fit), vcov(fit)))
  ref_predfun <- function(fit, newdata = NULL) {
    lp <- if (is.null(newdata)) {
      predict(fit, type = "lpmatrix")
    } else {
      predict(fit, newdata = newdata, type = "lpmatrix")
    }
    unname(lp %*% beta)
  }
  args <- list(fit, data = dat, formula = fml, family = fam,
               ref_predfun = ref_predfun,
               dis = rep(if (latent) 1 else sqrt(fit$sig2), ndraws))
  if (latent) {
    args <- c(args, list(latent = TRUE))
  }
  suppressWarnings(do.call(init_refmodel, args))
}

# The basis of mgcv::smoothCon() for the smooth term `lab` (a string).
smooth_con_x <- function(lab, dat) {
  spec <- eval(str2lang(lab), list(s = mgcv::s, t2 = mgcv::t2))
  mgcv::smoothCon(spec, data = dat, absorb.cons = TRUE)[[1]]$X
}

# Whether each smooth term comes after its linear terms in the ranking `rk`.
# `needs` is a named list: the linear terms of each smooth term.
smooth_after_linear <- function(rk, needs) {
  all(vapply(names(needs), function(sm) {
    all(match(needs[[sm]], rk) < match(sm, rk))
  }, logical(1)))
}

# A forward search with weighted least-squares fits to the draws `mu` on the
# columns `blocks` (a named list with the columns of each term; a smooth term
# has the basis of mgcv::smoothCon()). A term enters after its terms in
# `needs`.
search_ls <- function(blocks, needs, mu, wdraws, wobs) {
  rss <- function(trms) {
    x <- do.call(cbind, c(list(rep(1, nrow(mu))), blocks[trms]))
    sum(wdraws * colSums(qr.resid(qr(x * sqrt(wobs)), mu * sqrt(wobs))^2))
  }
  chosen <- character()
  for (k in seq_along(blocks)) {
    cands <- setdiff(names(blocks), chosen)
    cands <- cands[vapply(cands, function(cand) {
      all(needs[[cand]] %in% chosen)
    }, logical(1))]
    rss_cands <- vapply(cands, function(cand) rss(c(chosen, cand)),
                        numeric(1))
    chosen <- c(chosen, cands[which.min(rss_cands)])
  }
  return(chosen)
}

test_that(paste(
  "smooth_search_basis() gives the basis terms, and `NULL` in the cases",
  "without a fixed basis"
), {
  refm <- refm_search_smooth(y ~ s(x1) + t2(x2, x3) + f)
  dat <- refm$fetch_data()
  nms <- paste0("projpred_smooth_basis_", 1:2)
  sb <- smooth_search_basis(
    refm, c("1", "s(x1)", "t2(x2, x3)", "x1", "x2", "f")
  )
  expect_identical(sb$search_terms,
                   c("1", paste("x1 +", nms[1]), paste("x2 +", nms[2]), "x1",
                     "x2", "f"))
  expect_identical(sb$map, setNames(c("s(x1)", "t2(x2, x3)"), nms))
  expect_identical(sb$data[names(dat)], dat)
  # With the intercept and the linear terms, the basis term spans the space
  # of the mgcv basis, with the same number of columns:
  expect_same_span <- function(x_1, x_2) {
    expect_identical(ncol(x_1), ncol(x_2))
    expect_lt(max(abs(qr.resid(qr(x_1), x_2))), 1e-8)
    expect_lt(max(abs(qr.resid(qr(x_2), x_1))), 1e-8)
  }
  x_s <- smooth_con_x("s(x1)", dat)
  expect_same_span(cbind(1, dat$x1, sb$data[[nms[1]]]), cbind(1, x_s))
  x_t2 <- smooth_con_x("t2(x2, x3)", dat)
  expect_same_span(cbind(1, dat$x2, sb$data[[nms[2]]]), cbind(1, x_t2))
  sb_both <- smooth_search_basis(refm, c("1", "t2(x2, x3)", "x2", "x3"))
  expect_identical(sb_both$search_terms,
                   c("1", paste("x2 + x3 +", nms[1]), "x2", "x3"))
  expect_same_span(cbind(1, dat$x2, dat$x3, sb_both$data[[nms[1]]]),
                   cbind(1, x_t2))
  # Without linear search terms of its variables, a smooth term gets the mgcv
  # basis:
  sb_full <- smooth_search_basis(refm, c("1", "s(x1)", "f"))
  expect_identical(sb_full$search_terms, c("1", nms[1], "f"))
  expect_equal(sb_full$data[[nms[1]]], unname(x_s))
  # A search term with several terms, without a variable of a smooth term:
  sb_multi <- smooth_search_basis(refm, c("1", "s(x1)", "x1", "x2 + x3"))
  expect_identical(sb_multi$search_terms,
                   c("1", paste("x1 +", nms[1]), "x1", "x2 + x3"))

  expect_null(smooth_search_basis(refm, c("1", "x1", "f")))
  expect_null(smooth_search_basis(refm, c("1", "x1 + s(x1)", "f")))
  expect_null(smooth_search_basis(refm, c("1", "x1 + x2", "s(x1)", "f")))
  refm_clash <- refm
  refm_clash$fetch_data <- function(...) {
    dat[[nms[1]]] <- 0
    dat
  }
  expect_null(smooth_search_basis(refm_clash, c("1", "s(x1)", "f")))
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  expect_null(smooth_search_basis(refm, c("1", "s(x1)", "f")))
})

test_that(paste(
  "the cross-product search ranks smooth terms by least-squares fits on a",
  "fixed basis"
), {
  skip_on_cran()
  for (case in c("s", "weights", "t2")) {
    if (case == "t2") {
      refm <- refm_search_smooth(y ~ s(x1) + t2(x2, x3) + f)
      needs <- list("s(x1)" = "x1", "t2(x2, x3)" = c("x2", "x3"))
    } else {
      refm <- refm_search_smooth()
      needs <- list("s(x1)" = "x1", "s(x2)" = "x2")
    }
    dat <- refm$fetch_data()
    if (case == "weights") {
      # Observation weights, with a weight of 0 as in a LOO fold:
      set.seed(5529)
      refm$wobs <- runif(nrow(dat), 0.5, 2)
      refm$wobs[c(3, 17)] <- 0
    }
    p_ref <- get_refdist(refm, nclusters = 5)
    blocks <- c(
      list(x1 = dat$x1, x2 = dat$x2, x3 = dat$x3,
           f = model.matrix(~ f, dat)[, -1]),
      setNames(lapply(names(needs), smooth_con_x, dat = dat), names(needs))
    )
    search_terms <- c("1", names(needs), "x1", "x2", "x3", "f")
    out <- search_forward_gauss(
      p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
      verbose = FALSE, search_terms = search_terms,
      return_outdmins = case == "s"
    )
    expect_false(is.null(out), info = case)
    chosen <- search_ls(blocks, needs, mu = p_ref$mu,
                        wdraws = p_ref$wdraws_prj, wobs = refm$wobs)
    expect_true(smooth_after_linear(chosen, needs), info = case)
    expect_identical(out$predictor_ranking, chosen, info = case)
    if (case != "s") {
      expect_null(out$outdmins, info = case)
      next
    }
    # The submodel fits along the ranking come from the submodel fitters
    # (with a smooth term: the fits on the fixed basis):
    is_sm <- vapply(out$outdmins, function(fits) {
      inherits(fits[[1]], "subfit_smooth")
    }, logical(1))
    n_before <- min(match(names(needs), chosen))
    expect_identical(is_sm, seq_along(out$outdmins) > n_before)
    outdmin_all <- proj_to_submodl(predictor_terms = c("1", chosen),
                                   p_ref = p_ref, refmodel = refm,
                                   verbose = FALSE)$outdmin
    expect_equal(lapply(out$outdmins[[length(out$outdmins)]], coef),
                 lapply(outdmin_all, coef))
    # With `skip_full`, the submodel with all search terms is not projected,
    # and the ranking and the other submodel fits do not change:
    out_skip <- search_forward_gauss(
      p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
      verbose = FALSE, search_terms = search_terms, return_outdmins = TRUE,
      skip_full = TRUE
    )
    expect_identical(out_skip$predictor_ranking, chosen)
    n_out <- length(out$outdmins)
    expect_length(out_skip$outdmins, n_out)
    expect_null(out_skip$outdmins[[n_out]])
    coefs <- function(outdmins) {
      lapply(outdmins, function(fits) lapply(fits, coef))
    }
    expect_equal(coefs(out_skip$outdmins[-n_out]), coefs(out$outdmins[-n_out]))
    expect_s3_class(out_skip$outdmins[[n_out - 1]][[1]], "subfit_smooth")
    # Without the fixed basis, search_forward() runs its own search:
    opts_old <- options(projpred.smooth_fixed_basis = FALSE)
    on.exit(options(opts_old), add = TRUE)
    expect_null(search_forward_gauss(
      p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
      verbose = FALSE, search_terms = search_terms
    ))
    options(opts_old)
  }
})

test_that(paste(
  "varsel() and cv_varsel() rank smooth terms with the cross-product search"
), {
  skip_on_cran()
  needs <- list("s(x1)" = "x1", "s(x2)" = "x2")
  terms_all <- c("x1", "x2", "x3", "f", names(needs))
  for (latent in c(FALSE, TRUE)) {
    info <- paste("latent:", latent)
    refm <- refm_search_smooth(n = 40, latent = latent)
    expect_identical(isTRUE(refm$family$for_latent), latent, info = info)
    args_vs <- list(refm, nclusters = 3, nclusters_pred = 3, seed = 3317,
                    verbose = FALSE)
    res <- with_gauss_search_count(suppressWarnings(do.call(varsel, args_vs)))
    expect_identical(res$n, 1L, info = info)
    rk <- ranking(res$value)$fulldata
    expect_setequal(rk, terms_all)
    expect_true(smooth_after_linear(rk, needs), info = info)
    expect_true(all(is.finite(
      performances(res$value, deltas = FALSE)$submodels$elpd
    )), info = info)
  }

  # Without the fixed basis, the search projects draw by draw:
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  res_drawwise <- with_gauss_search_count(
    suppressWarnings(do.call(varsel, args_vs))
  )
  options(opts_old)
  expect_identical(res_drawwise$n, 0L)
  expect_true(smooth_after_linear(ranking(res_drawwise$value)$fulldata,
                                  needs))

  # Smooth terms without the linear terms of their variables:
  search_terms <- c(names(needs), "x3", "f")
  res_cust <- with_gauss_search_count(suppressWarnings(do.call(
    varsel, c(args_vs, list(search_terms = search_terms))
  )))
  expect_identical(res_cust$n, 1L)
  expect_setequal(ranking(res_cust$value)$fulldata, search_terms)

  # LOO CV with validated search: one search for each fold and one for the
  # full data. The fold-wise rankings have `NA` for the other observations.
  nloo <- 6L
  res_cv <- with_gauss_search_count(suppressWarnings(do.call(
    cv_varsel, c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                               nloo = nloo))
  )))
  expect_identical(res_cv$n, nloo + 1L)
  rk_cv <- ranking(res_cv$value)
  expect_identical(rk_cv$fulldata, rk)
  rk_fw <- rk_cv$foldwise
  rk_fw <- rk_fw[rowSums(is.na(rk_fw)) == 0, , drop = FALSE]
  expect_identical(nrow(rk_fw), nloo)
  expect_true(all(apply(rk_fw, 1, function(rk_k) {
    setequal(rk_k, terms_all) && smooth_after_linear(rk_k, needs)
  })))
})

test_that(paste(
  "varsel() with `refit_prj = FALSE` and smooth terms does not project onto",
  "the submodel with all terms in the cross-product search"
), {
  skip_on_cran()
  withr::local_options(projpred.full_size_ref = NULL)
  refm <- refm_search_smooth(n = 40)
  vs_fun <- function() {
    suppressWarnings(varsel(refm, refit_prj = FALSE, nclusters = 3,
                            seed = 3317, verbose = FALSE))
  }
  # The evaluation does not project onto the submodel with all 6 terms (the
  # search: `outdmins[[n_out]]` is `NULL` below):
  res <- with_gauss_search_count(with_full_prj_count(vs_fun(), nterms = 6L))
  expect_identical(res$n, 1L)
  expect_identical(res$value$n, 0L)
  vs <- res$value$value
  expect_true(vs$full_ref)
  outdmins <- vs$search_path$outdmins
  n_out <- length(outdmins)
  expect_identical(n_out, length(vs$predictor_ranking) + 1L)
  expect_null(outdmins[[n_out]])
  # (With two smooth terms, the submodel without the last term of the ranking
  # has a smooth term.)
  expect_s3_class(outdmins[[n_out - 1]][[1]], "subfit_smooth")
  # The submodel with all terms gets the results of the reference model:
  expect_identical(vs$summaries$sub[[n_out]], vs$summaries$ref)
  expect_true(is.finite(vs$ce[n_out]))
  expect_true(all(is.finite(
    performances(vs, deltas = FALSE)$submodels$elpd
  )))
  # The ranking and the smaller submodels are the same as without the option:
  vs_prj <- withr::with_options(list(projpred.full_size_ref = FALSE),
                                vs_fun())
  expect_false(vs_prj$full_ref)
  expect_s3_class(vs_prj$search_path$outdmins[[n_out]][[1]], "subfit_smooth")
  expect_identical(vs$predictor_ranking, vs_prj$predictor_ranking)
  expect_identical(vs$summaries$sub[-n_out], vs_prj$summaries$sub[-n_out])
  expect_identical(vs$ce[-n_out], vs_prj$ce[-n_out])
})

test_that(paste(
  "smooth_search_basis() and the cross-product search use the basis from the",
  "arguments `k` and `bs` of a smooth term"
), {
  skip_on_cran()
  # (The submodel with all terms reproduces the reference model draws; the
  # convergence check of the fits on the fixed basis can then fail.)
  opts_old <- options(projpred.check_convergence = FALSE)
  on.exit(options(opts_old), add = TRUE)
  s_x1 <- "s(x1, k = 4)"
  t2_x23 <- "t2(x2, x3, bs = c(\"cr\", \"ps\"), k = c(3, 4))"
  needs <- setNames(list("x1", c("x2", "x3")), c(s_x1, t2_x23))
  terms_all <- c("x1", "x2", "x3", "f", names(needs))
  refm <- refm_search_smooth(
    as.formula(paste("y ~", s_x1, "+", t2_x23, "+ f")), n = 40
  )
  dat <- refm$fetch_data()
  search_terms <- c("1", names(needs), "x1", "x2", "x3", "f")

  # The basis terms: the mgcv basis for these arguments (3 and 11 columns)
  # without the span of the linear terms.
  nms <- paste0("projpred_smooth_basis_", 1:2)
  sb <- smooth_search_basis(refm, search_terms)
  expect_identical(sb$map, setNames(names(needs), nms))
  x_sm <- lapply(names(needs), smooth_con_x, dat = dat)
  expect_identical(vapply(x_sm, ncol, integer(1)), c(3L, 11L))
  expect_identical(ncol(sb$data[[nms[1]]]), 2L)
  expect_identical(ncol(sb$data[[nms[2]]]), 9L)
  x_lin <- list(cbind(1, dat$x1), cbind(1, dat$x2, dat$x3))
  for (j in 1:2) {
    x_sb <- cbind(x_lin[[j]], sb$data[[nms[j]]])
    x_mgcv <- cbind(1, x_sm[[j]])
    expect_lt(max(abs(qr.resid(qr(x_sb), x_mgcv))), 1e-8,
              label = paste("smooth", j))
    expect_lt(max(abs(qr.resid(qr(x_mgcv), x_sb))), 1e-8,
              label = paste("smooth", j))
  }

  # The ranking is that of least-squares fits on these bases:
  p_ref <- get_refdist(refm, nclusters = 5)
  blocks <- c(
    list(x1 = dat$x1, x2 = dat$x2, x3 = dat$x3,
         f = model.matrix(~ f, dat)[, -1]),
    setNames(x_sm, names(needs))
  )
  out <- search_forward_gauss(
    p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
    verbose = FALSE, search_terms = search_terms, return_outdmins = TRUE
  )
  expect_false(is.null(out))
  chosen <- search_ls(blocks, needs, mu = p_ref$mu,
                      wdraws = p_ref$wdraws_prj, wobs = refm$wobs)
  expect_true(smooth_after_linear(chosen, needs))
  expect_identical(out$predictor_ranking, chosen)
  # The fits of the submodel with all terms are fits on the fixed basis with
  # the columns of these bases:
  fits <- out$outdmins[[length(out$outdmins)]]
  expect_s3_class(fits[[1]], "subfit_smooth")
  expect_identical(sort(unname(lengths(fits[[1]]$design$idxs))), c(3L, 11L))

  # varsel() and cv_varsel() (LOO CV with validated search) use this search:
  args_vs <- list(refm, nclusters = 3, nclusters_pred = 3, seed = 3317,
                  verbose = FALSE)
  res <- with_gauss_search_count(suppressWarnings(do.call(varsel, args_vs)))
  expect_identical(res$n, 1L)
  rk <- ranking(res$value)$fulldata
  expect_setequal(rk, terms_all)
  expect_true(smooth_after_linear(rk, needs))
  nloo <- 4L
  res_cv <- with_gauss_search_count(suppressWarnings(do.call(
    cv_varsel, c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                               nloo = nloo))
  )))
  expect_identical(res_cv$n, nloo + 1L)
  expect_identical(ranking(res_cv$value)$fulldata, rk)
  expect_true(all(is.finite(
    performances(res_cv$value, deltas = FALSE)$submodels$elpd
  )))
})

test_that(paste(
  "smooth_search_basis() and the cross-product search take a smooth term with",
  "a factor `by` variable"
), {
  skip_on_cran()
  # (The submodel with all terms reproduces the reference model draws; the
  # convergence check of the fits on the fixed basis can then fail.)
  opts_old <- options(projpred.check_convergence = FALSE)
  on.exit(options(opts_old), add = TRUE)
  sm_by <- "s(x1, by = f)"
  refm <- refm_search_smooth(y ~ f + s(x1, by = f) + x3, n = 60)
  dat <- refm$fetch_data()
  search_terms <- split_formula(refm$formula, data = dat)
  expect_setequal(search_terms,
                  c("1", "f", paste("f +", sm_by), "x1", "x3"))
  nm <- "projpred_smooth_basis_1"
  sb <- smooth_search_basis(refm, search_terms)
  expect_identical(sb$map, setNames(sm_by, nm))
  expect_identical(sb$search_terms[search_terms == paste("f +", sm_by)],
                   paste("x1 + f +", nm))
  # With the intercept, `x1` and the dummy columns of `f`, the basis term spans
  # the space of the mgcv bases of the 3 levels (and the dummy columns), with
  # the same number of columns:
  x_by <- do.call(cbind, lapply(
    mgcv::smoothCon(mgcv::s(x1, by = f), data = dat, absorb.cons = TRUE,
                    modCon = 3),
    `[[`, "X"
  ))
  x_f <- model.matrix(~ f, dat)
  x_sb <- cbind(x_f, dat$x1, sb$data[[nm]])
  x_mgcv <- cbind(x_f, x_by)
  expect_identical(ncol(x_sb), ncol(x_mgcv))
  expect_lt(max(abs(qr.resid(qr(x_sb), x_mgcv))), 1e-8)
  expect_lt(max(abs(qr.resid(qr(x_mgcv), x_sb))), 1e-8)

  # The ranking is that of least-squares fits on these bases; the smooth term
  # enters after `x1` and `f`:
  p_ref <- get_refdist(refm, nclusters = 5)
  blocks <- list(x1 = dat$x1, x3 = dat$x3, f = x_f[, -1])
  blocks[[sm_by]] <- x_by
  needs <- setNames(list(c("x1", "f")), sm_by)
  out <- search_forward_gauss(
    p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
    verbose = FALSE, search_terms = search_terms, return_outdmins = TRUE
  )
  expect_false(is.null(out))
  chosen <- search_ls(blocks, needs, mu = p_ref$mu,
                      wdraws = p_ref$wdraws_prj, wobs = refm$wobs)
  expect_identical(out$predictor_ranking, chosen)
  # The fits of the submodel with all terms are fits on the fixed basis with
  # one smooth for each level:
  fits <- out$outdmins[[length(out$outdmins)]]
  expect_s3_class(fits[[1]], "subfit_smooth")
  expect_length(fits[[1]]$design$smooths, 3)

  # varsel() and cv_varsel() (LOO CV with validated search) use this search:
  args_vs <- list(refm, nclusters = 3, nclusters_pred = 3, seed = 3317,
                  verbose = FALSE)
  res <- with_gauss_search_count(suppressWarnings(do.call(varsel, args_vs)))
  expect_identical(res$n, 1L)
  rk <- ranking(res$value)$fulldata
  expect_setequal(rk, names(blocks))
  expect_true(smooth_after_linear(rk, needs))
  nloo <- 3L
  res_cv <- with_gauss_search_count(suppressWarnings(do.call(
    cv_varsel, c(args_vs, list(cv_method = "LOO", validate_search = TRUE,
                               nloo = nloo))
  )))
  expect_identical(res_cv$n, nloo + 1L)
  expect_identical(ranking(res_cv$value)$fulldata, rk)
})

test_that(paste(
  "the cross-product search leaves a fold to the draw-wise search if only the",
  "observation with weight 0 has a level of a factor `by` variable"
), {
  opts_old <- options(projpred.check_convergence = FALSE)
  on.exit(options(opts_old), add = TRUE)
  refm <- refm_search_smooth(y ~ f + s(x1, by = f) + x3, n = 60)
  dat <- refm$fetch_data()
  search_terms <- split_formula(refm$formula, data = dat)
  p_ref <- get_refdist(refm, nclusters = 5)
  args <- list(p_ref = p_ref, nterms_max = 4, verbose = FALSE,
               search_terms = search_terms)
  expect_false(is.null(do.call(search_forward_gauss,
                               c(args, list(refmodel = refm)))))
  # Observation 1 gets a level of its own and the weight 0; the columns of the
  # smooth of this level are then 0 in all rows with a positive weight:
  dat$f <- factor(as.character(dat$f), levels = c(levels(dat$f), "d"))
  dat$f[1] <- "d"
  refm$fetch_data <- function(...) dat
  refm$wobs[1] <- 0
  expect_null(do.call(search_forward_gauss, c(args, list(refmodel = refm))))
})

test_that(paste(
  "smooth_search_basis() and the cross-product search take a factor smooth"
), {
  skip_on_cran()
  opts_old <- options(projpred.check_convergence = FALSE)
  on.exit(options(opts_old), add = TRUE)
  fs <- "s(x1, f, bs = \"fs\")"
  refm <- refm_search_smooth(as.formula(paste("y ~", fs, "+ x3")), n = 60)
  dat <- refm$fetch_data()
  search_terms <- split_formula(refm$formula, data = dat)
  expect_setequal(search_terms, c("1", fs, "x1", "x3"))
  nm <- "projpred_smooth_basis_1"
  sb <- smooth_search_basis(refm, search_terms)
  expect_identical(sb$map, setNames(fs, nm))
  expect_identical(sb$search_terms[search_terms == fs], paste("x1 +", nm))
  # With the intercept and `x1`, the basis term spans the space of the mgcv
  # basis (which contains the constant), with the same number of columns:
  x_fs <- mgcv::smoothCon(mgcv::s(x1, f, bs = "fs"), data = dat,
                          absorb.cons = TRUE, modCon = 3)[[1]]$X
  x_sb <- cbind(1, dat$x1, sb$data[[nm]])
  expect_identical(ncol(x_sb), ncol(x_fs))
  expect_lt(max(abs(qr.resid(qr(x_sb), x_fs))), 1e-8)
  expect_lt(max(abs(qr.resid(qr(x_fs), x_sb))), 1e-8)

  p_ref <- get_refdist(refm, nclusters = 5)
  blocks <- list(x1 = dat$x1, x3 = dat$x3)
  blocks[[fs]] <- x_fs
  needs <- setNames(list("x1"), fs)
  out <- search_forward_gauss(
    p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
    verbose = FALSE, search_terms = search_terms, return_outdmins = TRUE
  )
  expect_false(is.null(out))
  chosen <- search_ls(blocks, needs, mu = p_ref$mu,
                      wdraws = p_ref$wdraws_prj, wobs = refm$wobs)
  expect_identical(out$predictor_ranking, chosen)
  fits <- out$outdmins[[length(out$outdmins)]]
  expect_s3_class(fits[[1]], "subfit_smooth")

  args_vs <- list(refm, nclusters = 3, nclusters_pred = 3, seed = 3317,
                  verbose = FALSE)
  res <- with_gauss_search_count(suppressWarnings(do.call(varsel, args_vs)))
  expect_identical(res$n, 1L)
  expect_true(smooth_after_linear(ranking(res$value)$fulldata, needs))
})

test_that(paste(
  "smooth_search_basis() and the cross-product search take a factor smooth",
  "after its factor if the factor is a linear search term"
), {
  skip_on_cran()
  opts_old <- options(projpred.check_convergence = FALSE,
                      projpred.smooth_fixed_basis = TRUE)
  on.exit(options(opts_old), add = TRUE)
  fs <- "s(x1, f, bs = \"fs\")"
  refm <- refm_search_smooth(as.formula(paste("y ~ f +", fs, "+ x3")),
                             n = 60)
  dat <- refm$fetch_data()
  search_terms <- split_formula(refm$formula, data = dat)
  expect_setequal(search_terms, c("1", "f", fs, "x1", "x3"))
  nm <- "projpred_smooth_basis_1"
  sb <- smooth_search_basis(refm, search_terms)
  expect_identical(sb$search_terms[search_terms == fs],
                   paste("x1 + f +", nm))
  # The factor in a search term with several terms: no fixed basis
  expect_null(smooth_search_basis(refm, c("1", "f + x3", fs, "x1")))
  # With the intercept, `x1` and the dummy columns of `f`, the basis term spans
  # the space of the mgcv basis:
  x_fs <- mgcv::smoothCon(mgcv::s(x1, f, bs = "fs"), data = dat,
                          absorb.cons = TRUE, modCon = 3)[[1]]$X
  x_f <- stats::model.matrix(~ f, dat)[, -1, drop = FALSE]
  x_sb <- cbind(1, dat$x1, x_f, sb$data[[nm]])
  expect_lt(max(abs(qr.resid(qr(x_sb), x_fs))), 1e-8)
  expect_lt(max(abs(qr.resid(qr(x_fs), x_sb))), 1e-8)

  p_ref <- get_refdist(refm, nclusters = 5)
  blocks <- list(f = x_f, x1 = dat$x1, x3 = dat$x3)
  blocks[[fs]] <- x_fs
  needs <- setNames(list(c("x1", "f")), fs)
  out <- search_forward_gauss(
    p_ref = p_ref, refmodel = refm, nterms_max = length(blocks),
    verbose = FALSE, search_terms = search_terms, return_outdmins = TRUE
  )
  expect_false(is.null(out))
  chosen <- search_ls(blocks, needs, mu = p_ref$mu,
                      wdraws = p_ref$wdraws_prj, wobs = refm$wobs)
  expect_identical(out$predictor_ranking, chosen)
  expect_true(smooth_after_linear(out$predictor_ranking, needs))
  # The search of the formula path gives the factor before the factor smooth,
  # too:
  options(projpred.smooth_fixed_basis = FALSE)
  vs <- suppressWarnings(varsel(refm, nclusters = 3, nclusters_pred = 3,
                                seed = 3317, verbose = FALSE))
  expect_true(smooth_after_linear(ranking(vs)$fulldata, needs))
})
