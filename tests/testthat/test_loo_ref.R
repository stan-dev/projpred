# A Gaussian reference model with simulated draws (no model fit is necessary).
# Observation 1 is an outlier, so its Pareto k value is high.
refm_pk <- function(S = 400, n = 40, seed = 3871) {
  withr::local_seed(seed)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  dat$y <- dat$x1 + rnorm(n, sd = 0.5)
  dat$y[1] <- 6
  beta <- rbind(rnorm(S, sd = 0.05), 1 + rnorm(S, sd = 0.05),
                rnorm(S, sd = 0.05))
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) dat else newdata
    cbind(1, nd$x1, nd$x2) %*% fit$beta
  }
  ref <- suppressWarnings(init_refmodel(
    list(beta = beta), data = dat, formula = y ~ x1 + x2,
    family = gaussian(), ref_predfun = ref_predfun, dis = rep(0.5, S)
  ))
  # The log-likelihood of the reference model (draws x observations):
  ll <- t(dnorm(dat$y, ref$mu, 0.5, log = TRUE))
  return(list(ref = ref, ll = ll))
}

test_that(paste(
  "cv_varsel() with PSIS-LOO CV keeps the Pareto k diagnostics, and print()",
  "reports the values above the threshold"
), {
  skip_on_cran()
  # setup.R turns off the Pareto k warnings:
  withr::local_options(projpred.warn_psis = TRUE)
  r <- refm_pk()
  loo_direct <- suppressWarnings(loo::loo(r$ll, r_eff = NA, cores = 1))
  thres_ref <- .ps_khat_threshold(400)
  thres_eval <- .ps_khat_threshold(50)
  cases <- list(valsearch_false = list(validate_search = FALSE),
                valsearch_true = list(validate_search = TRUE),
                subsampled = list(validate_search = TRUE, nloo = 20))
  for (case_nm in names(cases)) {
    warns <- character()
    cvvs <- withCallingHandlers(
      do.call(cv_varsel, c(
        list(r$ref, nclusters = 2, nclusters_pred = 50, nterms_max = 1,
             seed = 5, verbose = 0),
        cases[[case_nm]]
      )),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    # The reference model: the result of loo::loo(), without the PSIS object:
    expect_s3_class(cvvs$loo_ref, "psis_loo")
    expect_true("psis_object" %in% names(cvvs$loo_ref), info = case_nm)
    expect_null(cvvs$loo_ref$psis_object, info = case_nm)
    expect_equal(cvvs$loo_ref, loo_direct, tolerance = 1e-12, info = case_nm)
    expect_equal(unname(cvvs$loo_ref$pointwise[, "elpd_loo"]),
                 cvvs$summaries$ref$lppd, tolerance = 1e-12, info = case_nm)
    pk <- pareto_k_high(cvvs)
    expect_equal(pk$ref[["n_high"]],
                 sum(loo::pareto_k_values(loo_direct) > thres_ref),
                 info = case_nm)
    expect_gt(pk$ref[["n_high"]], 0)
    out <- capture.output(print(cvvs))
    expect_true(any(grepl(
      sprintf("^Pareto k \\(reference model\\): %d of 40 values > %s\\. ",
              pk$ref[["n_high"]], round(thres_ref, 2)),
      out
    )), info = case_nm)
    # The projected clusters of the performance evaluation: only where these
    # weights enter the estimates (without validated search, and for
    # subsampled LOO CV):
    diag_eval <- cvvs$psis_eval_diagnostics
    if (case_nm == "valsearch_true") {
      expect_null(diag_eval, info = case_nm)
      expect_null(pk$eval, info = case_nm)
      next
    }
    expect_identical(attr(diag_eval, "dims"), c(50L, 40L), info = case_nm)
    expect_identical(attr(diag_eval, "is_method"), "psis", info = case_nm)
    expect_length(diag_eval$pareto_k, 40)
    expect_equal(pk$eval[["n_high"]],
                 sum(diag_eval$pareto_k > thres_eval), info = case_nm)
    # The count agrees with the warning:
    warn_eval <- grep("PSIS-LOO weights given", warns, value = TRUE)
    if (pk$eval[["n_high"]] == 0) {
      expect_length(warn_eval, 0)
    } else {
      expect_length(warn_eval, 1)
      expect_match(warn_eval,
                   sprintf("Some (%d / 40) ", pk$eval[["n_high"]]),
                   fixed = TRUE, info = case_nm)
    }
  }
  # The line for the projected clusters:
  smmry <- summary(cvvs)
  smmry$pareto_k_high$eval <- c(n_high = 2, n = 40, threshold = 0.6)
  out <- capture.output(print(smmry))
  expect_true(any(grepl(paste(
    "^Pareto k \\(projected clusters, performance evaluation\\): 2 of 40",
    "values > 0\\.6\\.$"
  ), out)))
  # A `vsel` object or a summary of an older projpred version (without the
  # diagnostics) prints without these lines:
  cvvs_old <- cvvs
  cvvs_old[c("loo_ref", "psis_eval_diagnostics")] <- NULL
  out <- capture.output(print(cvvs_old))
  expect_false(any(grepl("Pareto k", out)))
  smmry$pareto_k_high <- NULL
  out <- capture.output(print(smmry))
  expect_false(any(grepl("Pareto k", out)))
})

test_that(paste(
  "with standard importance sampling, the diagnostics of the projected draws",
  "have no Pareto k values"
), {
  skip_on_cran()
  r <- refm_pk()
  cvvs <- suppressWarnings(suppressMessages(cv_varsel(
    r$ref, validate_search = FALSE, nclusters = 2, nclusters_pred = 10,
    nterms_max = 1, seed = 5, verbose = 0
  )))
  diag_eval <- cvvs$psis_eval_diagnostics
  expect_identical(attr(diag_eval, "is_method"), "sis")
  expect_true(all(is.na(diag_eval$pareto_k)))
  expect_length(diag_eval$n_eff, 40)
  expect_null(pareto_k_high(cvvs)$eval)
})

test_that("varsel() keeps no Pareto k diagnostics", {
  r <- refm_pk(S = 40)
  vs <- varsel(r$ref, nclusters = 2, nterms_max = 1, verbose = 0)
  expect_null(vs$loo_ref)
  expect_null(vs$psis_eval_diagnostics)
  expect_identical(pareto_k_high(vs), list(ref = NULL, eval = NULL))
})

# Evaluates `expr` and counts the calls of loo_ref_parts(). Returns the value
# of `expr` and the count.
with_loo_ref_parts_count <- function(expr) {
  calls <- new.env()
  calls$n <- 0L
  ns <- asNamespace("projpred")
  suppressMessages(trace(
    "loo_ref_parts", where = ns, print = FALSE,
    tracer = bquote(assign("n", get("n", envir = .(calls)) + 1L,
                           envir = .(calls)))
  ))
  on.exit(suppressMessages(untrace("loo_ref_parts", where = ns)), add = TRUE)
  value <- expr
  return(list(value = value, n = calls$n))
}

# The reference models of the test below: the Gaussian reference model of
# refm_pk() and a latent reference model of the setup.
loo_ref_reuse_refms <- function() {
  refms <- list(gauss = refm_pk(S = 100)$ref)
  tstsetups_lat <- grep("\\.glm\\.brnll\\..*\\.latent$", names(args_ref),
                        value = TRUE)
  tstsetups_lat <- kept_tst("ref", tstsetups_lat, 1)
  if (length(tstsetups_lat) > 0) {
    refms$latent <- get_ref(tstsetups_lat)
  }
  return(refms)
}

test_that(paste(
  "subsampled PSIS-LOO CV with validated search computes the reference-model",
  "part once and gives the results of two computations"
), {
  skip_on_cran()
  # (the fast pass computes the part again if loo_varsel() gets no parts)
  loo_varsel_orig <- loo_varsel
  loo_varsel_noreuse <- function(..., ref_parts = NULL) {
    loo_varsel_orig(...)
  }
  refms <- loo_ref_reuse_refms()
  expect_true("latent" %in% names(refms))
  for (refm_nm in names(refms)) {
    # (subsampled LOO CV, and LOO CV with all observations and the
    # submodels along the full-data ranking)
    for (nloo in c(10L, refms[[refm_nm]]$nobs)) {
      info <- paste(refm_nm, nloo)
      cvvs_args <- list(refms[[refm_nm]], validate_search = TRUE,
                        nloo = nloo, nclusters = 2, nterms_max = 1,
                        fulldata_path = nloo > 10L, seed = 5207, verbose = 0)
      reuse <- with_loo_ref_parts_count(suppressWarnings(
        do.call(cv_varsel, cvvs_args)
      ))
      expect_identical(reuse$n, 1L, info = info)
      noreuse <- with_loo_ref_parts_count(testthat::with_mocked_bindings(
        suppressWarnings(do.call(cv_varsel, cvvs_args)),
        loo_varsel = loo_varsel_noreuse
      ))
      expect_identical(noreuse$n, 2L, info = info)
      expect_false(is.null(reuse$value$summaries_fast), info = info)
      expect_identical(reuse$value, noreuse$value, info = info)
    }
  }
  # With global option `projpred.mlvl_proj_ref_new = TRUE`, the part can use
  # random numbers, so each loo_varsel() call computes it:
  withr::local_options(projpred.mlvl_proj_ref_new = TRUE)
  optnew <- with_loo_ref_parts_count(suppressWarnings(
    cv_varsel(refms$gauss, validate_search = TRUE, nloo = 10, nclusters = 2,
              nterms_max = 1, seed = 5207, verbose = 0)
  ))
  expect_identical(optnew$n, 2L)
})

test_that(paste(
  "with the reuse of the reference-model part, cv_varsel() gives the Pareto k",
  "warning for the reference model once"
), {
  skip_on_cran()
  # setup.R turns off the Pareto k warnings:
  withr::local_options(projpred.warn_psis = TRUE)
  r <- refm_pk()
  for (valsearch in c(FALSE, TRUE)) {
    warns <- character()
    cvvs_args <- list(r$ref, validate_search = valsearch, nclusters = 2,
                      nterms_max = 1, seed = 5207, verbose = 0)
    if (valsearch) cvvs_args$nloo <- 20
    withCallingHandlers(
      do.call(cv_varsel, cvvs_args),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    # (not the warning for the weights of the projected draws, which says
    # "weights given <S> draws")
    pattern <- "Pareto k's for the reference model's PSIS-LOO weights are"
    n_ref <- sum(grepl(pattern, warns, fixed = TRUE))
    expect_identical(n_ref, 1L, info = paste("validate_search:", valsearch))
  }
})
