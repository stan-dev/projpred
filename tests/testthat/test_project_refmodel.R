# Argument `refmodel` of project(): the projection from another reference model
# onto the submodels of the predictor ranking of a `vsel` object.

# A reference model with simulated draws of the coefficients (no model fit is
# necessary) for the data `dat`, the formula `fml` and the family `family`
# (with `latent = TRUE`: the latent projection). The seed `seed` gives other
# draws, so that two reference models of the same data differ.
refm_other <- function(dat, fml = y ~ x1 + x2 + x3, family = gaussian(),
                       latent = FALSE, ndraws = 40, seed = 4127) {
  mm <- model.matrix(fml, dat)
  beta_hat <- c(0.2, 0.8, -0.4, rep(0, ncol(mm) - 3))[seq_len(ncol(mm))]
  beta <- beta_hat + withr::with_seed(seed, {
    matrix(rnorm(ncol(mm) * ndraws, sd = 0.05), ncol(mm))
  })
  fit <- list(beta = beta, data = dat, fml = fml)
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    unname(model.matrix(delete.response(terms(fit$fml)), nd) %*% fit$beta)
  }
  dis <- if (family$family == "gaussian" || latent) rep(0.7, ndraws)
  suppressWarnings(init_refmodel(
    fit, data = dat, formula = fml, family = family,
    ref_predfun = ref_predfun, dis = dis, cvfun = NULL, latent = latent
  ))
}

dat_other <- function(n = 40, seed = 3517) {
  withr::with_seed(seed, {
    dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
    eta <- 0.2 + 0.8 * dat$x1 - 0.4 * dat$x2
    dat$y <- eta + rnorm(n, sd = 0.7)
    dat$y_count <- rpois(n, exp(eta))
  })
  return(dat)
}

test_that(paste(
  "project() with argument `refmodel` projects from that reference model onto",
  "the submodels of the predictor ranking of the `vsel` object"
), {
  dat <- dat_other()
  refm_a <- refm_other(dat)
  refm_b <- refm_other(dat, seed = 911)
  vs <- suppressWarnings(varsel(refm_a, nterms_max = 2, verbose = FALSE))
  rk <- ranking(vs)$fulldata
  prj <- project(vs, nterms = 2, refmodel = refm_b, ndraws = 10, seed = 3,
                 verbose = FALSE)
  prj_b <- project(refm_b, predictor_terms = rk[1:2], ndraws = 10, seed = 3,
                   verbose = FALSE)
  expect_identical(prj$predictor_terms, rk[1:2])
  expect_identical(prj$refmodel, refm_b)
  expect_equal(as.matrix(prj), as.matrix(prj_b))
  # the projection from the reference model of `vs` differs:
  prj_a <- project(vs, nterms = 2, ndraws = 10, seed = 3, verbose = FALSE)
  expect_false(isTRUE(all.equal(as.matrix(prj), as.matrix(prj_a))))
  # several sizes, and `predictor_terms`:
  prjs <- project(vs, nterms = 0:1, refmodel = refm_b, ndraws = 10,
                  verbose = FALSE)
  expect_identical(lapply(prjs, `[[`, "predictor_terms"),
                   list(character(0), rk[1]))
  prj_t <- project(vs, predictor_terms = rk[2], refmodel = refm_b,
                   ndraws = 10, verbose = FALSE)
  expect_identical(prj_t$refmodel, refm_b)
  # `nterms = NULL`: the size from suggest_size() for `vs`
  sgg <- suggest_size(vs, warnings = FALSE)
  expect_false(is.na(sgg))
  prj_s <- project(vs, refmodel = refm_b, ndraws = 10, verbose = FALSE)
  expect_identical(prj_s$predictor_terms, utils::head(rk, sgg))
})

test_that(paste(
  "project() with argument `refmodel` projects onto the submodel with all",
  "terms also if the `vsel` object has the reference model results for it"
), {
  dat <- dat_other()
  refm_a <- refm_other(dat)
  refm_b <- refm_other(dat, seed = 911)
  vs <- suppressWarnings(varsel(refm_a, verbose = FALSE))
  expect_true(isTRUE(vs$full_ref))
  n_all <- length(ranking(vs)$fulldata)
  # without `refmodel`: the draws of the reference model of `vs`
  prj_a <- suppressWarnings(project(vs, nterms = n_all, ndraws = 10,
                                    verbose = FALSE))
  expect_s3_class(prj_a$outdmin, "projpred_ref_draws")
  prj <- project(vs, nterms = n_all, refmodel = refm_b, ndraws = 10,
                 verbose = FALSE)
  expect_false(inherits(prj$outdmin, "projpred_ref_draws"))
  expect_length(prj$outdmin, 10)
})

test_that("project() checks argument `refmodel`", {
  dat <- dat_other()
  refm_a <- refm_other(dat)
  refm_b <- refm_other(dat, seed = 911)
  vs <- suppressWarnings(varsel(refm_a, nterms_max = 2, verbose = FALSE))
  expect_error(project(refm_a, predictor_terms = "x1", refmodel = refm_b),
               "needs an `object` of class `vsel`")
  e <- expect_error(project(vs, nterms = 1, refmodel = list()),
                    "`refmodel` must be a reference model object")
  expect_identical(conditionCall(e)[[1]], quote(project))
  refm_dfit <- refm_b
  class(refm_dfit) <- c("datafit", class(refm_dfit))
  expect_error(project(vs, nterms = 1, refmodel = refm_dfit),
               "`refmodel` must not be of class `datafit`")
  expect_error(project(vs, nterms = 1, refmodel = refm_b, refit_prj = FALSE),
               "needs `refit_prj = TRUE`")
  # (the number of observations is compared by value, not by type)
  refm_num <- refm_b
  refm_num$nobs <- as.numeric(refm_num$nobs)
  expect_no_error(project(vs, nterms = 1, refmodel = refm_num, ndraws = 10,
                          verbose = FALSE))
  refm_n <- refm_other(dat[-1, ])
  expect_error(project(vs, nterms = 1, refmodel = refm_n),
               "must have the same number of observations")
  # the submodel has a term that the formula of `refmodel` does not have:
  rk <- ranking(vs)$fulldata
  trm_drop <- rk[1]
  fml_d <- as.formula(paste("y ~", paste(setdiff(c("x1", "x2", "x3"),
                                                 trm_drop), collapse = " + ")))
  refm_d <- refm_other(dat, fml = fml_d)
  expect_error(project(vs, nterms = 1, refmodel = refm_d),
               "not in the formula of argument `refmodel`")
  # `predictor_terms` that are not in the predictor ranking are dropped (as
  # without `refmodel`):
  trm_out <- setdiff(c("x1", "x2", "x3"), rk)
  expect_warning(
    prj_w <- project(vs, predictor_terms = c(rk[1], trm_out),
                     refmodel = refm_b, ndraws = 10, verbose = FALSE),
    "could not be found in the table of possible predictor terms"
  )
  expect_identical(prj_w$predictor_terms, rk[1])
  # the size 0 has no terms:
  expect_identical(project(vs, nterms = 0, refmodel = refm_d, ndraws = 10,
                           verbose = FALSE)$predictor_terms, character(0))
})

test_that(paste(
  "project() with argument `refmodel` projects from a latent reference model",
  "onto the ranking of a traditional search"
), {
  dat <- dat_other()
  fml <- y_count ~ x1 + x2 + x3
  refm_t <- refm_other(dat, fml = fml, family = poisson())
  refm_l <- refm_other(dat, fml = fml, family = poisson(), latent = TRUE)
  vs <- suppressWarnings(varsel(refm_t, nterms_max = 2, verbose = FALSE))
  rk <- ranking(vs)$fulldata
  prj <- suppressWarnings(project(vs, nterms = 2, refmodel = refm_l,
                                  ndraws = 10, seed = 5, verbose = FALSE))
  prj_l <- suppressWarnings(project(refm_l, predictor_terms = rk[1:2],
                                    ndraws = 10, seed = 5, verbose = FALSE))
  expect_true(prj$refmodel$family$for_latent)
  expect_equal(as.matrix(prj), as.matrix(prj_l))
  expect_equal(prj$lost_sd, prj_l$lost_sd)
})

test_that("the check of the terms of `refmodel` handles their notation", {
  dat <- dat_other()
  dat$g <- gl(4, 10)
  refm_of <- function(fml) {
    list(formula = fml, fetch_data = function(...) dat)
  }
  # an interaction in another order of its variables
  expect_null(check_other_refmodel_terms(c("x1", "x1:x2"),
                                         refm_of(y ~ x2 * x1 + x3)))
  expect_error(check_other_refmodel_terms("x1:x2", refm_of(y ~ x1 + x2)),
               "not in the formula of argument `refmodel`: `x1:x2`")
  # a group term
  expect_null(check_other_refmodel_terms(c("x1", "(1 | g)"),
                                         refm_of(y ~ x1 + (1 | g))))
  expect_error(check_other_refmodel_terms("(1 | g)", refm_of(y ~ x1)),
               "not in the formula of argument `refmodel`")
})

test_that(paste(
  "project() with argument `refmodel` compares the group terms of a submodel",
  "with those of `refmodel` term by term"
), {
  skip_on_cran()
  dat <- dat_other()
  dat$g <- gl(5, 8)
  # A reference model with group terms and simulated draws of the
  # population-level coefficients:
  refm_grp <- function(fml, seed = 4127) {
    fml_fix <- reformulas::nobars(fml)
    mm <- model.matrix(fml_fix, dat)
    beta_hat <- c(0.2, 0.8, -0.4, rep(0, ncol(mm)))[seq_len(ncol(mm))]
    beta <- beta_hat + withr::with_seed(seed, {
      matrix(rnorm(ncol(mm) * 40, sd = 0.05), ncol(mm))
    })
    fit <- list(beta = beta, data = dat, fml = fml_fix)
    ref_predfun <- function(fit, newdata = NULL) {
      nd <- if (is.null(newdata)) fit$data else newdata
      unname(model.matrix(delete.response(terms(fit$fml)), nd) %*% fit$beta)
    }
    suppressWarnings(init_refmodel(
      fit, data = dat, formula = fml, family = gaussian(),
      ref_predfun = ref_predfun, dis = rep(0.7, 40), cvfun = NULL
    ))
  }
  for (bar in c("|", "||")) {
    fml <- as.formula(paste("y ~ x1 + (x1", bar, "g)"))
    refm <- refm_grp(fml)
    expect_no_error(check_other_refmodel_terms(c("x1", "(1 | g)"), refm))
    expect_error(check_other_refmodel_terms(c("x1", "(x2 | g)"), refm),
                 "not in the formula of argument `refmodel`: `x2 | g`")
  }
  # A grouping factor with `:` or `/` and an interaction in a group term (no
  # model fit for these checks):
  dat$g2 <- gl(2, 20)
  refm_n <- refm_grp(y ~ x1 * x2 + (x1:x2 | g:g2) + (1 | g2/g))
  expect_no_error(check_other_refmodel_terms(
    c("x1", "x2", "(1 | g:g2)", "(x2:x1 | g:g2)", "(1 | g2)"), refm_n
  ))
  expect_error(check_other_refmodel_terms(c("x1", "(1 | g)"), refm_n),
               "not in the formula of argument `refmodel`: `1 | g`")
  # A size with the group-level intercept only:
  refm_a <- refm_grp(y ~ x1 + (x1 | g))
  refm_b <- refm_grp(y ~ x1 + (x1 | g), seed = 911)
  vs <- suppressWarnings(varsel(refm_a, search_terms = c("(1 | g)", "x1"),
                                nclusters = 2, nclusters_pred = 5,
                                verbose = FALSE))
  sz <- match("(1 | g)", ranking(vs)$fulldata)
  prj <- suppressWarnings(project(vs, nterms = sz, refmodel = refm_b,
                                  ndraws = 5, verbose = FALSE))
  expect_identical(prj$refmodel, refm_b)
  expect_true("(1 | g)" %in% prj$predictor_terms)
})
