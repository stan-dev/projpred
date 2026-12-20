# get_refdist() ----------------------------------------------------------

## ndraws and nclusters ---------------------------------------------------

test_that(paste(
  "get_refdist(): `ndraws = NULL` and `nclusters = NULL` leads to",
  "`ndraws = S` (and `nclusters = NULL`)"
), {
  skip_if_no_setups(args_ref)
  withr::local_seed(seed2_tst)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    refdist <- get_refdist(get_ref(tstsetup))
    if (args_ref[[tstsetup]]$prj_nm == "augdat") {
      nobsv_fac <- length(get_ref(tstsetup)$family$cats)
    } else {
      nobsv_fac <- 1L
    }
    # The following refdist_tester() call runs more expectations than necessary
    # for this test (only the one for `refdist$clust_used` and the dim() test
    # for `refdist$mu` are actually necessary):
    refdist_tester(
      refdist,
      nobsv_expected = nobsv * nobsv_fac,
      nprjdraws_expected = nrefdraws,
      clust_expected = FALSE,
      fam_expected = get_ref(tstsetup)$family$family,
      info_str = tstsetup
    )
  }
})

test_that(paste(
  "`ndraws` and/or `nclusters` too big causes them to be cut off at the number",
  "of posterior draws in the reference model"
), {
  skip_if_no_setups(args_ref)
  withr::local_seed(seed2_tst)
  for (tstsetup in kept_tst("ref", names(args_ref))) {
    for (ndraws_crr in list(nrefdraws + 1L)) {
      for (nclusters_crr in list(NULL, nrefdraws + 1L)) {
        refdist <- get_refdist(get_ref(tstsetup),
                               ndraws = ndraws_crr,
                               nclusters = nclusters_crr)
        if (args_ref[[tstsetup]]$prj_nm == "augdat") {
          nobsv_fac <- length(get_ref(tstsetup)$family$cats)
        } else {
          nobsv_fac <- 1L
        }
        refdist_tester(
          refdist,
          nobsv_expected = nobsv * nobsv_fac,
          nprjdraws_expected = nrefdraws,
          clust_expected = FALSE,
          fam_expected = get_ref(tstsetup)$family$family,
          info_str = paste(tstsetup, ndraws_crr, nclusters_crr, sep = "__")
        )
      }
    }
  }
})

# force_search_terms() ----------------------------------------------------

test_that("force_search_terms() works", {
  expect_identical(
    force_search_terms(
      forced_terms = paste0("X", 1:2),
      optional_terms = paste0("X", 3:5)
    ),
    c("X1 + X2", "X1 + X2 + X3", "X1 + X2 + X4", "X1 + X2 + X5"),
    info = "two forced, three optional terms"
  )
  expect_identical(
    force_search_terms(
      forced_terms = paste0("X", 1),
      optional_terms = paste0("X", 3:5)
    ),
    c("X1", "X1 + X3", "X1 + X4", "X1 + X5"),
    info = "one forced, three optional terms"
  )
  expect_identical(
    force_search_terms(
      forced_terms = paste0("X", 1:2),
      optional_terms = paste0("X", 3)
    ),
    c("X1 + X2", "X1 + X2 + X3"),
    info = "two forced, one optional term"
  )
  expect_identical(
    force_search_terms(
      forced_terms = paste0("X", 1),
      optional_terms = paste0("X", 3)
    ),
    c("X1", "X1 + X3"),
    info = "one forced, one optional term"
  )
  expect_error(
    force_search_terms(
      forced_terms = character(),
      optional_terms = paste0("X", 3)
    ),
    "^`forced_terms` must be a character vector with at least one term",
    info = "zero forced, one optional term"
  )
  expect_error(
    force_search_terms(
      forced_terms = paste0("X", 1),
      optional_terms = character()
    ),
    "^`optional_terms` must be `NULL` or a character vector with at least",
    info = "one forced, zero optional terms"
  )
})

test_that(paste(
  "force_search_terms() without `optional_terms` takes the optional terms",
  "from the default search terms"
), {
  skip_on_cran()
  frc <- force_search_terms(c("x1", "x2"))
  expect_s3_class(frc, "forced_search_terms", exact = TRUE)
  expect_identical(unclass(frc), c("x1", "x2"))
  expect_error(force_search_terms(character()),
               "^`forced_terms` must be a character vector with at least one")
  expect_error(c(frc, "x3"), "in one call of force_search_terms")
  expect_output(print(frc), "optional terms come from the reference model")
  # the elements of the default search terms without the forced terms; an
  # element with only forced terms is dropped
  trms <- split_formula(y ~ x1 + x2 + x3 + f + x1:x2 + poly(x3, 2))
  expect_identical(
    expand_forced_search_terms(frc, trms),
    force_search_terms(c("x1", "x2"),
                       c("x1:x2", "x3", "f", "poly(x3, 2)"))
  )
  expect_identical(
    expand_forced_search_terms(force_search_terms("x1"), trms),
    force_search_terms("x1", c("x2 + x1:x2", "x2", "x3", "f", "poly(x3, 2)"))
  )
  # other spacing and another order of an interaction
  expect_identical(
    expand_forced_search_terms(force_search_terms("poly(x3,2)"), trms),
    force_search_terms("poly(x3, 2)",
                       c("x1 + x2 + x1:x2", "x1", "x2", "x3", "f"))
  )
  expect_identical(
    expand_forced_search_terms(force_search_terms("x2:x1"), trms),
    force_search_terms("x2:x1", c("x1 + x2", "x1", "x2", "x3", "f",
                                  "poly(x3, 2)"))
  )
  # group-level terms: "(1 | g)" adds nothing to a forced "(x1 | g)"
  trms_mlvl <- split_formula(y ~ x1 + (x1 | g))
  expect_identical(
    expand_forced_search_terms(force_search_terms("(1 | g)"), trms_mlvl),
    force_search_terms("(1 | g)", c("x1 + (x1 | g)", "x1"))
  )
  expect_identical(
    expand_forced_search_terms(force_search_terms("(x1|g)"), trms_mlvl),
    force_search_terms("(x1 | g)", "x1")
  )
  # a monotonic term
  expect_identical(
    expand_forced_search_terms(force_search_terms("mo(e)"),
                               split_formula(y ~ mo(e) + x2)),
    force_search_terms("mo(e)", "x2")
  )
  # a reference model without an intercept
  expect_identical(
    expand_forced_search_terms(force_search_terms("x1"),
                               split_formula(y ~ 0 + x1 + x2)),
    force_search_terms(c("x1", "0"), "x2")
  )
  # all terms forced
  expect_identical(
    expand_forced_search_terms(force_search_terms(c("x2", "x1")),
                               split_formula(y ~ x1 + x2)),
    "x2 + x1"
  )
  # errors
  expect_error(expand_forced_search_terms(force_search_terms("z"), trms),
               "forced term\\(s\\) z are not terms of the reference model")
  expect_error(
    expand_forced_search_terms(force_search_terms("offset(o)"), trms),
    "forced term\\(s\\) offset\\(o\\) are not predictor terms"
  )
  expect_error(expand_forced_search_terms(force_search_terms("1"), trms),
               "at least one forced predictor term")
  expect_error(expand_forced_search_terms(force_search_terms("0"), trms),
               "at least one forced predictor term")
  # a forced smooth term: the linear terms of its variables are neither forced
  # nor optional terms
  dat_s <- data.frame(y = rnorm(20), x1 = rnorm(20), x2 = rnorm(20),
                      x3 = rnorm(20))
  trms_s <- split_formula(y ~ s(x1) + x2, data = dat_s)
  expect_identical(
    expand_forced_search_terms(force_search_terms("s(x1)"), trms_s),
    force_search_terms("s(x1)", "x2")
  )
  expect_identical(
    expand_forced_search_terms(force_search_terms(c("x1", "s(x1)")), trms_s),
    force_search_terms("s(x1)", "x2")
  )
  expect_identical(
    expand_forced_search_terms(
      force_search_terms("t2(x1, x2)"),
      split_formula(y ~ t2(x1, x2) + x3, data = dat_s)
    ),
    force_search_terms("t2(x1, x2)", "x3")
  )
  # a factor smooth contains only the linear term of its factor, so the linear
  # term of its other variable is an optional term
  dat_s$g <- gl(4, 5)
  fs <- "s(x1, g, bs = \"fs\")"
  trms_fs <- split_formula(y ~ s(x1, g, bs = "fs") + x2, data = dat_s)
  expect_identical(
    expand_forced_search_terms(force_search_terms(fs), trms_fs),
    force_search_terms(fs, c("x2", "x1"))
  )
  expect_identical(
    expand_forced_search_terms(force_search_terms(c("x1", fs)), trms_fs),
    force_search_terms(c("x1", fs), "x2")
  )
  # the factor of a factor smooth is not a search term, but a forced factor
  # smooth contains it
  expect_identical(
    expand_forced_search_terms(force_search_terms(c("g", fs)), trms_fs),
    force_search_terms(fs, c("x2", "x1"))
  )
  expect_error(
    expand_forced_search_terms(force_search_terms("g"), trms_fs),
    "g are not terms of the reference model"
  )
  # a smooth term with a `by` factor: the `by` factor is forced with it
  bys <- "s(x1, by = g)"
  trms_by <- split_formula(y ~ s(x1, by = g) + x2, data = dat_s)
  for (frc in list(bys, c("g", bys), c("x1", bys))) {
    expect_identical(
      expand_forced_search_terms(force_search_terms(frc), trms_by),
      force_search_terms(c("g", bys), "x2"),
      info = paste(frc, collapse = ", ")
    )
  }
  expect_identical(
    expand_forced_search_terms(force_search_terms(c(bys, "g")), trms_by),
    force_search_terms(c(bys, "g"), "x2")
  )
  # two smooth terms with the same `by` factor
  expect_identical(
    expand_forced_search_terms(
      force_search_terms(c(bys, "s(x2, by = g)")),
      split_formula(y ~ s(x1, by = g) + s(x2, by = g), data = dat_s)
    ),
    "g + s(x1, by = g) + s(x2, by = g)"
  )
  # a non-syntactic name of the `by` factor (default search terms written by
  # hand, see below)
  trms_nm_by <- c("1", "`my g`", "`my g` + s(x1, by = `my g`)", "x2", "x1")
  for (frc in list("s(x1, by = `my g`)",
                   c("`my g`", "s(x1, by = `my g`)"))) {
    expect_identical(
      expand_forced_search_terms(force_search_terms(frc), trms_nm_by),
      force_search_terms(c("`my g`", "s(x1, by = `my g`)"), "x2"),
      info = paste(frc, collapse = ", ")
    )
  }
  # a non-syntactic variable name (default search terms written by hand, in the
  # form of split_formula(y ~ s(x1) + x2, data = dat_s), because
  # split_formula() fails for such a smooth term)
  trms_nm <- c("1", "s(`my x`)", "x2", "`my x`")
  expect_identical(
    expand_forced_search_terms(force_search_terms("s(`my x`)"), trms_nm),
    force_search_terms("s(`my x`)", "x2")
  )
  expect_identical(
    expand_forced_search_terms(force_search_terms(c("`my x`", "s(`my x`)")),
                               trms_nm),
    force_search_terms("s(`my x`)", "x2")
  )
  # a forced linear term of the variable of a smooth term: the smooth term is
  # an optional term
  expect_identical(
    expand_forced_search_terms(force_search_terms("x1"),
                               split_formula(y ~ s(x1) + x2, data = dat_s)),
    force_search_terms("x1", c("s(x1)", "x2"))
  )
})

test_that(paste(
  "force_search_terms() without `optional_terms` gives a full search with",
  "a forced linear term or a forced smooth term"
), {
  skip_on_cran()
  withr::local_options(projpred.warn_proj_drawwise = FALSE,
                       projpred.check_convergence = FALSE,
                       projpred.mssg_smooth_linear = FALSE)
  withr::local_seed(7350)
  n <- 60L
  dat <- data.frame(x1 = runif(n), x2 = rnorm(n))
  mu0 <- sin(2 * pi * dat$x1) + 0.5 * dat$x2
  dat$y <- mu0 + rnorm(n, sd = 0.3)
  # Simulated reference model draws (no model fit is necessary):
  ndraws <- 20L
  mu <- mu0 + matrix(rnorm(n * ndraws, sd = 0.05), n, ndraws)
  refm <- suppressWarnings(init_refmodel(
    list(mu = mu), data = dat, formula = y ~ s(x1) + x2, family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      stopifnot(is.null(newdata))
      fit$mu
    },
    dis = rep(0.3, ndraws)
  ))
  vs <- suppressWarnings(varsel(
    refm, search_terms = force_search_terms("x1"), nclusters = 2,
    nclusters_pred = 2, verbose = FALSE, seed = 1
  ))
  rk <- ranking(vs)$fulldata
  expect_identical(rk[1], "x1")
  expect_setequal(rk[-1], c("s(x1)", "x2"))
  expect_true(ranking_is_full(rk, vs$nterms_all))
  # a forced smooth term: the search reaches the submodel with all terms
  vs_s <- suppressWarnings(varsel(
    refm, search_terms = force_search_terms("s(x1)"), nclusters = 2,
    nclusters_pred = 2, verbose = FALSE, seed = 1
  ))
  rk_s <- ranking(vs_s)$fulldata
  expect_identical(rk_s, c("s(x1)", "x2"))
  expect_identical(vs_s$nterms_all, 2L)
  expect_true(ranking_is_full(rk_s, vs_s$nterms_all))
  # a forced smooth term with a `by` factor: the `by` factor is forced with it
  dat$g <- gl(3, n / 3)
  refm_by <- suppressWarnings(init_refmodel(
    list(mu = mu), data = dat, formula = y ~ s(x1, by = g) + x2,
    family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      stopifnot(is.null(newdata))
      fit$mu
    },
    dis = rep(0.3, ndraws)
  ))
  vs_by <- suppressWarnings(varsel(
    refm_by, search_terms = force_search_terms("s(x1, by = g)"), nclusters = 2,
    nclusters_pred = 2, verbose = FALSE, seed = 1
  ))
  rk_by <- ranking(vs_by)$fulldata
  expect_identical(rk_by, c("g + s(x1, by = g)", "x2"))
  expect_identical(vs_by$nterms_all, 3L)
  expect_true(ranking_is_full(rk_by, vs_by$nterms_all))
})

# rstanarm: special formulas ----------------------------------------------

test_that("rstanarm: special formulas work", {
  # Skip this on CRAN to avoid depending too strongly on rstanarm internals:
  skip_on_cran()
  # Note: This test only tests that rstanarm handles special formulas correctly.
  # Within projpred, arithmetic expressions on the left-hand side of a formula
  # are handled by get_refmodel() and init_refmodel(); arithmetic expressions on
  # the right-hand side of a formula are handled by the `div_minimizer`.
  tstsetups <- grep("^rstanarm.*\\.spclformul", names(args_fit), value = TRUE)
  # Compare the "special formula" fit with the corresponding "standard formula"
  # fit (which does not have the special formula elements):
  for (tstsetup in tstsetups) {
    mf_spclformul <- get_fit(tstsetup)$model
    if (grepl("\\.glmm\\.", tstsetup)) {
      expect_null(mf_spclformul, info = tstsetup)
      mf_spclformul <- get_fit(tstsetup)$glmod$fr
    } else {
      expect_false(is.null(mf_spclformul), info = tstsetup)
    }
    nms_spclformul <- grep("y_|xco", names(mf_spclformul), value = TRUE)

    tstsetup_stdformul <- sub("\\.spclformul", ".stdformul", tstsetup)
    stopifnot(tstsetup_stdformul != tstsetup)
    if (tstsetup_stdformul %in% names(args_fit)) {
      mf_stdformul <- get_fit(tstsetup_stdformul)$model
      if (grepl("\\.glmm\\.", tstsetup_stdformul)) {
        expect_null(mf_stdformul, info = tstsetup_stdformul)
        mf_stdformul <- get_fit(tstsetup_stdformul)$glmod$fr
      } else {
        expect_false(is.null(mf_stdformul), info = tstsetup_stdformul)
      }
      nms_stdformul <- grep("y_|xco", names(mf_stdformul), value = TRUE)
      expect_equal(mf_spclformul[, setdiff(names(mf_spclformul),
                                           nms_spclformul)],
                   mf_stdformul[, setdiff(names(mf_stdformul),
                                          nms_stdformul)],
                   info = tstsetup)
    }
    # Check arithmetic expressions:
    for (nm_spclformul in nms_spclformul) {
      expect_equal(mf_spclformul[, nm_spclformul],
                   eval(str2lang(nm_spclformul), envir = dat),
                   info = paste(tstsetup, nm_spclformul, sep = "__"))
    }
  }
})

# Other internal functions ------------------------------------------------

test_that(paste(
  "`pseudo_data(f = 0, [...], family = extend_family(gaussian()), [...])` is",
  "essentially an identity function (apart from offsets)."
), {
  mu_crr <- matrix(1:3, ncol = 1)
  wobs_crr <- c(2.5, 6, 4)
  offs_crr <- c(-4.2, 3.5, 1.1)
  psdat <- pseudo_data(
    f = 0,
    y = mu_crr,
    family = extend_family(gaussian()),
    weights = wobs_crr,
    offset = offs_crr
  )
  expect_equal(psdat$z, mu_crr - offs_crr)
  expect_false(isTRUE(all.equal(psdat$z, mu_crr)))
  expect_equal(psdat$wobs, wobs_crr)
})

# Test copied from 'loo' package (see
# <https://github.com/stan-dev/projpred/pull/496#issuecomment-2481313265>), then
# changed function name and added seed reset:
test_that(".srs_diff_est_w() works as expected", {
  skip_on_cran()
  withr::local_seed(1234)
  N <- 1000
  y_true <- 1:N
  sigma_hat_true <- sqrt(N * sum((y_true - mean(y_true))^2) / length(y_true))
  y_approx <- rnorm(N, y_true, 0.1)
  m <- 100
  sigma_hat <- y_hat <- se_y_hat <- numeric(10000)
  for(i in 1:10000){
    y_idx <- sample(1:N, size = m)
    y <- y_true[y_idx]
    res <- .srs_diff_est_w(y_approx, y, y_idx)
    y_hat[i] <- res$y_hat
    se_y_hat[i] <- sqrt(res$v_y_hat)
    sigma_hat[i] <- sqrt(res$hat_v_y)
  }
  expect_equal(mean(y_hat), sum(y_true), tolerance = 0.1)

  in_ki <- y_hat + 2 * se_y_hat > sum(y_true) & y_hat - 2*se_y_hat < sum(y_true)
  expect_equal(mean(in_ki), 0.95, tolerance = 0.01)

  # Should be  unbiased
  expect_equal(mean(sigma_hat), sigma_hat_true, tolerance = 0.1)

  m <- N
  y_idx <- sample(1:N, size = m)
  y <- y_true[y_idx]
  res <- .srs_diff_est_w(y_approx, y, y_idx)
  expect_equal(res$y_hat, 500500, tolerance = 0.0001)
  expect_equal(res$v_y_hat, 0, tolerance = 0.0001)
  expect_equal(sqrt(res$hat_v_y), sigma_hat_true, tolerance = 0.1)
})

# Adapted from the test above:
test_that(".srs_diff_est_w() works as expected with `wobs` not full of ones", {
  skip_on_cran()
  withr::local_seed(seed3_tst)
  N <- 1e3
  y_true <- seq_len(N)
  wobs <- sample(2:7, size = N, replace = TRUE)
  sigma_hat_true <- sqrt(N * weighted.mean((y_true - mean(y_true))^2,
                                           w = wobs))
  y_approx <- rnorm(N, y_true, 0.1)
  m <- 1e2
  S <- 1e4
  sigma_hat <- y_hat <- se_y_hat <- numeric(S)
  for (i in seq_len(S)){
    y_idx <- sample.int(N, size = m)
    y <- y_true[y_idx]
    res <- .srs_diff_est_w(y_approx = y_approx,
                           y = y,
                           y_idx = y_idx,
                           wobs = wobs)
    y_hat[i] <- res$y_hat
    se_y_hat[i] <- sqrt(res$v_y_hat)
    sigma_hat[i] <- sqrt(res$hat_v_y)
  }
  sum_y_true <- N * weighted.mean(y_true, w = wobs)
  expect_equal(mean(y_hat), sum_y_true, tolerance = 1e-1)

  alpha_ci <- 0.05
  q_ci <- qnorm(1 - alpha_ci / 2)
  in_ci <- y_hat - q_ci * se_y_hat < sum_y_true &
    sum_y_true < y_hat + q_ci * se_y_hat
  expect_equal(mean(in_ci), 1 - alpha_ci, tolerance = 1e-1)

  # Should be unbiased:
  expect_equal(mean(sigma_hat), sigma_hat_true, tolerance = 1e-1)

  m <- N
  y_idx <- sample.int(N, size = m)
  y <- y_true[y_idx]
  res <- .srs_diff_est_w(y_approx = y_approx,
                         y = y,
                         y_idx = y_idx,
                         wobs = wobs)
  expect_equal(res$y_hat, 500845, tolerance = 1e-4)
  expect_equal(res$v_y_hat, 0, tolerance = 1e-4)
  expect_equal(sqrt(res$hat_v_y), sigma_hat_true, tolerance = 1e-1)
})

test_that(".srs_diff_est_w() gives a correct `v_y_hat` with unequal `wobs`", {
  skip_on_cran()
  withr::local_seed(3)
  N <- 1e3
  m <- 1e2
  S <- 1e4
  wobs <- rlnorm(N)
  y_true <- rnorm(N, -1, 1)
  y_approx <- y_true + rnorm(N, 0.2, 0.5)
  sum_y_true <- N * weighted.mean(y_true, w = wobs)
  y_hat <- v_y_hat <- numeric(S)
  for (i in seq_len(S)) {
    y_idx <- sample.int(N, size = m)
    res <- .srs_diff_est_w(y_approx = y_approx,
                           y = y_true[y_idx],
                           y_idx = y_idx,
                           wobs = wobs)
    y_hat[i] <- res$y_hat
    v_y_hat[i] <- res$v_y_hat
  }
  # `v_y_hat` estimates the variance of `y_hat` over the subsamples (the
  # linearization variance is a little too small for heavy-tailed `wobs`):
  expect_equal(mean(v_y_hat), var(y_hat), tolerance = 2e-1)
  q_ci <- qnorm(0.975)
  in_ci <- abs(y_hat - sum_y_true) < q_ci * sqrt(v_y_hat)
  # Here, the coverage is 0.931 (0.737 with the old variance formula):
  expect_equal(mean(in_ci), 0.95, tolerance = 4e-2)
})

test_that(".srs_diff_est_w() is stable for values with a large common offset", {
  withr::local_seed(4)
  N <- 1e5
  m <- 1e3
  wobs <- rlnorm(N)
  y_true <- rnorm(N, 0, 0.3)
  y_approx <- y_true + rnorm(N, 0, 0.1)
  y_idx <- sample.int(N, size = m)
  res_ref <- .srs_diff_est_w(y_approx = y_approx,
                             y = y_true[y_idx],
                             y_idx = y_idx,
                             wobs = wobs)
  offs <- 1e8
  res_offs <- .srs_diff_est_w(y_approx = y_approx + offs,
                              y = y_true[y_idx] + offs,
                              y_idx = y_idx,
                              wobs = wobs)
  expect_equal(res_offs$hat_v_y, res_ref$hat_v_y, tolerance = 1e-6)
  expect_equal(res_offs$v_y_hat, res_ref$v_y_hat, tolerance = 1e-6)
  expect_equal(res_offs$y_hat, res_ref$y_hat + N * offs, tolerance = 1e-12)
})

test_that(".srs_diff_est_w() with equal `wobs` equals the unweighted case", {
  withr::local_seed(5)
  N <- 1e3
  m <- 1e2
  y_true <- rnorm(N)
  y_approx <- y_true + rnorm(N, 0.2, 0.5)
  y_idx <- sample.int(N, size = m)
  res_unw <- .srs_diff_est_w(y_approx = y_approx,
                             y = y_true[y_idx],
                             y_idx = y_idx)
  res_w <- .srs_diff_est_w(y_approx = y_approx,
                           y = y_true[y_idx],
                           y_idx = y_idx,
                           wobs = rep(3, N))
  expect_equal(res_w, res_unw, tolerance = 1e-12)
  e_i <- y_true[y_idx] - y_approx[y_idx]
  expect_equal(res_unw$y_hat, sum(y_approx) + N * mean(e_i), tolerance = 1e-12)
  expect_equal(res_unw$v_y_hat, N^2 * (1 - m / N) * var(e_i) / m,
               tolerance = 1e-12)
})

test_that(".srs_diff_est_w() propagates input `NA`s to its output", {
  nloo_tst <- nobsv %/% 5L
  loo_inds_tst <- ceiling(seq(1L, nobsv, length.out = nloo_tst))
  stopifnot(length(unique(loo_inds_tst)) == nloo_tst)
  srs_diff_res_NAs <- list(
    m = nloo_tst,
    N = nobsv,
    y_hat = NA_real_,
    v_y_hat = NA_real_,
    hat_v_y = NA_real_
  )
  expect_identical(
    .srs_diff_est_w(y_approx = rep(NA, nobsv),
                    y = rep(NA, nloo_tst),
                    y_idx = loo_inds_tst,
                    wobs = rep(NA, nobsv)),
    srs_diff_res_NAs,
    info = "all inputs (except `y_idx`) are all-`NA`s"
  )
  expect_identical(
    .srs_diff_est_w(y_approx = rep(-0.8, nobsv),
                    y = rep(NA, nloo_tst),
                    y_idx = loo_inds_tst,
                    wobs = rep_len(c(2, 3), length.out = nobsv)),
    srs_diff_res_NAs,
    info = "`y_approx` without `NA`s, `y` only `NA`s, `wobs` without `NA`s"
  )
  expect_identical(
    .srs_diff_est_w(y_approx = rep(-0.8, nobsv),
                    y = c(rep(-0.7, nloo_tst - 1L), NA),
                    y_idx = loo_inds_tst,
                    wobs = rep_len(c(2, 3), length.out = nobsv)),
    srs_diff_res_NAs,
    info = paste0("`y_approx` without `NA`s, `y` with a single `NA`, ",
                  "`wobs` without `NA`s")
  )
  expect_identical(
    .srs_diff_est_w(y_approx = c(NA, rep(-0.8, nobsv - 1L)),
                    y = c(rep(NA, nloo_tst - 1L), -0.7),
                    y_idx = loo_inds_tst,
                    wobs = rep_len(c(2, 3), length.out = nobsv)),
    srs_diff_res_NAs,
    info = paste0("`y_approx` with a single `NA`, `y` with a single `NA`, ",
                  "`wobs` without `NA`s")
  )
})

test_that(".weighted_sd() with `na.rm = FALSE` propagates input `NA`s to its output", {
  expect_identical(
    .weighted_sd(x = rep(NA, nobsv),
                 w = rep(NA, nobsv)),
    NA_real_,
    info = "all inputs are all-`NA`s"
  )
  expect_identical(
    .weighted_sd(x = rep(-0.8, nobsv),
                 w = c(rep_len(c(2, 3), length.out = nobsv - 1L), NA)),
    NA_real_,
    info = "`x` without `NA`s, `w` with a single `NA`"
  )
  expect_identical(
    .weighted_sd(x = c(rep(-0.8, nobsv - 1L), NA),
                 w = rep_len(c(2, 3), length.out = nobsv)),
    NA_real_,
    info = "`x` with a single `NA`, `w` without `NA`s"
  )
  expect_identical(
    .weighted_sd(x = rep(-0.8, nobsv),
                 w = rep(NA, nobsv)),
    NA_real_,
    info = "`x` without `NA`s, `w` all-`NA`s"
  )
  expect_identical(
    .weighted_sd(x = rep(NA, nobsv),
                 w = rep_len(c(2, 3), length.out = nobsv)),
    NA_real_,
    info = "`x` all-`NA`s, `w` without `NA`s"
  )
})

test_that(".auc() works", {
  nobsv_auc <- 19L
  expect_equal(
    .auc(cbind(rep_len(c(0, 1), length.out = nobsv_auc),
               imperfect_alternation(c(0.3, 0.8), length.out = nobsv_auc),
               rep(1, nobsv_auc))),
    0.6833333333333333333333,
    info = "`wobs` column only `1`s"
  )
  expect_equal(
    .auc(cbind(rep_len(c(0, 1), length.out = nobsv_auc),
               imperfect_alternation(c(0.3, 0.8), length.out = nobsv_auc),
               imperfect_alternation(c(1, 2), n_tail = 11L, length.out = nobsv_auc))),
    0.717948717948718062587,
    info = "`wobs` column with imperfect alternation of `1`s and `2`s"
  )
})

test_that(".auc() propagates input `NA`s to its output", {
  nobsv_auc <- 19L
  expect_identical(
    .auc(cbind(rep(NA, nobsv_auc),
               rep(NA, nobsv_auc),
               rep(NA, nobsv_auc))),
    NA_real_,
    info = "all inputs are all-`NA`s"
  )
  expect_identical(
    .auc(cbind(rep(1, nobsv_auc),
               rep(NA, nobsv_auc),
               rep(1, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column without `NA`s, ",
                  "`pred` column only `NA`s, ",
                  "`wobs` column without `NA`s")
  )
  expect_identical(
    .auc(cbind(rep(1, nobsv_auc),
               rep(NA, nobsv_auc),
               c(rep(1, nobsv_auc - 1L), NA))),
    NA_real_,
    info = paste0("`resp` column without `NA`s, ",
                  "`pred` column only `NA`s, ",
                  "`wobs` column with a single `NA`")
  )
  expect_identical(
    .auc(cbind(c(rep_len(c(0, 1), length.out = nobsv_auc - 1L), NA),
               rep(0.7, nobsv_auc),
               rep(1, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column with a single `NA`, ",
                  "`pred` column without `NA`s, ",
                  "`wobs` column without `NA`s")
  )
  expect_identical(
    .auc(cbind(rep(NA, nobsv_auc),
               rep(0.7, nobsv_auc),
               rep(1, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column only `NA`s, ",
                  "`pred` column without `NA`s, ",
                  "`wobs` column without `NA`s")
  )
  expect_identical(
    .auc(cbind(c(rep_len(c(0, 1), length.out = nobsv_auc - 1L), NA),
               c(rep(0.7, nobsv_auc - 1L), NA),
               rep(1, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column with a single `NA`, ",
                  "`pred` column with a single `NA`, ",
                  "`wobs` column without `NA`s")
  )
  expect_identical(
    .auc(cbind(c(rep_len(c(0, 1), length.out = nobsv_auc - 1L), NA),
               c(NA, rep(0.7, nobsv_auc - 1L)),
               rep(1, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column with a single `NA`, ",
                  "`pred` column with a single `NA` (at different position), ",
                  "`wobs` column without `NA`s")
  )
  expect_identical(
    .auc(cbind(c(rep_len(c(0, 1), length.out = nobsv_auc - 1L), NA),
               rep(NA, nobsv_auc),
               rep(1, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column with a single `NA`, ",
                  "`pred` column only `NA`s, ",
                  "`wobs` column without `NA`s")
  )
  expect_identical(
    .auc(cbind(rep(NA, nobsv_auc),
               rep(0.7, nobsv_auc),
               c(rep(1, nobsv_auc - 1L), NA))),
    NA_real_,
    info = paste0("`resp` column only `NA`s, ",
                  "`pred` column without `NA`s, ",
                  "`wobs` column with a single `NA`")
  )
  expect_identical(
    .auc(cbind(rep_len(c(0, 1), length.out = nobsv_auc),
               imperfect_alternation(c(0.3, 0.8), length.out = nobsv_auc),
               rep(NA, nobsv_auc))),
    NA_real_,
    info = paste0("`resp` column without `NA`s, ",
                  "`pred` column without `NA`s, ",
                  "`wobs` column only `NA`s")
  )
})

test_that("all_ia_perms() gives all orders of an interaction term", {
  expect_identical(all_ia_perms("a"), "a")
  expect_identical(all_ia_perms("b:a"), c("b:a", "a:b"))
  expect_identical(
    all_ia_perms("x2:x1:s(x3)"),
    c("x2:x1:s(x3)", "x2:s(x3):x1", "x1:x2:s(x3)", "x1:s(x3):x2",
      "s(x3):x2:x1", "s(x3):x1:x2")
  )
  expect_identical(all_ia_perms(c("b", "a"), is_split = TRUE),
                   all_ia_perms("b:a"))
  expect_identical(all_ia_perms(c("a", "a"), is_split = TRUE),
                   c("a:a", "a:a"))
  expect_identical(perm_idxs(0L), matrix(integer(0), nrow = 1L, ncol = 0L))
  expect_identical(perm_idxs(1L), matrix(1L))
  expect_identical(perm_idxs(3L),
                   rbind(c(1L, 2L, 3L), c(1L, 3L, 2L), c(2L, 1L, 3L),
                         c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L)))
  perms4 <- all_ia_perms("d:c:b:a")
  expect_identical(perms4[c(1:3, 24)],
                   c("d:c:b:a", "d:c:a:b", "d:b:c:a", "a:b:c:d"))
  expect_length(perms4, 24)
  expect_identical(anyDuplicated(perms4), 0L)
  expect_identical(unique(vapply(strsplit(perms4, ":"), function(trms) {
    paste(sort(trms), collapse = ":")
  }, character(1))), "a:b:c:d")
})
