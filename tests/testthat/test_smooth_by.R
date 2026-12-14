# Smooth terms with a factor `by` variable (`s(x, by = id)`). The reference
# models are custom reference models without Stan.

n_sb <- 90L
idx_sb <- seq_len(n_sb)
dat_sb <- data.frame(x = (sin(1.7 * idx_sb) + 1) / 2,
                     z = cos(2.3 * idx_sb),
                     id = factor(c("a", "b", "c")[idx_sb %% 3 + 1]))
dat_sb$oid <- factor(dat_sb$id, ordered = TRUE)
dat_sb$idc <- as.character(dat_sb$id)
dat_sb$one <- factor(rep("a", n_sb))
eta_sb <- sin(2 * pi * dat_sb$x) * as.integer(dat_sb$id) + 0.5 * dat_sb$z
dat_sb$y <- eta_sb + 0.3 * sin(5.1 * idx_sb)
dat_sb$g <- factor(paste0("g", idx_sb %% 6))
ndr_sb <- 4L
eta_draws_sb <- sapply(seq_len(ndr_sb), function(s) {
  eta_sb + 0.05 * sin(s * idx_sb + s)
})
# With group effects (for the GAMM submodels):
eta_draws_g_sb <- eta_draws_sb +
  c(-0.4, -0.2, 0, 0.1, 0.2, 0.3)[as.integer(dat_sb$g)]
dat_new_sb <- data.frame(x = c(0.2, 0.7, 0.4, 0.9), z = c(0, 1, -1, 0.5),
                         id = factor(c("a", "c", "b", "a"),
                                     levels = levels(dat_sb$id)),
                         g = factor(c("g0", "g3", "g5", "g1"),
                                    levels = levels(dat_sb$g)),
                         y = 0)

refm_sb <- function(fml, data = dat_sb, eta_draws = eta_draws_sb) {
  withCallingHandlers(init_refmodel(
    structure(list(), class = "custom_fit_sb"), data = data, formula = fml,
    family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      if (!is.null(newdata)) stop("Unexpected `newdata`.")
      eta_draws
    },
    extract_model_data = function(object, newdata, wrhs = NULL, orhs = NULL,
                                  extract_y = TRUE) {
      list(y = newdata$y, weights = rep(1, nrow(newdata)),
           offset = rep(0, nrow(newdata)))
    },
    dis = rep(0.3, ncol(eta_draws_sb))
  ), warning = function(w) {
    if (grepl("cvrefbuilder", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that(paste(
  "parse_additive_terms() accepts a variable name as argument `by` of s() and",
  "t2() and fails for other values"
), {
  for (st in c("s(x, by = id)", "s(by = id, x)", "s(x, by = id, k = 5)",
               "s(x, z, by = id)", "s(x, bs = \"cr\", by = id)",
               "t2(x, z, by = id)", "t2(x, z, by = id, k = c(4, 5))",
               "s(x, by = `my id`)")) {
    expect_identical(parse_additive_terms(c("z", st)), st, info = st)
  }
  expect_identical(smooth_by("s(x, k = 5, by = id)"), "id")
  expect_null(smooth_by("s(x, k = 5)"))
  expect_identical(smooth_args("s(x, z, by = id)"), c("x", "z"))
  for (st in c("s(x, by = factor(g))", "s(x, by = 1)", "s(x, by = \"id\")",
               "s(x, by = g:h)")) {
    expect_error(parse_additive_terms(st),
                 "argument `by` must be the name of a factor variable",
                 fixed = TRUE, info = st)
  }
  for (st in c("s(x, by = x)", "t2(x, z, by = z)", "s(`my x`, by = `my x`)")) {
    expect_error(parse_additive_terms(st),
                 "the `by` variable must not be a predictor of the term",
                 fixed = TRUE, info = st)
  }
})

test_that(paste(
  "parse_additive_terms() fails for a smooth term with a `by` variable next to",
  "the smooth term of the same predictors with the same or without `by`"
), {
  expect_error(parse_additive_terms(c("s(x)", "s(x, by = id)")),
               paste("The smooth terms `s(x)`, `s(x, by = id)` have the same",
                     "predictors, with and without argument `by`."),
               fixed = TRUE)
  expect_error(parse_additive_terms(c("t2(x, z, by = id)", "t2(x, z, k = 4)")),
               "with and without argument `by`", fixed = TRUE)
  expect_error(parse_additive_terms(c("s(x, by = id)", "s(x, by = id, k = 5)")),
               "have the same predictors. Smooth terms that differ only",
               fixed = TRUE)
  # Not the same term for mgcv:
  for (sts in list(c("s(x, by = id)", "s(x, by = g)"),
                   c("s(x, by = id)", "s(z)"),
                   c("s(x, by = id)", "t2(x)"))) {
    expect_identical(parse_additive_terms(sts), sts,
                     info = paste(sts, collapse = " + "))
  }
})

test_that(paste(
  "split_formula() gives the factor of a `by` variable as a search term and",
  "together with the smooth term"
), {
  for (fml in list(y ~ x + id + s(x, by = id) + z, y ~ s(x, by = id) + z)) {
    expect_setequal(split_formula(fml),
                    c("1", "id", "id + s(x, by = id)", "x", "z"))
  }
  expect_setequal(split_formula(y ~ t2(x, z, by = id, k = 4)),
                  c("1", "id", "id + t2(x, z, by = id, k = 4)", "x", "z"))
  expect_identical(split_additive_term("s(x)"), "s(x)")
  expect_identical(split_additive_term("s(x, by = id)"),
                   c("id", "id + s(x, by = id)"))
  # The table of possible predictor terms of project() has the smooth term
  # alone:
  expect_identical(
    split_additive_term("s(x, by = id)", add_lower_terms = FALSE),
    c("id", "s(x, by = id)")
  )
  expect_setequal(split_formula(y ~ s(x, by = id) + z, add_lower_terms = FALSE),
                  c("1", "id", "s(x, by = id)", "x", "z"))
  # The linear term of the predictor is covered by the smooth term (together
  # with the main effect of the factor):
  expect_identical(smooth_covered_terms(y ~ x + id + s(x, by = id)), "x")
})

test_that(paste(
  "select_possible_terms_size() adds a smooth term with a `by` variable only",
  "after the linear terms of its predictors, together with the factor"
), {
  st <- split_formula(y ~ x + id + s(x, by = id) + z)
  expect_setequal(select_possible_terms_size("1", st, size = 2),
                  c("id", "x", "z"))
  # The smooth term needs `x` first:
  expect_null(select_possible_terms_size("1", st, size = 3))
  expect_setequal(select_possible_terms_size(c("1", "id"), st, size = 3),
                  c("x", "z"))
  # After `x`, the smooth term comes with the factor (two terms):
  expect_identical(select_possible_terms_size(c("1", "x"), st, size = 4),
                   "id + s(x, by = id)")
  expect_setequal(select_possible_terms_size(c("1", "x", "id"), st, size = 4),
                  c("s(x, by = id)", "z"))
})

test_that(paste(
  "init_refmodel() requires an unordered factor with at least two levels as",
  "the `by` variable"
), {
  expect_no_error(check_smooth_by_data("s(x, by = id)", dat_sb))
  expect_no_error(check_smooth_by_data(c("s(x)", "s(z)"), dat_sb))
  expect_error(refm_sb(y ~ s(x, by = oid)),
               "must be an unordered factor (ordered factors are not",
               fixed = TRUE)
  # A character variable becomes a factor (as in brms, which keeps the
  # character column in its data):
  refm_c <- refm_sb(y ~ s(x, by = idc))
  expect_identical(refm_c$fetch_data()$idc, factor(dat_sb$idc))
  dat_l <- dat_sb
  dat_l$idl <- dat_sb$x > 0.5
  expect_error(refm_sb(y ~ s(x, by = idl), data = dat_l),
               "(convert it with factor() in the data)", fixed = TRUE)
  expect_error(refm_sb(y ~ s(x, by = z)),
               "(a numeric variable is not supported)", fixed = TRUE)
  expect_error(refm_sb(y ~ s(x, by = one)),
               "must have at least two levels in the data", fixed = TRUE)
  expect_error(check_smooth_by_data("s(x, by = nope)", dat_sb),
               "is not a column of the data", fixed = TRUE)
  expect_error(refm_sb(y ~ s(x) + s(x, by = id)),
               "with and without argument `by`", fixed = TRUE)
  expect_s3_class(refm_sb(y ~ id + s(x, by = id) + z), "refmodel")
  expect_s3_class(refm_sb(y ~ s(x, by = id) + z), "refmodel")
})

test_that(paste(
  "init_refmodel() rejects a `by` variable that is also a grouping factor of",
  "a group-level term"
), {
  # Alone and in an interaction as the grouping factor:
  cases <- list(
    list(fml = y ~ s(x, by = g) + z + (1 | g), by = "g",
         trm = "s(x, by = g)", fs = "s(x, g, bs = \"fs\")"),
    list(fml = y ~ s(x, by = id) + z + (z | id), by = "id",
         trm = "s(x, by = id)", fs = "s(x, id, bs = \"fs\")"),
    list(fml = y ~ t2(x, z, by = id) + (z | g:id), by = "id",
         trm = "t2(x, z, by = id)", fs = "s(x, z, id, bs = \"fs\")")
  )
  for (case in cases) {
    info <- paste(deparse(case$fml), collapse = "")
    expect_error(
      refm_sb(case$fml),
      paste0("The `by` variable `", case$by, "` of the smooth term `",
             case$trm, "` must not be a grouping factor of a group-level ",
             "term"),
      fixed = TRUE, info = info
    )
    expect_error(refm_sb(case$fml),
                 paste0("for example `", case$fs, "`."), fixed = TRUE,
                 info = info)
  }
  # A `by` variable that is not a grouping factor (also on the left-hand side
  # of the bar, and as the name of a correlation ID of brms), and a factor
  # smooth of the grouping factor:
  expect_s3_class(refm_sb(y ~ id + s(x, by = id) + z + (1 | g)), "refmodel")
  expect_s3_class(refm_sb(y ~ t2(x, z, by = id) + (id | g)), "refmodel")
  expect_s3_class(
    suppressMessages(refm_sb(y ~ id + s(x, by = id) + z + (1 | id | g))),
    "refmodel"
  )
  expect_s3_class(refm_sb(y ~ z + s(x, g, bs = "fs") + (1 | g)), "refmodel")
})

test_that(paste(
  "varsel() and cv_varsel() reject search terms with a `by` variable that is",
  "also a grouping factor of a group-level term"
), {
  msg <- paste("The `by` variable `id` of the smooth term `s(x, by = id)`",
               "must not be a grouping factor of a group-level term")
  # The smooth term in the reference model formula and the group-level term
  # only in the search terms, and the other way round:
  refm_sm <- refm_sb(y ~ id + s(x, by = id) + z)
  refm_grp <- refm_sb(y ~ z + (1 | id))
  for (case in list(list(refm = refm_sm, st = c("s(x, by = id)", "(1 | id)")),
                    list(refm = refm_grp,
                         st = c("id + s(x, by = id)", "z", "(1 | id)")))) {
    expect_error(varsel(case$refm, search_terms = case$st, verbose = FALSE),
                 msg, fixed = TRUE)
    expect_error(cv_varsel(case$refm, search_terms = case$st,
                           verbose = FALSE),
                 msg, fixed = TRUE)
  }
  # Search terms without the smooth term are allowed (the submodels consist
  # of search terms only):
  vs <- suppressWarnings(varsel(refm_sm, search_terms = c("z", "(1 | id)"),
                                nclusters = 1, nclusters_pred = 2,
                                verbose = FALSE))
  expect_setequal(ranking(vs)$fulldata, c("z", "(1 | id)"))
})

# The predictor terms and the linear predictors for `dat_new_sb` (one row per
# projected draw) of the projection `prj`:
trms_sb <- c("id", "s(x, by = id)", "z")
lp_new_sb <- function(prj) {
  lp <- proj_linpred(prj, newdata = dat_new_sb, transform = FALSE,
                     integrated = FALSE)$pred
  matrix(lp, nrow(lp))
}

test_that(paste(
  "project() gives mgcv::gam() fits with one smooth for each level of the",
  "`by` variable, also without the factor in the reference model formula"
), {
  skip_on_cran()
  # The mgcv::gam() fits, not the fits on the fixed basis:
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  fml_gam <- y ~ id + s(x, by = id) + z
  for (fml in list(y ~ x + id + s(x, by = id) + z, y ~ s(x, by = id) + z)) {
    info_fml <- paste(deparse(fml), collapse = "")
    refm <- refm_sb(fml)
    prj <- expect_no_warning(
      project(refm, predictor_terms = trms_sb, ndraws = ndr_sb,
              verbose = FALSE)
    )
    expect_length(prj$outdmin, ndr_sb)
    for (s in seq_len(ndr_sb)) {
      fit_s <- prj$outdmin[[s]]
      info <- paste(info_fml, "draw", s)
      expect_s3_class(fit_s, "gam")
      expect_identical(vapply(fit_s$smooth, "[[", character(1), "label"),
                       paste0("s(x):id", c("a", "b", "c")), info = info)
      # The same fit as from mgcv::gam() for the response of the draw:
      dat_s <- dat_sb
      dat_s$y_s <- as.vector(fit_s$y)
      fit_ref <- mgcv::gam(update(fml_gam, y_s ~ .), data = dat_s)
      expect_equal(unname(coef(fit_s)), unname(coef(fit_ref)),
                   tolerance = 1e-6, info = info)
      expect_identical(names(coef(fit_s)), names(coef(fit_ref)), info = info)
    }
    lp_ref <- t(vapply(prj$outdmin, function(fit_s) {
      as.vector(predict(fit_s, newdata = dat_new_sb))
    }, numeric(nrow(dat_new_sb))))
    expect_equal(lp_new_sb(prj), lp_ref, tolerance = 1e-10, info = info_fml)
  }
})

test_that(paste(
  "the shared setup of mgcv::gam() for all draws takes smooth terms with a",
  "`by` variable"
), {
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z)
  coefs_of <- function(prj) do.call(cbind, lapply(prj$outdmin, coef))
  opts_old <- options(projpred.gam_shared = TRUE,
                      projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  # The shared fits must not fall back to draw-wise fits:
  prj_shared <- with_mocked_bindings(
    project(refm, predictor_terms = trms_sb, ndraws = ndr_sb,
            verbose = FALSE),
    fit_gam_callback = function(...) stop("draw-wise fallback")
  )
  options(projpred.gam_shared = FALSE)
  prj_drawwise <- project(refm, predictor_terms = trms_sb, ndraws = ndr_sb,
                          verbose = FALSE)
  # 1 intercept, 2 for `id`, 1 for `z` and 3 times 9 for the smooths:
  expect_identical(dim(coefs_of(prj_shared)), c(31L, ndr_sb))
  expect_equal(coefs_of(prj_shared), coefs_of(prj_drawwise), tolerance = 1e-8)
})

test_that("GAMM submodels take smooth terms with a `by` variable", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  # The fits of gamm4::gamm4(), not the fits on the fixed basis:
  opts_old <- options(projpred.mlvl_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  refm <- refm_sb(y ~ id + s(x, by = id) + z + (1 | g),
                  eta_draws = eta_draws_g_sb)
  # The known warnings of the multilevel projections and of lme4:
  prj <- withCallingHandlers(
    project(refm, predictor_terms = c(trms_sb, "(1 | g)"), ndraws = ndr_sb,
            verbose = FALSE),
    warning = function(w) {
      if (grepl(paste("issue #323|can be near zero|might not have converged",
                      "failed to converge", sep = "|"),
                conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  for (s in seq_len(ndr_sb)) {
    fit_s <- prj$outdmin[[s]]
    expect_s3_class(fit_s, "gamm4")
    expect_identical(vapply(fit_s$gam$smooth, "[[", character(1), "label"),
                     paste0("s(x):id", c("a", "b", "c")),
                     info = paste("draw", s))
  }
  lp_ref <- t(vapply(prj$outdmin, function(fit_s) {
    as.vector(predict(fit_s$gam, newdata = dat_new_sb)) +
      lme4::ranef(fit_s$mer)$g[as.character(dat_new_sb$g), 1]
  }, numeric(nrow(dat_new_sb))))
  expect_equal(lp_new_sb(prj), lp_ref, tolerance = 1e-10)
})

test_that("GAMM submodels fit `by` smooths on the fixed basis", {
  skip_if_not_installed("gamm4")
  refm <- refm_sb(y ~ id + s(x, by = id) + z + (1 | g),
                  eta_draws = eta_draws_g_sb)
  prj_of <- function(fixed) {
    opts_old <- options(projpred.mlvl_fixed_basis = fixed)
    on.exit(options(opts_old))
    suppressWarnings(project(refm, predictor_terms = c(trms_sb, "(1 | g)"),
                             ndraws = 1, verbose = FALSE))
  }
  prj_fx <- prj_of(TRUE)
  prj_g4 <- prj_of(FALSE)
  fit_fx <- prj_fx$outdmin[[1]]
  expect_s3_class(fit_fx, "projpred_gamm_fixed")
  # (suppressWarnings() above also hides a convergence warning.)
  expect_identical(fit_fx$convergence, 0L)
  expect_s3_class(prj_g4$outdmin[[1]], "gamm4")
  expect_identical(vapply(fit_fx$design$smooths, "[[", character(1), "label"),
                   paste0("s(x):id", c("a", "b", "c")))
  # One smoothing parameter for each level and one for `g`:
  expect_named(fit_fx$optinfo$lambda,
               c(paste0("s(x):id", c("a", "b", "c")), "g"))
  # The REML fit of gamm4::gamm4() for the same draw:
  expect_equal(lp_new_sb(prj_fx), lp_new_sb(prj_g4), tolerance = 1e-3)
})

test_that(paste(
  "GAMM submodels on the fixed basis and of gamm4::gamm4() recode a level of",
  "the `by` variable that only observations with weight 0 have"
), {
  skip_if_not_installed("gamm4")
  refm <- refm_sb(y ~ id + s(x, by = id) + z + (1 | g),
                  eta_draws = eta_draws_g_sb)
  refm$wobs[dat_sb$id == "c"] <- 0
  p_ref <- get_refdist(refm, ndraws = 1)
  # (Level `c` has all rows of the groups `g2` and `g5`. The new data have
  # only groups of the fits, so the predictions have no draws for new groups.)
  nd <- dat_new_sb
  nd$g[3] <- "g4"
  nd_ref <- nd
  nd_ref$id[nd$id == "c"] <- "a"
  mu_of <- function(fixed) {
    opts_old <- options(projpred.mlvl_fixed_basis = fixed)
    on.exit(options(opts_old))
    info <- paste("projpred.mlvl_fixed_basis:", fixed)
    submodl <- suppressWarnings(proj_to_submodl(
      predictor_terms = c(trms_sb, "(1 | g)"), p_ref = p_ref, refmodel = refm,
      verbose = FALSE
    ))
    fit <- submodl$outdmin[[1]]
    expect_s3_class(fit, if (fixed) "projpred_gamm_fixed" else "gamm4")
    smooths <- if (fixed) fit$design$smooths else fit$gam$smooth
    expect_identical(vapply(smooths, "[[", character(1), "label"),
                     paste0("s(x):id", c("a", "b")), info = info)
    expect_identical(attr(submodl$outdmin, "projpred_lost_lvls"),
                     list(id = list(lost = "c", ref = "a")), info = info)
    mu <- unname(drop(refm$mu_fun(submodl$outdmin, newdata = nd)))
    expect_equal(mu, unname(drop(refm$mu_fun(submodl$outdmin,
                                             newdata = nd_ref))),
                 tolerance = 1e-12, info = info)
    return(mu)
  }
  expect_equal(mu_of(TRUE), mu_of(FALSE), tolerance = 1e-3)
})

test_that(paste(
  "the mgcv::gam() fits recode a level of the `by` variable that only the",
  "observation with weight 0 has"
), {
  opts_old <- options(projpred.smooth_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  dat_l <- dat_sb
  dat_l$id <- factor(as.character(dat_l$id), levels = c("a", "b", "c", "d"))
  dat_l$id[1] <- "d"
  dat_l$id <- droplevels(dat_l$id)
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z, data = dat_l)
  refm$wobs[1] <- 0
  submodl <- proj_to_submodl(
    predictor_terms = c("x", "id", "s(x, by = id)", "z"),
    p_ref = get_refdist(refm, ndraws = 2), refmodel = refm, verbose = FALSE
  )
  expect_s3_class(submodl$outdmin[[1]], "gam")
  expect_identical(attr(submodl$outdmin, "projpred_lost_lvls"),
                   list(id = list(lost = "d", ref = "a")))
  dat_ref <- dat_l
  dat_ref$id[1] <- "a"
  expect_equal(refm$mu_fun(submodl$outdmin, obs = 1),
               refm$mu_fun(submodl$outdmin, newdata = dat_ref[1, ]))
})

test_that(paste(
  "varsel() and cv_varsel() rank a smooth term with a `by` variable after the",
  "linear term of its predictor and with or after the factor"
), {
  skip_on_cran()
  opts_keep <- options("projpred.smooth_fixed_basis", "projpred.full_size_ref")
  on.exit(options(opts_keep), add = TRUE)
  for (fixed in c(TRUE, FALSE)) {
    # (The submodel with all terms is a projection, so that its fits exist.)
    opts_old <- options(projpred.smooth_fixed_basis = fixed,
                        projpred.full_size_ref = FALSE)
    info <- paste("projpred.smooth_fixed_basis:", fixed)
    refm <- refm_sb(y ~ x + id + s(x, by = id) + z)
    vs <- varsel(refm, nclusters = 2, nclusters_pred = 2, seed = 1,
                 verbose = FALSE)
    rk <- ranking(vs)$fulldata
    expect_setequal(rk, c("x", "id", "s(x, by = id)", "z"))
    expect_lt(match("x", rk), match("s(x, by = id)", rk))
    expect_lt(match("id", rk), match("s(x, by = id)", rk))
    # The submodel with the smooth term has the smooths of the levels:
    fits <- vs$search_path$outdmins[[match("s(x, by = id)", rk) + 1]]
    expect_s3_class(fits[[1]], if (fixed) "subfit_smooth" else "gam")
    sms <- if (fixed) fits[[1]]$design$smooths else fits[[1]]$smooth
    expect_identical(vapply(sms, "[[", character(1), "label"),
                     paste0("s(x):id", c("a", "b", "c")), info = info)
    cvvs <- suppressWarnings(cv_varsel(
      refm, cv_method = "LOO", validate_search = TRUE, nloo = 3,
      nclusters = 2, nclusters_pred = 2, seed = 1, verbose = FALSE
    ))
    expect_identical(ranking(cvvs)$fulldata, rk, info = info)
    rk_fw <- ranking(cvvs)$foldwise
    rk_fw <- rk_fw[rowSums(is.na(rk_fw)) == 0, , drop = FALSE]
    expect_true(all(apply(rk_fw, 1, function(rk_k) {
      match("x", rk_k) < match("s(x, by = id)", rk_k) &&
        match("id", rk_k) < match("s(x, by = id)", rk_k)
    })), info = info)
    options(opts_old)
  }
})

test_that(paste(
  "project() drops the linear term of the predictor of a smooth term with a",
  "`by` variable"
), {
  # (setup.R turns the message off.)
  opts_old <- options(projpred.smooth_fixed_basis = FALSE,
                      projpred.mssg_smooth_linear = TRUE)
  on.exit(options(opts_old), add = TRUE)
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z)
  # (`x` is in the span of the intercept and the smooths of the levels, also
  # without the factor `id`.)
  for (trms in list(c("x", trms_sb), c("x", "s(x, by = id)"))) {
    info <- paste(trms, collapse = " + ")
    expect_message(
      prj <- project(refm, predictor_terms = trms, ndraws = 2,
                     verbose = FALSE),
      "The projection drops the linear term(s) `x`", fixed = TRUE
    )
    expect_false("x" %in% names(coef(prj$outdmin[[1]])), info = info)
  }
})

# Penalized weighted least squares of one draw `y` on the model matrix `x`
# (with intercept column) with the penalty `pen` (for the columns without the
# intercept) and the ridge of glm_ridge(), solved directly (as in
# test_smooth_fit.R).
pls_direct_sb <- function(x, y, w, pen, regul = 1e-4) {
  x_noi <- x[, -1, drop = FALSE]
  xc <- sweep(x_noi, 2, colSums(x_noi * w) / sum(w))
  sd2 <- nrow(x) / (nrow(x) - 1) * colSums(xc^2 * w) / sum(w)
  a <- crossprod(x, x * w)
  a[-1, -1] <- a[-1, -1] + pen + diag(regul * sd2, length(sd2))
  drop(solve(a, crossprod(x, y * w)))
}

test_that(paste(
  "divmin() fits submodels with a smooth term with a `by` variable on the",
  "fixed basis, with one smoothing parameter for each level"
), {
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z)
  for (weighted in c(FALSE, TRUE)) {
    info <- paste("weighted:", weighted)
    if (weighted) {
      set.seed(9203)
      refm$wobs <- runif(length(refm$wobs), 0.5, 2)
    }
    p_ref <- get_refdist(refm, ndraws = 3)
    prj <- proj_to_submodl(predictor_terms = c("1", trms_sb), p_ref = p_ref,
                           refmodel = refm, verbose = FALSE)
    fits <- prj$outdmin
    for (fit in fits) {
      expect_s3_class(fit, "subfit_smooth")
    }
    des <- fits[[1]]$design
    expect_identical(vapply(des$smooths, "[[", character(1), "label"),
                     paste0("s(x):id", c("a", "b", "c")), info = info)
    expect_length(fits[[1]]$sp, 3)
    expect_identical(fits[[2]]$sp, fits[[1]]$sp)
    # The coefficient names of mgcv::gam():
    fit_gam <- mgcv::gam(y ~ id + s(x, by = id) + z, data = dat_sb)
    expect_identical(names(coef(fits[[1]])), names(coef(fit_gam)))
    # The coefficients solve the penalized least-squares problem of each draw:
    x <- smooth_design_x(des, dat_sb)
    pen <- matrix(0, ncol(x) - 1, ncol(x) - 1)
    for (j in seq_along(des$smooths)) {
      idx <- des$idxs[[j]] - 1L
      pen[idx, idx] <- fits[[1]]$sp[j] * des$smooths[[j]]$S[[1]]
    }
    for (s in seq_along(fits)) {
      expect_equal(unname(coef(fits[[s]])),
                   unname(pls_direct_sb(x, p_ref$mu[, s], refm$wobs, pen)),
                   tolerance = 1e-6, info = info)
    }
    expect_equal(subprd(fits, dat_new_sb),
                 do.call(cbind, lapply(fits, predict, newdata = dat_new_sb)),
                 tolerance = 1e-10)
  }
})

test_that(paste(
  "the fits on the fixed basis predict `NA` for a missing value or a level of",
  "the `by` variable that the fit does not know"
), {
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z)
  # Without the factor `id` in the submodel (else model.frame() stops for the
  # new level):
  submodl <- proj_to_submodl(
    predictor_terms = c("1", "s(x, by = id)", "z"),
    p_ref = get_refdist(refm, ndraws = 2), refmodel = refm, verbose = FALSE
  )
  fit <- submodl$outdmin[[1]]
  expect_s3_class(fit, "subfit_smooth")
  nd <- dat_new_sb[1:3, ]
  nd$id <- factor(c("a", "d", NA), levels = c("a", "b", "c", "d"))
  # (The warning names the new level, not the missing value.)
  expect_warning(prd <- unname(drop(predict(fit, newdata = nd))),
                 "know the level(s) `d` of the `by` variable `id`.",
                 fixed = TRUE)
  expect_true(is.finite(prd[1]))
  expect_identical(is.na(prd[2:3]), c(TRUE, TRUE))
  expect_equal(prd[1], unname(drop(predict(fit, newdata = dat_new_sb[1, ]))))
  nd$id <- NULL
  expect_error(predict(fit, newdata = nd),
               "is not a column of `newdata`", fixed = TRUE)
})

test_that(paste(
  "proj_linpred() warns once for a level of the `by` variable that the fits",
  "on the fixed basis (also of GAMM submodels) do not know"
), {
  nd <- dat_new_sb
  nd$id <- factor(c("a", "d", "b", "d"))
  # Without the factor `id` in the submodel (else model.frame() stops for the
  # new level):
  cases <- list(
    list(fml = y ~ id + s(x, by = id) + z, trms = c("s(x, by = id)", "z"),
         cls = "subfit_smooth"),
    list(fml = y ~ id + s(x, by = id) + z + (1 | g),
         trms = c("s(x, by = id)", "z", "(1 | g)"),
         cls = "projpred_gamm_fixed")
  )
  for (case in cases) {
    info <- case$cls
    refm <- refm_sb(case$fml, eta_draws = eta_draws_g_sb)
    prj <- suppressWarnings(project(refm, predictor_terms = case$trms,
                                    ndraws = 2, verbose = FALSE))
    expect_s3_class(prj$outdmin[[1]], case$cls)
    msgs <- character()
    lp <- withCallingHandlers(
      proj_linpred(prj, newdata = nd, integrated = FALSE)$pred,
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_identical(
      msgs,
      paste("The submodel fit does not know the level(s) `d` of the `by`",
            "variable `id`. The predictions for these observations are `NA`."),
      info = info
    )
    expect_true(all(is.finite(lp[, c(1, 3)])), info = info)
    expect_true(all(is.na(lp[, c(2, 4)])), info = info)
  }
})

test_that(paste(
  "the fits on the fixed basis recode a level of the `by` variable that only",
  "the observation with weight 0 has"
), {
  dat_l <- dat_sb
  dat_l$id <- factor(as.character(dat_l$id), levels = c("a", "b", "c", "d"))
  dat_l$id[1] <- "d"
  dat_l$id <- droplevels(dat_l$id)
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z, data = dat_l)
  refm$wobs[1] <- 0
  submodl <- proj_to_submodl(
    predictor_terms = c("x", "id", "s(x, by = id)", "z"),
    p_ref = get_refdist(refm, ndraws = 2), refmodel = refm, verbose = FALSE
  )
  fit <- submodl$outdmin[[1]]
  expect_s3_class(fit, "subfit_smooth")
  # One smooth for each of the levels a, b and c:
  expect_length(fit$design$smooths, 3)
  expect_identical(attr(submodl$outdmin, "projpred_lost_lvls"),
                   list(id = list(lost = "d", ref = "a")))
  dat_ref <- dat_l
  dat_ref$id[1] <- "a"
  expect_equal(refm$mu_fun(submodl$outdmin, obs = 1),
               refm$mu_fun(submodl$outdmin, newdata = dat_ref[1, ]))
  # The response of the observation with weight 0 does not change the fit:
  p_ref <- get_refdist(refm, ndraws = 2)
  p_ref2 <- p_ref
  p_ref2$mu[1, ] <- p_ref2$mu[1, ] + 5
  trms <- c("x", "id", "s(x, by = id)", "z")
  fit1 <- proj_to_submodl(predictor_terms = trms, p_ref = p_ref,
                          refmodel = refm, verbose = FALSE)$outdmin
  fit2 <- proj_to_submodl(predictor_terms = trms, p_ref = p_ref2,
                          refmodel = refm, verbose = FALSE)$outdmin
  expect_equal(coef(fit1[[1]]), coef(fit2[[1]]), tolerance = 1e-10)
})

test_that(paste(
  "the fits on the fixed basis take a character `by` variable in `newdata`",
  "and other orders of its levels, and drop unused levels of the data"
), {
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z)
  submodl <- proj_to_submodl(
    predictor_terms = c("1", trms_sb), p_ref = get_refdist(refm, ndraws = 2),
    refmodel = refm, verbose = FALSE
  )
  fits <- submodl$outdmin
  prd_ref <- subprd(fits, dat_new_sb)
  nd_chr <- dat_new_sb
  nd_chr$id <- as.character(nd_chr$id)
  expect_equal(subprd(fits, nd_chr), prd_ref, tolerance = 1e-12)
  nd_rev <- dat_new_sb
  nd_rev$id <- factor(as.character(nd_rev$id), levels = c("c", "b", "a"))
  expect_equal(subprd(fits, nd_rev), prd_ref, tolerance = 1e-12)

  # An unused level of the factor in the data (for example in a K-fold
  # training set) does not turn the fixed basis off:
  dat_u <- dat_sb
  dat_u$id <- factor(as.character(dat_u$id), levels = c("a", "b", "c", "d"))
  refm_u <- refm_sb(y ~ x + id + s(x, by = id) + z, data = dat_u)
  fits_u <- proj_to_submodl(
    predictor_terms = c("1", trms_sb), p_ref = get_refdist(refm_u, ndraws = 2),
    refmodel = refm_u, verbose = FALSE
  )$outdmin
  expect_s3_class(fits_u[[1]], "subfit_smooth")
  expect_length(fits_u[[1]]$design$smooths, 3)
  expect_equal(subprd(fits_u, dat_new_sb), prd_ref, tolerance = 1e-8)
})

test_that(paste(
  "a `by` variable with a non-syntactic name gives search terms that parse,",
  "also with the fixed basis of the search"
), {
  # (Only the search terms: the draw-wise projections of projpred do not
  # support non-syntactic variable names in general.)
  dat_bt <- dat_sb
  names(dat_bt)[names(dat_bt) == "id"] <- "my id"
  fml <- y ~ x + `my id` + s(x, by = `my id`) + z
  st <- split_formula(fml)
  expect_setequal(st, c("1", "`my id`", "`my id` + s(x, by = `my id`)", "x",
                        "z"))
  for (trm in st) {
    expect_no_error(make_formula(trm))
  }
  refm <- refm_sb(fml, data = dat_bt)
  sb <- smooth_search_basis(refm, st)
  expect_false(is.null(sb))
  st_sb <- sb$search_terms[st == "`my id` + s(x, by = `my id`)"]
  expect_identical(st_sb, "x + `my id` + projpred_smooth_basis_1")
  expect_no_error(make_formula(st_sb))
  expect_identical(unname(sb$map), "s(x, by = `my id`)")
})

test_that(paste(
  "cv_varsel() with LOO CV and validated search handles a level of the `by`",
  "variable that only one observation has"
), {
  skip_on_cran()
  dat_l <- dat_sb[1:45, ]
  dat_l$id <- factor(as.character(dat_l$id), levels = c("a", "b", "c", "d"))
  dat_l$id[1] <- "d"
  eta_l <- eta_draws_sb[1:45, ]
  refm <- refm_sb(y ~ x + id + s(x, by = id) + z, data = dat_l,
                  eta_draws = eta_l)
  opts_keep <- options("projpred.smooth_fixed_basis")
  on.exit(options(opts_keep), add = TRUE)
  for (fixed in c(TRUE, FALSE)) {
    options(projpred.smooth_fixed_basis = fixed)
    cvvs <- suppressWarnings(cv_varsel(
      refm, cv_method = "LOO", validate_search = TRUE, nclusters = 2,
      nclusters_pred = 2, seed = 1, verbose = FALSE
    ))
    info <- paste("projpred.smooth_fixed_basis:", fixed)
    rk_fw <- ranking(cvvs)$foldwise
    expect_identical(nrow(rk_fw), 45L, info = info)
    expect_setequal(rk_fw[1, ], c("x", "id", "s(x, by = id)", "z"))
    expect_true(all(is.finite(
      performances(cvvs, deltas = FALSE)$submodels$elpd
    )), info = info)
  }
})

# Factor smooths (`s(x, id, bs = "fs")`) ---------------------------------------

fs_sb <- "s(x, id, bs = \"fs\")"
fml_fs_sb <- as.formula(paste("y ~ s(x) +", fs_sb, "+ z"))
trms_fs_sb <- c("s(x)", fs_sb, "z")

test_that(paste(
  "parse_additive_terms() accepts factor smooths with the factor as the last",
  "predictor, and split_formula() does not give the factor as a search term"
), {
  for (st in c(fs_sb, "s(x, id, bs = \"fs\", k = 5)",
               "s(x, z, id, bs = \"fs\")")) {
    expect_identical(parse_additive_terms(c("z", st)), st, info = st)
  }
  expect_true(smooth_is_fs(fs_sb))
  expect_false(smooth_is_fs("s(x, id)"))
  expect_false(smooth_is_fs("t2(x, id)"))
  expect_identical(smooth_fs_factor(fs_sb), "id")
  expect_null(smooth_fs_factor("s(x)"))
  expect_identical(smooth_lin_preds(fs_sb), "x")
  expect_identical(smooth_lin_preds("s(x, z)"), c("x", "z"))
  expect_error(parse_additive_terms("s(x, id, bs = \"fs\", by = g)"),
               "the basis \"fs\" does not allow argument `by`", fixed = TRUE)
  expect_error(parse_additive_terms("s(id, bs = \"fs\")"),
               "needs a numeric predictor and a factor as the last",
               fixed = TRUE)
  expect_error(parse_additive_terms("t2(x, id, bs = \"fs\")"),
               "argument `bs` must be one of the strings", fixed = TRUE)
  expect_error(parse_additive_terms("s(x, id, bs = \"fs\", k = 2)"),
               "argument `k` must be a whole number of at least 3",
               fixed = TRUE)
  # A smooth of the predictor and the factor smooth are allowed together:
  expect_identical(parse_additive_terms(c("s(x)", fs_sb)), c("s(x)", fs_sb))

  st <- split_formula(fml_fs_sb)
  expect_setequal(st, c("1", "s(x)", fs_sb, "x", "z"))
  # The factor smooth covers the main effect of its factor, but not the linear
  # term of its numeric predictor (its slopes are penalized):
  expect_identical(
    smooth_covered_terms(as.formula(paste("y ~ x + id +", fs_sb))), "id"
  )
  # The factor smooth enters after the linear term of its numeric predictor:
  expect_setequal(select_possible_terms_size("1", st, size = 2), c("x", "z"))
  expect_setequal(select_possible_terms_size(c("1", "x"), st, size = 3),
                  c("s(x)", fs_sb, "z"))
  # If the factor is a linear search term, the factor smooth also enters after
  # the factor (which the factor smooth contains):
  st_id <- split_formula(as.formula(paste("y ~ id + x +", fs_sb)))
  expect_setequal(st_id, c("1", "id", fs_sb, "x"))
  expect_identical(select_possible_terms_size(c("1", "x"), st_id, size = 3),
                   "id")
  expect_identical(select_possible_terms_size(c("1", "id"), st_id, size = 3),
                   "x")
  expect_identical(
    select_possible_terms_size(c("1", "x", "id"), st_id, size = 4), fs_sb
  )
  # A factor with a non-syntactic name:
  fs_bt <- "s(x, `my id`, bs = \"fs\")"
  st_bt <- c("1", "`my id`", "x", fs_bt)
  expect_identical(select_possible_terms_size(c("1", "x"), st_bt, size = 3),
                   "`my id`")
  expect_identical(
    select_possible_terms_size(c("1", "x", "`my id`"), st_bt, size = 4),
    fs_bt
  )
})

test_that(paste(
  "the forward search for a non-Gaussian family takes the factor of a factor",
  "smooth before the factor smooth and reaches all terms"
), {
  dat_p <- dat_sb
  eta_p <- eta_draws_sb / 2
  dat_p$y <- as.integer(round(exp(rowMeans(eta_p))))
  refm <- withCallingHandlers(init_refmodel(
    structure(list(), class = "custom_fit_sb"), data = dat_p,
    formula = as.formula(paste("y ~ id + x +", fs_sb)), family = poisson(),
    ref_predfun = function(fit, newdata = NULL) {
      if (!is.null(newdata)) stop("Unexpected `newdata`.")
      eta_p
    },
    extract_model_data = function(object, newdata, wrhs = NULL, orhs = NULL,
                                  extract_y = TRUE) {
      list(y = newdata$y, weights = rep(1, nrow(newdata)),
           offset = rep(0, nrow(newdata)))
    }
  ), warning = function(w) {
    if (grepl("cvrefbuilder", conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
  vs <- suppressWarnings(varsel(refm, nclusters = 1, nclusters_pred = 2,
                                seed = 1, verbose = FALSE))
  rk <- ranking(vs)$fulldata
  expect_identical(vs$nterms_all, 3L)
  expect_true(ranking_is_full(rk, vs$nterms_all))
  expect_lt(match("id", rk), match(fs_sb, rk))
})

test_that(paste(
  "init_refmodel() requires an unordered factor as the last predictor of a",
  "factor smooth and numeric other predictors"
), {
  expect_s3_class(refm_sb(fml_fs_sb), "refmodel")
  expect_error(refm_sb(y ~ s(z, x, bs = "fs")),
               "The factor (the last predictor) `x` of the smooth term",
               fixed = TRUE)
  expect_error(refm_sb(y ~ s(id, g, bs = "fs")),
               "only the last predictor can be a factor", fixed = TRUE)
  refm_c <- refm_sb(y ~ s(x, idc, bs = "fs"))
  expect_identical(refm_c$fetch_data()$idc, factor(dat_sb$idc))
  # The factor must not be in other terms (the predictions for a new level
  # set the level to a known one), apart from its main effect and group-level
  # terms:
  for (fml in list(y ~ s(z, by = id) + s(x, id, bs = "fs"),
                   y ~ z:id + z + s(x, id, bs = "fs"))) {
    expect_error(refm_sb(fml),
                 "must not be a `by` variable or a variable of a",
                 fixed = TRUE, info = paste(deparse(fml), collapse = ""))
  }
  expect_s3_class(refm_sb(y ~ id + z + s(x, id, bs = "fs")), "refmodel")
  expect_s3_class(refm_sb(y ~ z + s(x, id, bs = "fs") + (1 | id)),
                  "refmodel")
})

# The linear predictors of the projection `prj` for `newdata` (one row per
# projected draw):
lp_nd_sb <- function(prj, newdata) {
  lp <- proj_linpred(prj, newdata = newdata, transform = FALSE,
                     integrated = FALSE)$pred
  matrix(lp, nrow(lp))
}

# The linear predictors of the submodel fit `fit` (a `gam` fit or a fit on the
# fixed basis) for `newdata` without the factor smooth:
lp_no_fs_sb <- function(fit, newdata) {
  if (inherits(fit, "gam")) {
    # (The column of the factor smooth is not used, so a known level avoids
    # the warning of predict.gam() about a new level.)
    newdata$id <- factor("a", levels = levels(dat_sb$id))
    tt <- predict(fit, newdata = newdata, type = "terms")
    return(unname(rowSums(tt[, colnames(tt) != "s(x,id)", drop = FALSE]) +
                    attr(tt, "constant")))
  }
  x <- smooth_design_x(fit$design, newdata)
  labs <- vapply(fit$design$smooths, `[[`, character(1), "label")
  cols <- fit$design$idxs[[which(labs == "s(x,id)")]]
  return(unname(drop(x[, -cols, drop = FALSE] %*% coef(fit)[-cols])))
}

test_that(paste(
  "the fits of submodels with a factor smooth give a level that the fit does",
  "not know the contribution 0 of the factor smooth, also in a LOO fold"
), {
  skip_on_cran()
  nd <- dat_new_sb
  nd$id <- factor(c("a", "zz", "b", "zz"), levels = c("a", "b", "c", "zz"))
  dat_l <- dat_sb
  dat_l$id <- factor(as.character(dat_l$id), levels = c("a", "b", "c", "d"))
  dat_l$id[1] <- "d"
  opts_keep <- options("projpred.smooth_fixed_basis")
  on.exit(options(opts_keep), add = TRUE)
  for (fixed in c(FALSE, TRUE)) {
    options(projpred.smooth_fixed_basis = fixed)
    info <- paste("projpred.smooth_fixed_basis:", fixed)
    refm <- refm_sb(fml_fs_sb)
    prj <- suppressWarnings(project(refm, predictor_terms = trms_fs_sb,
                                    ndraws = ndr_sb, verbose = FALSE))
    fit_1 <- prj$outdmin[[1]]
    expect_s3_class(fit_1, if (fixed) "subfit_smooth" else "gam")
    lp <- lp_nd_sb(prj, nd)
    known <- nd$id != "zz"
    expect_true(all(is.finite(lp)), info = info)
    expect_equal(lp[1, !known], lp_no_fs_sb(fit_1, nd[!known, ]),
                 tolerance = 1e-10, info = info)
    # Known levels keep the factor smooth:
    expect_gt(max(abs(lp[1, known] - lp_no_fs_sb(fit_1, nd[known, ]))), 1e-3,
              label = info)
    # The same with one fit (for the mgcv::gam() fits, the draw-wise path of
    # subprd(), because subprd_gam_direct() needs at least two fits):
    expect_equal(unname(drop(subprd(list(fit_1), nd))), lp[1, ],
                 tolerance = 1e-10, info = info)
    if (!fixed) {
      # The gam() fit with the response of the draw, for the known levels:
      expect_equal(lp[1, known],
                   as.vector(predict(fit_1, newdata = nd[known, ])),
                   tolerance = 1e-10, info = info)
    }

    # The observation with weight 0 has the only row of level `d`; its level
    # is not recoded, so it gets the contribution 0 of the factor smooth:
    refm_l <- refm_sb(fml_fs_sb, data = dat_l)
    refm_l$wobs[1] <- 0
    submodl <- suppressWarnings(proj_to_submodl(
      predictor_terms = trms_fs_sb, p_ref = get_refdist(refm_l, ndraws = 2),
      refmodel = refm_l, verbose = FALSE
    ))
    expect_null(attr(submodl$outdmin, "projpred_lost_lvls"))
    nd_new <- dat_l[1, ]
    nd_new$id <- factor("zz")
    expect_true(all(is.finite(refm_l$mu_fun(submodl$outdmin, obs = 1))),
                info = info)
    expect_equal(refm_l$mu_fun(submodl$outdmin, obs = 1),
                 refm_l$mu_fun(submodl$outdmin, newdata = nd_new),
                 tolerance = 1e-10, info = info)
  }
})

# The known warnings of the multilevel projections and of lme4 (for
# withCallingHandlers()):
muffle_known_sb <- function(w) {
  if (grepl(paste("issue #323|can be near zero|might not have converged",
                  "failed to converge|repeated 1-d smooths",
                  "thrown by the current submodel fitter", sep = "|"),
            conditionMessage(w))) {
    invokeRestart("muffleWarning")
  }
}

test_that("GAMM submodels take factor smooths, also with new levels", {
  skip_if_not_installed("gamm4")
  refm <- refm_sb(update(fml_fs_sb, . ~ . + (1 | g)),
                  eta_draws = eta_draws_g_sb)
  opts_keep <- options("projpred.mlvl_fixed_basis")
  on.exit(options(opts_keep), add = TRUE)
  for (shared in c(TRUE, FALSE)) {
    options(projpred.mlvl_fixed_basis = shared)
    info <- paste("projpred.mlvl_fixed_basis:", shared)
    prj <- withCallingHandlers(
      project(refm, predictor_terms = c(trms_fs_sb, "(1 | g)"), ndraws = 2,
              verbose = FALSE),
      warning = muffle_known_sb
    )
    fit_1 <- prj$outdmin[[1]]
    # A factor smooth has several penalty matrices, so the fits are those of
    # gamm4::gamm4() at one theta (see slopes_fixed_setup()):
    expect_s3_class(fit_1, "gamm4")
    if (shared) {
      expect_false(is.null(fit_1$projpred_vc), info = info)
      theta_1 <- lme4::getME(fit_1$mer, "theta")
      for (f in prj$outdmin) {
        expect_identical(lme4::getME(f$mer, "theta"), theta_1, info = info)
      }
      # No covariance matrix for the random parts of the smooth terms:
      expect_identical(vapply(fit_1$projpred_vc, is.null, logical(1)),
                       startsWith(names(fit_1$mer@cnms), "Xr"), info = info)
    } else {
      expect_null(fit_1$projpred_vc, info = info)
    }
    nd <- dat_new_sb
    nd$id <- factor(c("a", "zz", "b", "zz"), levels = c("a", "b", "c", "zz"))
    lp <- lp_nd_sb(prj, nd)
    re_g <- lme4::ranef(fit_1$mer)$g[as.character(nd$g), 1]
    known <- nd$id != "zz"
    expect_equal(lp[1, !known], lp_no_fs_sb(fit_1$gam, nd[!known, ]) +
                   re_g[!known], tolerance = 1e-10, info = info)
    expect_equal(lp[1, known],
                 as.vector(predict(fit_1$gam, newdata = nd[known, ])) +
                   re_g[known], tolerance = 1e-10, info = info)
    # The same from predict.gamm4() (the draw-wise path):
    expect_equal(
      drop(predict(fit_1, newdata = cbind(`(Intercept)` = 1, nd))), lp[1, ],
      tolerance = 1e-10, info = info
    )
  }
})

# Counts the setups of slopes_fixed_setup() in the calling test (the fits at
# one theta ran):
local_slopes_count_sb <- function(env = parent.frame()) {
  cnt <- new.env()
  cnt$n <- 0L
  setup_orig <- slopes_fixed_setup
  local_mocked_bindings(slopes_fixed_setup = function(...) {
    out <- setup_orig(...)
    cnt$n <- cnt$n + !is.null(out)
    out
  }, .env = env)
  cnt
}

# The effects of group `g` (term `(z | g)`) of the gamm4 fit `fit` for
# `newdata`: the conditional modes for known levels, `b_new` (named by the
# coefficients) for the other levels.
re_zg_sb <- function(fit, newdata, b_new) {
  re <- lme4::ranef(fit$mer)$g
  lv <- as.character(newdata$g)
  b <- t(vapply(lv, function(l) {
    if (l %in% rownames(re)) unlist(re[l, c("(Intercept)", "z")]) else
      b_new[c("(Intercept)", "z")]
  }, numeric(2)))
  unname(b[, 1] + b[, 2] * newdata$z)
}

test_that(paste(
  "GAMM submodels with a factor smooth and a group-level slope use the fits",
  "at one theta, also for new levels of the grouping variable and of the",
  "factor"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  refm <- refm_sb(update(fml_fs_sb, . ~ . + (z | g)),
                  eta_draws = eta_draws_g_sb)
  cnt <- local_slopes_count_sb()
  prj <- withCallingHandlers(
    project(refm, predictor_terms = c(trms_fs_sb, "(z | g)"), ndraws = 2,
            verbose = FALSE),
    warning = muffle_known_sb
  )
  expect_identical(cnt$n, 1L)
  fits <- prj$outdmin
  k_g <- match("g", names(fits[[1]]$mer@cnms))
  expect_identical(fits[[1]]$mer@cnms[[k_g]], c("(Intercept)", "z"))
  nd <- dat_new_sb
  nd$id <- factor(c("a", "zz", "b", "zz"), levels = c("a", "b", "c", "zz"))
  nd$g <- factor(c("g0", "gNEW", "g5", "gNEW"),
                 levels = c(levels(dat_sb$g), "gNEW"))
  prd <- withr::with_seed(3, subprd(fits, nd))
  expect_true(all(is.finite(prd)))
  # One draw for the new level `gNEW` in each fit, from the covariance matrix
  # of the fit (see projpred_varcorr()):
  b_new <- withr::with_seed(3, lapply(fits, function(f) {
    setNames(drop(mvtnorm::rmvnorm(1, sigma = f$projpred_vc[[k_g]],
                                   checkSymmetry = FALSE)),
             c("(Intercept)", "z"))
  }))
  known <- nd$id != "zz"
  for (s in seq_along(fits)) {
    f <- fits[[s]]
    lp_fix <- numeric(nrow(nd))
    lp_fix[!known] <- lp_no_fs_sb(f$gam, nd[!known, ])
    lp_fix[known] <- as.vector(predict(f$gam, newdata = nd[known, ]))
    expect_equal(unname(prd[, s]), lp_fix + re_zg_sb(f, nd, b_new[[s]]),
                 tolerance = 1e-10, info = paste("draw", s))
  }
  # as.matrix(): the covariance of the slope and the intercept of g (from
  # the covariance matrix of the fit) and the factor smooth:
  m <- suppressWarnings(as.matrix(prj, nm_scheme = "rstanarm"))
  expect_equal(unname(m[, "Sigma[g:z,(Intercept)]"]),
               vapply(fits, function(f) f$projpred_vc[[k_g]][2, 1],
                      numeric(1)))
  expect_true(any(grepl("x,id", colnames(m), fixed = TRUE)))
})

test_that(paste(
  "GAMM submodels with a `by` smooth and a group-level slope use the fits at",
  "one theta and predict `NA` for a level of the `by` variable that the fit",
  "does not know"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  refm <- refm_sb(y ~ id + s(x, by = id) + z + (z | g),
                  eta_draws = eta_draws_g_sb)
  cnt <- local_slopes_count_sb()
  # Without the factor `id` in the submodel (else model.frame() stops for the
  # new level):
  prj <- withCallingHandlers(
    project(refm, predictor_terms = c("s(x, by = id)", "z", "(z | g)"),
            ndraws = 2, verbose = FALSE),
    warning = muffle_known_sb
  )
  expect_identical(cnt$n, 1L)
  fits <- prj$outdmin
  expect_s3_class(fits[[1]], "gamm4")
  expect_false(is.null(fits[[1]]$projpred_vc))
  # Known levels:
  prd <- subprd(fits, dat_new_sb)
  for (s in seq_along(fits)) {
    f <- fits[[s]]
    expect_equal(unname(prd[, s]),
                 as.vector(predict(f$gam, newdata = dat_new_sb)) +
                   re_zg_sb(f, dat_new_sb, NULL),
                 tolerance = 1e-10, info = paste("draw", s))
  }
  # A level of `id` that the fit does not know:
  nd <- dat_new_sb
  nd$id <- factor(c("a", "d", "b", "d"))
  msgs <- character()
  lp <- withCallingHandlers(
    proj_linpred(prj, newdata = nd, integrated = FALSE)$pred,
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  # (For gamm4 fits, the warning of mgcv::predict.gam().)
  expect_true(any(grepl(paste0("does not know the level\\(s\\) `d` of the|",
                               "levels? .*d.* not in original fit"), msgs)),
              info = paste(msgs, collapse = " || "))
  expect_true(all(is.finite(lp[, c(1, 3)])))
  expect_true(all(is.na(lp[, c(2, 4)])))
})

test_that(paste(
  "in a LOO fold, a GAMM submodel with a factor smooth and a group-level",
  "slope gives the observation with weight 0 and the only case of a level",
  "the contribution 0 of the factor smooth"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  dat_l <- dat_sb
  dat_l$id <- factor(as.character(dat_l$id), levels = c("a", "b", "c", "d"))
  dat_l$id[1] <- "d"
  refm_l <- refm_sb(update(fml_fs_sb, . ~ . + (z | g)), data = dat_l,
                    eta_draws = eta_draws_g_sb)
  refm_l$wobs[1] <- 0
  cnt <- local_slopes_count_sb()
  submodl <- withCallingHandlers(
    proj_to_submodl(predictor_terms = c(trms_fs_sb, "(z | g)"),
                    p_ref = get_refdist(refm_l, ndraws = 2),
                    refmodel = refm_l, verbose = FALSE),
    warning = muffle_known_sb
  )
  expect_identical(cnt$n, 1L)
  expect_null(attr(submodl$outdmin, "projpred_lost_lvls"))
  nd_new <- dat_l[1, ]
  nd_new$id <- factor("zz")
  mu_obs <- refm_l$mu_fun(submodl$outdmin, obs = 1)
  expect_true(all(is.finite(mu_obs)))
  expect_equal(mu_obs, refm_l$mu_fun(submodl$outdmin, newdata = nd_new),
               tolerance = 1e-10)
})

test_that(paste(
  "the fits on the fixed basis with two smooth terms that have the same `by`",
  "variable predict"
), {
  skip_on_cran()
  refm <- refm_sb(y ~ id + s(x, by = id) + s(z, by = id))
  prj <- project(refm, predictor_terms = c("id", "s(x, by = id)",
                                           "s(z, by = id)"),
                 ndraws = ndr_sb, verbose = FALSE)
  fits <- prj$outdmin
  expect_s3_class(fits[[1]], "subfit_smooth")
  # The model matrix of the fit (smooth_design()) and the one for new data
  # (smooth_design_x()) agree:
  dsg <- smooth_design(formula(fits[[1]]), dat_sb)
  rows <- c(1, 5, 9, 14)
  coefs <- do.call(cbind, lapply(fits, coef))
  expect_equal(unname(subprd(fits, dat_sb[rows, ])),
               unname(dsg$x[rows, ] %*% coefs), tolerance = 1e-10)
  expect_true(all(is.finite(lp_new_sb(prj))))
})
