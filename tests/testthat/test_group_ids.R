# Group terms with a brms correlation ID (`(1 |p| g)`), group terms with `||`,
# and several group terms of one grouping factor. These tests run on CRAN: the
# reference model is a custom one (no Stan fit).

# Data with 8 groups of 10 observations, and draws of the linear predictor:
# the fitted values of an lmer() fit plus a small noise.
ids_inputs <- withr::with_seed(4, {
  g <- factor(paste0("g", rep(1:8, each = 10)))
  x <- rnorm(80)
  b0 <- rnorm(8, sd = 0.8)
  b1 <- rnorm(8, sd = 0.5)
  dat <- data.frame(y = 0.5 + 0.7 * x + b0[g] + b1[g] * x +
                      rnorm(80, sd = 0.5),
                    x = x, z = rnorm(80), g = g)
  fit_lmer <- lme4::lmer(y ~ x + (x | g), data = dat)
  eta <- fitted(fit_lmer) + matrix(rnorm(80 * 20, sd = 0.05), 80, 20)
  list(dat = dat, eta = eta)
})

refm_ids <- function(formula, ...) {
  # Without the test setup, a custom reference model without `cvrefbuilder`
  # gives a warning:
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  init_refmodel(list(eta = ids_inputs$eta), data = ids_inputs$dat,
                formula = formula, family = gaussian(),
                ref_predfun = function(fit, newdata = NULL) {
                  stopifnot(is.null(newdata))
                  fit$eta
                },
                dis = rep(0.5, ncol(ids_inputs$eta)), ...)
}

test_that("rm_group_ids() removes the correlation IDs of group terms", {
  fml <- y ~ x + (1 |p| g) + (0 + x |p| g) + (1 | h) + I(m[, 1])
  expect_message(out <- rm_group_ids(fml), "`p`")
  expect_identical(
    out$formula,
    `environment<-`(y ~ x + (1 | g) + (0 + x | g) + (1 | h) + I(m[, 1]),
                    environment(fml))
  )
  expect_identical(out$grp_fctrs_shared_id, "g")
  expect_identical(out$grp_fctrs_some_id, "g")
  expect_silent(out_q <- rm_group_ids(fml, verbose = FALSE))
  expect_identical(out_q, out)

  # No ID: no change and no message.
  fml_noid <- y ~ x + (1 + x | g)
  expect_silent(out_noid <- rm_group_ids(fml_noid))
  expect_identical(out_noid$formula, fml_noid)
  expect_length(out_noid$grp_fctrs_shared_id, 0)

  # One-sided formula, a two-column response and an offset:
  expect_identical(rm_group_ids(~ (1 |p| g), verbose = FALSE)$formula,
                   `environment<-`(~ (1 | g), environment(fml)))
  fml_cb <- cbind(s, f) ~ x + (x |q| g) + offset(o)
  expect_identical(
    rm_group_ids(fml_cb, verbose = FALSE)$formula,
    `environment<-`(cbind(s, f) ~ x + (x | g) + offset(o), environment(fml))
  )

  # A `|` inside another call does not change:
  fml_or <- y ~ I(a | b | c) + (1 | g)
  expect_silent(out_or <- rm_group_ids(fml_or))
  expect_identical(out_or$formula, fml_or)

  # A non-syntactic grouping factor name: the same text as in the term labels
  # of terms(), so that grp_fctrs_multi() and rm_group_ids() agree:
  out_bt <- rm_group_ids(y ~ (1 |p| `my g`) + (0 + x |p| `my g`),
                         verbose = FALSE)
  expect_identical(out_bt$grp_fctrs_shared_id, "`my g`")
  expect_identical(
    grp_fctrs_multi(attr(terms(out_bt$formula), "term.labels")),
    "`my g`"
  )

  # Terms of one grouping factor with other IDs or without an ID:
  fml_mix <- y ~ (1 |p| g) + (0 + x | g) + (1 |p| h) + (0 + x |q| h)
  out_mix <- rm_group_ids(fml_mix, verbose = FALSE)
  expect_length(out_mix$grp_fctrs_shared_id, 0)
  expect_length(out_mix$grp_fctrs_some_id, 0)
  # An ID on two of three terms: these two terms are correlated.
  out_some <- rm_group_ids(y ~ (1 |p| g) + (0 + x |p| g) + (0 + z | g),
                           verbose = FALSE)
  expect_length(out_some$grp_fctrs_shared_id, 0)
  expect_identical(out_some$grp_fctrs_some_id, "g")
})

test_that("extract_terms_response() gives informative errors", {
  expect_error(extract_terms_response(y ~ x + (1 |p| g)),
               "more than one `|`", fixed = TRUE)
  expect_error(extract_terms_response(y ~ x + (1 || p || g)),
               "more than one `|`", fixed = TRUE)
  expect_error(extract_terms_response(y ~ x + (1 | g) + (0 + x || g)),
               "`||` for the same grouping factor (`g`)", fixed = TRUE)
  expect_identical(
    extract_terms_response(y ~ x + (x || g) + (1 | h))$group_terms,
    c("x || g", "1 | h")
  )
})

test_that("the term strings keep `||`", {
  # One `||` term and one `|` term per grouping factor:
  expect_identical(flatten_group_terms(c("1 || g", "1 | h", "0 + x || g")),
                   c("(x || g)", "(1 | h)"))
  expect_identical(flatten_group_terms("1 || g"), "(1 || g)")
  expect_identical(flatten_group_terms(c("0 + x || g", "0 + z || g")),
                   "(0 + x + z || g)")
  expect_identical(flatten_group_terms(c("x || g", "0 + z || g", "0 + x || g")),
                   "(x + z || g)")
  # `|` terms: the merged term has an intercept if a part has one.
  expect_identical(flatten_group_terms(c("1 | g", "0 + x | g")), "(x | g)")
  expect_identical(flatten_group_terms(c("x | g", "0 + z | g")),
                   "(x + z | g)")
  expect_identical(flatten_group_terms(c("0 + x | g", "0 + z | g")),
                   "(0 + x + z | g)")

  # The search terms: a slope does not need the group-level intercept.
  fml <- y ~ x + z + (x + z || g)
  st <- split_formula(fml, data = ids_inputs$dat)
  expect_setequal(st, c("1", "(1 || g)", "x + (0 + x || g)",
                        "z + (0 + z || g)", "x", "z"))
  expect_setequal(
    unlist(split_group_term("x + z || g", add_lower_terms = FALSE)),
    c("(1 || g)", "(0 + x || g)", "(0 + z || g)")
  )
  expect_setequal(split_formula(y ~ x + (0 + x || g), data = ids_inputs$dat),
                  c("1", "x + (0 + x || g)", "x"))

  # The sizes: the group-level intercept counts only if the term has one.
  expect_identical(count_terms_in_formula(fml), 6L)
  expect_identical(count_terms_chosen("(1 || g)"), 2L)
  expect_identical(count_terms_chosen("x + (0 + x || g)"), 3L)
  expect_identical(count_terms_chosen(c("(1 || g)", "x + (0 + x || g)")), 4L)
  expect_identical(count_terms_chosen("x + (0 + x | g)"), 3L)
  expect_identical(count_terms_chosen("x + (x | g)"), 4L)

  # The candidates after a slope term: the chosen group term is not a
  # candidate again.
  chosen <- "x + (0 + x || g)"
  st <- setdiff(st, "1")
  expect_identical(select_possible_terms_size(chosen, st, size = 4),
                   c("(1 || g)", "z"))
  expect_identical(select_possible_terms_size(chosen, st, size = 5),
                   "z + (0 + z || g)")
  expect_identical(
    select_possible_terms_size(c(chosen, "(1 || g)"), st, size = 6),
    "z + (0 + z || g)"
  )
  st_ni <- setdiff(
    split_formula(y ~ x + z + (0 + x + z | g), data = ids_inputs$dat), "1"
  )
  chosen_ni <- "x + (0 + x | g)"
  expect_identical(select_possible_terms_size(chosen_ni, st_ni, size = 4), "z")
  expect_identical(select_possible_terms_size(chosen_ni, st_ni, size = 5),
                   "z + (0 + z | g)")
  expect_null(select_possible_terms_size(chosen_ni, st_ni, size = 6))
})

test_that("expand_dbl_bars() gives one `|` term per term of a `||` term", {
  dprs <- function(fml) paste(deparse(fml), collapse = " ")
  expect_identical(
    dprs(expand_dbl_bars(y ~ x + (x + z || g) + (1 | h))),
    "y ~ x + (1 | g) + (0 + x | g) + (0 + z | g) + (1 | h)"
  )
  expect_identical(dprs(expand_dbl_bars(y ~ x + (1 || g))),
                   "y ~ x + (1 | g)")
  expect_identical(dprs(expand_dbl_bars(y ~ x + (0 + x || g))),
                   "y ~ x + (0 + x | g)")
  expect_identical(dprs(expand_dbl_bars(cbind(s, f) ~ (x:z || g))),
                   "cbind(s, f) ~ (1 | g) + (0 + x:z | g)")
  expect_setequal(
    labels(terms(expand_dbl_bars(y ~ x + (x || g) + offset(o)))),
    c("x", "1 | g", "0 + x | g")
  )
  expect_true(grepl("offset(o)", dprs(expand_dbl_bars(y ~ (x || g) + offset(o))),
                    fixed = TRUE))
  # No `||`: no change.
  fml <- y ~ x + (x | g) + I(a || b)
  expect_identical(expand_dbl_bars(fml), fml)
  # The environment stays:
  env <- new.env()
  fml_env <- `environment<-`(y ~ (x || g), env)
  expect_identical(environment(expand_dbl_bars(fml_env)), env)
})

test_that(paste(
  "norm_group_bars() writes uncorrelated terms of one grouping factor as one",
  "`||` term"
), {
  grp_of <- function(fml) extract_terms_response(fml)$group_terms
  expect_identical(grp_of(norm_group_bars(y ~ x + (1 | g) + (0 + x | g))),
                   "x || g")
  expect_setequal(
    grp_of(norm_group_bars(y ~ (0 + z | g) + (1 | h) + (0 + x | g))),
    c("0 + z + x || g", "1 | h")
  )
  # A `||` term next to `|` terms with one group-level effect each:
  expect_identical(grp_of(norm_group_bars(y ~ (1 + x || g) + (0 + z | g))),
                   "x + z || g")
  # No change: a term with more than one group-level effect (also next to a
  # `||` term), one term per grouping factor, and correlated terms.
  for (fml in list(y ~ x + (x | g) + (0 + z | g),
                   y ~ x + (1 | g) + (0 + x + z | g),
                   y ~ x + (x | g) + (1 | h),
                   y ~ x + (x || g),
                   y ~ x + (x || g) + (1 + z | g))) {
    expect_identical(norm_group_bars(fml), fml, info = deparse(fml))
  }
  fml_id <- y ~ x + (1 | g) + (0 + x | g)
  expect_identical(norm_group_bars(fml_id, grp_fctrs_corr = "g"), fml_id)
})

test_that(paste(
  "check_dbl_bars_brms() stops for a `||` term with more than one coefficient",
  "in a term of its left-hand side"
), {
  dat_f <- ids_inputs$dat
  dat_f$f <- factor(rep(c("a", "b"), 40))
  expect_silent(check_dbl_bars_brms(y ~ x + (1 + x + x:z || g), dat_f))
  expect_silent(check_dbl_bars_brms(y ~ x + (1 + f | g), dat_f))
  expect_error(check_dbl_bars_brms(y ~ x + (1 + f || g), dat_f),
               "the term `f` has more than one coefficient", fixed = TRUE)
  expect_error(check_dbl_bars_brms(y ~ x + (0 + x:f || g), dat_f),
               "the term `x:f` has more than one coefficient", fixed = TRUE)
})

test_that(paste(
  "init_refmodel() removes the correlation ID with a message, and project()",
  "works"
), {
  expect_message(refm <- refm_ids(y ~ x + (1 + x |p| g)),
                 "correlation ID(s) `p`", fixed = TRUE)
  fml_txt <- paste(deparse(refm$formula), collapse = " ")
  expect_true(grepl("(1 + x | g)", fml_txt, fixed = TRUE), info = fml_txt)
  # No message for the fold-wise reference models:
  expect_no_message(refm_ids(y ~ x + (1 + x |p| g),
                             called_from_cvrefbuilder = TRUE))
  prj <- project(refm, predictor_terms = c("x", "(x | g)"), nclusters = 2,
                 verbose = FALSE)
  expect_s4_class(prj$outdmin[[1]], "lmerMod")
  expect_identical(names(lme4::VarCorr(prj$outdmin[[1]])), "g")
})

test_that(paste(
  "init_refmodel() keeps a `||` group term and uses uncorrelated group terms",
  "of one grouping factor as one `||` term"
), {
  grp_of <- function(refm) extract_terms_response(refm$formula)$group_terms
  expect_no_warning(refm <- refm_ids(y ~ x + (x || g)))
  expect_identical(grp_of(refm), "x || g")
  expect_no_warning(refm_s <- refm_ids(y ~ x + (1 | g) + (0 + x | g)))
  expect_identical(grp_of(refm_s), "x || g")
  # Terms with different IDs (or one without an ID) are uncorrelated in brms:
  expect_no_warning(expect_message(
    refm_p <- refm_ids(y ~ x + (1 |p| g) + (0 + x | g)), "`p`"
  ))
  expect_identical(grp_of(refm_p), "x || g")
  # Terms with the same ID are correlated in brms:
  expect_no_warning(expect_message(
    refm_pp <- refm_ids(y ~ x + (1 |p| g) + (0 + x |p| g)), "`p`"
  ))
  expect_setequal(grp_of(refm_pp), c("1 | g", "0 + x | g"))
  expect_no_warning(refm_ids(y ~ x + (1 + x | g)))
  # A `||` term next to a `|` term with one group-level effect:
  expect_no_warning(refm_m <- refm_ids(y ~ x + z + (x || g) + (0 + z | g)))
  expect_identical(grp_of(refm_m), "x + z || g")
})

test_that(paste(
  "init_refmodel() warns if a grouping factor has more than one group term",
  "and one of them has more than one group-level effect"
), {
  wrn <- "more than one group term for the grouping factor(s) `g`"
  expect_warning(refm_ids(y ~ x + z + (x | g) + (0 + z | g)), wrn,
                 fixed = TRUE)
  expect_no_warning(refm_ids(y ~ x + z + (x | g) + (0 + z | g),
                             called_from_cvrefbuilder = TRUE))
  # Two of three terms have the same ID, so they are correlated, and `||`
  # cannot express the terms:
  expect_warning(
    expect_message(
      refm_some <- refm_ids(
        y ~ x + z + (1 |p| g) + (0 + x |p| g) + (0 + z | g)
      ),
      "`p`"
    ),
    wrn, fixed = TRUE
  )
  expect_setequal(extract_terms_response(refm_some$formula)$group_terms,
                  c("1 | g", "0 + x | g", "0 + z | g"))
})

test_that(paste(
  "project() and varsel() give submodels with uncorrelated group-level",
  "effects for a `||` group term"
), {
  refm <- refm_ids(y ~ x + (x || g))
  prj <- project(refm, predictor_terms = c("x", "(1 || g)", "(0 + x || g)"),
                 ndraws = 3, verbose = FALSE)
  fit <- prj$outdmin[[1]]
  expect_s4_class(fit, "lmerMod")
  # Two terms of g with one group-level effect each, so no correlation:
  expect_identical(fit@cnms, list(g = "(Intercept)", g = "x"))
  expect_length(lme4::getME(fit, "theta"), 2)
  fml_txt <- paste(deparse(formula(prj)), collapse = " ")
  expect_true(grepl("(x || g)", fml_txt, fixed = TRUE), info = fml_txt)

  # The names of the projected draws have the grouping factor of each term:
  nms_rs <- colnames(as.matrix(prj, nm_scheme = "rstanarm"))
  expect_true(all(c("Sigma[g:(Intercept),(Intercept)]", "Sigma[g:x,x]",
                    "b[(Intercept) g:g1]", "b[x g:g1]") %in% nms_rs),
              info = paste(nms_rs, collapse = "; "))
  expect_false("Sigma[g:x,(Intercept)]" %in% nms_rs)
  expect_identical(anyDuplicated(nms_rs), 0L)
  expect_identical(sum(grepl("^b\\[", nms_rs)), 16L)
  nms_br <- colnames(as.matrix(prj, nm_scheme = "brms"))
  expect_true(all(c("sd_g__Intercept", "sd_g__x", "r_g[g1,Intercept]",
                    "r_g[g1,x]") %in% nms_br),
              info = paste(nms_br, collapse = "; "))
  expect_false(any(grepl("^cor_", nms_br)))
  expect_identical(anyDuplicated(nms_br), 0L)

  # A group-level slope without the group-level intercept:
  prj_s <- project(refm, predictor_terms = c("x", "(0 + x || g)"),
                   ndraws = 3, verbose = FALSE)
  expect_identical(prj_s$outdmin[[1]]@cnms, list(g = "x"))

  # The search has the group-level intercept and the slope as separate terms:
  vs <- varsel(refm, nclusters = 2, nclusters_pred = 2, verbose = FALSE,
               seed = 1)
  rk <- ranking(vs)[["fulldata"]]
  rk_grp <- grep("|", rk, fixed = TRUE, value = TRUE)
  expect_length(rk, 3)
  expect_length(rk_grp, 2)
  expect_true(all(is_dbl_bar(rk_grp)), info = paste(rk, collapse = "; "))
})

test_that(paste(
  "project() gives uncorrelated group-level effects for a `||` group term of",
  "a binomial reference model"
), {
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  dat <- ids_inputs$dat
  dat$yb <- as.integer(dat$y > median(dat$y))
  # (A multilevel binomial reference model gives a warning about the projected
  # group-level SDs.)
  refm <- suppressWarnings(init_refmodel(
    list(eta = ids_inputs$eta), data = dat, formula = yb ~ x + (x || g),
    family = binomial(),
    ref_predfun = function(fit, newdata = NULL) {
      stopifnot(is.null(newdata))
      fit$eta
    }
  ))
  prj <- suppressWarnings(project(
    refm, predictor_terms = c("x", "(1 || g)", "(0 + x || g)"), ndraws = 2,
    verbose = FALSE
  ))
  fit <- prj$outdmin[[1]]
  expect_s4_class(fit, "glmerMod")
  expect_identical(fit@cnms, list(g = "(Intercept)", g = "x"))
  nms_br <- colnames(suppressWarnings(as.matrix(prj, nm_scheme = "brms")))
  expect_true(all(c("sd_g__Intercept", "sd_g__x", "r_g[g1,x]") %in% nms_br),
              info = paste(nms_br, collapse = "; "))
  expect_false(any(grepl("^cor_", nms_br)))
  # The workaround of the option `projpred.PQL` for several group terms does
  # not fit two terms of one grouping factor:
  withr::local_options(projpred.PQL = TRUE)
  expect_error(
    suppressWarnings(project(
      refm, predictor_terms = c("x", "(1 || g)", "(0 + x || g)"), ndraws = 2,
      verbose = FALSE
    )),
    "does not support several group terms of one grouping factor"
  )
})
