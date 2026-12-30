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
  dprs <- function(fml) {
    paste(deparse(fml, width.cutoff = 500L), collapse = " ")
  }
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
  expect_true(grepl("offset(o)",
                    dprs(expand_dbl_bars(y ~ (x || g) + offset(o))),
                    fixed = TRUE))
  # The indicator columns of a factor (see dbl_bar_dummies_brms()) follow the
  # term as written:
  ind <- paste0('as.numeric(f == "', c("a", "b", "c"), '")')
  dmms <- list(`f || g` = list(full = ind, contr = ind[-1], ref_full = FALSE))
  expect_identical(
    dprs(expand_dbl_bars(y ~ x + (f + x || g), dummies = dmms)),
    paste('y ~ x + (1 | g) + (0 + as.numeric(f == "b") | g) +',
          '(0 + as.numeric(f == "c") | g) + (0 + x | g)')
  )
  expect_identical(
    dprs(expand_dbl_bars(y ~ x + (0 + x + f || g), dummies = dmms)),
    paste('y ~ x + (0 + x | g) + (0 + as.numeric(f == "a") | g) +',
          '(0 + as.numeric(f == "b") | g) + (0 + as.numeric(f == "c") | g)')
  )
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
  # Only `||` terms of one grouping factor:
  expect_identical(grp_of(norm_group_bars(y ~ x + (1 || g) + (0 + x || g))),
                   "x || g")
  expect_setequal(
    grp_of(norm_group_bars(y ~ (0 + z || g) + (1 | h) + (0 + x || g))),
    c("0 + z + x || g", "1 | h")
  )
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
  # With data (brms): a `|` term with a factor has more than one column, so it
  # does not become a part of a `||` term (brms would code the factor
  # differently there):
  dat_f <- data.frame(x = 1:6, f = factor(rep(c("a", "b", "c"), 2)),
                      g = rep(1:2, 3))
  fml_f <- y ~ x + (1 | g) + (0 + f | g)
  expect_identical(norm_group_bars(fml_f, data = dat_f), fml_f)
  expect_identical(grp_of(norm_group_bars(fml_f)), "f || g")
  expect_identical(grp_of(norm_group_bars(fml_id, data = dat_f)), "x || g")
})

test_that(paste(
  "dbl_bar_dummies_brms() gives the indicator columns of the factors in `||`",
  "group terms"
), {
  dat_f <- ids_inputs$dat
  dat_f$f <- factor(rep(c("a", "b", "c"), length.out = 80))
  dat_f$ch <- rep(c("u", "v"), 40)
  dat_f$fo <- factor(dat_f$f, ordered = TRUE)
  # No factor in a `||` term:
  expect_identical(dbl_bar_dummies_brms(y ~ x + (1 + x + x:z || g), dat_f),
                   list())
  expect_identical(dbl_bar_dummies_brms(y ~ x + (1 + f | g), dat_f), list())
  ind_f <- paste0('as.numeric(f == "', c("a", "b", "c"), '")')
  ind_ch <- paste0('as.numeric(ch == "', c("u", "v"), '")')
  # With the intercept, the first level has no column in the reference model:
  expect_identical(
    dbl_bar_dummies_brms(y ~ x + (1 + f + x || g), dat_f),
    list(`f || g` = list(full = ind_f, contr = ind_f[-1], ref_full = FALSE))
  )
  # Without the intercept, all levels of the first factor have a column:
  expect_identical(
    dbl_bar_dummies_brms(y ~ (0 + f + ch || g), dat_f),
    list(`f || g` = list(full = ind_f, contr = ind_f[-1], ref_full = TRUE),
         `ch || g` = list(full = ind_ch, contr = ind_ch[-1],
                          ref_full = FALSE))
  )
  # Sum contrasts: no indicator columns for the contrasts, which only a term
  # with the intercept uses:
  dat_s <- dat_f
  contrasts(dat_s$f) <- "contr.sum"
  expect_identical(
    dbl_bar_dummies_brms(y ~ (0 + f || g), dat_s),
    list(`f || g` = list(full = ind_f, contr = NULL, ref_full = TRUE))
  )
  expect_error(dbl_bar_dummies_brms(y ~ (1 + f || g), dat_s),
               "the term `f` has more than one coefficient", fixed = TRUE)
  # Columns that are not indicators of levels, and an interaction:
  expect_error(dbl_bar_dummies_brms(y ~ x + (1 + fo || g), dat_f),
               "the term `fo` has more than one coefficient", fixed = TRUE)
  expect_error(dbl_bar_dummies_brms(y ~ x + (0 + x:f || g), dat_f),
               "the term `x:f` has more than one coefficient", fixed = TRUE)
  # An expression that gives a factor with two levels has one column next to
  # the intercept, but it is not one group-level effect in the submodel fits:
  expect_error(dbl_bar_dummies_brms(y ~ x + (1 + factor(ch) || g), dat_f),
               "the term `factor(ch)` has more than one coefficient",
               fixed = TRUE)
  expect_error(dbl_bar_dummies_brms(y ~ x + (1 + I(x > 0) || g), dat_f),
               "the term `I(x > 0)` has more than one coefficient",
               fixed = TRUE)
  # A logical variable, and a term with one column:
  dat_f$l <- dat_f$x > 0
  expect_identical(
    dbl_bar_dummies_brms(y ~ (1 + l + I(x^2) || g), dat_f),
    list(`l || g` = list(full = c('as.numeric(l == "FALSE")',
                                  'as.numeric(l == "TRUE")'),
                         contr = 'as.numeric(l == "TRUE")', ref_full = FALSE))
  )

  # The coefficient names of the indicator columns:
  expect_identical(
    dummy_coef_nms(c("(Intercept)", 'as.numeric(f == "b")', "x",
                     'as.numeric(f == "a\\"b")', "as.numeric(x)")),
    c("(Intercept)", "fb", "x", 'fa"b', "as.numeric(x)")
  )

  # A merge of two `||` terms of one grouping factor would remove the column
  # of the first level of a factor, so the terms stay apart:
  grp_of <- function(fml) extract_terms_response(fml)$group_terms
  grp_exp <- function(fml) {
    d <- dbl_bar_dummies_brms(fml, dat_f)
    fml_n <- norm_group_bars(fml, dummies = d)
    list(norm = grp_of(fml_n), fit = grp_of(expand_dbl_bars(fml_n, d)))
  }
  ind_terms <- paste0("0 + ", ind_f, " | g")
  ge <- grp_exp(y ~ x + (1 || g) + (0 + f || g))
  expect_setequal(ge$norm, c("1 || g", "0 + f || g"))
  expect_setequal(ge$fit, c("1 | g", ind_terms))
  ge <- grp_exp(y ~ x + (0 + f || g) + (1 + x || g))
  expect_setequal(ge$norm, c("0 + f || g", "1 + x || g"))
  expect_setequal(ge$fit, c("1 | g", ind_terms, "0 + x | g"))
  # A `|` term with the intercept only becomes a `||` term:
  expect_setequal(grp_exp(y ~ (1 | g) + (0 + f || g))$norm,
                  c("1 || g", "0 + f || g"))
  # A merge that keeps the columns:
  expect_identical(grp_exp(y ~ (1 + f || g) + (0 + x || g))$norm,
                   "f + x || g")
})

test_that(paste(
  "flatten_group_terms() merges the `||` terms of a submodel only where the",
  "columns of a factor stay those of its part or of the reference model"
), {
  dat_f <- ids_inputs$dat
  dat_f$f <- factor(rep(c("a", "b", "c"), length.out = 80))
  dat_f$h <- factor(rep(c("u", "v"), 40))
  flat <- function(fml_ref, trms) {
    flatten_group_terms(trms, dummies = dbl_bar_dummies_brms(fml_ref, dat_f))
  }
  # The intercept and a factor of the reference term are merged in any order:
  fml_a <- y ~ (1 + f || g)
  expect_identical(flat(fml_a, c("1 || g", "0 + f || g")), "(f || g)")
  expect_identical(flat(fml_a, c("0 + f || g", "1 || g")), "(f || g)")
  # A factor without the intercept has the columns of all levels:
  expect_identical(flat(fml_a, "0 + f || g"), "(0 + f || g)")
  expect_identical(flat(fml_a, c("0 + f || g", "0 + x || g")),
                   "(0 + f + x || g)")
  # Separate terms in the reference model:
  fml_b <- y ~ (1 || g) + (0 + f || g)
  expect_identical(flat(fml_b, c("1 || g", "0 + f || g")),
                   c("(1 || g)", "(0 + f || g)"))
  # A factor with the columns of all levels in the reference model comes
  # first, in any order of the parts:
  fml_c <- y ~ (1 + f || g) + (0 + h || g)
  d_c <- dbl_bar_dummies_brms(fml_c, dat_f)
  fit_c <- c("1 | g", paste0("0 + ", d_c[["f || g"]]$contr, " | g"),
             paste0("0 + ", d_c[["h || g"]]$full, " | g"))
  for (trms in list(c("1 || g", "0 + f || g", "0 + h || g"),
                    c("0 + h || g", "0 + f || g", "1 || g"))) {
    fml_s <- make_formula(flat(fml_c, trms), formula = y ~ 1)
    expect_setequal(
      extract_terms_response(expand_dbl_bars(fml_s, d_c))$group_terms, fit_c
    )
  }
  fml_d <- y ~ (0 + f + h || g)
  expect_identical(flat(fml_d, c("0 + h || g", "0 + f || g")),
                   "(0 + f + h || g)")
  # The factors have the order of the reference model, so the columns do not
  # depend on the order of the parts:
  fml_e <- y ~ (1 + f + h || g)
  expect_identical(flat(fml_e, c("0 + f || g", "0 + h || g")),
                   "(0 + f + h || g)")
  expect_identical(flat(fml_e, c("0 + h || g", "0 + f || g")),
                   "(0 + f + h || g)")
  # Without factors of `dummies`, all `||` terms are merged:
  expect_identical(flat(fml_b, c("1 || g", "0 + x || g")), "(x || g)")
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
  expect_no_warning(refm_d <- refm_ids(y ~ x + (1 || g) + (0 + x || g)))
  expect_identical(grp_of(refm_d), "x || g")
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
  skip_on_cran()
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
  skip_on_cran()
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

test_that(paste(
  "a factor in a `||` group term of a brms reference model gets one",
  "uncorrelated group-level effect per coefficient"
), {
  skip_on_cran()
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  dat_f <- ids_inputs$dat
  dat_f$f <- factor(rep(c("a", "b"), 40))
  # init_refmodel() needs only the class of a brms fit here:
  refm <- init_refmodel(
    structure(list(eta = ids_inputs$eta), class = "brmsfit"), data = dat_f,
    formula = y ~ f + (1 + f || g), family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      stopifnot(is.null(newdata))
      fit[["eta"]]
    },
    dis = rep(0.5, ncol(ids_inputs$eta))
  )
  expect_identical(
    refm$dbl_bar_dummies,
    list(`f || g` = list(full = c('as.numeric(f == "a")',
                                  'as.numeric(f == "b")'),
                         contr = 'as.numeric(f == "b")', ref_full = FALSE))
  )
  expect_identical(extract_terms_response(refm$formula)$group_terms,
                   "1 + f || g")
  prj <- project(refm, predictor_terms = c("f", "(1 || g)", "(0 + f || g)"),
                 ndraws = 3, verbose = FALSE)
  fit <- prj$outdmin[[1]]
  # brms has the coefficients `Intercept` and `fb`, without a correlation:
  expect_identical(fit@cnms,
                   list(g = "(Intercept)", g = 'as.numeric(f == "b")'))
  nms_br <- colnames(as.matrix(prj, nm_scheme = "brms"))
  expect_true(all(c("sd_g__Intercept", "sd_g__fb", "r_g[g1,Intercept]",
                    "r_g[g1,fb]") %in% nms_br),
              info = paste(nms_br, collapse = "; "))
  expect_false(any(grepl("as.numeric", nms_br, fixed = TRUE)))
  expect_false(any(grepl("^cor_", nms_br)))
  # Without the group-level intercept, the factor has the columns of all
  # levels, as brms codes `formula(prj_f)`:
  prj_f <- project(refm, predictor_terms = c("f", "(0 + f || g)"),
                   ndraws = 3, verbose = FALSE)
  expect_identical(prj_f$outdmin[[1]]@cnms,
                   list(g = 'as.numeric(f == "a")', g = 'as.numeric(f == "b")'))
  expect_identical(extract_terms_response(formula(prj_f))$group_terms,
                   "0 + f || g")
  expect_true(all(c("sd_g__fa", "sd_g__fb") %in%
                    colnames(as.matrix(prj_f, nm_scheme = "brms"))))
  # Separate terms in the reference model stay separate (a merge would remove
  # the column of the first level):
  expect_no_warning(refm_s <- init_refmodel(
    structure(list(eta = ids_inputs$eta), class = "brmsfit"), data = dat_f,
    formula = y ~ f + (1 || g) + (0 + f || g), family = gaussian(),
    ref_predfun = function(fit, newdata = NULL) {
      stopifnot(is.null(newdata))
      fit[["eta"]]
    },
    dis = rep(0.5, ncol(ids_inputs$eta))
  ))
  prj_s <- project(refm_s,
                   predictor_terms = c("f", "(1 || g)", "(0 + f || g)"),
                   ndraws = 3, verbose = FALSE)
  expect_setequal(extract_terms_response(formula(prj_s))$group_terms,
                  c("1 || g", "0 + f || g"))
  expect_setequal(unlist(prj_s$outdmin[[1]]@cnms),
                  c("(Intercept)", 'as.numeric(f == "a")',
                    'as.numeric(f == "b")'))
  # Search terms with other columns than the reference model do not give the
  # reference model at the full size:
  withr::local_options(projpred.full_size_ref = TRUE,
                       projpred.mlvl_proj_ref_new = FALSE)
  expect_true(full_size_ref_ok(
    refm_s, c("f", "(1 || g)", "f + (0 + f || g)"), FALSE
  ))
  expect_false(full_size_ref_ok(refm_s, c("f", "(1 + f || g)"), FALSE))
  # A `|` term with a factor stays a `|` term (brms would code `(f || g)` with
  # other columns), with the warning about correlations:
  expect_warning(
    refm_b <- init_refmodel(
      structure(list(eta = ids_inputs$eta), class = "brmsfit"), data = dat_f,
      formula = y ~ f + (1 | g) + (0 + f | g), family = gaussian(),
      ref_predfun = function(fit, newdata = NULL) {
        stopifnot(is.null(newdata))
        fit[["eta"]]
      },
      dis = rep(0.5, ncol(ids_inputs$eta))
    ),
    "more than one group term for the grouping factor(s) `g`", fixed = TRUE
  )
  expect_setequal(extract_terms_response(refm_b$formula)$group_terms,
                  c("1 | g", "0 + f | g"))
  # The submodel merges these terms, and its formula describes the fit:
  prj_b <- project(refm_b, predictor_terms = c("f", "(1 | g)", "(0 + f | g)"),
                   ndraws = 3, verbose = FALSE)
  expect_identical(extract_terms_response(formula(prj_b))$group_terms, "f | g")
  expect_identical(unlist(prj_b$outdmin[[1]]@cnms, use.names = FALSE),
                   c("(Intercept)", "fb"))
  # Other reference models keep the lme4 meaning (the columns of a factor
  # stay one term):
  expect_null(refm_ids(y ~ x + (x || g))$dbl_bar_dummies)

  # Predictions for new data: rows of the training data, with another order
  # of the factor levels, give the predictions of the training data.
  idx <- c(1, 2, 11, 12)
  nd <- dat_f[idx, ]
  nd$f <- factor(as.character(nd$f), levels = c("b", "a"))
  pl_trn <- proj_linpred(prj)
  pl_nd <- proj_linpred(prj, newdata = nd)
  expect_equal(unname(pl_nd$pred), unname(pl_trn$pred[, idx, drop = FALSE]),
               tolerance = 1e-10)
  # A value of the factor that the reference data do not have stops if the
  # submodel has the group-level effects of the factor levels:
  nd_new <- nd
  nd_new$f <- factor(c("a", "b", "c", "a"))
  prj_grp <- project(refm, predictor_terms = c("(1 || g)", "(0 + f || g)"),
                     ndraws = 3, verbose = FALSE)
  expect_error(proj_linpred(prj_grp, newdata = nd_new),
               "have the value(s) `c` of `f`", fixed = TRUE)
  expect_identical(dim(proj_linpred(prj_grp, newdata = nd)$pred), c(3L, 4L))
  # A submodel without these group-level effects does not use the factor:
  prj_int <- project(refm, predictor_terms = "(1 || g)", ndraws = 3,
                     verbose = FALSE)
  expect_identical(dim(proj_linpred(prj_int, newdata = nd_new)$pred),
                   c(3L, 4L))
})

test_that(paste(
  "check_dbl_bar_levels() stops only for a new value of a factor whose",
  "indicator columns the submodel fits have"
), {
  dummies <- list(`f || g` = list(
    full = c('as.numeric(f == "a")', 'as.numeric(f == "b")'),
    contr = 'as.numeric(f == "b")', ref_full = FALSE
  ))
  dat <- data.frame(f = c("a", "b"), x = 1:2)
  nd_new <- data.frame(f = c("a", "c"), x = 1:2)
  fit_f <- structure(list(), class = "fit_tst")
  local_mocked_bindings(fit_grp_cnms = function(fit) {
    if (inherits(fit, "fit_tst")) {
      return(c("(Intercept)", 'as.numeric(f == "b")'))
    }
    return("(Intercept)")
  })
  expect_error(check_dbl_bar_levels(list(fit_f), nd_new, dat, dummies),
               "have the value(s) `c` of `f`", fixed = TRUE)
  # At most 5 values in the message:
  nd_many <- data.frame(f = letters[3:9], x = 1)
  expect_error(check_dbl_bar_levels(list(fit_f), nd_many, dat, dummies),
               "`c`, `d`, `e`, `f`, `g`, ... of `f`", fixed = TRUE)
  # No stop: known values, a fit without the indicator column, new data
  # without the factor, and a reference model without indicator columns.
  expect_silent(check_dbl_bar_levels(list(fit_f), dat[2:1, ], dat, dummies))
  expect_silent(check_dbl_bar_levels(list(list()), nd_new, dat, dummies))
  expect_silent(check_dbl_bar_levels(list(fit_f), nd_new["x"], dat, dummies))
  expect_silent(check_dbl_bar_levels(list(fit_f), nd_new, dat, NULL))
})

test_that(paste(
  "project() gives uncorrelated group-level effects for a `||` group term of",
  "a cumulative reference model, and predicts for a new group level"
), {
  skip_on_cran()
  withr::local_options(projpred.warn_cvrefbuilder_NULL = FALSE)
  n_draws <- 6
  inp <- withr::with_seed(11, {
    dat <- data.frame(x = rnorm(120),
                      g = factor(paste0("g", rep(1:8, each = 15))))
    b0 <- rnorm(8, sd = 0.8)
    b1 <- rnorm(8, sd = 0.6)
    eta <- 0.7 * dat$x + b0[dat$g] + b1[dat$g] * dat$x
    dat$y <- cut(eta + rlogis(120), c(-Inf, -0.8, 0.2, 1.1, Inf),
                 labels = paste0("c", 1:4), ordered_result = TRUE)
    list(dat = dat,
         eta = eta + matrix(rnorm(120 * n_draws, sd = 0.1), 120, n_draws))
  })
  thres <- c(-0.8, 0.2, 1.1)
  # An S x N x C_lat array of the thresholds minus the linear predictor:
  ref_predfun <- function(fit, newdata = NULL) {
    stopifnot(is.null(newdata))
    aperm(vapply(thres, function(thr) thr - fit$eta,
                 matrix(0, nrow(fit$eta), ncol(fit$eta))), c(2, 1, 3))
  }
  fam <- extend_family(
    structure(list(family = "cumulative", link = "logit",
                   cats = paste0("c", 1:4)), class = "family"),
    augdat_y_unqs = paste0("c", 1:4), augdat_link = augdat_link_cumul,
    augdat_ilink = augdat_ilink_cumul, augdat_args_link = list(link = "logit"),
    augdat_args_ilink = list(link = "logit")
  )
  # (A multilevel augmented-data reference model gives a warning about the
  # projected group-level SDs.)
  refm <- suppressWarnings(init_refmodel(
    list(eta = inp$eta), data = inp$dat, formula = y ~ x + (x || g),
    family = fam, ref_predfun = ref_predfun
  ))
  expect_identical(extract_terms_response(refm$formula)$group_terms,
                   "x || g")
  # (ordinal::clmm() can give convergence warnings for the projected draws.)
  prj <- suppressWarnings(project(
    refm, predictor_terms = c("x", "(1 || g)", "(0 + x || g)"), ndraws = 2,
    verbose = FALSE
  ))
  fit <- prj$outdmin[[1]]
  expect_s3_class(fit, "clmm")
  vc <- ordinal::VarCorr(fit)
  expect_identical(names(vc), c("g", "g"))
  expect_setequal(vapply(vc, rownames, character(1)), c("(Intercept)", "x"))
  expect_setequal(fit_grp_cnms(fit), c("(Intercept)", "x"))
  nms_br <- colnames(as.matrix(prj, nm_scheme = "brms"))
  expect_true(all(c("sd_g__Intercept", "sd_g__x", "r_g[g1,Intercept]",
                    "r_g[g1,x]") %in% nms_br),
              info = paste(nms_br, collapse = "; "))
  expect_false(any(grepl("^cor_", nms_br)))
  expect_identical(anyDuplicated(nms_br), 0L)
  # A new level of g gets draws of both terms of g:
  nd <- data.frame(x = c(-1, 0.5, 2), g = c("g1", "gNEW", "gNEW"))
  pl <- proj_linpred(prj, newdata = nd, .seed = 1)
  expect_true(all(is.finite(pl$pred)))
  # Draws, observations and latent categories:
  expect_identical(dim(pl$pred), c(2L, 3L, 3L))
})

test_that(paste(
  "the predictor rankings do not repeat a forced group term with an",
  "interaction of group-level slopes"
), {
  skip_on_cran()
  # (Few draws, so PSIS-LOO gives warnings about the Pareto k values.)
  withr::local_options(projpred.warn_psis = FALSE)
  refm <- refm_ids(y ~ x + z + (x * z | g))
  grp_term <- "(x + z + x:z | g)"
  cvvs <- withCallingHandlers(
    cv_varsel(
      refm, method = "forward", cv_method = "LOO", validate_search = TRUE,
      nloo = 3, nclusters = 1, nclusters_pred = 1, seed = 1, verbose = 0,
      search_terms = force_search_terms("(x * z | g)", c("x", "z"))
    ),
    warning = function(w) {
      if (grepl("Not enough tail samples", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  rk <- ranking(cvvs)
  expect_identical(rk$fulldata[1], grp_term)
  expect_setequal(rk$fulldata, c(grp_term, "x", "z"))
  rk_folds <- rk$foldwise[!is.na(rk$foldwise[, 1]), , drop = FALSE]
  expect_gt(nrow(rk_folds), 0)
  expect_setequal(rk_folds, c(grp_term, "x", "z"))
  expect_setequal(colnames(cv_proportions(rk)), c(grp_term, "x", "z"))
})
