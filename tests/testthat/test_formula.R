test_that(paste(
  "check that we recover the correct terms for a simple linear",
  "model without interactions or group terms"
), {
  formula <- y ~ x + z
  tt <- extract_terms_response(formula)
  expect_length(tt$individual_terms, 2)
  expect_length(tt$interaction_terms, 0)
  expect_length(tt$group_terms, 0)
  expect_length(tt$response, 1)

  formula <- y ~ 1
  tt <- extract_terms_response(formula)
  expect_length(tt$individual_terms, 0)
  expect_length(tt$interaction_terms, 0)
  expect_length(tt$group_terms, 0)
  expect_length(tt$response, 1)
})

test_that(paste(
  "check that we recover the correct terms for a simple ",
  "multilevel model with interactions"
), {
  formula <- y ~ x + z + x:z + (x:z | g)
  tt <- extract_terms_response(formula)
  expect_length(tt$individual_terms, 2)
  expect_length(tt$interaction_terms, 1)
  expect_length(tt$group_terms, 1)
  expect_length(tt$response, 1)
})

test_that(paste(
  "check that we recover the correct terms for a simple ",
  "additive model without interactions"
), {
  formula <- y ~ x + s(z)
  tt <- extract_terms_response(formula)
  expect_length(tt$individual_terms, 1)
  expect_length(tt$interaction_terms, 0)
  expect_length(tt$additive_terms, 1)
  expect_length(tt$group_terms, 0)
  expect_length(tt$response, 1)
})

test_that(paste(
  "check that we recover the correct terms for a simple ",
  "additive model with multidimensional interactions"
), {
  formula <- y ~ t2(x, z)
  tt <- extract_terms_response(formula)
  expect_length(tt$individual_terms, 0)
  expect_length(tt$interaction_terms, 0)
  expect_length(tt$additive_terms, 1)
  expect_length(tt$group_terms, 0)
  expect_length(tt$response, 1)
})

test_that(paste(
  "check that we return a list of length one containing the same formula for a",
  "single response"
), {
  formula <- y ~ x + z
  valrespformul <- validate_response_formula(formula)
  expect_type(valrespformul, "list")
  expect_length(valrespformul, 1)
  expect_equal(formula, valrespformul[[1]])
})

test_that("check that we return a list of formulas for multiple responses", {
  formula <- cbind(y.1, y.2) ~ x + z
  valrespformul <- validate_response_formula(formula)
  expect_type(valrespformul, "list")
  expect_length(valrespformul, 2)
  expect_equal(y.1 ~ x + z, valrespformul[[1]])
  expect_equal(y.2 ~ x + z, valrespformul[[2]])
})

test_that("check that we properly flatten a formula with duplicated terms", {
  formula <- (y ~ x + z + x:z + (1 | g) + (x | g) + (z | g) + (x + z | g) +
                (x + z + x:z | g))
  flat <- flatten_formula(formula)
  # don't check 'flat' directly as sorting of terms is OS specific
  terms <- attr(terms(flat), "term.labels")
  expect_length(terms, 4)
  expect_all_true_tst(terms %in% c("x", "z", "x + z + x:z | g", "x:z"))
})

test_that("split_interaction_term() works for 2-way interaction terms", {
  ia_split <- split_interaction_term("X1:X2")
  expect_identical(ia_split, "X1 + X2 + X1:X2")
  ia_noop <- split_interaction_term("X1:X2", add_lower_terms = FALSE)
  expect_identical(ia_noop, "X1:X2")
})

test_that("split_interaction_term() works for 3-way interaction terms", {
  ia_split <- split_interaction_term("X1:X2:X3")
  expect_identical(ia_split, "X1 + X2 + X3 + X1:X2 + X1:X3 + X2:X3 + X1:X2:X3")
  ia_noop <- split_interaction_term("X1:X2:X3", add_lower_terms = FALSE)
  expect_identical(ia_noop, "X1:X2:X3")
})

test_that("split_interaction_term() works for 4-way interaction terms", {
  ia_split <- split_interaction_term("X1:X2:X3:X4")
  expect_identical(ia_split, paste0(
    "X1 + X2 + X3 + X4 + ",
    "X1:X2 + X1:X3 + X1:X4 + X2:X3 + X2:X4 + X3:X4 + ",
    "X1:X2:X3 + X1:X2:X4 + X1:X3:X4 + X2:X3:X4 + ",
    "X1:X2:X3:X4"
  ))
  ia_noop <- split_interaction_term("X1:X2:X3:X4", add_lower_terms = FALSE)
  expect_identical(ia_noop, "X1:X2:X3:X4")
})

test_that("check that we properly split a formula", {
  formula <- y ~ x + z + x:z + (x + z + x:z | g)
  sp <- split_formula(formula)
  expect_length(sp, 11)
  expect_length(setdiff(
    c(
      "1", "x", "z", "x + z + x:z", "(1 | g)", "x + (x | g)", "z + (z | g)",
      "x + (1 | g)", "z + (1 | g)", "x + z + x:z + (1 | g)",
      "x + z + x:z + (x + z + x:z | g)"
    ),
    sp
  ), 0)

  formula <- y ~ 0 + (x + z + x:z | g)
  sp <- split_formula(formula)
  expect_length(sp, 7)
  expect_length(setdiff(
    c(
      "(1 | g) + 0", "x + (x | g) + 0", "z + (z | g) + 0",
      "x + (1 | g) + 0", "z + (1 | g) + 0", "x + z + x:z + (1 | g) + 0",
      "x + z + x:z + (x + z + x:z | g) + 0"
    ),
    sp
  ), 0)

  formula <- y ~ (x + z + x:z | g)
  sp <- split_formula(formula)
  expect_length(sp, 8)
  expect_length(setdiff(
    c(
      "(1 | g)", "x + (x | g)", "z + (z | g)",
      "x + (1 | g)", "z + (1 | g)", "x + z + x:z + (1 | g)",
      "x + z + x:z + (x + z + x:z | g)"
    ),
    sp
  ), 0)

  formula <- y ~ (0 + x + z + x:z | g)
  sp <- split_formula(formula)
  expect_length(sp, 4)
  expect_length(setdiff(
    c(
      "1", "x + (0 + x | g)", "z + (0 + z | g)",
      "x + z + x:z + (0 + x + z + x:z | g)"
    ),
    sp
  ), 0)

  formula <- y ~ x + z + x:z
  sp <- split_formula(formula)
  expect_length(sp, 4)
  expect_length(setdiff(
    c(
      "1", "x", "z", "x + z + x:z"
    ),
    sp
  ), 0)

  formula <- y ~ 0 + x + z + x:z
  sp <- split_formula(formula)
  expect_length(sp, 3)
  expect_length(setdiff(
    c(
      "x + 0", "z + 0", "x + z + x:z + 0"
    ),
    sp
  ), 0)

  formula <- y ~ s(x) + s(z)
  sp <- split_formula(formula)
  expect_length(sp, 5)
  expect_length(setdiff(
    c(
      "1", "s(x)", "s(z)", "x", "z"
    ),
    sp
  ), 0)

  formula <- y ~ t2(x, z)
  sp <- split_formula(formula)
  expect_length(sp, 4)
  expect_length(setdiff(
    c(
      "1", "t2(x, z)", "x", "z"
    ),
    sp
  ), 0)
})

test_that("check that we can identify formulas with group terms", {
  formula <- y ~ x + z + x:z + (x + z + x:z | g)
  expect_true(formula_contains_group_terms(formula))

  formula <- y ~ x + z
  expect_false(formula_contains_group_terms(formula))
})

test_that(paste(
  "check that we can subset a formula and update the data",
  "columns properly"
), {
  data <- data.frame(y = rnorm(20), x = matrix(rnorm(40), 20, 4))
  fake_y <- matrix(rnorm(20), 20, 1)
  formula <- y ~ x.1 + x.2 + x.3 + x.4
  s <- subset_formula_and_data(formula, c("x.1", "x.3"), data, y = fake_y)

  cols <- colnames(s$data)
  expect_equal(cols[1], ".y")
  expect_equal(s$data[, 1], as.vector(fake_y))
  expect_equal(s$formula, .y ~ x.1 + x.3)

  formula <- y ~ x.1 + x.2 + x.3 + x.4
  fake_y <- matrix(rnorm(40), 20, 2)
  s <- subset_formula_and_data(formula, c("x.1", "x.3"), data, y = fake_y)
  cols <- colnames(s$data)
  expect_equal(cols[1:2], c(".y.1", ".y.2"))
  expect_all_true_tst(s$data[, 1:2] == fake_y)
  expect_equal(s$formula, cbind(.y.1, .y.2) ~ x.1 + x.3)
})

test_that("check that we count terms correctly", {
  formula <- y ~ x + z
  expect_equal(count_terms_in_formula(formula), 3)

  formula <- y ~ x + z + x:z
  expect_equal(count_terms_in_formula(formula), 4)

  formula <- y ~ x + z + x:z + (1 | g)
  expect_equal(count_terms_in_formula(formula), 5)

  formula <- y ~ x + z + x:z + (x | g)
  expect_equal(count_terms_in_formula(formula), 6)

  expect_equal(count_terms_chosen(c("x", "z")), 3)
  expect_equal(count_terms_chosen(c("x", "z", "x:z")), 4)
  expect_equal(count_terms_chosen(c("x", "z", "x:z", "x + (x | g)")), 6)
})

test_that("select_possible_terms_size() avoids redundant models", {
  chosen <- "x1 * x2"
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 4)
  allterms <- c("x1 * x2", "x1", "x2")
  expect_null(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1)
  )

  chosen <- "x + (x | g)"
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 4)
  allterms <- c("x + (x | g)", "x", "(1 | g)", "(x | g)")
  expect_null(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1)
  )

  chosen <- "s(x1)"
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 2)
  allterms <- c("s(x1)", "x1")
  expect_null(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1)
  )
})

test_that("select_possible_terms_size() works for non-redundant models", {
  chosen <- "x1"
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 2)
  allterms <- c("x1 * x2", "x1", "x2")
  expect_identical(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1),
    "x2"
  )
  chosen <- c(chosen, "x2")
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 3)
  expect_identical(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1),
    "x1:x2"
  )

  chosen <- "x"
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 2)
  allterms <- c("x", "(1 | g)", "(x | g)")
  expect_identical(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1),
    "(1 | g)"
  )

  chosen <- "x1"
  size_chosen <- count_terms_chosen(chosen)
  expect_equal(size_chosen, 2)
  allterms <- c("s(x1)", "x1")
  expect_identical(
    select_possible_terms_size(chosen, allterms, size = size_chosen + 1),
    "s(x1)"
  )
})

test_that(paste(
  "select_possible_terms_size() combines the terms of different search terms",
  "(the example in the documentation of `search_terms`)"
), {
  allterms <- c("1", "x1 + x2", "x1 + x3", "x1 + x2 + x4")
  for (use_info in c(FALSE, TRUE)) {
    info_txt <- paste0("use_term_info = ", use_info)
    # `size` counts the intercept:
    expect_null(
      select_possible_terms_size("1", allterms, size = 2,
                                 use_term_info = use_info),
      info = info_txt
    )
    expect_setequal(
      select_possible_terms_size("1", allterms, size = 3,
                                 use_term_info = use_info),
      c("x1 + x2", "x1 + x3")
    )
    # After `x1 + x2`, `x3` is still a candidate (expect_setequal() has no
    # `info` argument):
    expect_setequal(
      select_possible_terms_size(c("1", "x1 + x2"), allterms, size = 4,
                                 use_term_info = use_info),
      c("x3", "x4")
    )
    chosen <- c("1", "x1 + x3")
    expect_identical(
      select_possible_terms_size(chosen, allterms, size = 4,
                                 use_term_info = use_info),
      "x2",
      info = info_txt
    )
    chosen <- c(chosen, "x2")
    expect_identical(
      select_possible_terms_size(chosen, allterms, size = 5,
                                 use_term_info = use_info),
      "x4",
      info = info_txt
    )
  }
})

test_that(paste(
  "select_possible_terms_size() adds a smooth term only after the linear",
  "terms of its variables that are search terms"
), {
  allterms <- c("1", "s(x1)", "x2", "x1")
  for (use_ti in c(FALSE, TRUE)) {
    expect_identical(
      select_possible_terms_size("1", allterms, size = 2,
                                 use_term_info = use_ti),
      c("x2", "x1"),
      info = paste("use_term_info:", use_ti)
    )
  }
  expect_identical(select_possible_terms_size(c("1", "x2"), allterms, size = 3),
                   "x1")
  expect_identical(select_possible_terms_size(c("1", "x1"), allterms, size = 3),
                   c("s(x1)", "x2"))
  # The submodel with all search terms has the same size on all search paths:
  expect_identical(nterms_search_all(allterms), 3L)
  dat <- data.frame(y = 1:4, x1 = 1:4, x2 = 1:4, g = gl(2, 2))
  fml <- y ~ x2 + s(x1) + (1 | g)
  expect_identical(
    nterms_search_all(union("1", split_formula(fml, data = dat))), 4L
  )
  # Without the linear term in the search terms:
  allterms <- c("1", "s(x1)", "x2")
  expect_identical(select_possible_terms_size("1", allterms, size = 2),
                   c("s(x1)", "x2"))
  expect_identical(nterms_search_all(allterms), 2L)
  # A smooth term of two variables:
  allterms <- c("1", "t2(x1, x3)", "x1", "x3")
  expect_identical(select_possible_terms_size(c("1", "x1"), allterms, size = 3),
                   "x3")
  expect_identical(
    select_possible_terms_size(c("1", "x1", "x3"), allterms, size = 4),
    "t2(x1, x3)"
  )
  allterms <- c("1", "t2(x1, x3)", "x1")
  expect_identical(select_possible_terms_size(c("1", "x1"), allterms, size = 3),
                   "t2(x1, x3)")
  # A search term with the linear and the smooth term:
  expect_identical(
    select_possible_terms_size("1", c("1", "x1 + s(x1)", "x2"), size = 3),
    "x1 + s(x1)"
  )
  # Linear terms in search terms with a smooth term do not count (otherwise,
  # these two search terms would wait for each other):
  expect_identical(
    select_possible_terms_size("1", c("1", "x2 + s(x1)", "x1 + s(x2)"),
                               size = 3),
    c("x2 + s(x1)", "x1 + s(x2)")
  )
  # Non-syntactic names:
  allterms <- c("1", "s(`my x`)", "`my x`")
  expect_identical(select_possible_terms_size("1", allterms, size = 2),
                   "`my x`")
  expect_identical(
    select_possible_terms_size(c("1", "`my x`"), allterms, size = 3),
    "s(`my x`)"
  )
})

test_that(paste(
  "the warning about the projection onto the full multilevel model uses the",
  "submodel with all search terms"
), {
  # Without the option, the submodel with all terms of the reference model is
  # not projected and gives no warning (see the test below):
  withr::local_options(projpred.warn_instable_projections = TRUE,
                       projpred.full_size_ref = FALSE)
  dat <- data.frame(y = 1:12, x1 = sin(1:12), x2 = cos(1:12), g = gl(3, 4))
  refmod_fake <- function(fml) {
    list(formula = fml, fetch_data = function(...) dat,
         family = list(family = "gaussian", for_latent = FALSE,
                       for_augdat = FALSE))
  }
  parse_args <- function(fml, search_terms) {
    parse_args_varsel(refmod_fake(fml), method = "forward", refit_prj = TRUE,
                      nterms_max = NULL, nclusters = 1,
                      search_terms = search_terms, verbose = 0)
  }
  warn_full <- "the projection onto the full model can be instable"
  # varsel() and cv_varsel():
  warns <- capture_warnings(
    args <- parse_args(y ~ x2 + s(x1) + (1 | g), NULL)
  )
  expect_match(warns, warn_full, all = FALSE)
  expect_identical(args$nterms_all, 4L)
  expect_equal(args$nterms_max, 4)
  # The factor of the projected group-level SD and its condition:
  expect_match(warns, "sqrt(q / (n - p))", fixed = TRUE, all = FALSE)
  expect_match(warns, "q < n - p", fixed = TRUE, all = FALSE)
  expect_match(warns, "(here: 3;", fixed = TRUE, all = FALSE)
  expect_warning(args <- parse_args(y ~ x2 + s(x1) + (1 | g),
                                    c("s(x1)", "x2", "(1 | g)")),
                 warn_full)
  expect_identical(args$nterms_all, 3L)
  # Search terms without group-level terms:
  expect_no_warning(args <- parse_args(y ~ x1 + x2 + (1 | g), c("x1", "x2")))
  expect_identical(args$nterms_all, 2L)
  # project(): a submodel with a smooth term and without the linear term of its
  # variable is the full model:
  refmod <- refmod_fake(y ~ s(x1) + (1 | g))
  expect_true(is_full_projection(c("s(x1)", "(1 | g)"), refmod, refmod))
  expect_true(is_full_projection(c("x1", "s(x1)", "(1 | g)"), refmod, refmod))
  expect_false(is_full_projection(c("x1", "(1 | g)"), refmod, refmod))
  vs <- structure(list(args_search = list(search_terms = NULL)),
                  class = "vsel")
  expect_true(is_full_projection(c("x1", "s(x1)", "(1 | g)"), vs, refmod))
  vs$args_search$search_terms <- c("x1", "(1 | g)")
  expect_true(is_full_projection(c("x1", "(1 | g)"), vs, refmod))
  # Group-level slopes:
  refmod <- refmod_fake(y ~ x1 + (x1 | g))
  expect_true(is_full_projection(c("x1", "(x1 | g)"), refmod, refmod))
  expect_false(is_full_projection(c("x1", "(1 | g)"), refmod, refmod))
  vs$args_search$search_terms <- NULL
  expect_true(is_full_projection(c("(1 | g)", "x1 + (x1 | g)"), vs, refmod))
  expect_false(is_full_projection(c("(1 | g)", "x1 + (1 | g)"), vs, refmod))
})

test_that(paste(
  "parse_args_varsel() uses the reference model for the submodel with all",
  "terms of the reference model, without the warning about its projection"
), {
  withr::local_options(projpred.warn_instable_projections = TRUE,
                       projpred.full_size_ref = NULL)
  dat <- data.frame(y = 1:12, x1 = sin(1:12), x2 = cos(1:12), g = gl(3, 4))
  refmod_fake <- function(fml, cls = NULL) {
    structure(list(formula = fml, fetch_data = function(...) dat,
                   family = list(family = "gaussian", for_latent = FALSE,
                                 for_augdat = FALSE)),
              class = cls)
  }
  parse_args <- function(fml, search_terms, nterms_max = NULL, cls = NULL) {
    parse_args_varsel(refmod_fake(fml, cls = cls), method = "forward",
                      refit_prj = FALSE, nterms_max = nterms_max,
                      nclusters = 1, search_terms = search_terms, verbose = 0)
  }
  warn_full <- "the projection onto the full model can be instable"
  fml <- y ~ x2 + s(x1) + (1 | g)
  # Default search terms:
  expect_no_warning(args <- parse_args(fml, NULL))
  expect_true(args$full_ref)
  expect_equal(args$nterms_max, 4)
  # The search does not reach the submodel with all search terms:
  expect_no_warning(args <- parse_args(fml, NULL, nterms_max = 3))
  expect_false(args$full_ref)
  # Custom search terms that give all terms of the reference model (`x1` is part
  # of `s(x1)`):
  expect_no_warning(args <- parse_args(fml, c("s(x1)", "x2", "(1 | g)")))
  expect_true(args$full_ref)
  expect_identical(args$nterms_all, 3L)
  expect_no_warning(args <- parse_args(y ~ x1 + x2 + (1 | g),
                                       c("x1 + x2", "x1 + x2 + (1 | g)")))
  expect_true(args$full_ref)
  # Custom search terms without a term of the reference model:
  expect_no_warning(args <- parse_args(y ~ x1 + x2 + (1 | g), c("x1", "x2")))
  expect_false(args$full_ref)
  expect_warning(args <- parse_args(y ~ x1 + x2 + (1 | g), c("x1", "(1 | g)")),
                 warn_full)
  expect_false(args$full_ref)
  # Group-level slopes:
  expect_no_warning(args <- parse_args(y ~ x1 + (x1 | g),
                                       c("x1", "(1 | g)", "(x1 | g)")))
  expect_true(args$full_ref)
  expect_warning(args <- parse_args(y ~ x1 + (x1 | g), c("x1", "(1 | g)")),
                 warn_full)
  expect_false(args$full_ref)
  # A `datafit`:
  args <- parse_args(y ~ x1 + x2, NULL, cls = c("datafit", "refmodel"))
  expect_false(args$full_ref)
  # The global options:
  withr::local_options(projpred.mlvl_proj_ref_new = TRUE)
  expect_warning(args <- parse_args(fml, NULL), warn_full)
  expect_false(args$full_ref)
  args <- parse_args(y ~ x1 + x2, NULL)
  expect_true(args$full_ref)
  withr::local_options(projpred.full_size_ref = FALSE)
  args <- parse_args(y ~ x1 + x2, NULL)
  expect_false(args$full_ref)
})

test_that("split_plus() splits term strings only at the `+` between terms", {
  expect_identical(split_plus("x1"), "x1")
  expect_identical(split_plus(c("x1 + x2", "x3")), c("x1", "x2", "x3"))
  expect_identical(
    split_plus(c("log(p + 1)", "log(q + 1) + d")),
    c("log(p + 1)", "log(q + 1)", "d")
  )
  expect_identical(
    split_plus("I(a+b) + x1:x2 + (1 | g) + s(x, k = 3) + offset(o)"),
    c("I(a + b)", "x1:x2", "(1 | g)", "s(x, k = 3)", "offset(o)")
  )
  expect_identical(split_plus("1 + x"), c("1", "x"))
  expect_identical(split_plus("poly(x3,2)"), "poly(x3, 2)")
  expect_identical(split_plus("`a b` + x2 + I(`a b`^2)"),
                   c("`a b`", "x2", "I(`a b`^2)"))
  expect_identical(split_plus(character(0)), character(0))
  expect_identical(split_plus("a + (b + c)"), c("a", "(b + c)"))
  expect_identical(split_plus("+x + y"), c("+x", "y"))
  expect_identical(split_plus("a + NULL"), c("a", "NULL"))
  # The order of the parts with `+` calls as right operands:
  expect_identical(split_plus("a + `+`(b, `+`(c, d)) + e"),
                   c("a", "b", "c", "d", "e"))
  # A long chain of `+` (a left-deep call tree of 4999 levels):
  long_terms <- paste0("x", seq_len(5000))
  expect_identical(split_plus(paste(long_terms, collapse = " + ")), long_terms)
})

test_that(paste(
  "collapse_ranked_predictors() gives the term of each model-matrix column,",
  "also if a column name is the start of another column name"
), {
  withr::local_seed(7714)
  n <- 60
  dat <- data.frame(
    x1 = rnorm(n), x3 = rnorm(n),
    f = factor(sample(c("c", "a", "ab"), n, replace = TRUE),
               levels = c("c", "a", "ab")),
    g = factor(sample(c("u", "v", "w"), n, replace = TRUE))
  )
  dat$y <- rnorm(n)
  # The column "fa" is the start of "fab", and "poly(x3, 10)1" is the start of
  # "poly(x3, 10)10". The last four formulas have no such column names:
  fmls <- list(y ~ x1 + f, y ~ x1 * f, y ~ g * f, y ~ f - 1,
               y ~ x1 + poly(x3, 10), y ~ poly(x3, 10) * x1,
               y ~ x1 + g + poly(x3, 2), y ~ poly(x3, 2) * g,
               y ~ poly(x3, 2):g, y ~ x1:g)
  for (fml in fmls) {
    info <- paste(deparse(fml), collapse = "")
    fr <- model.frame(fml, dat)
    cols <- setdiff(colnames(model.matrix(fml, data = fr)), "(Intercept)")
    labs <- attr(terms(fml), "term.labels")
    # The columns of a term are next to each other, so the terms come in the
    # order of the columns:
    expect_identical(collapse_ranked_predictors(cols, fml, fr), labs,
                     info = info)
    expect_identical(collapse_ranked_predictors(rev(cols), fml, fr), rev(labs),
                     info = info)
  }
  # An element that is not a column stays, and each term comes once:
  fml <- y ~ x1 + f
  fr <- model.frame(fml, dat)
  expect_identical(
    collapse_ranked_predictors(c("fab", NA, "x1", "fa"), fml, fr),
    c("f", NA, "x1")
  )
})

test_that(paste(
  "collapse_ranked_predictors() gives the term for a term with several",
  "columns and without contrasts"
), {
  skip_if_not_installed("splines")
  withr::local_seed(7714)
  dat <- data.frame(x1 = rnorm(60), x3 = rnorm(60), y = rnorm(60))
  fml <- y ~ x1 + splines::ns(x3, df = 3)
  fr <- model.frame(fml, dat)
  cols <- setdiff(colnames(model.matrix(fml, data = fr)), "(Intercept)")
  expect_identical(collapse_ranked_predictors(rev(cols), fml, fr),
                   c("splines::ns(x3, df = 3)", "x1"))
})

test_that(paste(
  "select_possible_terms_size() returns a long search term without line",
  "breaks"
), {
  # as.character() of a formula breaks a right-hand side of this length (1289
  # characters) into lines:
  long_term <- paste0("v", 1:200, collapse = " + ")
  allterms <- c("z", long_term)
  for (use_term_info in c(FALSE, TRUE)) {
    expect_identical(
      select_possible_terms_size("z", allterms, size = 202,
                                 use_term_info = use_term_info),
      long_term,
      info = as.character(use_term_info)
    )
  }
  # A candidate that overlaps with the chosen terms:
  expect_identical(
    select_possible_terms_size("v1", allterms, size = 201),
    paste0("v", 2:200, collapse = " + ")
  )
  expect_identical(to_character_rhs(as.formula(paste(". ~", long_term))),
                   long_term)
  # One term above 500 characters: split_plus() and the terms() label give the
  # same text.
  long_i <- paste0("I(", long_term, ")")
  expect_identical(split_plus(paste("z +", long_i)), c("z", long_i))
  lbls <- attr(terms(as.formula(paste("~ z +", long_i))), "term.labels")
  expect_identical(norm_term_labels(lbls), c("z", long_i))
})

test_that(paste(
  "match_term_notation() gives a term in another notation the notation of",
  "the table"
), {
  tbl <- c("z", "poly(x, 2)", "x1:x2", "s(x, z)", "(1 | g)", "x + (x | g)",
           "f(a, b = \"u v\")")
  expect_identical(
    match_term_notation(c("poly(x,2)", "x2:x1", "z", "s(x,z)", "(1|g)",
                          "x+(x|g)", "f(a,b='u v')"), tbl),
    c("poly(x, 2)", "x1:x2", "z", "s(x, z)", "(1 | g)", "x + (x | g)",
      "f(a, b = \"u v\")")
  )
  # Terms that are not in the table, and strings that are not R code:
  other <- c("nope", "poly(x, 3)", "x1:x3", "x1 +", "1", "f(a, b = \"uv\")")
  expect_identical(match_term_notation(other, tbl), other)
  expect_identical(match_term_notation(c("x1 +", "poly(x,2)"), tbl),
                   c("x1 +", "poly(x, 2)"))
  # Only the `:` at the top of a term is an interaction. A `:` inside a call
  # or inside a string gives another term:
  tbl_int <- c("f(b:a:c)", "(1 | a:b:c)", "s(x, bs = \"a:b\")", "x1:x2:x3",
               "I(x1^2):x2")
  other_int <- c("a:f(b:c)", "b:(1 | a:c)", "s(x, bs = \"a : b\")",
                 "f(a:b:c)", "(1 | c:b:a)", "x1:(x2:x3)")
  expect_identical(match_term_notation(other_int, tbl_int), other_int)
  expect_identical(
    match_term_notation(c("x3:x1:x2", "x2:I(x1 ^ 2)", "f(b:a:c)"), tbl_int),
    c("x1:x2:x3", "I(x1^2):x2", "f(b:a:c)")
  )
  # A sum matches only with its terms in the same order:
  expect_identical(match_term_notation("(x|g)+x", "x + (x | g)"), "(x|g)+x")
  # Elements and the order stay, also duplicates:
  expect_identical(match_term_notation(c("z", "x2:x1", "z", "x2:x1"), tbl),
                   c("z", "x1:x2", "z", "x1:x2"))
  expect_identical(match_term_notation(character(0), tbl), character(0))
  expect_identical(match_term_notation("poly(x,2)", character(0)),
                   "poly(x,2)")
})

test_that(paste(
  "smooth_covered_terms() finds the linear terms next to a smooth term of the",
  "same variable, and flatten_formula() drops them with `duplicates = FALSE`"
), {
  expect_identical(smooth_covered_terms(y ~ x + s(x) + z), "x")
  expect_identical(smooth_covered_terms(y ~ x + z + t2(x, z)), c("x", "z"))
  expect_identical(smooth_covered_terms(y ~ x + s(log(z), x)), "x")
  expect_identical(smooth_covered_terms(y ~ x + s(z)), character(0))
  expect_identical(smooth_covered_terms(y ~ x + z), character(0))
  expect_identical(
    labels(terms(flatten_formula(y ~ x + s(x) + z + (1 | g),
                                 duplicates = FALSE))),
    c("z", "s(x)", "1 | g")
  )
})

test_that(paste(
  "smooth_term_info() and smooth_args() separate the predictors of a smooth",
  "term from its other arguments"
), {
  info <- smooth_term_info("t2(x, log(z), k = c(4, 6), bs = \"cr\")")
  expect_identical(info$fun, "t2")
  expect_identical(info$preds, list(quote(x), quote(log(z))))
  expect_identical(info$args, list(k = quote(c(4, 6)), bs = "cr"))
  expect_identical(smooth_term_info(quote(s(x)))$args, list())
  expect_identical(smooth_args("s(x)"), "x")
  expect_identical(smooth_args("s(x, z, k = 5)"), c("x", "z"))
  expect_identical(smooth_args("s(k = 5, x)"), "x")
  expect_identical(smooth_args("t2(log(z), x, bs = \"ps\")"),
                   c("log(z)", "x"))
})

test_that(paste(
  "parse_additive_terms() accepts the arguments `k` and `bs` of s() and t2()",
  "and fails for other arguments and for values that are not allowed"
), {
  skip_on_cran()
  expect_identical(parse_additive_terms(c("z", "s(x)", "t2(x, z)")),
                   c("s(x)", "t2(x, z)"))
  expect_identical(parse_additive_terms(c("s(log(z), x)", "s(X[, 1])")),
                   c("s(log(z), x)", "s(X[, 1])"))
  for (st in c("s(x, k = 3)", "s(k = 5, x)", "s(x, k = 5L)", "s(x, z, k = 4)",
               "s(x, bs = \"tp\")", "s(x, bs = \"cr\")",
               "s(x, bs = \"cr\", k = 3)", "s(x, bs = \"ps\", k = 4)",
               "t2(x, z, k = 4)", "t2(k = 4, x, z)",
               "t2(x, z, k = c(4, 6))", "t2(x, z, bs = \"ps\")",
               "t2(x, z, bs = \"tp\", k = 3)",
               "t2(x, z, bs = c(\"cr\", \"ps\"), k = c(3, 4))")) {
    expect_identical(parse_additive_terms(c("z", st)), st, info = st)
  }
  expect_identical(
    extract_terms_response(y ~ x + s(x,k=3) + (1 | g))$additive_terms,
    "s(x, k = 3)"
  )
  expect_parse_error <- function(sts, msg) {
    for (st in sts) {
      expect_error(parse_additive_terms(c("z", st)), msg, fixed = TRUE,
                   info = st)
    }
  }
  # Other arguments:
  for (arg in c("id = 1", "sp = 1", "fx = TRUE", "m = 2",
                "xt = NULL", "pc = 0", "d = 1", "x = x1")) {
    arg_nm <- sub(" =.*$", "", arg)
    expect_parse_error(
      c(paste0("s(x, ", arg, ")"), paste0("t2(", arg, ", x, z)")),
      paste0("only the arguments `k`, `bs` and `by` are allowed apart from ",
             "the predictors. The term `")
    )
    expect_parse_error(paste0("s(x, k = 5, ", arg, ")"),
                       paste0("has the argument(s) `", arg_nm, "`."))
  }
  expect_identical(
    extract_terms_response(y ~ x + g + s(by = g, x))$additive_terms,
    "s(by = g, x)"
  )
  # A smooth term inside another call, and a named argument in a predictor:
  expect_parse_error(c("log(s(x, k = 5))", "log(s(x))", "I(2 * t2(x, z))"),
                     "A call to s() or t2() inside another call is not")
  expect_parse_error(c("s(poly(x, degree = 2))", "t2(x, f(z, a = 1), k = 4)"),
                     "has a call with a named argument as a predictor")
  # A constant without a name:
  expect_parse_error(c("s(x, 3)", "s(x, \"cr\")", "t2(x, z, 4)", "s(x, TRUE)",
                       "s(x, NULL)"),
                     "has an unnamed argument that is not a predictor")
  expect_parse_error("s(k = 5)", "has no predictor")
  expect_parse_error("s(x, k = 3, k = 4)", "has an argument more than once")
  # Values of `k`:
  expect_parse_error(
    c("s(x, k = 2)", "s(x, k = kk)", "s(x, k = 3.5)", "s(x, k = c(3, 4))",
      "s(x, k = -1)", "s(x, k = NA)", "s(x, k = \"3\")", "s(x, k = 1 + 2)"),
    "argument `k` must be a whole number of at least 3 for the basis \"tp\","
  )
  expect_parse_error(
    c("s(x, z, k = 3)", "s(x, bs = \"ps\", k = 3)"),
    "argument `k` must be a whole number of at least 4 for the basis"
  )
  expect_parse_error(
    c("t2(x, z, k = 2)", "t2(x, z, k = c(4, 2))", "t2(x, z, k = c(4, 6, 7))",
      "t2(x, z, k = c(4, k2))", "t2(x, z, k = c(a = 4, 6))"),
    paste("argument `k` must be a whole number of at least 3 for the basis",
          "\"cr\" (or, with `c()`, one value for each of the 2 predictors)")
  )
  expect_parse_error(
    c("t2(x, k = 2)", "t2(x, k = c(3, 3))"),
    "of at least 3 for the basis \"cr\", not a variable"
  )
  expect_parse_error(
    c("t2(x, z, bs = c(\"cr\", \"ps\"), k = 3)",
      "t2(x, z, bs = c(\"cr\", \"ps\"), k = c(4, 3))"),
    "of at least 3 or 4 for the basis \"cr\" or \"ps\""
  )
  # Values of `bs`:
  expect_parse_error(
    c("s(x, bs = \"ts\")", "s(x, bs = \"cs\")", "s(x, bs = \"cc\")",
      "s(x, bs = \"re\")", "s(x, bs = bb)", "s(x, bs = c(\"cr\", \"ps\"))",
      "s(x, bs = 1)", "t2(x, z, bs = \"ts\")",
      "t2(x, z, bs = c(\"cr\", \"ps\", \"tp\"))",
      "t2(x, z, bs = c(a = \"cr\", \"ps\"))"),
    "argument `bs` must be one of the strings \"tp\", \"cr\", \"ps\""
  )
  expect_parse_error(c("s(x, z, bs = \"cr\")", "s(x, z, bs = \"ps\", k = 4)"),
                     "needs a single predictor")
})

test_that(paste(
  "parse_additive_terms() fails for smooth terms of the same predictors that",
  "differ in `k` or `bs`"
), {
  for (sts in list(c("s(x)", "s(x, k = 3)"),
                   c("s(x, k = 3)", "s(x,k=4)"),
                   c("t2(x, z)", "z", "t2(x, z, bs = \"tp\")"))) {
    expect_error(parse_additive_terms(sts),
                 "have the same predictors. Smooth terms that differ only",
                 fixed = TRUE, info = paste(sts, collapse = " + "))
  }
  expect_error(extract_terms_response(y ~ s(x) + s(x, bs = "cr")),
               "The smooth terms `s(x)`, `s(x, bs = \"cr\")` have the same",
               fixed = TRUE)
  # Not the same term for mgcv:
  for (sts in list(c("s(x)", "t2(x)"), c("s(x, z)", "s(z, x)"),
                   c("s(x, k = 3)", "s(x,k=3)"),
                   c("s(x, k = 3)", "s(z, k = 3)"))) {
    expect_identical(parse_additive_terms(sts), sts,
                     info = paste(sts, collapse = " + "))
  }
})

test_that(paste(
  "parse_additive_terms() finds smooth terms by their calls, and a smooth",
  "term with a namespace gives an error"
), {
  funs <- c("s", "t2", "te", "ti")
  expr <- quote(f(s(x), g(t2(y, z)), "te(1)", mgcv::ti(u), s))
  expect_setequal(called_funs(expr, funs), c("s", "t2"))
  expect_identical(called_funs(expr, funs, ns = TRUE), "ti")
  expect_identical(called_funs(quote(x), funs), character(0))
  # A call whose function is a call, and a function inside a list:
  expect_identical(called_funs(quote(f(s(x))(y)), funs), "s")
  expect_identical(called_funs(quote(x$s(1)), funs), character(0))
  expect_error(parse_additive_terms("f(s(x))(y)"),
               "A call to s() or t2() inside another call is not",
               fixed = TRUE)
  # A sum of many terms (a deep call tree):
  sum_expr <- str2lang(paste(c(paste0("x", 1:5000), "s(z)"), collapse = " + "))
  expect_identical(called_funs(sum_expr, funs), "s")

  # The name of a smooth function inside a string is not a smooth term:
  trms_str <- c("factor(f, levels = c(\"s(1)\", \"b\"))",
                "relevel(f, ref = \"class t2(1)\")",
                "relevel(f, ref = \"te(1) ti(2)\")")
  expect_identical(parse_additive_terms(c(trms_str, "z")), character(0))
  expect_identical(parse_additive_terms(c(trms_str, "t2(x, z)", "s(x)")),
                   c("s(x)", "t2(x, z)"))
  tt <- extract_terms_response(
    y ~ relevel(f, ref = "class s(1)") + s(x, k = 4) + z
  )
  expect_identical(tt$additive_terms, "s(x, k = 4)")
  expect_identical(tt$individual_terms,
                   c("relevel(f, ref = \"class s(1)\")", "z"))
  for (trm in c("te(x, z)", "ti(x, z)", "I(2 * te(x, z))")) {
    expect_error(parse_additive_terms(c("z", trm)),
                 "te() and ti() terms are not supported", fixed = TRUE,
                 info = trm)
  }

  # With a namespace, the `:` would make the term an interaction:
  for (fml in list(y ~ mgcv::s(x) + z, y ~ z + mgcv::t2(x, z, k = 4),
                   y ~ mgcv::s(x, by = g), y ~ mgcv:::te(x, z))) {
    expect_error(extract_terms_response(fml),
                 "Smooth terms with a namespace are not supported",
                 fixed = TRUE, info = paste(deparse(fml), collapse = ""))
  }
  # Other functions with a namespace do not give this error (only the absence
  # of the error is tested, not the kind of term):
  expect_no_error(extract_terms_response(y ~ splines::ns(x, 3) + z))
})

test_that("smooth_k_min() gives the smallest `k` that mgcv does not change", {
  idx <- seq_len(80)
  dat <- data.frame(x = sin(1.7 * idx), z = cos(2.3 * idx),
                    w = sin(0.9 * idx + 1))
  cases <- list(list("s", "tp", 1L), list("s", "tp", 2L), list("s", "tp", 3L),
                list("s", "cr", 1L), list("s", "ps", 1L), list("t2", "cr", 2L),
                list("t2", "tp", 2L), list("t2", "ps", 2L))
  for (case in cases) {
    info <- paste(case, collapse = ", ")
    k_min <- smooth_k_min(case[[1]], case[[2]], case[[3]])
    trm <- function(k) {
      sprintf("%s(%s, bs = \"%s\", k = %d)", case[[1]],
              paste(names(dat)[seq_len(case[[3]])], collapse = ", "),
              case[[2]], k)
    }
    expect_identical(parse_additive_terms(trm(k_min)), trm(k_min), info = info)
    expect_error(parse_additive_terms(trm(k_min - 1)),
                 paste("at least", k_min, "for the basis"), fixed = TRUE,
                 info = info)
    # mgcv builds the basis with `k_min` and gives a warning or an error for
    # `k_min - 1`:
    build <- function(k) {
      spec <- eval(str2lang(paste0("mgcv::", trm(k))))
      mgcv::smoothCon(spec, data = dat, absorb.cons = TRUE)[[1]]
    }
    expect_warning(sm <- build(k_min), NA)
    k_built <- if (case[[1]] == "t2") {
      vapply(sm$margin, "[[", numeric(1), "bs.dim")
    } else {
      sm$bs.dim
    }
    expect_equal(unique(k_built), k_min, info = info)
    cond <- tryCatch(build(k_min - 1), warning = identity, error = identity)
    expect_s3_class(cond, "condition")
  }
})

test_that(paste(
  "split_formula() gives the predictors of smooth terms with `k` or `bs` as",
  "linear terms"
), {
  expect_identical(
    split_formula(y ~ x + s(x, k = 3) + t2(z, w, k = c(4, 6)) +
                    s(log(v), bs = "cr")),
    c("1", "s(x, k = 3)", "s(log(v), bs = \"cr\")", "t2(z, w, k = c(4, 6))",
      "x", "log(v)", "z", "w")
  )
  # As without the arguments:
  expect_identical(
    split_formula(y ~ x + s(x) + t2(z, w) + s(log(v))),
    c("1", "s(x)", "s(log(v))", "t2(z, w)", "x", "log(v)", "z", "w")
  )
})

test_that(paste(
  "split_formula() gives a group-level slope of a smooth predictor the",
  "smooth term of the formula, with its `k` and `bs`"
), {
  st <- split_formula(y ~ s(x, k = 3) + t2(z, bs = "ps") + (x + z | g))
  expect_identical(
    st,
    c("1", "s(x, k = 3)", "t2(z, bs = \"ps\")", "(1 | g)",
      "s(x, k = 3) + (x | g)", "t2(z, bs = \"ps\") + (z | g)",
      "s(x, k = 3) + (1 | g)", "t2(z, bs = \"ps\") + (1 | g)", "x", "z")
  )
  # Without `k` and `bs`: the smooth term of the formula, also for t2():
  expect_identical(
    split_formula(y ~ s(x) + t2(z) + (x + z | g)),
    c("1", "s(x)", "t2(z)", "(1 | g)", "s(x) + (x | g)", "t2(z) + (z | g)",
      "s(x) + (1 | g)", "t2(z) + (1 | g)", "x", "z")
  )
  # A predictor that only a smooth term of several predictors has:
  expect_identical(
    split_formula(y ~ t2(x, z, k = 4) + (x | g)),
    c("1", "t2(x, z, k = 4)", "(1 | g)", "s(x) + (x | g)", "s(x) + (1 | g)",
      "x", "z")
  )
  # The search terms give one formula (the smooth terms, `x`, `z` and the three
  # terms of the group term), and the search uses them:
  expect_identical(nterms_search_all(st), 7L)
  expect_identical(select_possible_terms_size(character(), st, size = 2),
                   c("(1 | g)", "x", "z"))
  expect_identical(
    select_possible_terms_size(c("x", "(1 | g)"), st, size = 4),
    c("s(x, k = 3)", "z")
  )
  expect_identical(
    select_possible_terms_size(c("x", "(1 | g)"), st, size = 5),
    "s(x, k = 3) + (x | g)"
  )
})

test_that(paste(
  "the order rule of select_possible_terms_size() and smooth_covered_terms()",
  "use the predictors of a smooth term with `k` or `bs`"
), {
  s_x <- "s(x, k = 3)"
  t2_xz <- "t2(x, z, bs = \"cr\", k = c(4, 5))"
  trms <- c("x", "z", s_x, t2_xz)
  # A smooth term enters after the linear terms of its predictors:
  expect_identical(select_possible_terms_size(character(), trms, size = 2),
                   c("x", "z"))
  expect_identical(select_possible_terms_size("x", trms, size = 3),
                   c("z", s_x))
  expect_identical(select_possible_terms_size(c("x", "z"), trms, size = 4),
                   c(s_x, t2_xz))
  expect_identical(select_possible_terms_size(c("x", s_x), trms, size = 4),
                   "z")
  # Without the linear terms in the search terms:
  expect_identical(
    select_possible_terms_size(character(), c("v", s_x, t2_xz), size = 2),
    c("v", s_x, t2_xz)
  )
  # A search term gets the spacing of the term labels:
  expect_identical(
    select_possible_terms_size("x", c("x", "s(x,k=3)", "s(z,bs='cr')"),
                               size = 3),
    c(s_x, "s(z, bs = \"cr\")")
  )
  # A linear term does not enter after a smooth term of its variable:
  expect_identical(
    select_possible_terms_size(c(s_x, t2_xz), c("x", "z", "v"), size = 4),
    "v"
  )
  # (Also for each predictor of a smooth term without `k` and `bs`.)
  expect_identical(
    select_possible_terms_size("t2(x, z)", c("x", "w", "t2(x, z)"), size = 3),
    "w"
  )
  expect_identical(smooth_covered_terms(y ~ x + s(x, k = 3) + z), "x")
  expect_identical(
    smooth_covered_terms(y ~ x + z + v + t2(x, z, k = 4, bs = "ps")),
    c("x", "z")
  )
  expect_identical(
    labels(terms(flatten_formula(y ~ x + s(x, bs = "cr") + z + (1 | g),
                                 duplicates = FALSE))),
    c("z", "s(x, bs = \"cr\")", "1 | g")
  )
  expect_identical(count_terms_chosen(c("x", "s(x, k = 3)")), 3L)
  expect_identical(nterms_search_all(c("x", "s(x, k = 3)", "z")), 3L)
})

test_that(paste(
  "formula.gamm4() for an rstanarm::stan_gamm4() fit does not add the",
  "variables of the smooth terms as linear terms"
), {
  # The elements of an rstanarm::stan_gamm4() fit that formula.gamm4() uses:
  fit <- structure(list(formula = y ~ x + s(z),
                        glmod = list(formula = y ~ x + s(z) + (1 + x | g))),
                   class = "gamm4")
  expect_setequal(labels(terms(formula(fit))), c("x", "s(z)", "x | g"))
  # Without group-level terms, the formula does not change:
  fit$glmod <- NULL
  expect_identical(formula(fit), y ~ x + s(z))
})

# Sums of variable names --------------------------------------------------

test_that(paste(
  "the formula functions give the same results with and without the fast path",
  "for a sum of variable names"
), {
  # Element `plain` of each case: the expected labels of plain_sum_labels():
  cases <- list(
    list(y ~ a, "a"),
    list(~ a + b, c("a", "b")),
    list(y ~ 1 + b + a + b, c("b", "a")),
    list(. ~ a + b, c("a", "b")),
    list(cbind(y, n - y) ~ b + a, c("b", "a")),
    list(log(y) ~ `a b` + a + `if`, c("`a b`", "a", "`if`")),
    list(y ~ .a + T, c(".a", "T")),
    list(y ~ (a + b), NULL),
    list(y ~ a + y, NULL),
    list(y ~ 0 + a, NULL),
    list(y ~ a - 1, NULL),
    list(y ~ 1, NULL),
    list(y ~ a + a:b, NULL),
    list(y ~ `a:b` + a, NULL),
    list(y ~ a + log(b), NULL),
    list(y ~ a + (1 | b), NULL),
    list(y ~ a + offset(b), NULL)
  )
  expect_null(plain_sum_labels(y ~ .))
  dat <- data.frame(y = 1:3, a = 1:3, b = 1:3)
  responses <- c("y", ".y", "cbind(a, b)")
  run <- function(fml) {
    list(extract_terms_response_uncached(fml),
         norm_group_bars(fml),
         expand_formula(fml, dat),
         rm_group_ids(fml),
         lapply(responses, update_response, formula = fml))
  }
  for (cs in cases) {
    info <- paste(deparse(cs[[1]]), collapse = " ")
    expect_identical(plain_sum_labels(cs[[1]]), cs[[2]], info = info)
    expect_identical(
      run(cs[[1]]),
      with_mocked_bindings(run(cs[[1]]),
                           plain_sum_labels = function(formula) NULL,
                           has_bar = function(formula) TRUE),
      info = info
    )
  }
})

test_that(paste(
  "the search-term functions give the same results with and without the fast",
  "path for variable names"
), {
  expect_identical(
    is_name_label(c("a", ".a", "`a b`", "1", "`a`", "a b", "a:b", "`a:b`",
                    "log(a)", ".", "...", "if", "a + b")),
    rep(c(TRUE, FALSE), c(3, 10))
  )
  terms_list <- list(c("1", "a", "b"), c("a", "`a b`", "1", "a"), "1",
                     c("a + b", "c"), c("a", "a:b"), c("mo(a)", "a"))
  run <- function(search_terms) {
    list(search_term_info_uncached(search_terms),
         as.numeric(nterms_search_all(search_terms)))
  }
  for (search_terms in terms_list) {
    expect_identical(
      run(search_terms),
      with_mocked_bindings(run(search_terms),
                           is_name_label = function(x) rep(FALSE, length(x))),
      info = paste(search_terms, collapse = ", ")
    )
  }
})
