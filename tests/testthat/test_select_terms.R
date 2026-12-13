test_that(paste(
  "select_possible_terms_size() gives the same candidates with and without",
  "search_term_info()"
), {
  skip_on_cran()
  term_sets <- list(
    union("1", split_formula(
      y ~ x1 + x2 + x3 + f + x1:x2 + poly(x4, 2) + I(x5^2) + x3:x6,
      data = NULL
    )),
    c("1", "x1", "x2", "x1:x2", "x3", "f", "poly(x4,2)"),
    c("1", paste0("x", 1:15))
  )
  for (st in term_sets) {
    info <- search_term_info(st)
    expect_false(is.null(info))
    for (rep_i in 1:10) {
      set.seed(rep_i)
      chosen <- character()
      for (size in 1:8) {
        cands <- select_possible_terms_size(chosen, st, size)
        cands_info <- select_possible_terms_size(chosen, st, size,
                                                 use_term_info = TRUE)
        expect_identical(cands_info, cands)
        if (is.null(cands)) next
        chosen <- c(chosen, cands[sample.int(length(cands), 1)])
      }
    }
  }
})

test_that("search_term_info() returns `NULL` for smooth or group-level terms", {
  expect_null(search_term_info(c("1", "x1", "s(x2)")))
  expect_null(search_term_info(c("1", "x1", "(1 | g)")))
})

test_that(paste(
  "select_possible_terms_size() continues after a chosen element with a",
  "smooth term and its linear term"
), {
  st <- c("1", "x1 + s(x1)", "x1 + s(x1) + x2")
  expect_identical(select_possible_terms_size("1", st, 3), "x1 + s(x1)")
  expect_identical(select_possible_terms_size(c("1", "x1 + s(x1)"), st, 4),
                   "x2")
  # a factor smooth contains the linear term of its factor
  fs <- "s(x1, g, bs = \"fs\")"
  st <- c("1", paste("g +", fs), paste("g +", fs, "+ x2"))
  expect_identical(select_possible_terms_size("1", st, 3), st[2])
  expect_identical(select_possible_terms_size(c("1", st[2]), st, 4), "x2")
  # but not the linear terms of its other predictors
  st <- c("1", fs, paste(fs, "+ x1"))
  expect_identical(select_possible_terms_size(c("1", fs), st, 3), "x1")
})

test_that(paste(
  "select_possible_terms_size() gives one candidate for an element that",
  "leaves several terms after a chosen smooth term"
), {
  st <- c("1", "s(x1)", "x1 + x2 + x3", "x1 + (1 | g)")
  # x1 does not count after s(x1)
  expect_identical(select_possible_terms_size(c("1", "s(x1)"), st, 4),
                   "x2 + x3")
  expect_identical(select_possible_terms_size(c("1", "s(x1)"), st, 3),
                   "(1 | g)")
})

test_that(paste(
  "drop_unreachable_linear() drops the linear terms that can enter the",
  "search only after their smooth terms"
), {
  msg <- "x1 can enter the forward search only after their smooth terms"
  expect_message(
    out <- drop_unreachable_linear(c("1", "s(x1)", "s(x1) + x2",
                                     "s(x1) + x1")),
    msg
  )
  expect_identical(out, c("1", "s(x1)", "s(x1) + x2"))
  expect_message(
    out <- drop_unreachable_linear(c("1", "t2(x1, x2)", "t2(x1, x2) + x1",
                                     "t2(x1, x2) + x3")),
    msg
  )
  expect_identical(out, c("1", "t2(x1, x2)", "t2(x1, x2) + x3"))
  expect_message(
    out <- drop_unreachable_linear(c("1", "s(`my x`)",
                                     "s(`my x`) + `my x`")),
    "my x can enter"
  )
  expect_identical(out, c("1", "s(`my x`)"))
  # a block next to the smooth term alone: the smooth term enters first
  expect_message(
    out <- drop_unreachable_linear(c("1", "x1 + s(x1)", "s(x1)", "x2")),
    msg
  )
  expect_identical(out, c("1", "s(x1)", "x2"))
  # an interaction written with `*`
  expect_message(
    out <- drop_unreachable_linear(c("1", "s(x1)", "x1*x2 + s(x1)")),
    msg
  )
  expect_identical(out, c("1", "s(x1)", "x2 + s(x1) + x1:x2"))
  # a factor smooth contains the linear term of its factor, but not the linear
  # terms of its other predictors
  fs <- "s(x1, g, bs = \"fs\")"
  expect_message(
    out <- drop_unreachable_linear(c("1", fs, paste(fs, "+ x1 + g"))),
    "g can enter the forward search only after their smooth terms"
  )
  expect_identical(out, c("1", fs, paste(fs, "+ x1")))
  # no change: the linear term enters with the smooth term or before it, or
  # the element with the smooth term alone is not smaller, or the smooth term
  # does not contain the linear term
  for (st in list(
    c("1", fs, paste(fs, "+ x1")),
    c("1", "x1 + s(x1)", "x1 + s(x1) + x2"),
    c("1", "s(x1)", "x2", "x1"),
    c("1", "x1 + s(x1)", "s(x1) + x2 + x3"),
    c("1", "x1 + s(x1)", "s(x1) + x2"),
    c("1", "s(x1)", "(x1 | g) + s(x1)"),
    c("1", "x1 + s(x1) + s(x2)", "x2 + s(x2) + s(x1)")
  )) {
    expect_message(out <- drop_unreachable_linear(st), NA,
                   info = paste(st, collapse = ", "))
    expect_identical(out, st, info = paste(st, collapse = ", "))
  }
})

test_that(paste(
  "select_possible_terms_size() does not count a linear term next to a chosen",
  "mo() term of its variable (with an intercept)"
), {
  expect_identical(
    select_possible_terms_size(c("1", "mo(x)"), c("1", "mo(x)", "x + z"), 3),
    "z"
  )
  expect_identical(
    select_possible_terms_size(c("1", "mo(`my x`)"),
                               c("1", "mo(`my x`)", "`my x` + z"), 3),
    "z"
  )
  # a chosen element with the mo() term and its linear term
  st <- c("1", "x + mo(x)", "x + mo(x) + z")
  expect_identical(select_possible_terms_size(c("1", st[2]), st, 4), "z")
  # without an intercept, mo(x) does not contain `x`
  st <- c("0", "mo(x)", "x + z")
  expect_identical(select_possible_terms_size(c("0", "mo(x)"), st, 4),
                   "x + z")
})

test_that(paste(
  "drop_unreachable_linear() drops the linear terms that can enter the",
  "search only after their mo() terms (with an intercept)"
), {
  msg <- "x can enter the forward search only after their smooth terms"
  expect_message(
    out <- drop_unreachable_linear(c("1", "mo(x)", "x + mo(x) + s(z)",
                                     "s(z)")),
    msg
  )
  expect_identical(out, c("1", "mo(x)", "mo(x) + s(z)", "s(z)"))
  expect_message(
    out <- drop_unreachable_linear(c("1", "mo(`my x`)",
                                     "`my x` + mo(`my x`) + s(z)")),
    "my x can enter"
  )
  expect_identical(out, c("1", "mo(`my x`)", "mo(`my x`) + s(z)"))
  # no change: elements with mo() terms but without smooth terms (the linear
  # term blocks the mo() term), or no intercept
  for (st in list(
    c("1", "mo(x)", "x + mo(x)"),
    c("1", "x", "mo(x) + x"),
    c("1", "0", "mo(x)", "x + mo(x) + s(z)", "s(z)")
  )) {
    expect_message(out <- drop_unreachable_linear(st), NA,
                   info = paste(st, collapse = ", "))
    expect_identical(out, st, info = paste(st, collapse = ", "))
  }
  # after the drop, the search reaches all search terms
  st <- suppressMessages(drop_unreachable_linear(
    c("1", "mo(x)", "x + mo(x) + s(z)", "s(z)")
  ))
  chosen <- "1"
  for (size in 2:3) {
    cands <- select_possible_terms_size(chosen, st, size)
    expect_gt(length(cands), 0, label = paste("size", size))
    chosen <- c(chosen, cands[1])
  }
  expect_identical(nterms_search_all(st), 2L)
})

test_that(paste(
  "the forward search reaches the linear term of a smaller block before an",
  "element with the smooth term alone (the case that",
  "drop_unreachable_linear() must not change)"
), {
  st <- c("1", "x1 + s(x1)", "s(x1) + x2 + x3")
  expect_identical(select_possible_terms_size("1", st, 3), "x1 + s(x1)")
  expect_null(select_possible_terms_size(c("1", "x1 + s(x1)"), st, 4))
  expect_identical(select_possible_terms_size(c("1", "x1 + s(x1)"), st, 5),
                   "x2 + x3")
})

test_that(paste(
  "the forward search with a smooth term and its linear term in one element,",
  "or with the linear term after the smooth term, reaches all search terms"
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
    ref_predfun = function(fit, newdata = NULL) fit$mu,
    dis = rep(0.3, ndraws)
  ))
  args_vs <- list(refm, nclusters = 2, nclusters_pred = 2, verbose = FALSE,
                  seed = 1)
  cases <- list(
    block = list(st = c("x1 + s(x1)", "x1 + s(x1) + x2"),
                 rk = c("x1 + s(x1)", "x2"), nterms_all = 3L),
    after = list(st = c("s(x1)", "s(x1) + x2", "s(x1) + x1"),
                 rk = c("s(x1)", "x2"), nterms_all = 2L)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    vs <- suppressWarnings(suppressMessages(do.call(varsel, c(
      args_vs, list(search_terms = cs$st)
    ))))
    expect_identical(ranking(vs)$fulldata, cs$rk, info = nm)
    expect_identical(vs$nterms_all, cs$nterms_all, info = nm)
    cvvs <- suppressWarnings(suppressMessages(do.call(cv_varsel, c(
      args_vs, list(search_terms = cs$st, cv_method = "LOO", nloo = 3,
                    validate_search = TRUE)
    ))))
    expect_identical(ranking(cvvs)$fulldata, cs$rk, info = nm)
    rk_fw <- ranking(cvvs)$foldwise
    rk_fw <- rk_fw[!is.na(rk_fw[, 1]), , drop = FALSE]
    expect_true(all(apply(rk_fw, 1, ranking_is_full,
                          nterms_all = cs$nterms_all)), info = nm)
  }
})
