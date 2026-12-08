# Helpers -----------------------------------------------------------------

# Imitates brms::mo(), which returns a list that model.frame() cannot use. The
# reference model formulas below have this function in their environment (as
# if brms was attached), so the tests also check that projpred uses its own
# mo().
mo_brms_like <- function(x, id = NA) {
  structure(list(term = deparse(substitute(x))),
            class = c("mo_term", "sp_term"))
}

# Simulated data and draws of a reference model with the brms parametrization
# b * D * sum(zeta[seq_len(j)]) of monotonic effects (`j` is the position of
# the value in the levels, starting at 0): `x` is an integer with levels
# x_min, ..., x_min + D, `f` an ordered factor with 3 levels, `z` and `w` are
# continuous (`w` has no effect), and `g` is a grouping variable.
mo_sim <- function(n = 120, S = 40, D = 4, x_min = 0L, seed = 5602) {
  set.seed(seed)
  dat <- data.frame(
    x = sample(rep_len(x_min + 0:D, n)),
    f = factor(sample(rep_len(c("lo", "mid", "hi"), n)),
               levels = c("lo", "mid", "hi"), ordered = TRUE),
    z = rnorm(n),
    w = rnorm(n),
    g = factor(sample(rep_len(paste0("gr", 1:6), n)))
  )
  zeta_x <- rev(seq_len(D)) / sum(seq_len(D))
  zeta_f <- c(0.7, 0.3)
  b <- cbind(alpha = rnorm(S, 0.2, 0.05), bx = rnorm(S, 0.8, 0.05),
             bf = rnorm(S, -0.6, 0.05), bz = rnorm(S, 0.5, 0.05))
  # Linear predictor (N x S) for data `nd`:
  eta_fun <- function(nd) {
    mo_x <- D * c(0, cumsum(zeta_x))[nd$x - x_min + 1]
    mo_f <- 2 * c(0, cumsum(zeta_f))[as.integer(nd$f)]
    cbind(1, mo_x, mo_f, nd$z) %*% t(b)
  }
  eta_mean <- rowMeans(eta_fun(dat))
  dat$y_gauss <- eta_mean + rnorm(n, sd = 0.5)
  dat$y_binom <- rbinom(n, 1, plogis(eta_mean))
  dat$y_poiss <- rpois(n, exp(eta_mean))
  # The coefficients of the cumulative indicators (S x number of columns):
  coef_true <- cbind(
    "(Intercept)" = b[, "alpha"],
    b[, "bx"] * D * matrix(zeta_x, S, D, byrow = TRUE,
                           dimnames = list(NULL,
                                           paste0("mo(x)", x_min + seq_len(D)))),
    b[, "bf"] * 2 * matrix(zeta_f, S, 2, byrow = TRUE,
                           dimnames = list(NULL, c("mo(f)mid", "mo(f)hi"))),
    z = b[, "bz"]
  )
  return(nlist(dat, eta_fun, coef_true, S, D, b, zeta_x, zeta_f))
}

# A reference model for `sim` (see mo_sim()). `ref_predfun_arr` turns the N x S
# linear predictor into the output of `ref_predfun` (for the augmented-data
# projection).
mo_refm <- function(sim, fml, family = gaussian(), data = sim$dat,
                    ref_predfun_arr = identity, ...) {
  environment(fml) <- list2env(list(mo = mo_brms_like),
                               parent = environment(fml))
  ref_predfun <- function(fit, newdata = NULL) {
    nd <- if (is.null(newdata)) fit$data else newdata
    ref_predfun_arr(fit$sim$eta_fun(nd))
  }
  dis <- if (family$family == "gaussian") rep(0.5, sim$S) else NULL
  cvfun <- function(folds) {
    lapply(seq_len(max(folds)), function(k) {
      list(sim = sim, data = data[folds != k, , drop = FALSE],
           omitted = which(folds == k))
    })
  }
  dot_args <- list(...)
  cvrefbuilder <- function(cvfit) {
    do.call(init_refmodel, c(
      list(object = cvfit, data = cvfit$data, formula = fml, family = family,
           ref_predfun = ref_predfun, dis = dis, cvfun = cvfun,
           called_from_cvrefbuilder = TRUE),
      dot_args
    ))
  }
  init_refmodel(
    list(sim = sim, data = data), data = data, formula = fml, family = family,
    ref_predfun = ref_predfun, dis = dis, cvfun = cvfun,
    cvrefbuilder = cvrefbuilder, ...
  )
}

# Evaluate `expr` without the warnings whose message contains `msg`.
muffle_warning <- function(expr, msg) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(msg, conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

# MASS::polr() warns about non-integer data. projpred filters this warning for
# the draw-wise fits, but the filter misses calls with `:` (here
# `MASS::polr()`), so the warning appears once per draw.
muffle_polr_warning <- function(expr) {
  muffle_warning(expr, "non-integer #successes in a binomial glm!")
}

# The training rows of `nd` (a subset of the training data):
rows_of <- function(nd) as.integer(rownames(nd))

# `a` without attributes other than the dimensions:
strip_attr <- function(a) {
  if (is.null(dim(a))) {
    return(as.vector(a))
  }
  return(array(as.vector(a), dim = dim(a)))
}

# New data that lack some levels of `x` and `f`:
mo_newdata <- function(sim) {
  dat <- sim$dat
  dat[dat$x <= 2 & dat$f != "hi", , drop = FALSE][1:8, ]
}

# mo() --------------------------------------------------------------------

test_that("mo() gives the cumulative indicators of an integer predictor", {
  x <- c(0, 2, 1, 3, 2)
  b <- mo(x)
  expect_identical(dim(b), c(5L, 3L))
  expect_identical(colnames(b), c("1", "2", "3"))
  expect_identical(attr(b, "mo_levels"), 0:3)
  expect_identical(strip_attr(b), outer(x, 1:3, ">=") * 1)
  # With the levels of the training data:
  b_new <- mo(c(1, 0), mo_levels = 0:3)
  expect_identical(strip_attr(b_new), rbind(c(1, 0, 0), c(0, 0, 0)))
  # As in brms, the levels start at the smallest value (also if negative):
  b_shift <- mo(c(3, 1, 2))
  expect_identical(attr(b_shift, "mo_levels"), 1:3)
  expect_identical(strip_attr(b_shift), rbind(c(1, 1), c(0, 0), c(1, 0)))
  b_neg <- mo(c(0, -1, 1))
  expect_identical(colnames(b_neg), c("0", "1"))
  expect_identical(strip_attr(b_neg), rbind(c(1, 0), c(0, 0), c(1, 1)))
  # Missing values give missing rows:
  expect_all_true_tst(is.na(mo(c(1, NA, 2))[2, ]))
})

test_that("mo() gives the cumulative indicators of an ordered factor", {
  f <- factor(c("b", "a", "c", "b"), levels = c("a", "b", "c"), ordered = TRUE)
  b <- mo(f)
  expect_identical(colnames(b), c("b", "c"))
  expect_identical(attr(b, "mo_levels"), c("a", "b", "c"))
  expect_identical(strip_attr(b), cbind(c(1, 0, 1, 1), c(0, 0, 1, 0)))
  # A factor with dropped levels uses the levels of the training data:
  b_new <- mo(droplevels(f[2]), mo_levels = c("a", "b", "c"))
  expect_identical(dim(b_new), c(1L, 2L))
})

test_that("mo() throws errors for unsupported predictors", {
  expect_error(mo(factor(c("a", "b"))), "ordered factor")
  expect_error(mo(c(0, 1.5)), "integer vector")
  expect_error(mo(c("a", "b")), "integer vector")
  expect_error(mo(c(0, 0)), "at least two levels")
  expect_error(mo(c(0, 4), mo_levels = 0:3), "outside the range")
  expect_error(mo(c(-1, 2), mo_levels = 0:3), "outside the range")
  f_new <- factor("d", levels = c("a", "d"), ordered = TRUE)
  expect_error(mo(f_new, mo_levels = c("a", "b", "c")), "do not exist")
  expect_error(mo(c(0, Inf)), "integer vector")
  expect_error(mo(c(0, Inf), mo_levels = 0:3), "integer vector")
})

test_that("mo() matches new data by the type of the training levels", {
  lvls <- c("lo", "mid", "hi")
  b_ref <- strip_attr(mo(factor(c("mid", "hi"), levels = lvls,
                                ordered = TRUE)))
  # Character vectors and unordered factors are matched by their labels:
  expect_identical(strip_attr(mo(c("mid", "hi"), mo_levels = lvls)), b_ref)
  expect_identical(strip_attr(mo(factor(c("mid", "hi")), mo_levels = lvls)),
                   b_ref)
  # Integer codes are not accepted for an ordered factor, and factors are not
  # accepted for an integer:
  expect_error(mo(c(2L, 3L), mo_levels = lvls), "factor or a character")
  expect_error(mo(factor(1), mo_levels = 0:3), "must be an integer in new")
})

test_that("mo() terms in unsupported positions throw an error", {
  sim <- mo_sim(n = 60, S = 4)
  expect_error(mo_refm(sim, y_gauss ~ z + (mo(x) | g)),
               "not supported in group-level terms")
  expect_error(mo_refm(sim, y_gauss ~ mo(x) + s(z) + (1 | g)),
               "not supported in additive multilevel models")
})

test_that(paste(
  "collapse_ranked_predictors() does not change mo() terms by the",
  "replacements for factor terms"
), {
  dat <- data.frame(y = rnorm(6), gbx = c(0:2, 0:2),
                    g = factor(rep(c("a", "b"), 3)))
  fml <- y ~ mo(gbx) + g
  environment(fml) <- list2env(list(mo = mo), parent = globalenv())
  fr <- model.frame(fml, data = dat)
  expect_identical(
    collapse_ranked_predictors(c("mo(gbx)1", "gb", "mo(gbx)2"),
                               formula = fml, data = fr),
    c("mo(gbx)", "g")
  )
})

test_that("the terms of mo() store the training levels in \"predvars\"", {
  dat <- data.frame(x = c(0, 1, 3, 2), y = 1:4)
  mf <- model.frame(y ~ mo(x), data = dat)
  pv <- attr(attr(mf, "terms"), "predvars")
  expect_identical(pv[[3]][[1]], quote(projpred:::mo))
  expect_identical(pv[[3]]$mo_levels, 0:3)
  # The stored call works from the global environment (as for mgcv::gam(),
  # which sets the environment of the terms to the global environment):
  expect_equal(dim(eval(pv[[3]], list(x = 1), globalenv())), c(1L, 3L))
})

test_that("mo_formula_env() makes `mo` refer to projpred's mo()", {
  env_user <- new.env()
  assign("mo", mo_brms_like, envir = env_user)
  assign("user_obj", 1, envir = env_user)
  fml <- y ~ mo(x) + z
  environment(fml) <- env_user
  fml_new <- mo_formula_env(fml)
  expect_identical(get("mo", envir = environment(fml_new)), mo)
  expect_identical(parent.env(environment(fml_new)), env_user)
  expect_identical(get("user_obj", envir = environment(fml_new)), 1)
  # A second call does not add another environment:
  expect_identical(environment(mo_formula_env(fml_new)),
                   environment(fml_new))
  # Formulas without mo() calls (also with a variable called `mo`) stay as
  # they are:
  fml_no <- y ~ mo + z
  environment(fml_no) <- env_user
  expect_identical(environment(mo_formula_env(fml_no)), env_user)
})

test_that("mo_formula_env_drop() reverses mo_formula_env()", {
  env_user <- new.env()
  assign("mo", mo_brms_like, envir = env_user)
  fml <- y ~ mo(x) + z
  environment(fml) <- env_user
  expect_identical(environment(mo_formula_env_drop(mo_formula_env(fml))),
                   env_user)
  # An environment with another mo() stays as it is:
  expect_identical(environment(mo_formula_env_drop(fml)), env_user)
  # An environment with projpred's mo() and other objects stays as it is:
  env_mo <- environment(mo_formula_env(fml))
  assign("user_obj", 1, envir = env_mo)
  fml_obj <- fml
  environment(fml_obj) <- env_mo
  expect_identical(environment(mo_formula_env_drop(fml_obj)), env_mo)
  # A formula in the global environment prints without an environment line:
  fml_glob <- y ~ mo(x) + z
  environment(fml_glob) <- globalenv()
  fml_out <- mo_formula_env_drop(mo_formula_env(fml_glob))
  expect_identical(environment(fml_out), globalenv())
  expect_false(any(grepl("<environment", utils::capture.output(fml_out),
                         fixed = TRUE)))
})

test_that(paste(
  "formula.projection() gives the environment of the formula of the",
  "reference model before mo_formula_env()"
), {
  sim <- mo_sim()
  refm <- mo_refm(sim, y_gauss ~ mo(x) + mo(f) + z + w)
  env_ref <- environment(refm$formula)
  expect_identical(get("mo", envir = env_ref, inherits = FALSE), mo)
  prj <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = 5,
                 seed = 3906, verbose = FALSE)
  fml_prj <- formula(prj)
  expect_identical(environment(fml_prj), parent.env(env_ref))
  expect_identical(get("mo", envir = environment(fml_prj), inherits = FALSE),
                   mo_brms_like)
  expect_equal(fml_prj, y_gauss ~ mo(x) + z, ignore_formula_env = TRUE)
})

# Sign groups of the monotonicity constraint ------------------------------

# The groups of mo_sign_groups() as column names:
sign_groups_of <- function(fml, dat) {
  fml <- mo_formula_env(fml)
  fr <- model.frame(fml, data = dat)
  mm <- model.matrix(fml, data = fr)
  lapply(mo_sign_groups(fr, mm), function(g) colnames(mm)[g])
}

test_that(paste(
  "has_mo_call(), mo_calls() and split_term_exprs() work for a sum of more",
  "than 1000 terms"
), {
  # The call tree of a sum of p terms has the depth p. The mo() call is the
  # first term, so it is at the bottom of the tree:
  p <- 3000
  vars_chr <- sprintf("v%04d", seq_len(p))
  sum_chr <- paste(c("mo(z)", vars_chr), collapse = " + ")
  sum_expr <- str2lang(sum_chr)
  expect_true(has_mo_call(sum_expr))
  expect_false(has_mo_call(str2lang(paste(vars_chr, collapse = " + "))))
  expect_identical(mo_calls(sum_expr), list(quote(mo(z))))
  exprs <- split_term_exprs(c("1", sum_chr))
  expect_length(exprs, p + 1)
  expect_identical(exprs[[1]], quote(mo(z)))
  expect_identical(exprs[[p + 1]], as.name(vars_chr[p]))
  # mo_calls() gives the calls from left to right, also inside other calls:
  expect_identical(mo_calls(quote(mo(a) + f(b, mo(c))[, 1] + d:brms::mo(e))),
                   list(quote(mo(a)), quote(mo(c)), quote(brms::mo(e))))
  expect_identical(mo_calls(quote(g(a = mo(x), b = 1))), list(quote(mo(x))))
  expect_identical(mo_calls(quote(f())), list())
  expect_identical(mo_calls(quote(x)), list())
})

test_that("mo_sign_groups() gives one group per mo() column set", {
  dat <- data.frame(
    y = rnorm(12), x = rep(1:4, 3), x2 = rep(c(5, 6, 7), 4),
    bin = rep(0:1, 6), z = seq(-1, 1, length.out = 12),
    f = factor(rep(c("a", "b", "c"), each = 4)),
    o = factor(rep(c("lo", "mid", "mid:x", "hi"), 3),
               levels = c("lo", "mid", "mid:x", "hi"), ordered = TRUE)
  )
  # Main effects; a binary predictor has no group:
  expect_identical(
    sign_groups_of(y ~ mo(x) + mo(bin) + z, dat),
    list("mo(x)" = c("mo(x)2", "mo(x)3", "mo(x)4"))
  )
  # Interaction with a numeric variable:
  expect_identical(
    sign_groups_of(y ~ z + mo(x2):z, dat),
    list("z:mo(x2)" = c("z:mo(x2)6", "z:mo(x2)7"))
  )
  # Interaction with a factor: one group per column of the factor:
  expect_identical(
    sign_groups_of(y ~ mo(x) * f, dat),
    list("mo(x)" = c("mo(x)2", "mo(x)3", "mo(x)4"),
         "mo(x):fb" = c("mo(x)2:fb", "mo(x)3:fb", "mo(x)4:fb"),
         "mo(x):fc" = c("mo(x)2:fc", "mo(x)3:fc", "mo(x)4:fc"))
  )
  expect_identical(
    sign_groups_of(y ~ f + mo(x):f:z, dat),
    list("fa:mo(x):z" = c("fa:mo(x)2:z", "fa:mo(x)3:z", "fa:mo(x)4:z"),
         "fb:mo(x):z" = c("fb:mo(x)2:z", "fb:mo(x)3:z", "fb:mo(x)4:z"),
         "fc:mo(x):z" = c("fc:mo(x)2:z", "fc:mo(x)3:z", "fc:mo(x)4:z"))
  )
  # Without the main effect of the factor (indicators of all levels), and with
  # a term whose variables are not in the order of the formula:
  expect_identical(
    sign_groups_of(y ~ z + f:mo(x) + z:mo(x2), dat),
    list("fa:mo(x)" = c("fa:mo(x)2", "fa:mo(x)3", "fa:mo(x)4"),
         "fb:mo(x)" = c("fb:mo(x)2", "fb:mo(x)3", "fb:mo(x)4"),
         "fc:mo(x)" = c("fc:mo(x)2", "fc:mo(x)3", "fc:mo(x)4"),
         "z:mo(x2)" = c("z:mo(x2)6", "z:mo(x2)7"))
  )
  # A binary predictor in an interaction with a factor has no group:
  expect_identical(sign_groups_of(y ~ mo(bin) * f, dat), list())
  # An ordered factor with `:` in a level (also with a variable `x`, so that
  # `mid:x` is both a level and a level-variable pair):
  expect_identical(
    sign_groups_of(y ~ mo(o) + z + mo(o):z, dat),
    list("mo(o)" = c("mo(o)mid", "mo(o)mid:x", "mo(o)hi"),
         "mo(o):z" = c("mo(o)mid:z", "mo(o)mid:x:z", "mo(o)hi:z"))
  )
  expect_identical(
    sign_groups_of(y ~ mo(o) + mo(o):x, dat),
    list("mo(o)" = c("mo(o)mid", "mo(o)mid:x", "mo(o)hi"),
         "mo(o):x" = c("mo(o)mid:x", "mo(o)mid:x:x", "mo(o)hi:x"))
  )
  # The indices refer to the model matrix (here with the intercept column):
  fml <- mo_formula_env(y ~ z + mo(x))
  fr <- model.frame(fml, data = dat)
  mm <- model.matrix(fml, data = fr)
  grps <- mo_sign_groups(fr, mm)
  expect_identical(attr(grps, "keys"), "mo(x)#")
  attr(grps, "keys") <- NULL
  expect_identical(grps, list("mo(x)" = 3:5))
  # The keys distinguish the codings of a factor in an interaction (the
  # difference to the first level, or the effect within a level), but not of
  # numeric variables:
  keys_of <- function(fml) {
    fml <- mo_formula_env(fml)
    fr <- model.frame(fml, data = dat)
    attr(mo_sign_groups(fr, model.matrix(fml, data = fr)), "keys")
  }
  expect_identical(keys_of(y ~ f * mo(x)),
                   c("mo(x)#", "fb:mo(x)#1", "fc:mo(x)#1"))
  expect_identical(keys_of(y ~ f + f:mo(x)),
                   c("fa:mo(x)#2", "fb:mo(x)#2", "fc:mo(x)#2"))
  expect_identical(keys_of(y ~ mo(x) * z), c("mo(x)#", "mo(x):z#"))
  expect_identical(keys_of(y ~ z + mo(x):z), "z:mo(x)#")
  # No mo() terms:
  expect_identical(sign_groups_of(y ~ z + f, dat), list())
})

test_that("mo_sign_groups() throws an error for unsupported mo() terms", {
  dat <- data.frame(y = rnorm(12), x = rep(1:4, 3), x2 = rep(c(5, 6, 7), 4))
  expect_error(sign_groups_of(y ~ mo(x):mo(x2), dat),
               "more than one mo\\(\\) call")
  expect_error(sign_groups_of(y ~ I(2 * mo(x)), dat),
               "inside other calls")
})

# Sign-constrained glm_ridge() --------------------------------------------

# Data with non-monotonic effects of two mo() predictors (columns 1-4 and 5-7
# of `x`), so that the constraints bind:
cons_data <- function(family, n = 150, seed = 3611) {
  set.seed(seed)
  x1 <- sample(rep_len(0:4, n))
  x2 <- sample(rep_len(1:4, n))
  z <- rnorm(n)
  eta <- 0.3 + c(0, 0.8, -0.4, 0.6, 0.2)[x1 + 1] +
    c(0, -0.5, -0.2, -0.9)[x2] + 0.4 * z
  y <- switch(family$family,
              gaussian = eta + rnorm(n, sd = 0.7),
              binomial = rbinom(n, 1, family$linkinv(eta)),
              poisson = rpois(n, family$linkinv(eta)))
  x <- cbind(strip_attr(mo(x1)), strip_attr(mo(x2)), z, rnorm(n))
  list(x = x, y = y, weights = sample(1:3, n, replace = TRUE),
       offset = rnorm(n, sd = 0.2))
}

# Gradient of the penalized loss of glm_ridge() on the scale of the
# standardized `x` (with the intercept first, if any):
ridge_grad <- function(fit, x, y, family, weights, offset, lambda,
                       intercept = TRUE, normalize = TRUE) {
  transf <- standardization(x, center = intercept, scale = normalize,
                            weights = weights)
  x_std <- t((t(x) - transf$shift) / transf$scale)
  b_std <- drop(fit$beta) * transf$scale
  pen <- rep(1, ncol(x))
  if (intercept) {
    x_std <- cbind(1, x_std)
    b_std <- c(fit$beta0 + sum(transf$shift * fit$beta), b_std)
    pen <- c(0, pen)
  }
  pd <- pseudo_data(drop(x_std %*% b_std), y, family, offset = offset,
                    weights = weights)
  drop(crossprod(x_std, pd$grad)) + lambda * pen * b_std
}

test_that(paste(
  "glm_ridge() with sign constraints gives the constrained optimum (KKT",
  "conditions, equality with the fit without the bound columns)"
), {
  lambda <- 1e-4
  fams <- list(extend_family(gaussian()), extend_family(binomial()),
               extend_family(poisson()))
  # Constrained columns and their signs (the first four settings: both mo()
  # predictors with all sign patterns; the last: columns not in order):
  cons_sets <- list(
    list(cols = 1:7, s = rep(c(1, 1), c(4, 3))),
    list(cols = 1:7, s = rep(c(-1, 1), c(4, 3))),
    list(cols = 1:7, s = rep(c(1, -1), c(4, 3))),
    list(cols = 1:7, s = rep(c(-1, -1), c(4, 3))),
    list(cols = c(5L, 2L, 3L, 7L), s = c(-1, 1, 1, -1))
  )
  settings <- list(c(intercept = TRUE, normalize = TRUE),
                   c(intercept = FALSE, normalize = TRUE),
                   c(intercept = TRUE, normalize = FALSE))
  n_bound_total <- 0
  for (fam in fams) {
    d <- cons_data(fam)
    for (cs in cons_sets) {
      for (st in settings) {
        cons <- cs$cols
        s <- cs$s
        fit <- glm_ridge(d$x, d$y, family = fam, lambda = lambda,
                         weights = d$weights, offset = d$offset,
                         intercept = st[["intercept"]],
                         normalize = st[["normalize"]], thresh = 1e-12,
                         cons_cols = cons, cons_signs = s)
        b <- drop(fit$beta)
        expect_all_true_tst(s * b[cons] >= 0)
        bound <- cons[b[cons] == 0]
        n_bound_total <- n_bound_total + length(bound)
        # The KKT conditions:
        grad <- ridge_grad(fit, d$x, d$y, fam, d$weights, d$offset, lambda,
                           intercept = st[["intercept"]],
                           normalize = st[["normalize"]])
        i0 <- as.integer(st[["intercept"]])
        scale_g <- max(abs(grad), 1)
        free <- setdiff(seq_len(ncol(d$x)), bound)
        expect_lt(max(abs(grad[c(seq_len(i0), free + i0)])), 1e-6 * scale_g)
        if (length(bound) > 0) {
          expect_all_true_tst(s[match(bound, cons)] * grad[bound + i0] >
                                -1e-6 * scale_g)
        }
        # The fit without the bound columns (without constraints) has the
        # same coefficients:
        fit_free <- glm_ridge(d$x[, free, drop = FALSE], d$y, family = fam,
                              lambda = lambda, weights = d$weights,
                              offset = d$offset,
                              intercept = st[["intercept"]],
                              normalize = st[["normalize"]], thresh = 1e-12)
        expect_equal(c(fit$beta0, b[free]),
                     c(fit_free$beta0, drop(fit_free$beta)),
                     tolerance = 1e-6)
      }
    }
  }
  # The constraints bind in most of these fits:
  expect_gt(n_bound_total, 60)
})

test_that(paste(
  "glm_ridge() with sign constraints that do not bind gives the",
  "unconstrained fit, also from an infeasible start"
), {
  lambda <- 1e-4
  for (fam in list(extend_family(gaussian()), extend_family(binomial()))) {
    d <- cons_data(fam)
    fit_unc <- glm_ridge(d$x, d$y, family = fam, lambda = lambda,
                         weights = d$weights, offset = d$offset,
                         thresh = 1e-12)
    b_unc <- drop(fit_unc$beta)
    # One constraint per column, with the sign of the unconstrained solution:
    cons <- seq_len(ncol(d$x))
    s <- ifelse(b_unc >= 0, 1, -1)
    fit <- glm_ridge(d$x, d$y, family = fam, lambda = lambda,
                     weights = d$weights, offset = d$offset, thresh = 1e-12,
                     cons_cols = cons, cons_signs = s)
    expect_equal(c(fit$beta0, drop(fit$beta)), c(fit_unc$beta0, b_unc),
                 tolerance = 1e-6)
    # An infeasible start (on the standardized scale) is moved to the bounds:
    fit_start <- glm_ridge(d$x, d$y, family = fam, lambda = lambda,
                           weights = d$weights, offset = d$offset,
                           thresh = 1e-12, cons_cols = cons, cons_signs = s,
                           beta_init = -s)
    expect_equal(c(fit_start$beta0, drop(fit_start$beta)),
                 c(fit_unc$beta0, b_unc), tolerance = 1e-6)
  }
})

test_that(paste(
  "glm_ridge() with sign constraints and a column that is constant over the",
  "observations with positive weight gives the fit without that column"
), {
  lambda <- 1e-4
  # Columns 1:4 are mo(x1), 5:7 mo(x2). Each case gives zero weight to some
  # observations, so that the columns `const` are constant over the
  # observations with positive weight. The effect of x1 is not monotonic, so
  # the constraint on columns 1:4 binds.
  cases <- list(
    # The last constrained column of a group:
    last = list(zero_w = function(x) x[, 4] == 1, const = 4),
    # The first one (the other constrained columns move in the active set):
    first = list(zero_w = function(x) x[, 1] == 0, const = 1),
    # All columns of the group mo(x2) (x2 = 1 only):
    group = list(zero_w = function(x) x[, 5] == 1, const = 5:7)
  )
  for (fam in list(extend_family(gaussian()), extend_family(binomial()))) {
    for (nm in names(cases)) {
      for (icpt in c(TRUE, FALSE)) {
        # Without intercept, the column of ones in case `first` is a regular
        # predictor:
        if (!icpt && nm == "first") next
        info_crr <- paste(fam$family, nm, "intercept:", icpt)
        d <- cons_data(fam)
        d$weights[cases[[nm]]$zero_w(d$x)] <- 0
        const <- cases[[nm]]$const
        fit <- glm_ridge(d$x, d$y, family = fam, lambda = lambda,
                         weights = d$weights, offset = d$offset,
                         intercept = icpt, thresh = 1e-12,
                         cons_cols = 1:7, cons_signs = rep(1, 7))
        # The same fit without the constant columns:
        keep <- setdiff(seq_len(ncol(d$x)), const)
        cons_keep <- which(keep %in% 1:7)
        fit_drop <- glm_ridge(d$x[, keep], d$y, family = fam, lambda = lambda,
                              weights = d$weights, offset = d$offset,
                              intercept = icpt, thresh = 1e-12,
                              cons_cols = cons_keep,
                              cons_signs = rep(1, length(cons_keep)))
        b <- drop(fit$beta)
        expect_identical(unname(b[const]), rep(0, length(const)),
                         info = info_crr)
        expect_all_true_tst(b[1:7] >= 0, info = info_crr)
        expect_true(any(b[setdiff(1:4, const)] == 0), info = info_crr)
        expect_equal(c(fit$beta0, b[keep]),
                     c(fit_drop$beta0, drop(fit_drop$beta)),
                     tolerance = 1e-8, info = info_crr)
      }
    }
  }
})

test_that("glm_ridge() checks the sign constraints", {
  d <- cons_data(extend_family(gaussian()), n = 20)
  expect_error(glm_ridge(d$x, d$y, cons_cols = 1:2, cons_signs = 1),
               "invalid sign constraints")
  expect_error(glm_ridge(d$x, d$y, cons_cols = 10L, cons_signs = 1),
               "invalid sign constraints")
  expect_error(glm_ridge(d$x, d$y, cons_cols = 1L, cons_signs = 0),
               "invalid sign constraints")
  expect_error(glm_ridge(d$x, d$y, cons_cols = c(2L, 2L), cons_signs = c(1, 1)),
               "invalid sign constraints")
  expect_error(glm_ridge(NULL, d$y, cons_cols = 1L, cons_signs = 1),
               "invalid sign constraints")
})

# Traditional projection --------------------------------------------------

test_that(paste(
  "the projection onto the full submodel reproduces the monotonic effects of",
  "the reference model draw by draw"
), {
  sim <- mo_sim(x_min = -2L)
  trms <- c("mo(x)", "mo(f)", "z", "w")
  for (fam in list(gaussian(), binomial(), poisson())) {
    y_nm <- switch(fam$family, gaussian = "y_gauss", binomial = "y_binom",
                   poisson = "y_poiss")
    fml <- as.formula(paste(y_nm, "~ mo(x) + mo(f) + z + w"))
    refm <- mo_refm(sim, fml, family = fam)
    prj <- project(refm, predictor_terms = trms, ndraws = sim$S,
                   verbose = FALSE)
    coefs <- do.call(rbind, lapply(prj$outdmin, function(o) {
      drop(coef(o))
    }))
    # The ridge penalty of the submodel fitter (`regul`) has a larger effect
    # for the non-Gaussian families:
    tol <- if (fam$family == "gaussian") 1e-4 else 1e-3
    expect_equal(strip_attr(coefs[, colnames(sim$coef_true)]),
                 strip_attr(sim$coef_true), tolerance = tol,
                 info = fam$family)
    expect_equal(unname(coefs[, "w"]), rep(0, sim$S), tolerance = tol,
                 info = fam$family)
    expect_equal(strip_attr(proj_linpred(prj, transform = FALSE)$pred),
                 t(sim$eta_fun(sim$dat)), tolerance = tol, info = fam$family)
  }
})

test_that(paste(
  "projected predictions for new data with mo() terms equal the predictions",
  "for the same training observations"
), {
  sim <- mo_sim()
  nd <- mo_newdata(sim)
  refm <- mo_refm(sim, y_gauss ~ mo(x) + mo(f) + z + w)
  prj <- project(refm, predictor_terms = c("mo(x)", "mo(f)", "z"),
                 ndraws = 25, seed = 3906, verbose = FALSE)
  pred_train <- proj_linpred(prj)$pred
  pred_new <- proj_linpred(prj, newdata = nd)$pred
  expect_equal(unname(pred_new), unname(pred_train[, rows_of(nd)]),
               tolerance = 1e-10)
  # New data with a value of `x` above the training levels:
  nd_out <- nd[1, ]
  nd_out$x <- sim$D + 1L
  expect_error(proj_linpred(prj, newdata = nd_out), "outside the range")
})

test_that("forward search ranks mo() terms as single terms", {
  sim <- mo_sim()
  refm <- mo_refm(sim, y_gauss ~ mo(x) + mo(f) + z + w)
  vs <- varsel(refm, nclusters = 4, nclusters_pred = 8, seed = 3906,
               verbose = FALSE)
  rk <- ranking(vs)$fulldata
  expect_setequal(rk, c("mo(x)", "mo(f)", "z", "w"))
  expect_identical(utils::tail(rk, 1), "w")
})

test_that(paste(
  "L1 search ranks mo() terms as single terms, also with more than 10",
  "levels, and its submodels predict new data"
), {
  sim <- mo_sim(D = 11)
  nd <- sim$dat[sim$dat$x <= 5, , drop = FALSE][1:8, ]
  refm <- mo_refm(sim, y_gauss ~ mo(x) + z + w)
  # Monotonic projections do not support L1 search:
  expect_error(varsel(refm, method = "L1", verbose = FALSE),
               "do not support L1 search")
  opts_old <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs <- varsel(refm, method = "L1", refit_prj = FALSE, seed = 3906,
               verbose = FALSE)
  rk <- ranking(vs)$fulldata
  expect_setequal(rk, c("mo(x)", "z", "w"))
  # The L1 submodel with all terms (`nterms = 3` would give the reference
  # model draws, see test_full_size_ref.R):
  prj <- project(vs, predictor_terms = rk, refit_prj = FALSE, verbose = FALSE)
  pred_train <- proj_linpred(prj)$pred
  pred_new <- proj_linpred(prj, newdata = nd)$pred
  expect_equal(unname(drop(pred_new)), unname(drop(pred_train)[rows_of(nd)]),
               tolerance = 1e-10)
})

test_that("interactions of mo() terms work in forward and L1 search", {
  sim <- mo_sim()
  refm <- mo_refm(sim, y_gauss ~ mo(x) + z + mo(x):z)
  vs_fw <- varsel(refm, nclusters = 4, nclusters_pred = 8, seed = 3906,
                  verbose = FALSE)
  rk_fw <- ranking(vs_fw)$fulldata
  expect_setequal(rk_fw, c("mo(x)", "z", "mo(x):z"))
  expect_identical(rk_fw[3], "mo(x):z")
  # (L1 search only with unconstrained projections.)
  opts_old <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts_old), add = TRUE)
  vs_l1 <- varsel(refm, method = "L1", seed = 3906, verbose = FALSE)
  expect_setequal(ranking(vs_l1)$fulldata, c("mo(x)", "z", "mo(x):z"))
})

test_that("multilevel and additive submodels with mo() terms work", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("mgcv")
  sim <- mo_sim()
  nd <- mo_newdata(sim)
  # The binomial multilevel fits to non-integer pseudo-data throw lme4
  # convergence warnings; this test only compares the predictions (of
  # unconstrained projections, because monotonic projections do not support
  # these submodels):
  opts_old <- options(projpred.warn_instable_projections = FALSE,
                      projpred.warn_proj_drawwise = FALSE,
                      projpred.check_convergence = FALSE,
                      projpred.mo_monotone = FALSE)
  on.exit(options(opts_old), add = TRUE)
  cases <- list(
    glmm = list(fml = y_gauss ~ mo(x) + z + (1 | g),
                trms = c("mo(x)", "z", "(1 | g)"), family = gaussian()),
    glmm_binom = list(fml = y_binom ~ mo(x) + z + (1 | g),
                      trms = c("mo(x)", "z", "(1 | g)"), family = binomial()),
    gam = list(fml = y_gauss ~ mo(x) + s(z), trms = c("mo(x)", "s(z)"),
               family = gaussian())
  )
  for (nm in names(cases)) {
    refm <- mo_refm(sim, cases[[nm]]$fml, family = cases[[nm]]$family)
    prj <- muffle_warning(muffle_warning(muffle_warning(
      project(refm, predictor_terms = cases[[nm]]$trms, ndraws = 25,
              seed = 3906, verbose = FALSE),
      "Model failed to converge"
    ), "Model is nearly unidentifiable"),
    "maximum number of function evaluations exceeded")
    pred_train <- proj_linpred(prj)$pred
    pred_new <- proj_linpred(prj, newdata = nd)$pred
    expect_equal(unname(pred_new), unname(pred_train[, rows_of(nd)]),
                 tolerance = 1e-8, info = nm)
  }
})

# Monotonic projections ---------------------------------------------------

# A reference model with an effect `eff_x` of the integer `x` (levels 0, ...,
# 4; by default non-monotonic), an effect of `z`, an effect `c_w` of `w` (which
# decreases with `x`), and no effect of the integer `x2` (levels 1, 2, 3), of
# the factor `f` and of the grouping variable `g`. Each draw adds `dip`
# (normal with mean `dip_mean` and SD `dip_sd`) to the effect of the levels 2,
# 3 and 4 of `x`. `contr_f` (optional) sets the contrasts of `f`.
mo_nonmono_refm <- function(family = gaussian(), fml = y ~ mo(x) + z + mo(x2),
                            S = 20, n = 100, seed = 5129,
                            eff_x = c(0, 0.8, -0.4, 0.6, 0.2), c_w = 0,
                            dip_mean = 0, dip_sd = 0, sd_g = 0, c_h = 0,
                            contr_f = NULL, ...) {
  set.seed(seed)
  dat <- data.frame(x = sample(rep_len(0:4, n)), z = rnorm(n),
                    x2 = sample(rep_len(1:3, n)),
                    f = factor(sample(rep_len(c("a", "b"), n))),
                    g = factor(sample(rep_len(paste0("gr", 1:5), n))))
  if (!is.null(contr_f)) {
    contrasts(dat$f) <- contr_f
  }
  dat$w <- -0.5 * dat$x + rnorm(n, sd = 0.5)
  b <- cbind(alpha = rnorm(S, 0.1, 0.05), bx = rnorm(S, 1, 0.1),
             bz = rnorm(S, 0.4, 0.05), dip = rnorm(S, dip_mean, dip_sd))
  # Group effects (the same in all draws), only if `sd_g > 0`:
  eff_g <- if (sd_g > 0) rnorm(nlevels(dat$g), sd = sd_g) else 0
  # A covariate `h` which is not in the formulas, so that no submodel fits the
  # draws exactly (only if `c_h > 0`):
  dat$h <- if (c_h > 0) rnorm(n) else 0
  # Linear predictor (N x S) for data `nd`:
  eta_fun <- function(nd) {
    outer(eff_x[nd$x + 1], b[, "bx"]) + outer(nd$z, b[, "bz"]) +
      outer(nd$x >= 2, b[, "dip"]) + c_w * nd$w + c_h * nd$h +
      matrix(b[, "alpha"], nrow(nd), S, byrow = TRUE) +
      if (sd_g > 0) eff_g[as.integer(nd$g)] else 0
  }
  eta_mean <- rowMeans(eta_fun(dat))
  dat$y <- switch(family$family,
                  gaussian = eta_mean + rnorm(n, sd = 0.5),
                  binomial = rbinom(n, 1, plogis(eta_mean)))
  environment(fml) <- list2env(list(mo = mo_brms_like),
                               parent = environment(fml))
  init_refmodel(
    list(data = dat), data = dat, formula = fml, family = family,
    ref_predfun = function(fit, newdata = NULL) {
      eta_fun(if (is.null(newdata)) fit$data else newdata)
    },
    dis = if (family$family == "gaussian") rep(0.5, S) else NULL,
    cvfun = function(folds) NULL, cvrefbuilder = function(cvfit) NULL, ...
  )
}

# The coefficients (S x columns, without intercept) of the projected draws:
prj_coefs <- function(prj) {
  out <- t(vapply(prj$outdmin, function(o) as.vector(o$beta),
                  numeric(nrow(prj$outdmin[[1]]$beta))))
  colnames(out) <- rownames(prj$outdmin[[1]]$beta)
  out
}

# Are the rows of `b` monotonic (all elements >= 0 or all <= 0, with the
# tolerance of the constraint check)?
is_mono <- function(b, tol = 1e-8) {
  apply(b, 1, function(v) all(v >= -tol) || all(v <= tol))
}

# The number of calls of the function `fun` of projpred while `expr` runs
# (with `non_null = TRUE`: of the calls that return a value other than
# `NULL`). Element `n_all` is the number of all calls.
count_calls <- function(expr, fun, non_null = FALSE) {
  n <- 0
  n_all <- 0
  fun_orig <- get(fun, envir = asNamespace("projpred"))
  wrapper <- function(...) {
    out <- fun_orig(...)
    n_all <<- n_all + 1
    if (!non_null || !is.null(out)) {
      n <<- n + 1
    }
    out
  }
  out <- do.call(with_mocked_bindings,
                 c(list(code = substitute(expr)), stats::setNames(list(wrapper),
                                                                  fun)),
                 envir = parent.frame())
  list(value = out, n = n, n_all = n_all)
}

test_that(paste(
  "monotonic projections give monotonic mo() effects with the signs from",
  "the projection onto the full model"
), {
  cols_x <- paste0("mo(x)", 1:4)
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  for (fam in list(gaussian(), binomial())) {
    # `w` decreases with `x`, so the effect of `x` in the submodel without `w`
    # has the opposite sign of its effect in the full model:
    refm <- mo_nonmono_refm(fam, fml = y ~ mo(x) + z + w, c_w = 1)
    S <- ncol(refm$mu)
    # (With a small convergence threshold for the comparison with glm_ridge()
    # below.)
    options(projpred.mo_monotone = TRUE)
    prj <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = S,
                   thresh_conv = 1e-12, verbose = FALSE)
    b_x <- prj_coefs(prj)[, cols_x]
    expect_all_true_tst(is_mono(b_x), info = fam$family)
    # Unconstrained projections (onto the submodel and onto the full model):
    options(projpred.mo_monotone = FALSE)
    prj_unc <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = S,
                       thresh_conv = 1e-12, verbose = FALSE)
    prj_full <- project(refm, predictor_terms = c("mo(x)", "z", "w"),
                        ndraws = S, verbose = FALSE)
    b_unc <- prj_coefs(prj_unc)
    binding <- !is_mono(b_unc[, cols_x])
    expect_gt(sum(binding), S / 2)
    s_full <- ifelse(rowSums(prj_coefs(prj_full)[, cols_x]) >= 0, 1, -1)
    s_sum <- ifelse(rowSums(b_unc[, cols_x]) >= 0, 1, -1)
    # The signs of the full model differ from those of the submodel:
    expect_all_true_tst(s_full[binding] != s_sum[binding], info = fam$family)
    expect_all_true_tst(b_x[binding, ] * s_full[binding] >= 0,
                        info = fam$family)
    # Draws without a binding constraint keep the unconstrained fit:
    expect_equal(prj_coefs(prj)[!binding, , drop = FALSE],
                 b_unc[!binding, , drop = FALSE], tolerance = 1e-12,
                 info = fam$family)
    # The constrained draws equal sign-constrained glm_ridge() fits to the
    # reference model's draws (`ndraws = S` projects all draws). This checks
    # the signs, columns and arguments that the projection passes, not the
    # bounded solver (see the KKT tests above):
    dat <- refm$fetch_data()
    x <- cbind(strip_attr(mo(dat$x)), z = dat$z)
    for (s in which(binding)[1:3]) {
      fit_s <- glm_ridge(x, refm$mu[, s], family = refm$family,
                         weights = refm$wobs, lambda = 1e-4, thresh = 1e-12,
                         cons_cols = 1:4, cons_signs = rep(s_full[s], 4))
      expect_equal(unname(c(prj$outdmin[[s]]$alpha, prj_coefs(prj)[s, ])),
                   unname(c(fit_s$beta0, drop(fit_s$beta))),
                   tolerance = 1e-6, info = fam$family)
    }
  }
})

test_that(paste(
  "divmin() with sign constraints uses the native fits of all draws, fits the",
  "binding draws again and reports the messages of each draw once"
), {
  cols_x <- paste0("mo(x)", 1:4)
  refm <- mo_nonmono_refm(binomial(), fml = y ~ mo(x) + z + w, c_w = 1)
  S <- ncol(refm$mu)
  dat <- refm$fetch_data()
  n <- nrow(dat)
  y_nms <- paste0(".y.", seq_len(S))
  dat[y_nms] <- as.data.frame(refm$mu)
  fml <- mo_formula_env(as.formula(paste0(
    "cbind(", paste(y_nms, collapse = ", "), ") ~ mo(x) + z"
  )))
  signs <- matrix(1, S, 1, dimnames = list(NULL, "mo(x)#"))
  # The calls of divmin_multi() (argument `report`, and whether it gave fits)
  # and of warn_prj_drawwise() (the draws with messages):
  calls_multi <- list()
  calls_warn <- list()
  divmin_multi_orig <- divmin_multi
  warn_prj_drawwise_orig <- warn_prj_drawwise
  divmin_rec <- function(...) {
    calls_multi <<- list()
    calls_warn <<- list()
    with_mocked_bindings(
      # (`throw_warn_sdivmin = TRUE`, because setup.R turns these warnings
      # off with a global option.)
      divmin(formula = fml, data = dat, family = refm$family,
             weights = refm$wobs, projpred_var = matrix(NA, n, S),
             projpred_ws_aug = matrix(NA, n, S), verbose_divmin = FALSE,
             projpred_mo_signs = signs, throw_warn_sdivmin = TRUE, ...),
      divmin_multi = function(..., report = TRUE) {
        out <- divmin_multi_orig(..., report = report)
        calls_multi[[length(calls_multi) + 1]] <<-
          list(report = report, fits = !is.null(out))
        return(out)
      },
      warn_prj_drawwise = function(mssgs_warns_capts, throw_warn = TRUE) {
        calls_warn[[length(calls_warn) + 1]] <<-
          lengths(mssgs_warns_capts) > 0
        warn_prj_drawwise_orig(mssgs_warns_capts, throw_warn = throw_warn)
      }
    )
  }
  fits <- divmin_rec(thresh_conv = 1e-12)
  expect_identical(calls_multi, list(list(report = FALSE, fits = TRUE)))
  b <- do.call(rbind, lapply(fits, function(f) drop(f$beta)))
  expect_all_true_tst(is_mono(b[, cols_x]))
  # Without the native fitters:
  opts_old <- options(projpred.glm_native = FALSE)
  on.exit(options(opts_old), add = TRUE)
  fits_r <- divmin_rec(thresh_conv = 1e-12)
  options(opts_old)
  expect_identical(calls_multi, list(list(report = FALSE, fits = FALSE)))
  b_r <- do.call(rbind, lapply(fits_r, function(f) drop(f$beta)))
  expect_equal(b, b_r, tolerance = 1e-10)
  expect_equal(vapply(fits, "[[", numeric(1), "alpha"),
               vapply(fits_r, "[[", numeric(1), "alpha"), tolerance = 1e-10)
  # With too few iterations, all draws have messages. The binding draws must
  # not report the messages of the native fit in addition to those of the
  # constrained fit:
  expect_warning(divmin_rec(qa_updates_max = 2),
                 "maximum number of quadratic approximation updates")
  expect_length(calls_warn, 1)
  expect_all_true_tst(calls_warn[[1]])
})

test_that(paste(
  "mo_cons_signs() takes the signs of the full model and otherwise the sign",
  "of the sum of the coefficients"
), {
  groups <- structure(list(1:2, 3:4, 5:6), keys = c("a#", "b#", "c#1"))
  beta <- c(1, -2, 3, -1, -0.5, 0.2)
  expect_identical(mo_cons_signs(beta, groups, NULL), c(-1, 1, -1))
  expect_identical(mo_cons_signs(beta, groups, c("a#" = 1, "c#" = 1)),
                   c(1, 1, -1))
})

test_that(paste(
  "a failure of the projection onto the full model gives a warning and no",
  "full-model signs (once per set of projected draws)"
), {
  refm <- mo_nonmono_refm()
  refm$div_minimizer <- function(...) stop("full fit failed")
  p_ref <- get_refdist(refm, ndraws = 4)
  expect_warning(
    signs <- mo_full_signs(p_ref, refm, args_divmin = list()),
    "failed with the error \"full fit failed\""
  )
  expect_identical(dim(signs), c(4L, 0L))
  # The second call uses the cache:
  expect_silent(signs2 <- mo_full_signs(p_ref, refm, args_divmin = list()))
  expect_identical(signs2, signs)
})

test_that(paste(
  "monotonic projections equal the unconstrained ones if no constraint binds"
), {
  sim <- mo_sim()
  refm <- mo_refm(sim, y_gauss ~ mo(x) + mo(f) + z + w)
  prj <- project(refm, predictor_terms = c("mo(x)", "mo(f)", "z"),
                 ndraws = 10, verbose = FALSE)
  opts_old <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts_old), add = TRUE)
  prj_unc <- project(refm, predictor_terms = c("mo(x)", "mo(f)", "z"),
                     ndraws = 10, verbose = FALSE)
  expect_identical(prj_coefs(prj), prj_coefs(prj_unc))
})

test_that(paste(
  "the joint Gaussian solve with refits of the binding draws gives the",
  "draw-wise monotonic projections"
), {
  # About half of the draws have a non-monotonic effect of `x`:
  refm <- mo_nonmono_refm(eff_x = c(0, 0.4, 0.8, 1.2, 1.6), dip_mean = -0.4,
                          dip_sd = 0.4)
  prj_trms <- c("mo(x)", "z")
  cnt_joint <- count_calls(
    project(refm, predictor_terms = prj_trms, ndraws = 20, verbose = FALSE),
    "glm_ridge_gauss_multi", non_null = TRUE
  )
  # The joint solve ran (for the submodel and for the full model):
  expect_identical(cnt_joint$n, 2)
  # The binding draws are solved again exactly (see glm_ridge_gauss_mo()),
  # with no call of glm_ridge():
  n_exact <- integer()
  gauss_mo_orig <- glm_ridge_gauss_mo
  cnt_exact <- count_calls(with_mocked_bindings(
    project(refm, predictor_terms = prj_trms, ndraws = 20, verbose = FALSE),
    glm_ridge_gauss_mo = function(outdmin, draws, ...) {
      out <- gauss_mo_orig(outdmin, draws, ...)
      if (!is.null(out)) n_exact <<- c(n_exact, length(draws))
      out
    }
  ), "mo_cons_args")
  expect_length(n_exact, 1)
  expect_gt(n_exact, 0)
  expect_lt(n_exact, 20)
  expect_identical(cnt_exact$n, 0)
  b_exact <- prj_coefs(cnt_exact$value)
  expect_all_true_tst(is_mono(b_exact[, paste0("mo(x)", 1:4)]))
  expect_identical(
    sum(vapply(cnt_exact$value$outdmin, function(o) {
      isTRUE(o$mo_constrained)
    }, logical(1))),
    n_exact
  )
  # Without the exact solution, the binding draws get the constrained fits of
  # glm_ridge():
  cnt_refit <- count_calls(with_mocked_bindings(
    project(refm, predictor_terms = prj_trms, ndraws = 20, verbose = FALSE),
    glm_ridge_gauss_mo = function(...) NULL
  ), "mo_cons_args")
  expect_equal(cnt_refit$n, n_exact)
  expect_equal(b_exact, prj_coefs(cnt_refit$value), tolerance = 1e-10)
  expect_equal(vapply(cnt_exact$value$outdmin, "[[", numeric(1), "alpha"),
               vapply(cnt_refit$value$outdmin, "[[", numeric(1), "alpha"),
               tolerance = 1e-10)
  # Without the joint solve and without the exact solution of the binding
  # draws (the unconstrained fits come from glm_ridge_native_multi(), the
  # binding draws from glm_ridge()):
  prj_dw <- with_mocked_bindings(
    project(refm, predictor_terms = prj_trms, ndraws = 20, verbose = FALSE),
    glm_ridge_gauss_multi = function(...) NULL,
    glm_ridge_gauss_mo = function(...) NULL
  )
  expect_equal(b_exact, prj_coefs(prj_dw), tolerance = 1e-10)
})

test_that(paste(
  "the exact solution of the binding Gaussian draws equals the constrained",
  "glm_ridge() fits (two sign groups, observation weights, latent family),",
  "and offsets keep glm_ridge()"
), {
  set.seed(3)
  n <- 150
  S <- 4
  dat <- data.frame(x = sample(0:4, n, TRUE),
                    f = factor(sample(c("a", "b"), n, TRUE)))
  eta <- c(0, 1, 0.4, 1.3, 2)[dat$x + 1] -
    (dat$f == "b") * c(0, 1.2, 0.5, 1.5, 2.2)[dat$x + 1]
  for (s in seq_len(S)) {
    dat[[paste0(".y.", s)]] <- eta + rnorm(n, sd = 0.4)
  }
  fml <- mo_formula_env(cbind(.y.1, .y.2, .y.3, .y.4) ~ mo(x) * f)
  sign_mat <- function(sg) {
    matrix(sg, S, length(sg), byrow = TRUE,
           dimnames = list(NULL, names(sg)))
  }
  w_rand <- runif(n, 0.5, 2)
  # (Observation 1 with weight 0, as in LOO CV.)
  w_loo <- replace(w_rand, 1, 0)
  dm <- function(family, signs, w = w_rand, ...) {
    divmin(formula = fml, data = dat, family = family, weights = w,
           projpred_var = matrix(NA, n, S),
           projpred_ws_aug = matrix(NA, n, S), verbose_divmin = FALSE,
           projpred_mo_signs = signs, ...)
  }
  coefs <- function(fits) {
    t(vapply(fits, function(o) c(o$alpha, drop(o$beta)), numeric(10)))
  }
  fam_gauss <- extend_family(gaussian())
  fam_latent <- extend_family(binomial(), latent = TRUE)
  # The signs of the sums of the unconstrained coefficients are 1 for `mo(x)`
  # and -1 for `mo(x):fb`. Case `flip` gives the opposite signs as the signs
  # of the full model; case `nosigns` has no signs of the full model (the
  # signs of the sums apply):
  cases <- list(
    gaussian = list(fam = fam_gauss, sg = c(1, -1)),
    latent = list(fam = fam_latent, sg = c(1, -1)),
    loo = list(fam = fam_latent, sg = c(1, -1), w = w_loo),
    flip = list(fam = fam_gauss, sg = c(-1, 1)),
    nosigns = list(fam = fam_gauss, sg = c(1, -1), no_signs = TRUE)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    signs <- if (isTRUE(cs$no_signs)) {
      matrix(numeric(), S, 0)
    } else {
      sign_mat(stats::setNames(cs$sg, c("mo(x)#", "mo(x):fb#1")))
    }
    w <- cs$w %||% w_rand
    cnt <- count_calls(dm(cs$fam, signs, w = w), "fit_glm_ridge_callback")
    expect_identical(cnt$n, 0, info = nm)
    b <- coefs(cnt$value)
    expect_true(all(vapply(cnt$value, function(o) isTRUE(o$mo_constrained),
                           logical(1))), info = nm)
    # The signs of the two groups:
    expect_all_true_tst(cs$sg[1] * b[, 2:5] >= 0, info = nm)
    expect_all_true_tst(cs$sg[2] * b[, 7:10] >= 0, info = nm)
    fits_r <- with_mocked_bindings(dm(cs$fam, signs, w = w),
                                   glm_ridge_gauss_mo = function(...) NULL)
    expect_equal(b, coefs(fits_r), tolerance = 1e-10, info = nm)
  }
  # With offsets, glm_ridge() fits the binding draws:
  cnt_offs <- count_calls(dm(fam_gauss, sign_mat(c("mo(x)#" = 1,
                                                   "mo(x):fb#1" = -1)),
                             offset = rep(0.1, n)),
                          "fit_glm_ridge_callback")
  expect_gt(cnt_offs$n, 0)
  b_offs <- coefs(cnt_offs$value)
  expect_all_true_tst(b_offs[, 2:5] >= -1e-8)
  expect_all_true_tst(b_offs[, 7:10] <= 1e-8)
})

test_that(paste(
  "the parallel case of divmin() gives the same monotonic projections"
), {
  # The parallel branch of divmin() without workers: par_lapply() runs its
  # tasks in this R session (`.backend = NULL`).
  n_par <- 0L
  par_lapply_orig <- get("par_lapply", envir = asNamespace("projpred"))
  # (Without the exact solution of the binding Gaussian draws, which needs no
  # draw-wise fits, see glm_ridge_gauss_mo().)
  testthat::local_mocked_bindings(
    par_backend = function(...) "future",
    par_lapply = function(..., .backend) {
      n_par <<- n_par + 1L
      par_lapply_orig(..., .backend = NULL)
    },
    glm_ridge_gauss_mo = function(...) NULL,
    .package = "projpred"
  )
  opts_old <- options(projpred.parallel_proj_trigger = Inf)
  on.exit(options(opts_old), add = TRUE)
  for (fam in list(gaussian(), binomial())) {
    refm <- mo_nonmono_refm(fam, eff_x = c(0, 0.4, 0.8, 1.2, 1.6),
                            dip_mean = -0.4, dip_sd = 0.4)
    options(projpred.parallel_proj_trigger = Inf)
    n_par <- 0L
    prj_seq <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = 20,
                       verbose = FALSE)
    expect_identical(n_par, 0L, info = fam$family)
    options(projpred.parallel_proj_trigger = 1)
    prj_par <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = 20,
                       verbose = FALSE)
    expect_gt(n_par, 0L)
    expect_equal(prj_coefs(prj_par), prj_coefs(prj_seq), tolerance = 1e-12,
                 info = fam$family)
  }
})

test_that(paste(
  "the signs from the full model are computed once per set of projected",
  "draws"
), {
  refm <- mo_nonmono_refm()
  cnt <- count_calls(
    varsel(refm, nclusters = 4, nclusters_pred = 6, seed = 3906,
           verbose = FALSE),
    "mo_fit_coefs"
  )
  # One full-model projection for the search (4 clusters) and one for the
  # performance evaluation (6 clusters):
  expect_identical(cnt$n, 4 + 6)
  expect_setequal(ranking(cnt$value)$fulldata, c("mo(x)", "z", "mo(x2)"))
})

test_that(paste(
  "monotonic projections work in LOO CV with validated search, in the",
  "latent projection and with a multilevel reference model"
), {
  opts_old <- options(projpred.warn_psis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  cols_x <- paste0("mo(x)", 1:4)
  refm <- mo_nonmono_refm()
  cv_loo <- muffle_warning(muffle_warning(cv_varsel(
    refm, cv_method = "LOO", validate_search = TRUE, nloo = 3, nclusters = 3,
    nclusters_pred = 6, seed = 3906, verbose = FALSE
  ), "Some Pareto k diagnostic values are too high"), "Not enough tail samples")
  expect_all_true_tst(is.finite(summary(cv_loo)$perf_sub$elpd))
  # The projection onto the submodel with all terms (`nterms = 3` would give
  # the reference model draws, see test_full_size_ref.R):
  prj <- project(cv_loo, predictor_terms = cv_loo$predictor_ranking,
                 ndraws = 20, verbose = FALSE)
  expect_all_true_tst(is_mono(prj_coefs(prj)[, cols_x]))
  # Latent projection:
  refm_lat <- suppressMessages(mo_nonmono_refm(binomial(), latent = TRUE))
  prj_lat <- project(refm_lat, predictor_terms = c("mo(x)", "z"), ndraws = 20,
                     verbose = FALSE)
  b_lat <- prj_coefs(prj_lat)[, cols_x]
  expect_all_true_tst(is_mono(b_lat))
  expect_gt(sum(rowSums(abs(b_lat)) > 0), 0)
  # Multilevel reference model (the full model is projected on the fixed
  # basis, see divmin_mlvl_fixed()), GLM submodel. (With the draw-wise fits of
  # lme4::lmer(), lme4 warns about the full-model fits because `g` has no
  # effect.)
  skip_if_not_installed("lme4")
  refm_ml <- mo_nonmono_refm(fml = y ~ mo(x) + z + (1 | g), sd_g = 0.7,
                            c_h = 0.5)
  prj_ml <- muffle_warning(muffle_warning(muffle_warning(
    project(refm_ml, predictor_terms = c("mo(x)", "z"), ndraws = 20,
            verbose = FALSE),
    "Model failed to converge"
  ), "Model is nearly unidentifiable"), "might not have converged")
  expect_all_true_tst(is_mono(prj_coefs(prj_ml)[, cols_x]))
})

# KKT conditions of the generalized least-squares step of the constrained
# multilevel fit `fit` (an lmerMod object) with the constraints
# signs[k] * beta[cols[k]] >= 0: the largest gradient of the free coefficients
# (relative to the largest gradient) and the smallest signed gradient of the
# coefficients at the bound 0 (must be nonnegative).
lmm_kkt <- function(fit, cols, signs) {
  X <- lme4::getME(fit, "X")
  sw <- sqrt(stats::weights(fit))
  LtZt <- lme4::getME(fit, "Lambdat") %*% lme4::getME(fit, "Zt") %*%
    Matrix::Diagonal(x = sw)
  L <- Matrix::Cholesky(Matrix::tcrossprod(LtZt), LDL = FALSE, Imult = 1)
  vinv <- function(a) {
    as.matrix(a) - as.matrix(Matrix::crossprod(
      LtZt, Matrix::solve(L, LtZt %*% as.matrix(a), system = "A")
    ))
  }
  Xw <- X * sw
  beta <- lme4::fixef(fit)
  g <- drop(crossprod(Xw, vinv(Xw)) %*% beta -
              crossprod(Xw, vinv(lme4::getME(fit, "y") * sw)))
  bound <- seq_along(beta) %in% cols & beta == 0
  list(free = max(abs(g[!bound])) / max(abs(g)),
       bound = min(c(Inf, (g * signs[match(seq_along(beta), cols)])[bound])))
}

test_that(paste(
  "monotonic projections onto Gaussian multilevel submodels satisfy the KKT",
  "conditions and predict new data"
), {
  skip_if_not_installed("lme4")
  # (The submodels include the full model, for which projpred warns.) This
  # test is for the draw-wise fits of lme4::lmer() (without the option, the
  # fits are those on the fixed basis, see divmin_mlvl_fixed() and the next
  # test):
  opts_old <- options(projpred.warn_instable_projections = FALSE,
                      projpred.mlvl_fixed_basis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  cols_x <- paste0("mo(x)", 1:4)
  trms <- c("mo(x)", "z", "(1 | g)")
  refm <- mo_nonmono_refm(fml = y ~ mo(x) + z + (1 | g), sd_g = 0.7,
                          c_h = 0.5, eff_x = c(0, 0.4, 0.8, 1.2, 1.6),
                          dip_mean = -0.4,
                          dip_sd = 0.4)
  prj <- project(refm, predictor_terms = trms, ndraws = 10, verbose = FALSE)
  fixefs <- t(vapply(prj$outdmin, lme4::fixef, numeric(6)))
  expect_all_true_tst(is_mono(fixefs[, cols_x]))
  opts_old2 <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts_old2), add = TRUE)
  prj_unc <- project(refm, predictor_terms = trms, ndraws = 10,
                     verbose = FALSE)
  fixefs_unc <- t(vapply(prj_unc$outdmin, lme4::fixef, numeric(6)))
  binding <- !is_mono(fixefs_unc[, cols_x])
  expect_gt(sum(binding), 0)
  expect_lt(sum(binding), 10)
  # Draws without a binding constraint keep the lmer() fit:
  expect_equal(fixefs[!binding, ], fixefs_unc[!binding, ], tolerance = 1e-12)
  # The submodel is the full model, so the signs are those of the
  # unconstrained fits:
  s_full <- ifelse(rowSums(fixefs_unc[, cols_x]) >= 0, 1, -1)
  for (s in which(binding)) {
    fit <- prj$outdmin[[s]]
    kkt <- lmm_kkt(fit, cols = 2:5, signs = rep(s_full[s], 4))
    expect_lt(kkt$free, 1e-8)
    expect_gt(kkt$bound, -1e-8)
    # The lmerMod object: fitted values, conditional modes and sigma for the
    # constrained coefficients:
    X <- lme4::getME(fit, "X")
    Zt <- as.matrix(lme4::getME(fit, "Zt"))
    Lt <- as.matrix(lme4::getME(fit, "Lambdat"))
    w <- stats::weights(fit)
    y <- lme4::getME(fit, "y")
    beta <- lme4::fixef(fit)
    u <- lme4::getME(fit, "u")
    expect_equal(unname(fitted(fit)),
                 unname(drop(X %*% beta +
                               t(Zt) %*% as.matrix(lme4::getME(fit, "b")))),
                 tolerance = 1e-10)
    lhs <- Lt %*% Zt %*% (w * t(Zt)) %*% t(Lt) + diag(nrow(Lt))
    rhs <- Lt %*% Zt %*% (w * (y - drop(X %*% beta)))
    expect_equal(drop(lhs %*% u), drop(rhs), tolerance = 1e-8)
    pwrss <- sum(w * (y - fitted(fit))^2) + sum(u^2)
    expect_equal(sigma(fit)^2, pwrss / (nrow(X) - ncol(X)), tolerance = 1e-10)
  }
  # Predictions for new data equal the predictions for the same training
  # observations:
  nd <- refm$fetch_data()[c(3, 8, 20, 41), ]
  pred_train <- proj_linpred(prj)$pred
  pred_new <- proj_linpred(prj, newdata = nd)$pred
  expect_equal(unname(pred_new), unname(pred_train[, rows_of(nd)]),
               tolerance = 1e-10)
})

test_that(paste(
  "the monotonic fits on the fixed basis satisfy the KKT conditions at the",
  "shared penalty (with negative signs, observation weights and a factor",
  "interaction)"
), {
  set.seed(3)
  n <- 150
  dat <- data.frame(x = sample(0:4, n, TRUE),
                    f = factor(sample(c("a", "b"), n, TRUE)),
                    g = factor(sample(1:8, n, TRUE)))
  eta <- c(0, 1, 0.4, 1.3, 2)[dat$x + 1] + rnorm(8)[dat$g]
  # Within level "b" of `f`, a non-monotonic decrease of the effect of `x`:
  eta_f <- eta - (dat$f == "b") * c(0, 1.2, 0.5, 1.5, 2.2)[dat$x + 1]
  noise <- matrix(rnorm(n * 3, sd = 0.4), n, 3)
  w_rand <- runif(n, 0.5, 2)
  # `signs`: the signs of the sign groups (by key). In `mo(x) * f`, the
  # unconstrained column `fb` lies between the two groups:
  cases <- list(
    pos = list(rhs = ~ mo(x), y = eta + noise, w = rep(1, n),
               signs = c("mo(x)#" = 1)),
    neg_w = list(rhs = ~ mo(x), y = -(eta + noise), w = w_rand,
                 signs = c("mo(x)#" = -1)),
    inter = list(rhs = ~ mo(x) * f, y = eta_f + noise, w = w_rand,
                 signs = c("mo(x)#" = 1, "mo(x):fb#1" = -1))
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    w <- cs$w
    for (s in 1:3) dat[[paste0(".y.", s)]] <- cs$y[, s]
    x_mat <- model.matrix(mo_formula_env(cs$rhs), data = dat)
    # The sign of each column (0: no constraint):
    sgn <- rep(0, ncol(x_mat))
    sgn[grepl("^mo\\(x\\)[0-9]$", colnames(x_mat))] <- cs$signs[["mo(x)#"]]
    if ("mo(x):fb#1" %in% names(cs$signs)) {
      sgn[grepl(":fb$", colnames(x_mat))] <- cs$signs[["mo(x):fb#1"]]
    }
    fml <- mo_formula_env(update(cs$rhs, cbind(.y.1, .y.2, .y.3) ~ . +
                                   (1 | g)))
    dm <- function(signs) {
      divmin(formula = fml, data = dat, family = extend_family(gaussian()),
             weights = w, projpred_var = matrix(NA, n, 3),
             projpred_ws_aug = matrix(NA, n, 3), verbose_divmin = FALSE,
             projpred_mo_signs = signs, regul = 1e-6)
    }
    fits_unc <- dm(NULL)
    cnt <- count_calls(
      dm(matrix(cs$signs, 3, length(cs$signs), byrow = TRUE,
                dimnames = list(NULL, names(cs$signs)))),
      "mo_lmer_cons"
    )
    fits <- cnt$value
    expect_identical(cnt$n_all, 0, info = nm)
    expect_all_true_tst(vapply(c(fits, fits_unc), inherits, logical(1),
                               "projpred_mlvl"), info = nm)
    lam <- fits[[1]]$optinfo$lambda[["g"]]
    expect_identical(lam, fits_unc[[1]]$optinfo$lambda[["g"]], info = nm)
    n_bound <- 0
    for (s in 1:3) {
      info_s <- paste(nm, s)
      b <- coef(fits[[s]])[colnames(x_mat)]
      b_unc <- coef(fits_unc[[s]])[colnames(x_mat)]
      expect_true(any(sgn * b_unc < 0), info = info_s)
      expect_all_true_tst(sgn * b >= 0, info = info_s)
      u <- fits[[s]]$ranef$g
      r <- dat[[paste0(".y.", s)]] - drop(x_mat %*% b) -
        unname(u[as.character(dat$g)])
      # The gradient of sum(w * r^2) + lam * sum(u^2) (divided by -2) with
      # respect to the coefficients and the group-level effects:
      grad_b <- drop(crossprod(x_mat, w * r))
      grad_u <- tapply(w * r, dat$g, sum)[names(u)] - lam * u
      scl <- max(abs(crossprod(x_mat, w * dat[[paste0(".y.", s)]])))
      bound <- sgn != 0 & b == 0
      n_bound <- n_bound + sum(bound)
      expect_lt(max(abs(grad_b[!bound])) / scl, 1e-5)
      expect_lt(max(abs(grad_u)) / scl, 1e-5)
      # A coefficient at the bound does not decrease the criterion in the
      # direction of its sign:
      expect_all_true_tst(sgn[bound] * grad_b[bound] / scl < 1e-5,
                          info = info_s)
      # The residual variance of the constrained solution:
      expect_equal(unname(fits[[s]]$optinfo$sigma2),
                   (sum(w * r^2) + lam * sum(u^2)) / (n - ncol(x_mat)),
                   tolerance = 1e-5, info = info_s)
    }
    expect_gt(n_bound, 0)
  }
})

test_that(paste(
  "the monotonic fits on the fixed basis satisfy the KKT conditions also",
  "with a group-level variance near 0 (a large penalty)"
), {
  set.seed(5)
  n <- 150
  dat <- data.frame(x = sample(0:4, n, TRUE),
                    g = factor(sample(1:8, n, TRUE)))
  # No group-level effects, and noise without group means, so the REML
  # estimate of the group-level variance is near 0 (a large penalty). Draw 1
  # has a monotonic effect (its fit stays unconstrained), draws 2 and 3 a
  # non-monotonic one:
  noise <- matrix(rnorm(n * 3, sd = 0.4), n, 3)
  noise <- noise - apply(noise, 2, function(e) ave(e, dat$g))
  y <- cbind(c(0, 1, 2, 3, 4)[dat$x + 1],
             c(0, 1, 0.4, 1.3, 2)[dat$x + 1],
             c(0, 1, 0.4, 1.3, 2)[dat$x + 1]) + noise
  for (s in 1:3) dat[[paste0(".y.", s)]] <- y[, s]
  x_mat <- model.matrix(mo_formula_env(~ mo(x)), data = dat)
  sgn <- c(0, rep(1, 4))
  fml <- mo_formula_env(cbind(.y.1, .y.2, .y.3) ~ mo(x) + (1 | g))
  dm <- function(signs) {
    divmin(formula = fml, data = dat, family = extend_family(gaussian()),
           weights = rep(1, n), projpred_var = matrix(NA, n, 3),
           projpred_ws_aug = matrix(NA, n, 3), verbose_divmin = FALSE,
           projpred_mo_signs = signs)
  }
  fits_unc <- dm(NULL)
  wrns <- character()
  out <- capture.output(
    cnt <- withCallingHandlers(
      count_calls(dm(matrix(1, 3, 1, dimnames = list(NULL, "mo(x)#"))),
                  "mo_lmer_cons"),
      warning = function(w) {
        wrns <<- c(wrns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    type = "message"
  )
  expect_length(wrns, 0)
  expect_false(any(grepl("singular", out)))
  fits <- cnt$value
  expect_identical(cnt$n_all, 0)
  expect_s3_class(fits[[1]], "projpred_mlvl")
  # (The REML criterion is flat for large penalties, so the optimizer can
  # stop before the bound of the penalty; the group-level SD is near 0 at
  # the point where it stops.)
  expect_lt(max(fits_unc[[1]]$sd), 1e-3)
  lam <- fits[[1]]$optinfo$lambda[["g"]]
  expect_identical(lam, fits_unc[[1]]$optinfo$lambda[["g"]])
  # Draw 1 keeps its unconstrained fit:
  expect_all_true_tst(sgn * coef(fits_unc[[1]])[colnames(x_mat)] >= 0)
  expect_equal(coef(fits[[1]]), coef(fits_unc[[1]]), tolerance = 1e-12)
  n_bound <- 0
  for (s in 2:3) {
    b <- coef(fits[[s]])[colnames(x_mat)]
    expect_true(any(sgn * coef(fits_unc[[s]])[colnames(x_mat)] < 0),
                info = s)
    expect_all_true_tst(sgn * b >= 0, info = s)
    u <- fits[[s]]$ranef$g
    r <- y[, s] - drop(x_mat %*% b) - unname(u[as.character(dat$g)])
    grad_b <- drop(crossprod(x_mat, r))
    grad_u <- tapply(r, dat$g, sum)[names(u)] - lam * u
    scl <- max(abs(crossprod(x_mat, y[, s])))
    bound <- sgn != 0 & b == 0
    n_bound <- n_bound + sum(bound)
    expect_lt(max(abs(grad_b[!bound])) / scl, 1e-5)
    expect_lt(max(abs(grad_u)) / scl, 1e-5)
    expect_all_true_tst(sgn[bound] * grad_b[bound] / scl < 1e-5, info = s)
    # The residual variance of the constrained solution:
    expect_equal(unname(fits[[s]]$optinfo$sigma2),
                 (sum(r^2) + lam * sum(u^2)) / (n - ncol(x_mat)),
                 tolerance = 1e-5, info = s)
  }
  expect_gt(n_bound, 0)
})

test_that(paste(
  "if the constrained solution on the fixed basis fails, the draws get the",
  "constrained fits of lme4::lmer()"
), {
  set.seed(3)
  n <- 150
  dat <- data.frame(x = sample(0:4, n, TRUE),
                    g = factor(sample(1:8, n, TRUE)))
  eta <- c(0, 1, 0.4, 1.3, 2)[dat$x + 1] + rnorm(8)[dat$g]
  for (s in 1:3) dat[[paste0(".y.", s)]] <- eta + rnorm(n, sd = 0.4)
  dm <- function() {
    divmin(
      formula = mo_formula_env(cbind(.y.1, .y.2, .y.3) ~ mo(x) + (1 | g)),
      data = dat, family = extend_family(gaussian()), weights = rep(1, n),
      projpred_var = matrix(NA, n, 3), projpred_ws_aug = matrix(NA, n, 3),
      verbose_divmin = FALSE,
      projpred_mo_signs = matrix(1, 3, 1, dimnames = list(NULL, "mo(x)#"))
    )
  }
  local_mocked_bindings(mlvl_fixed_mo_fix = function(...) stop("Failed."))
  cnt <- count_calls(dm(), "mo_lmer_cons")
  expect_identical(cnt$n_all, 3)
  for (fit in cnt$value) {
    expect_s4_class(fit, "lmerMod")
    expect_all_true_tst(lme4::fixef(fit)[-1] >= -1e-8)
  }
  # An internal error is thrown again:
  local_mocked_bindings(
    mlvl_fixed_mo_fix = function(...) stop("Internal error: a test.")
  )
  expect_error(dm(), "^Internal error: a test")
})

test_that(paste(
  "monotonic projections onto Gaussian random-intercept submodels use the",
  "fits on the fixed basis and predict new data"
), {
  opts_old <- options(projpred.warn_instable_projections = FALSE,
                      projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  cols_x <- paste0("mo(x)", 1:4)
  trms <- c("mo(x)", "z", "(1 | g)")
  refm <- mo_nonmono_refm(fml = y ~ mo(x) + z + (1 | g), sd_g = 0.7,
                          c_h = 0.5, eff_x = c(0, 0.4, 0.8, 1.2, 1.6),
                          dip_mean = -0.4, dip_sd = 0.4)
  cnt <- count_calls(
    project(refm, predictor_terms = trms, ndraws = 10, verbose = FALSE),
    "mo_lmer_cons"
  )
  prj <- cnt$value
  expect_identical(cnt$n_all, 0)
  expect_all_true_tst(vapply(prj$outdmin, inherits, logical(1),
                             "projpred_mlvl"))
  coefs <- t(vapply(prj$outdmin, coef, numeric(6)))
  expect_all_true_tst(is_mono(coefs[, cols_x]))
  options(projpred.mo_monotone = FALSE)
  prj_unc <- project(refm, predictor_terms = trms, ndraws = 10,
                     verbose = FALSE)
  coefs_unc <- t(vapply(prj_unc$outdmin, coef, numeric(6)))
  binding <- !is_mono(coefs_unc[, cols_x])
  expect_gt(sum(binding), 0)
  expect_lt(sum(binding), 10)
  # Draws without a binding constraint keep the unconstrained solution:
  expect_equal(coefs[!binding, ], coefs_unc[!binding, ], tolerance = 1e-12)
  # Predictions for new data equal the predictions for the same training
  # observations:
  nd <- refm$fetch_data()[c(3, 8, 20, 41), ]
  pred_train <- proj_linpred(prj)$pred
  pred_new <- proj_linpred(prj, newdata = nd)$pred
  expect_equal(unname(pred_new), unname(pred_train[, rows_of(nd)]),
               tolerance = 1e-10)
})

test_that(paste(
  "the constrained ML fit of a multilevel submodel equals the lmer() ML fit",
  "without the columns at the bound (with observation weights)"
), {
  skip_if_not_installed("lme4")
  refm <- mo_nonmono_refm(fml = y ~ mo(x) + z + (z | g), sd_g = 0.7,
                          c_h = 0.5)
  dat <- refm$fetch_data()
  dat$y1 <- refm$mu[, 1]
  set.seed(4117)
  wts <- runif(nrow(dat), 0.5, 2)
  for (re in c("(1 | g)", "(z | g)")) {
    fml <- mo_formula_env(as.formula(paste("y1 ~ mo(x) + z +", re)))
    args <- list(data = dat, weights = wts, REML = FALSE,
                 control = lme4::lmerControl())
    fit_u <- do.call(lme4::lmer, c(list(formula = fml), args))
    b_u <- lme4::fixef(fit_u)[2:5]
    expect_false(all(b_u >= 0) || all(b_u <= 0), info = re)
    # Positive signs (the reference model's effect of `x`):
    fit_c <- mo_lmer_cons(fit_u, fml, args, c("mo(x)#" = 1))
    beta <- lme4::fixef(fit_c)
    bound <- which(seq_along(beta) %in% 2:5 & beta == 0)
    expect_gt(length(bound), 0)
    expect_all_true_tst(beta[2:5] >= 0)
    # The ML fit without the columns at the bound:
    dat$xr <- I(lme4::getME(fit_u, "X")[, -bound, drop = FALSE])
    fit_r <- lme4::lmer(as.formula(paste("y1 ~ 0 + xr +", re)), data = dat,
                        weights = wts, REML = FALSE)
    expect_equal(unname(beta[-bound]), unname(lme4::fixef(fit_r)),
                 tolerance = 1e-5, info = re)
    expect_equal(unname(lme4::getME(fit_c, "theta")),
                 unname(lme4::getME(fit_r, "theta")), tolerance = 1e-4,
                 info = re)
    expect_equal(deviance(fit_c), deviance(fit_r), tolerance = 1e-8,
                 info = re)
  }
})

test_that(paste(
  "monotonic projections use the signs from the full model, and without them",
  "the signs of the sums of the unconstrained coefficients (GLM and LMM",
  "submodels)"
), {
  skip_if_not_installed("lme4")
  opts_old <- options(projpred.warn_instable_projections = FALSE,
                      projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  cols_x <- paste0("mo(x)", 1:4)
  # `w` decreases with `x`, so the signs from the full model and the signs of
  # the sums differ:
  cases <- list(
    glm = list(fml = y ~ mo(x) + z + w, trms = c("mo(x)", "z")),
    lmm = list(fml = y ~ mo(x) + z + w + (1 | g),
               trms = c("mo(x)", "z", "(1 | g)"))
  )
  for (nm in names(cases)) {
    refm <- mo_nonmono_refm(fml = cases[[nm]]$fml, c_w = 1, sd_g = 0.7,
                            c_h = 0.5)
    trms_full <- c(cases[[nm]]$trms, "w")
    prj <- project(refm, predictor_terms = cases[[nm]]$trms, ndraws = 10,
                   verbose = FALSE)
    prj_sum <- with_mocked_bindings(
      project(refm, predictor_terms = cases[[nm]]$trms, ndraws = 10,
              verbose = FALSE),
      mo_full_signs = function(p_ref, ...) {
        matrix(numeric(), nrow = NCOL(p_ref$mu), ncol = 0)
      }
    )
    options(projpred.mo_monotone = FALSE)
    prj_unc <- project(refm, predictor_terms = cases[[nm]]$trms, ndraws = 10,
                       verbose = FALSE)
    prj_full <- project(refm, predictor_terms = trms_full, ndraws = 10,
                        verbose = FALSE)
    options(projpred.mo_monotone = TRUE)
    coefs_of <- function(p) {
      t(vapply(p$outdmin, function(f) mo_fit_coefs(f)[cols_x], numeric(4)))
    }
    b_unc <- coefs_of(prj_unc)
    binding <- !is_mono(b_unc)
    expect_gt(sum(binding), 0)
    s_sum <- ifelse(rowSums(b_unc) >= 0, 1, -1)
    s_full <- ifelse(rowSums(coefs_of(prj_full)) >= 0, 1, -1)
    expect_all_true_tst(s_full[binding] != s_sum[binding], info = nm)
    b_x <- coefs_of(prj)
    expect_all_true_tst(is_mono(b_x), info = nm)
    expect_all_true_tst(b_x[binding, ] * s_full[binding] >= 0, info = nm)
    b_sum <- coefs_of(prj_sum)
    expect_all_true_tst(is_mono(b_sum), info = nm)
    expect_all_true_tst(b_sum[binding, ] * s_sum[binding] >= 0, info = nm)
  }
})

test_that(paste(
  "monotonic projections onto multilevel submodels work in the latent",
  "projection and throw an error for non-Gaussian families"
), {
  skip_if_not_installed("lme4")
  # (The submodels include the full model, for which projpred warns.)
  opts_old <- options(projpred.warn_instable_projections = FALSE,
                      projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  cols_x <- paste0("mo(x)", 1:4)
  trms <- c("mo(x)", "z", "(1 | g)")
  refm_lat <- suppressMessages(mo_nonmono_refm(
    binomial(), fml = y ~ mo(x) + z + (1 | g), sd_g = 0.7, c_h = 0.5,
    latent = TRUE
  ))
  prj_lat <- project(refm_lat, predictor_terms = trms, ndraws = 10,
                     verbose = FALSE)
  # (The fits on the fixed basis, see divmin_mlvl_fixed().)
  expect_all_true_tst(vapply(prj_lat$outdmin, inherits, logical(1),
                             "projpred_mlvl"))
  fixefs <- t(vapply(prj_lat$outdmin, mo_fit_coefs, numeric(6)))
  expect_all_true_tst(is_mono(fixefs[, cols_x]))
  options(projpred.mo_monotone = FALSE)
  prj_lat_unc <- project(refm_lat, predictor_terms = trms, ndraws = 10,
                         verbose = FALSE)
  options(projpred.mo_monotone = TRUE)
  fixefs_unc <- t(vapply(prj_lat_unc$outdmin, mo_fit_coefs, numeric(6)))
  expect_gt(sum(!is_mono(fixefs_unc[, cols_x])), 0)
  refm_bin <- mo_nonmono_refm(binomial(), fml = y ~ mo(x) + z + (1 | g),
                              sd_g = 0.7, c_h = 0.5)
  expect_error(
    project(refm_bin, predictor_terms = trms, ndraws = 4, verbose = FALSE),
    "do not support multilevel submodels with a non-Gaussian family"
  )
})

test_that(paste(
  "monotonic projections throw errors for unsupported cases before the",
  "search or the projection starts"
), {
  opts_old <- options(projpred.warn_instable_projections = FALSE,
                      projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  # get_refdist() runs at the start of each search and projection:
  expect_error_early <- function(expr, msg) {
    with_mocked_bindings(
      expect_error(expr, msg),
      get_refdist = function(...) stop("The search started.")
    )
  }
  refm_s <- mo_nonmono_refm(fml = y ~ mo(x) + s(z))
  expect_error_early(varsel(refm_s, verbose = FALSE),
                     "do not support reference models with smooth terms")
  expect_error_early(project(refm_s, predictor_terms = "mo(x)",
                             verbose = FALSE),
                     "do not support reference models with smooth terms")
  refm <- mo_nonmono_refm()
  expect_error_early(varsel(refm, method = "L1", verbose = FALSE),
                     "do not support L1 search")
  refm_c <- refm
  refm_c$div_minimizer <- function(...) divmin(...)
  expect_error_early(varsel(refm_c, verbose = FALSE),
                     "do not support custom divergence minimizers")
  opts_old2 <- options(projpred.glm_fitter = "fit_glm_callback")
  on.exit(options(opts_old2), add = TRUE)
  expect_error_early(varsel(refm, verbose = FALSE),
                     "do not support other submodel fitters")
  # Multilevel submodels in project() do not use this fitter:
  expect_silent(check_mo_monotone(refm, c("mo(x)", "(1 | g)")))
  expect_error(check_mo_monotone(refm, c("mo(x)", "(1 | g)"),
                                 method = "forward"),
               "do not support other submodel fitters")
  options(opts_old2)
  expect_error(check_mo_monotone(refm, c("z", "I(2 * mo(x))")),
               "do not support mo\\(\\) calls inside other calls")
  # A nested mo() call in the reference model formula (used for the signs
  # from the full model), also if the search terms leave it out:
  refm_n <- mo_nonmono_refm(fml = y ~ mo(x2) + I(2 * mo(x)))
  expect_error(check_mo_monotone(refm_n, "mo(x2)"),
               "do not support mo\\(\\) calls inside other calls")
  # Terms that contain `+` (also without mo() terms):
  expect_silent(check_mo_monotone(refm, c("(1 + z | g)", "I(x2 + z)")))
  expect_silent(check_mo_monotone(refm, c("mo(x) + I(x2 + z)", "1")))
  refm_ia <- mo_nonmono_refm(fml = y ~ mo(x) + mo(x2) + mo(x):mo(x2))
  expect_error_early(varsel(refm_ia, verbose = FALSE),
                     "do not support terms with more than one mo\\(\\) call")
  refm_bin <- mo_nonmono_refm(binomial(), fml = y ~ mo(x) + z + (1 | g),
                              sd_g = 0.7, c_h = 0.5)
  expect_error_early(
    varsel(refm_bin, verbose = FALSE),
    "do not support multilevel submodels with a non-Gaussian family"
  )
  # Without such terms in `search_terms`, the search runs:
  vs_ia <- varsel(refm_ia, search_terms = c("mo(x)", "mo(x2)"),
                  nclusters = 2, nclusters_pred = 3, seed = 3906,
                  verbose = FALSE)
  expect_setequal(ranking(vs_ia)$fulldata, c("mo(x)", "mo(x2)"))
  # A reference model without mo() terms, with a term that contains `+`:
  refm_i <- mo_nonmono_refm(fml = y ~ I(x2 + z) + z)
  vs_i <- varsel(refm_i, nclusters = 2, nclusters_pred = 3, seed = 3906,
                 verbose = FALSE)
  expect_setequal(ranking(vs_i)$fulldata, c("I(x2 + z)", "z"))
  # With unconstrained projections, the checks do not apply:
  options(projpred.mo_monotone = FALSE)
  expect_s3_class(project(refm_s, predictor_terms = "mo(x)", ndraws = 4,
                          verbose = FALSE), "projection")
})

test_that(paste(
  "the checks in proj_to_submodl() stop unsupported monotonic projections",
  "also without the early checks"
), {
  opts_old <- options(projpred.warn_instable_projections = FALSE)
  on.exit(options(opts_old), add = TRUE)
  refm_bin <- mo_nonmono_refm(binomial(), fml = y ~ mo(x) + z + (1 | g),
                              sd_g = 0.7, c_h = 0.5)
  expect_error(
    with_mocked_bindings(
      project(refm_bin, predictor_terms = c("mo(x)", "z", "(1 | g)"),
              ndraws = 4, verbose = FALSE),
      check_mo_monotone = function(...) invisible(TRUE)
    ),
    "multilevel submodels with a non-Gaussian family"
  )
  refm_c <- mo_nonmono_refm()
  refm_c$div_minimizer <- function(...) divmin(...)
  expect_error(
    with_mocked_bindings(
      project(refm_c, predictor_terms = c("mo(x)", "z"), ndraws = 4,
              verbose = FALSE),
      check_mo_monotone = function(...) invisible(TRUE)
    ),
    "custom divergence minimizers"
  )
})

test_that(paste(
  "monotonic projections throw an error for terms with two mo() calls, but",
  "not for submodels without such terms"
), {
  refm <- mo_nonmono_refm(fml = y ~ mo(x) + mo(x2) + mo(x):mo(x2))
  trms_ia <- c("mo(x)", "mo(x2)", "mo(x):mo(x2)")
  expect_error(project(refm, predictor_terms = trms_ia, ndraws = 4,
                       verbose = FALSE),
               "more than one mo\\(\\) call")
  prj <- project(refm, predictor_terms = c("mo(x)", "mo(x2)"), ndraws = 4,
                 verbose = FALSE)
  expect_all_true_tst(is_mono(prj_coefs(prj)[, paste0("mo(x)", 1:4)]))
  opts_old <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts_old), add = TRUE)
  expect_s3_class(project(refm, predictor_terms = trms_ia, ndraws = 4,
                          verbose = FALSE), "projection")
})

# Monotonic effects in the parametrization of brms ------------------------

test_that("mo_effects() gives the b and zeta of the brms parametrization", {
  skip_if_not_installed("posterior")
  sim <- mo_sim(x_min = -2L)
  refm <- mo_refm(sim, y_gauss ~ mo(x) + mo(f) + z + w)
  prj <- project(refm, predictor_terms = c("mo(x)", "mo(f)", "z", "w"),
                 ndraws = sim$S, verbose = FALSE)
  eff <- mo_effects(prj)
  expect_s3_class(eff, "draws_matrix")
  nms_x <- c("bsp_mox", paste0("simo_mox1[", 1:4, "]"))
  nms_f <- c("bsp_mof", "simo_mof1[1]", "simo_mof1[2]")
  expect_identical(posterior::variables(eff), c(nms_x, nms_f))
  eff <- unclass(posterior::merge_chains(eff))
  # The projection onto the full model reproduces the reference model draw by
  # draw (up to the ridge penalty of the submodel fitter):
  expect_equal(unname(eff[, "bsp_mox"]), unname(sim$b[, "bx"]),
               tolerance = 1e-4)
  expect_equal(unname(eff[, "bsp_mof"]), unname(sim$b[, "bf"]),
               tolerance = 1e-4)
  expect_equal(unname(eff[, nms_x[-1]]),
               matrix(sim$zeta_x, sim$S, 4, byrow = TRUE), tolerance = 1e-4)
  expect_equal(unname(eff[, nms_f[-1]]),
               matrix(sim$zeta_f, sim$S, 2, byrow = TRUE), tolerance = 1e-4)
  # A list of projections gives a list:
  prjs <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = 4,
                  verbose = FALSE)
  expect_identical(posterior::variables(mo_effects(list(prjs, prj))[[1]]),
                   nms_x)
  expect_error(mo_effects(refm), "must be of class `projection`")
  prj_z <- project(refm, predictor_terms = "z", ndraws = 4, verbose = FALSE)
  expect_error(mo_effects(prj_z), "no mo\\(\\) terms")
})

test_that(paste(
  "mo_effects() names interactions as brms, keeps the weights and gives `NA`",
  "for a simplex of zero coefficients"
), {
  skip_if_not_installed("posterior")
  refm <- mo_nonmono_refm(fml = y ~ f + f:mo(x) + z + z:mo(x2))
  prj <- project(refm, predictor_terms = c("f", "f:mo(x)", "z", "z:mo(x2)"),
                 nclusters = 3, verbose = FALSE)
  eff <- mo_effects(prj)
  # The names of brms (see brms::default_prior() for the same formula):
  expect_identical(
    posterior::variables(eff),
    c(unlist(lapply(c("fa", "fb"), function(lv) {
      c(paste0("bsp_", lv, ":mox"), paste0("simo_", lv, ":mox1[", 1:4, "]"))
    })), "bsp_z:mox2", "simo_z:mox21[1]", "simo_z:mox21[2]")
  )
  expect_equal(unname(stats::weights(eff)), prj$wdraws_prj)
  # Each simplex sums to 1 and has nonnegative elements:
  eff_m <- unclass(posterior::merge_chains(eff))
  for (grp in c("fa:mox", "fb:mox", "z:mox2")) {
    zeta <- eff_m[, grep(paste0("^simo_", grp, "1\\["), colnames(eff_m)),
                  drop = FALSE]
    expect_equal(unname(rowSums(zeta)), rep(1, 3), tolerance = 1e-12,
                 info = grp)
    expect_all_true_tst(zeta >= 0, info = grp)
  }
  # With the main effects (contrast coding of `f`), each group is monotonic:
  refm_c <- mo_nonmono_refm(fml = y ~ mo(x) * f)
  prj_c <- project(refm_c, predictor_terms = c("mo(x)", "f", "mo(x):f"),
                   ndraws = 10, verbose = FALSE)
  b_c <- prj_coefs(prj_c)
  expect_all_true_tst(is_mono(b_c[, paste0("mo(x)", 1:4)]))
  expect_all_true_tst(is_mono(b_c[, paste0("mo(x)", 1:4, ":fb")]))
  # Draws whose monotonic effect is 0 (the sign from the full model is the
  # opposite of the sign of the effect in the submodel):
  refm_w <- mo_nonmono_refm(fml = y ~ mo(x) + z + w, c_w = 1)
  prj_w <- project(refm_w, predictor_terms = c("mo(x)", "z"), ndraws = 20,
                   verbose = FALSE)
  eff_w <- unclass(posterior::merge_chains(mo_effects(prj_w)))
  is_zero <- eff_w[, "bsp_mox"] == 0
  expect_gt(sum(is_zero), 0)
  cols_simo <- grep("^simo_", colnames(eff_w), value = TRUE)
  expect_all_true_tst(is.na(eff_w[is_zero, cols_simo]))
  expect_false(anyNA(eff_w[!is_zero, cols_simo]))
})

test_that(paste(
  "the signs from the full model and mo_effects() use the contrasts of the",
  "reference model"
), {
  skip_if_not_installed("posterior")
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  # With sum contrasts, the column of `f` is `f1` (not `fb`), and `mo(x)` is
  # the mean effect of `x` over the levels of `f`:
  refm <- mo_nonmono_refm(fml = y ~ mo(x) * f + z, contr_f = contr.sum(2))
  S <- ncol(refm$mu)
  trms_full <- c("mo(x)", "f", "mo(x):f", "z")
  cols_x <- paste0("mo(x)", 1:4)
  cols_xf <- paste0(cols_x, ":f1")
  p_ref <- get_refdist(refm, ndraws = S)
  signs <- mo_full_signs(p_ref, refm, list(
    family = refm$family, weights = refm$wobs, projpred_var = p_ref$var,
    projpred_ws_aug = p_ref$mu, verbose_divmin = FALSE
  ))
  # The keys of the sign groups of the submodel fits:
  expect_identical(colnames(signs), c("mo(x)#", "mo(x):f1#1"))
  # The signs of the sums of the coefficients in the unconstrained projection
  # onto the full model:
  options(projpred.mo_monotone = FALSE)
  b_full <- prj_coefs(project(refm, predictor_terms = trms_full, ndraws = S,
                              verbose = FALSE))
  options(projpred.mo_monotone = TRUE)
  expect_all_true_tst(c(cols_x, cols_xf) %in% colnames(b_full))
  expect_identical(
    unname(signs),
    unname(cbind(ifelse(rowSums(b_full[, cols_x]) >= 0, 1, -1),
                 ifelse(rowSums(b_full[, cols_xf]) >= 0, 1, -1)))
  )
  # mo_effects() finds the coefficients of the fits by these column names:
  prj <- project(refm, predictor_terms = trms_full, ndraws = S,
                 verbose = FALSE)
  expect_identical(
    posterior::variables(mo_effects(prj)),
    c("bsp_mox", paste0("simo_mox1[", 1:4, "]"),
      "bsp_mox:f1", paste0("simo_mox:f11[", 1:4, "]"))
  )
})

# Latent and augmented-data projection ------------------------------------

test_that("the latent projection reproduces the monotonic effects", {
  sim <- mo_sim()
  refm <- suppressMessages(mo_refm(sim, y_binom ~ mo(x) + mo(f) + z,
                                   family = binomial(), latent = TRUE))
  prj <- project(refm, predictor_terms = c("mo(x)", "mo(f)", "z"),
                 ndraws = sim$S, verbose = FALSE)
  expect_equal(strip_attr(proj_linpred(prj, transform = FALSE)$pred),
               t(sim$eta_fun(sim$dat)), tolerance = 1e-4)
})

test_that(paste(
  "the augmented-data projection (cumulative family) reproduces the",
  "monotonic effects and predicts new data"
), {
  skip_if_not_installed("MASS")
  # Levels 1, ..., 5 (as in a Likert scale):
  sim <- mo_sim(x_min = 1L)
  thres <- c(-0.5, 0.8)
  dat <- sim$dat
  eta_mean <- rowMeans(sim$eta_fun(dat))
  dat$y_cumul <- factor(
    1L + (runif(nrow(dat)) > plogis(thres[1] - eta_mean)) +
      (runif(nrow(dat)) > plogis(thres[2] - eta_mean)),
    levels = 1:3
  )
  # The output of `ref_predfun`: an S x N x C_lat array of thres_c - eta:
  thres_arr <- function(eta) {
    arr <- vapply(thres, function(th) t(th - eta), t(eta))
    return(arr)
  }
  refm <- mo_refm(
    sim, y_cumul ~ mo(x) + mo(f) + z,
    family = structure(list(family = "cumulative_rstanarm", link = "logit"),
                       class = "family"),
    data = dat, ref_predfun_arr = thres_arr,
    augdat_y_unqs = as.character(1:3),
    augdat_link = augdat_link_cumul, augdat_ilink = augdat_ilink_cumul,
    augdat_args_link = list(link = "logit"),
    augdat_args_ilink = list(link = "logit")
  )
  # Monotonic projections do not support the augmented-data projection (the
  # error comes before the projection starts, that is, before get_refdist()):
  with_mocked_bindings(
    expect_error(
      project(refm, predictor_terms = c("mo(x)", "mo(f)", "z"), ndraws = 4,
              verbose = FALSE),
      "do not support the augmented-data projection"
    ),
    get_refdist = function(...) stop("The projection started.")
  )
  opts_old <- options(projpred.mo_monotone = FALSE)
  on.exit(options(opts_old), add = TRUE)
  prj <- muffle_polr_warning(project(
    refm, predictor_terms = c("mo(x)", "mo(f)", "z"), ndraws = sim$S,
    verbose = FALSE
  ))
  pred_train <- strip_attr(proj_linpred(prj, transform = FALSE)$pred)
  expect_equal(pred_train, thres_arr(sim$eta_fun(dat)), tolerance = 1e-3)
  expect_error(mo_effects(prj),
               "does not support the augmented-data projection")
  nd <- mo_newdata(sim)
  pred_new <- proj_linpred(prj, newdata = dat[rows_of(nd), ],
                           transform = FALSE)$pred
  expect_equal(strip_attr(pred_new),
               pred_train[, rows_of(nd), , drop = FALSE], tolerance = 1e-10)
})

# Cross-validation --------------------------------------------------------

test_that("cv_varsel() works with mo() terms (LOO and K-fold CV)", {
  # The Pareto k warnings come from the small number of draws:
  opts_old <- options(projpred.warn_psis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  sim <- mo_sim()
  refm <- mo_refm(sim, y_gauss ~ mo(x) + mo(f) + z + w)
  cv_loo <- muffle_warning(cv_varsel(
    refm, cv_method = "LOO", validate_search = TRUE, nloo = 5, nclusters = 3,
    nclusters_pred = 6, seed = 3906, verbose = FALSE
  ), "Some Pareto k diagnostic values are too high")
  expect_setequal(ranking(cv_loo)$fulldata, c("mo(x)", "mo(f)", "z", "w"))
  cv_kf <- cv_varsel(
    refm, cv_method = "kfold", K = 2, nclusters = 3, nclusters_pred = 6,
    seed = 3906, verbose = FALSE
  )
  expect_length(ranking(cv_kf)$foldwise, 2 * 4)
  expect_all_true_tst(is.finite(summary(cv_kf)$perf_sub$elpd))
})

test_that(paste(
  "multilevel submodels keep the mo() levels of an observation with weight 0",
  "that has the only case of a level"
), {
  skip_on_cran()
  set.seed(5)
  n <- 40
  # Observation n has the only case of a level: the largest value of `x`, the
  # smallest value of `xl`, the top level of `xo`, a middle level of `xm`:
  dat <- data.frame(g = factor(rep(1:5, length.out = n)),
                    x = c(rep(1:4, length.out = n - 1), 5L),
                    xl = c(rep(1:4, length.out = n - 1), 0L),
                    z = rnorm(n))
  dat$xo <- factor(dat$x, levels = 1:5, ordered = TRUE)
  dat$xm <- factor(c(rep(c(1, 2, 4), length.out = n - 1), 3), levels = 1:4,
                   ordered = TRUE)
  # Non-monotonic effects, so that the constraints bind:
  eta <- c(0, 1, 0.2, 1.2, 2)[dat$x] + c(0, 1, 0.5, 0.3)[dat$xm] +
    rnorm(5)[dat$g]
  for (s in 1:2) dat[[paste0(".y.", s)]] <- eta + rnorm(n, sd = 0.3)
  for (s in 1:2) dat[[paste0(".p.", s)]] <- plogis(eta - 1 + rnorm(n))
  wobs <- c(rep(1, n - 1), 0)
  # The lost level of each variable and its neighboring level:
  lost_nb <- list(x = list(lost = 5L, ref = 4L),
                  xl = list(lost = 0L, ref = 1L),
                  xo = list(lost = "5", ref = "4"),
                  xm = list(lost = "3", ref = "2"))
  # Observation n (row 1) and observation n with the neighboring level (row 2):
  nd_nb <- function(x_nm) {
    nd <- dat[rep(n, 2), ]
    nd[[x_nm]][2] <- lost_nb[[x_nm]]$ref
    return(nd)
  }
  # The predictions as in the `mu_fun()` of a reference model:
  expect_pred_nb <- function(fits, x_nm, info, prd_fun = subprd) {
    expect_identical(attr(fits, "projpred_lost_lvls"),
                     setNames(list(lost_nb[[x_nm]]), x_nm), info = info)
    nd <- recode_lost_levels(nd_nb(x_nm), attr(fits, "projpred_lost_lvls"))
    prd <- lapply(1:2, function(i) {
      prd_i <- prd_fun(fits, nd[i, ])
      dimnames(prd_i) <- NULL
      return(prd_i)
    })
    expect_all_true_tst(is.finite(unlist(prd)), info = info)
    expect_equal(prd[[1]], prd[[2]], info = info)
  }
  divmin_w0 <- function(fml, fam, signs = NULL) {
    divmin(formula = mo_formula_env(as.formula(fml)), data = dat,
           family = extend_family(fam), weights = wobs,
           projpred_var = matrix(NA, n, 2),
           projpred_ws_aug = matrix(NA, n, 2), verbose_divmin = FALSE,
           projpred_mo_signs = signs)
  }
  # Gaussian multilevel submodels, unconstrained and monotonic:
  for (x_nm in names(lost_nb)) {
    fml <- paste0("cbind(.y.1, .y.2) ~ mo(", x_nm, ") + (1 | g)")
    for (mono in c(FALSE, TRUE)) {
      info_txt <- paste(x_nm, if (mono) "mono" else "unconstrained")
      signs <- if (mono) {
        matrix(1, 2, 1, dimnames = list(NULL, paste0("mo(", x_nm, ")#")))
      }
      expect_no_warning(fits <- divmin_w0(fml, gaussian(), signs = signs))
      for (fit in fits) {
        # The fits on the fixed basis (see divmin_mlvl_fixed()):
        expect_s3_class(fit, "projpred_mlvl")
        b_mo <- coef(fit)[-1]
        if (mono) {
          expect_all_true_tst(b_mo >= -1e-8, info = info_txt)
        } else {
          expect_true(any(b_mo < 0), info = info_txt)
        }
      }
      if (!mono) {
        # The unconstrained fits equal the fits for the data without
        # observation n:
        dat_rm <- droplevels(dat[-n, ])
        fits_rm <- divmin(formula = mo_formula_env(as.formula(fml)),
                          data = dat_rm, family = extend_family(gaussian()),
                          weights = rep(1, n - 1),
                          projpred_var = matrix(NA, n - 1, 2),
                          projpred_ws_aug = matrix(NA, n - 1, 2),
                          verbose_divmin = FALSE)
        expect_equal(coef(fits[[1]]), coef(fits_rm[[1]]), tolerance = 1e-8,
                     info = info_txt)
        expect_equal(fits[[1]]$optinfo$lambda, fits_rm[[1]]$optinfo$lambda,
                     tolerance = 1e-8, info = info_txt)
        # The draw-wise fits of lme4::lmer() (global option
        # `projpred.mlvl_fixed_basis = FALSE`) equal lme4::lmer() for the data
        # without observation n:
        withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
          expect_no_warning(fits_dw <- divmin_w0(fml, gaussian()))
        })
        fit_rm <- lme4::lmer(
          mo_formula_env(as.formula(paste0(".y.1 ~ mo(", x_nm, ") + (1 | g)"))),
          data = dat_rm
        )
        expect_equal(lme4::fixef(fits_dw[[1]]), lme4::fixef(fit_rm),
                     tolerance = 1e-4, info = info_txt)
      } else {
        # The draw-wise constrained fits of lme4::lmer() (global option
        # `projpred.mlvl_fixed_basis = FALSE`; also the fallback of the fits
        # on the fixed basis):
        withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
          expect_no_warning(fits_dw <- divmin_w0(fml, gaussian(),
                                                 signs = signs))
        })
        for (fit in fits_dw) {
          expect_s4_class(fit, "lmerMod")
          expect_all_true_tst(lme4::fixef(fit)[-1] >= -1e-8, info = info_txt)
        }
        expect_pred_nb(fits_dw, x_nm, info = paste(info_txt, "draw-wise"))
      }
      expect_pred_nb(fits, x_nm, info = info_txt)
    }
  }
  # A variable that occurs also outside mo():
  fits <- divmin_w0("cbind(.y.1, .y.2) ~ mo(xo) + xo:z + (1 | g)", gaussian())
  expect_pred_nb(fits, "xo", info = "mo(xo) + xo:z")
  # A numeric variable that occurs also outside mo() is not recoded (this would
  # change the terms outside mo()):
  for (fml in c("cbind(.y.1, .y.2) ~ mo(x) + x:z + (1 | g)",
                "cbind(.y.1, .y.2) ~ mo(x) + (x | g)",
                "cbind(.y.1, .y.2) ~ mo(x) + factor(x) + (1 | g)")) {
    fits <- suppressWarnings(divmin_w0(fml, gaussian()))
    expect_null(attr(fits, "projpred_lost_lvls"), info = fml)
  }
  # Binomial multilevel and Gaussian additive submodels (unconstrained):
  for (x_nm in c("x", "xl")) {
    fits <- suppressWarnings(divmin_w0(
      paste0("cbind(.p.1, .p.2) ~ mo(", x_nm, ") + (1 | g)"), binomial()
    ))
    expect_pred_nb(fits, x_nm, info = paste("glmer", x_nm))
    fits <- divmin_w0(paste0("cbind(.y.1, .y.2) ~ mo(", x_nm, ") + s(z)"),
                      gaussian())
    expect_pred_nb(fits, x_nm, info = paste("gam", x_nm))
  }
  # Augmented-data projection (MASS::polr()), unconstrained:
  skip_if_not_installed("MASS")
  ncat <- 3
  lv <- paste0("c", seq_len(ncat))
  dat_aug <- dat[rep(seq_len(n), ncat), ]
  dat_aug$y <- factor(rep(lv, each = n), levels = lv, ordered = TRUE)
  fam <- structure(list(family = "cumulative", link = "logit"),
                   class = "family")
  for (x_nm in c("x", "xl")) {
    fits <- suppressWarnings(divmin_augdat(
      formula = mo_formula_env(as.formula(paste0("y ~ mo(", x_nm, ") + z"))),
      data = dat_aug, family = fam, weights = wobs,
      projpred_var = matrix(NA, n * ncat, 2),
      projpred_ws_aug = matrix(runif(n * ncat * 2), ncol = 2),
      verbose_divmin = FALSE
    ))
    expect_pred_nb(fits, x_nm, info = paste("polr", x_nm),
                   prd_fun = subprd_augdat)
  }
})

test_that(paste(
  "LOO CV with validated search works with a multilevel reference model if",
  "an observation has the only case of a mo() level"
), {
  skip_on_cran()
  skip_if_not_installed("lme4")
  opts_old <- options(projpred.warn_psis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  set.seed(8)
  n <- 25
  S <- 10
  # Observation 1 has the only case of the largest value of `x` and of level
  # "c" of `f`:
  dat <- data.frame(x = c(4L, rep_len(0:3, n - 1)), z = rnorm(n),
                    f = factor(c("c", rep_len(c("a", "b"), n - 1))),
                    g = factor(rep_len(paste0("gr", 1:5), n)))
  alpha <- rnorm(S, sd = 0.05)
  eta_fun <- function(nd) {
    outer(c(0, 0.8, -0.4, 0.6, 0.2)[nd$x + 1] + 0.4 * nd$z +
            0.3 * (nd$f == "b") * nd$x +
            c(-1, -0.5, 0, 0.5, 1)[as.integer(nd$g)], rep(1, S)) +
      matrix(alpha, nrow(nd), S, byrow = TRUE)
  }
  dat$y <- rowMeans(eta_fun(dat)) + rnorm(n, sd = 0.5)
  refm_fun <- function(fml, dat) {
    init_refmodel(
      list(data = dat), data = dat, formula = fml, family = gaussian(),
      ref_predfun = function(fit, newdata = NULL) {
        eta_fun(if (is.null(newdata)) fit$data else newdata)
      },
      dis = rep(0.5, S), cvfun = function(folds) NULL,
      cvrefbuilder = function(cvfit) NULL
    )
  }
  # The full-model signs with weight 0 for observation 1 equal those for the
  # data without observation 1 (also for the interaction with the factor `f`
  # whose level "c" is lost):
  fml_f <- y ~ mo(x) * f + z + (1 | g)
  signs_w0 <- function(refm) {
    p_ref <- mo_add_cache(get_refdist(refm, ndraws = S), refm)
    args_divmin <- list(family = refm$family, weights = refm$wobs,
                        projpred_var = p_ref$var, projpred_ws_aug = p_ref$mu,
                        verbose_divmin = FALSE)
    suppressWarnings(mo_full_signs(p_ref, refm, args_divmin))
  }
  refm_f <- refm_fun(fml_f, dat)
  refm_f$wobs[1] <- 0
  signs_f <- signs_w0(refm_f)
  # Groups `mo(x)` and `mo(x):fb`. The fallback signs would have no columns:
  expect_equal(dim(signs_f), c(S, 2))
  expect_identical(signs_f, signs_w0(refm_fun(fml_f, dat[-1, ])))
  # LOO CV. The handler turns the warning of a failed projection onto the full
  # model into an error:
  cv_loo <- withCallingHandlers(cv_varsel(
    refm_fun(y ~ mo(x) + z + (1 | g), dat), cv_method = "LOO",
    validate_search = TRUE, nclusters = 2, nclusters_pred = 3, seed = 3906,
    verbose = FALSE
  ), warning = function(w) {
    if (grepl("projection onto the full model \\(for the signs",
              conditionMessage(w))) {
      stop(w)
    }
    invokeRestart("muffleWarning")
  })
  expect_all_true_tst(is.finite(summary(cv_loo)$perf_sub$elpd))
})

test_that(paste(
  "K-fold CV throws an error if the training data of a fold lack the largest",
  "value of an integer mo() predictor"
), {
  sim <- mo_sim()
  # Only one observation with the largest value:
  is_max <- sim$dat$x == sim$D
  sim$dat$x[is_max] <- sim$D - 1L
  sim$dat$x[which(is_max)[1]] <- sim$D
  refm <- mo_refm(sim, y_gauss ~ mo(x) + z)
  expect_error(
    cv_varsel(refm, cv_method = "kfold", K = 2, nclusters = 3,
              nclusters_pred = 6, seed = 3906, verbose = FALSE),
    "outside the range of the training data"
  )
})

test_that(paste(
  "the Gaussian cross-product computations give the results of the draw-wise",
  "fits, with and without monotonic projections of mo() terms"
), {
  opts_old <- options(projpred.mo_monotone = TRUE,
                      projpred.search_gauss_crossprod = TRUE,
                      projpred.warn_psis = FALSE)
  on.exit(options(opts_old), add = TRUE)
  # The effect of `x` in the submodels without `w` is not monotonic. The second
  # reference model adds a second mo() term and an interaction with `z`:
  # In the third one, the one-column candidate `f` comes after `mo(x)` in the
  # search (this step does not use crit_single()):
  refms <- list(
    one = mo_nonmono_refm(fml = y ~ mo(x) + z + w, c_w = 1),
    two = mo_nonmono_refm(fml = y ~ mo(x) + mo(x2) + z + mo(x):z + w, c_w = 1),
    three = mo_nonmono_refm(fml = y ~ mo(x) + z + w + f, c_w = 1),
    # (More draws, for the PSIS-LOO of the reference model on the original
    # scale.)
    latent = suppressMessages(mo_nonmono_refm(
      binomial(), fml = y ~ mo(x) + z + w, c_w = 1, S = 100, latent = TRUE
    ))
  )
  # The PSIS warnings come from the small number of draws:
  cv_quiet <- function() {
    muffle_warning(muffle_warning(cv_varsel(
      refm, cv_method = "LOO", validate_search = TRUE, nloo = 5,
      nclusters = 3, ndraws_pred = 20, seed = 5821, verbose = FALSE
    ), "Some Pareto k diagnostic values are too high"),
    "Not enough tail samples to fit the generalized Pareto distribution")
  }
  # The number of draws (or clusters) that gauss_mo_fix() changes, and the
  # number of columns of the calls that change draws:
  n_fixed <- 0
  ncols_fixed <- integer()
  record_fix <- function(out, n_cols) {
    n_fixed <<- n_fixed + length(out$fixed)
    if (length(out$fixed) > 0) ncols_fixed <<- c(ncols_fixed, n_cols)
  }
  # (The exit expression runs in the frame of gauss_mo_fix(), so it can read
  # `cols`; `record_fix` is inserted as a function object.)
  trace("gauss_mo_fix",
        exit = substitute(rec(returnValue(), length(cols)),
                          list(rec = record_fix)),
        print = FALSE, where = asNamespace("projpred"))
  on.exit(untrace("gauss_mo_fix", where = asNamespace("projpred")),
          add = TRUE)
  # The search and the LOO CV evaluation use the cross-product computations
  # (they do not return `NULL`). The results must equal those without them.
  for (case in names(refms)) for (mono in c(TRUE, FALSE)) {
    info_crr <- paste0("refm: ", case, ", mo_monotone: ", mono)
    refm <- refms[[case]]
    args_vs <- list(refm, nclusters = 5, nclusters_pred = 10, seed = 3317,
                    verbose = FALSE)
    options(projpred.mo_monotone = mono,
            projpred.search_gauss_crossprod = TRUE)
    n_fixed <- 0
    ncols_fixed <- integer()
    cnt_vs <- count_calls(do.call(varsel, args_vs), "search_forward_gauss",
                          non_null = TRUE)
    n_fixed_vs <- n_fixed
    if (case == "three" && mono) {
      # The step after `mo(x)` (4 columns), `w` and `z` with the candidate `f`:
      expect_identical(head(ranking(cnt_vs$value)$fulldata, 3),
                       c("w", "z", "mo(x)"))
      expect_true(7L %in% ncols_fixed)
    }
    cnt_cv <- count_calls(cv_quiet(), "perf_eval_gauss", non_null = TRUE)
    n_fixed_cv <- n_fixed - n_fixed_vs
    expect_identical(cnt_vs$n_all, 1, info = info_crr)
    expect_identical(cnt_cv$n_all, 5, info = info_crr)
    expect_identical(cnt_vs$n, 1, info = info_crr)
    expect_identical(cnt_cv$n, 5, info = info_crr)
    # The constraint binds in the search and in the evaluation:
    expect_identical(n_fixed_vs > 0, mono, info = info_crr)
    expect_identical(n_fixed_cv > 0, mono, info = info_crr)
    options(projpred.search_gauss_crossprod = FALSE)
    vs_dw <- do.call(varsel, args_vs)
    cv_dw <- cv_quiet()
    expect_identical(ranking(cnt_vs$value), ranking(vs_dw), info = info_crr)
    expect_equal(performances(cnt_vs$value, deltas = FALSE),
                 performances(vs_dw, deltas = FALSE), info = info_crr)
    expect_identical(ranking(cnt_cv$value), ranking(cv_dw), info = info_crr)
    expect_equal(performances(cnt_cv$value, deltas = FALSE),
                 performances(cv_dw, deltas = FALSE), info = info_crr)
  }
})

test_that(paste(
  "gauss_mo_fix() gives the constrained draw-wise fits, with the signs from",
  "the full model and with observation weights"
), {
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  refm <- mo_nonmono_refm(fml = y ~ mo(x) + z + w, c_w = 1)
  set.seed(4417)
  refm$wobs <- runif(length(refm$wobs), 0.5, 1.5)
  p_ref <- mo_add_cache(get_refdist(refm, nclusters = 8), refm)
  args_divmin <- list(family = refm$family, weights = refm$wobs,
                      projpred_var = p_ref$var, projpred_ws_aug = p_ref$mu,
                      verbose_divmin = FALSE)
  signs_full <- mo_full_signs(p_ref, refm, args_divmin)
  # Signs opposite to those of the full model (in the cache, so that the
  # draw-wise fits use them too), so that the source of the signs matters:
  p_ref$mo_cache$signs <- -signs_full
  terms_sub <- c("mo(x)", "z")
  b_dw <- prj_coefs(proj_to_submodl(terms_sub, p_ref = p_ref, refmodel = refm,
                                    verbose = FALSE))
  des <- gauss_crossprod_design(refm, terms_sub, regul = 1e-4)
  c_mat <- crossprod(des$x_c, p_ref$mu * des$wobs)
  cols <- seq_len(ncol(des$x_c))
  beta_unc <- solve(des$a_full, c_mat)
  out <- gauss_mo_fix(beta_unc, cols, des, c_mat, function() -signs_full)
  expect_gt(length(out$fixed), 0)
  expect_equal(t(out$beta), b_dw[, colnames(des$x_c)], tolerance = 1e-8,
               ignore_attr = TRUE)
  # The signs of the full model give other fits:
  out_full <- gauss_mo_fix(beta_unc, cols, des, c_mat, function() signs_full)
  expect_false(isTRUE(all.equal(out$beta, out_full$beta)))
  # q_s of the changed draws (see the top of R/gauss_crossprod.R):
  wobs <- des$wobs
  mu <- p_ref$mu
  ybar <- colSums(mu * wobs) / sum(wobs)
  fit <- sweep(des$x_c %*% out$beta, 2, ybar, "+")
  q_direct <- colSums(wobs * sweep(mu, 2, ybar)^2) - colSums(wobs * (mu - fit)^2)
  expect_equal(gauss_quad_cols(out$beta, cols, des, c_mat, out$fixed),
               q_direct[out$fixed], tolerance = 1e-10)
})

test_that(paste(
  "if mo_bls_draw() fails, the Gaussian monotonic projections fall back to",
  "the other fits with the monotonicity constraint"
), {
  withr::local_options(projpred.mo_monotone = TRUE)
  # The mock counts its calls, so that each part shows that the fallback comes
  # from the failure of mo_bls_draw():
  n_bls <- 0
  local_mocked_bindings(mo_bls_draw = function(...) {
    n_bls <<- n_bls + 1
    NULL
  })
  # Cross-product path: gauss_mo_fix() gives `NULL`:
  refm <- mo_nonmono_refm(fml = y ~ mo(x) + z + w, c_w = 1)
  p_ref <- mo_add_cache(get_refdist(refm, nclusters = 8), refm)
  args_divmin <- list(family = refm$family, weights = refm$wobs,
                      projpred_var = p_ref$var, projpred_ws_aug = p_ref$mu,
                      verbose_divmin = FALSE)
  signs_full <- mo_full_signs(p_ref, refm, args_divmin)
  des <- gauss_crossprod_design(refm, c("mo(x)", "z"), regul = 1e-4)
  c_mat <- crossprod(des$x_c, p_ref$mu * des$wobs)
  beta_unc <- solve(des$a_full, c_mat)
  expect_null(gauss_mo_fix(beta_unc, seq_len(ncol(des$x_c)), des, c_mat,
                           function() signs_full))
  # GLM path: the binding draws get the constrained fits of glm_ridge():
  refm <- mo_nonmono_refm(eff_x = c(0, 0.4, 0.8, 1.2, 1.6), dip_mean = -0.4,
                          dip_sd = 0.4)
  n_bls <- 0
  cnt <- count_calls(
    project(refm, predictor_terms = c("mo(x)", "z"), ndraws = 20,
            verbose = FALSE),
    "mo_cons_args"
  )
  expect_gt(n_bls, 0)
  expect_gt(cnt$n, 0)
  expect_all_true_tst(is_mono(prj_coefs(cnt$value)[, paste0("mo(x)", 1:4)]))
  # Fixed basis of random-intercept submodels: each draw gets the constrained
  # fit of lme4::lmer():
  set.seed(3)
  n <- 150
  dat <- data.frame(x = sample(0:4, n, TRUE),
                    g = factor(sample(1:8, n, TRUE)))
  eta <- c(0, 1, 0.4, 1.3, 2)[dat$x + 1] + rnorm(8)[dat$g]
  for (s in 1:3) dat[[paste0(".y.", s)]] <- eta + rnorm(n, sd = 0.4)
  n_bls <- 0
  cnt <- count_calls(divmin(
    formula = mo_formula_env(cbind(.y.1, .y.2, .y.3) ~ mo(x) + (1 | g)),
    data = dat, family = extend_family(gaussian()), weights = rep(1, n),
    projpred_var = matrix(NA, n, 3), projpred_ws_aug = matrix(NA, n, 3),
    verbose_divmin = FALSE,
    projpred_mo_signs = matrix(1, 3, 1, dimnames = list(NULL, "mo(x)#"))
  ), "mo_lmer_cons")
  # The fixed basis ran and had a binding draw:
  expect_gt(n_bls, 0)
  expect_identical(cnt$n_all, 3)
})

# A reference model `y ~ mo(x) + z + w` with `S` draws for the monotonic
# projection with offsets. The offsets increase with `x`, so a fit to the means
# without the offsets gives the opposite sign of the effect of `x` in the full
# model. `w` decreases with `x`, so the effect of `x` in the submodel without
# `w` has the opposite sign of its effect in the full model (log link).
# `y_fun(mu)` draws the response from the means `mu`. `dis` is evaluated in
# init_refmodel(), after the response is drawn. Returns a list with the
# reference model `refm` and the data `dat`.
mo_offs_refm <- function(seed, family, y_fun, dis = NULL, n = 100, S = 12) {
  set.seed(seed)
  dat <- data.frame(x = sample(rep_len(0:4, n)), z = rnorm(n))
  dat$w <- -0.5 * dat$x + rnorm(n, sd = 0.5)
  dat$off <- 0.6 * dat$x + log(runif(n, 0.5, 2))
  eff_x <- c(0, 0.4, -0.2, 0.3, 0.3)
  b <- cbind(alpha = rnorm(S, 1, 0.05), bx = rnorm(S, 1, 0.1),
             bz = rnorm(S, 0.3, 0.05))
  # The linear predictor with the offsets (init_refmodel() subtracts them):
  eta_fun <- function(nd) {
    outer(eff_x[nd$x + 1], b[, "bx"]) + outer(nd$z, b[, "bz"]) + 0.5 * nd$w +
      matrix(b[, "alpha"], nrow(nd), S, byrow = TRUE) + nd$off
  }
  dat$y <- y_fun(exp(rowMeans(eta_fun(dat))))
  fml <- y ~ mo(x) + z + w
  environment(fml) <- list2env(list(mo = mo_brms_like),
                               parent = environment(fml))
  refm <- init_refmodel(
    list(data = dat), data = dat, formula = fml, family = family,
    ref_predfun = function(fit, newdata = NULL) {
      eta_fun(if (is.null(newdata)) fit$data else newdata)
    },
    extract_model_data = function(object, newdata = NULL, wrhs = NULL,
                                  orhs = NULL, extract_y = TRUE) {
      nd <- if (is.null(newdata)) dat else newdata
      list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
           offset = nd$off)
    },
    dis = dis, cvfun = function(folds) NULL,
    cvrefbuilder = function(cvfit) NULL
  )
  return(list(refm = refm, dat = dat))
}

# Checks of the monotonic projection of `ref` (output of mo_offs_refm()) onto
# `mo(x) + z` (with global option `projpred.mo_monotone = TRUE`): the projected
# effects of `x` are monotonic, the binding draws have the signs of the
# unconstrained projection onto the full model (these differ from the signs of
# the submodel), the other draws keep the unconstrained fit (tolerance
# `tol_unc`), and each draw is the glm_ridge() fit to the means with the
# offsets (family `fam_s(prj, s)` for draw `s`, tolerance `tol_glm`). Returns a
# list with the projection `prj`, the unconstrained projection `prj_unc` and
# the logical vector `binding`.
check_mo_offs <- function(ref, fam_s, tol_unc, tol_glm) {
  refm <- ref$refm
  S <- ncol(refm$mu)
  cols_x <- paste0("mo(x)", 1:4)
  terms_sub <- c("mo(x)", "z")
  expect_equal(refm$offset, ref$dat$off)
  # (With a small convergence threshold for the comparison with glm_ridge()
  # below.)
  expect_no_warning(prj <- project(refm, predictor_terms = terms_sub,
                                   ndraws = S, thresh_conv = 1e-12,
                                   verbose = FALSE))
  b_x <- prj_coefs(prj)[, cols_x]
  expect_true(all(is_mono(b_x)))
  # Unconstrained projections (onto the submodel and onto the full model):
  withr::with_options(list(projpred.mo_monotone = FALSE), {
    prj_unc <- project(refm, predictor_terms = terms_sub, ndraws = S,
                       thresh_conv = 1e-12, verbose = FALSE)
    prj_full <- project(refm, predictor_terms = c(terms_sub, "w"), ndraws = S,
                        verbose = FALSE)
  })
  b_unc <- prj_coefs(prj_unc)
  binding <- !is_mono(b_unc[, cols_x])
  expect_gt(sum(binding), S / 2)
  s_full <- ifelse(rowSums(prj_coefs(prj_full)[, cols_x]) >= 0, 1, -1)
  s_sum <- ifelse(rowSums(b_unc[, cols_x]) >= 0, 1, -1)
  # The signs of the full model differ from those of the submodel:
  expect_true(all(s_full[binding] != s_sum[binding]))
  expect_true(all(b_x[binding, ] * s_full[binding] >= 0))
  expect_equal(prj_coefs(prj)[!binding, , drop = FALSE],
               b_unc[!binding, , drop = FALSE], tolerance = tol_unc)
  # Each draw is the glm_ridge() fit to the means with the offsets, with the
  # signs of the full model for the binding draws:
  x <- cbind(strip_attr(mo(ref$dat$x)), z = ref$dat$z)
  for (s in seq_len(S)) {
    args_cons <- if (binding[s]) {
      list(cons_cols = 1:4, cons_signs = rep(s_full[s], 4))
    }
    fit_s <- do.call(glm_ridge, c(list(
      x, refm$mu_offs[, s], family = fam_s(prj, s), weights = refm$wobs,
      offset = refm$offset, lambda = 1e-4, thresh = 1e-12
    ), args_cons))
    expect_equal(unname(c(prj$outdmin[[s]]$alpha, prj_coefs(prj)[s, ])),
                 unname(c(fit_s$beta0, drop(fit_s$beta))),
                 tolerance = tol_glm, info = paste("draw", s))
  }
  return(list(prj = prj, prj_unc = prj_unc, binding = binding))
}

test_that(paste(
  "monotonic projections onto negative binomial submodels take the signs",
  "from the negative binomial projection onto the full model"
), {
  skip_if_not_installed("MASS")
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  S <- 12
  ref <- suppressWarnings(mo_offs_refm(
    6213, family = MASS::negative.binomial(theta = 4),
    y_fun = function(mu) rnbinom(length(mu), size = 4, mu = mu),
    dis = 4 * exp(rnorm(S, sd = 0.2)), S = S
  ))
  refm <- ref$refm
  expect_identical(refm$family$family, "negbinomial")
  # Each draw has its projected shape fixed (the fixed point of
  # nb_alternate()). Draws without a binding constraint keep the
  # unconstrained fit and shape up to the stopping rule of nb_alternate(),
  # which depends on all draws:
  out <- check_mo_offs(
    ref, fam_s = function(prj, s) refm$family$fixed_dis_family(prj$dis[s]),
    tol_unc = 1e-4, tol_glm = 1e-4
  )
  prj <- out$prj
  expect_equal(prj$dis[!out$binding], out$prj_unc$dis[!out$binding],
               tolerance = 1e-4)
  # The parallel path of divmin() (the mo() signs and the family of each
  # draw):
  opts_par <- options(projpred.parallel_proj_trigger = 1)
  n_par <- 0
  prj_par <- with_mocked_bindings(
    project(refm, predictor_terms = c("mo(x)", "z"), ndraws = S,
            thresh_conv = 1e-12, verbose = FALSE),
    par_backend = function(...) "future",
    par_lapply = function(.X, .FUN, ..., .backend, .rng = FALSE,
                          .progress = FALSE) {
      n_par <<- n_par + 1
      par_chunk(list(xs = .X, seeds = NULL),
                list(fun = .FUN, args = list(...), opts = list(),
                     globs = list()))
    }
  )
  options(opts_par)
  expect_gt(n_par, 0)
  expect_equal(prj_coefs(prj_par), prj_coefs(prj), tolerance = 1e-12)
  expect_equal(prj_par$dis, prj$dis, tolerance = 1e-12)
  # Forward search with monotonic projections:
  vs <- varsel(refm, method = "forward", ndraws = 4, nclusters_pred = 4,
               verbose = FALSE)
  expect_setequal(ranking(vs)$fulldata, c("mo(x)", "z", "w"))
  expect_true(all(is.finite(summary(vs)$perf_sub$elpd)))
})

test_that(paste(
  "monotonic projections with offsets take the signs from the projection",
  "onto the full model with offsets"
), {
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  ref <- mo_offs_refm(6214, family = poisson(),
                      y_fun = function(mu) rpois(length(mu), mu))
  check_mo_offs(ref, fam_s = function(prj, s) ref$refm$family,
                tol_unc = 1e-8, tol_glm = 1e-5)
  # Forward search with monotonic projections:
  vs <- varsel(ref$refm, method = "forward", ndraws = 4, nclusters_pred = 4,
               verbose = FALSE)
  expect_setequal(ranking(vs)$fulldata, c("mo(x)", "z", "w"))
  expect_true(all(is.finite(summary(vs)$perf_sub$elpd)))
})

test_that(paste(
  "the projection onto the full model for the signs of mo() terms throws the",
  "error for an unsupported submodel fitter with offsets"
), {
  opts_old <- options(projpred.mo_monotone = TRUE, projpred.PQL = TRUE)
  on.exit(options(opts_old), add = TRUE)
  set.seed(6215)
  n <- 60
  S <- 4
  dat <- data.frame(x = sample(rep_len(0:3, n)), z = rnorm(n),
                    g = gl(6, 10), off = log(runif(n, 0.5, 2)))
  eta_fun <- function(nd) {
    matrix(0.2 * nd$x + 0.3 * nd$z + nd$off, nrow(nd), S)
  }
  dat$y <- rpois(n, exp(rowMeans(eta_fun(dat))))
  fml <- y ~ mo(x) + z + (1 | g)
  environment(fml) <- list2env(list(mo = mo_brms_like),
                               parent = environment(fml))
  refm <- init_refmodel(
    list(data = dat), data = dat, formula = fml, family = poisson(),
    ref_predfun = function(fit, newdata = NULL) {
      eta_fun(if (is.null(newdata)) fit$data else newdata)
    },
    extract_model_data = function(object, newdata = NULL, wrhs = NULL,
                                  orhs = NULL, extract_y = TRUE) {
      nd <- if (is.null(newdata)) dat else newdata
      list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
           offset = nd$off)
    },
    cvfun = function(folds) NULL, cvrefbuilder = function(cvfit) NULL
  )
  # Only the projection onto the full model has a group-level term, so only
  # it reaches the check of `projpred.PQL`:
  expect_error(
    project(refm, predictor_terms = c("mo(x)", "z"), ndraws = S,
            verbose = FALSE),
    "`projpred.PQL` must be `FALSE`", class = "projpred_offs_error"
  )
})

test_that(paste(
  "monotonic projections take the signs from the submodel with a warning if",
  "the projection onto the full model fails"
), {
  skip_if_not_installed("MASS")
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  set.seed(6216)
  n <- 60
  S <- 4
  dat <- data.frame(x = sample(rep_len(0:3, n)), z = rnorm(n), g = gl(6, 10))
  alpha <- rnorm(S, sd = 0.05)
  eta_fun <- function(nd) {
    matrix(0.2 * nd$x + 0.3 * nd$z, nrow(nd), S) +
      matrix(alpha, nrow(nd), S, byrow = TRUE)
  }
  dat$y <- rnbinom(n, size = 4, mu = exp(rowMeans(eta_fun(dat))))
  fml <- y ~ mo(x) + z + (1 | g)
  environment(fml) <- list2env(list(mo = mo_brms_like),
                               parent = environment(fml))
  refm <- suppressWarnings(init_refmodel(
    list(data = dat), data = dat, formula = fml,
    family = MASS::negative.binomial(theta = 4),
    ref_predfun = function(fit, newdata = NULL) {
      eta_fun(if (is.null(newdata)) fit$data else newdata)
    },
    extract_model_data = function(object, newdata = NULL, wrhs = NULL,
                                  orhs = NULL, extract_y = TRUE) {
      nd <- if (is.null(newdata)) dat else newdata
      list(y = if (extract_y) nd$y, weights = rep(1, nrow(nd)),
           offset = rep(0, nrow(nd)))
    },
    dis = rep(4, S), cvfun = function(folds) NULL,
    cvrefbuilder = function(cvfit) NULL
  ))
  # The negative binomial projection does not support group-level terms, so
  # the projection onto the full model fails, but the submodel without the
  # group-level term works:
  expect_warning(
    prj <- project(refm, predictor_terms = c("mo(x)", "z"), ndraws = S,
                   verbose = FALSE),
    "The projection onto the full model"
  )
  expect_true(all(is_mono(prj_coefs(prj)[, paste0("mo(x)", 1:3)])))
})

test_that(paste(
  "the negative binomial projection converges for draws close to the point",
  "where the sign constraint of mo() terms switches"
), {
  skip_if_not_installed("MASS")
  opts_old <- options(projpred.mo_monotone = TRUE)
  on.exit(options(opts_old), add = TRUE)
  set.seed(6213)
  n <- 100
  # The first effect `a` of `x` in the submodel without `w`: for a < 0 the
  # unconstrained effect decreases monotonically (opposite to the sign of the
  # full model), for a > 0 it is not monotonic. Close to a = 0, the decision
  # depends on the shape (with this grid, 2 draws cycle without the rule of
  # nb_alternate()):
  a_grid <- seq(-0.04, -0.01, length.out = 21)
  S <- length(a_grid)
  dat <- data.frame(x = sample(rep_len(0:4, n)), z = rnorm(n))
  dat$w <- -0.5 * dat$x + rnorm(n, sd = 0.5)
  g_mat <- sapply(a_grid, function(a) c(0, a, -0.3, -0.6, -0.9) + 0.25 * 0:4)
  eta_fun <- function(nd) {
    g_mat[nd$x + 1, , drop = FALSE] + 0.3 * nd$z + 0.5 * nd$w + 1
  }
  dat$y <- rnbinom(n, size = 20, mu = exp(rowMeans(eta_fun(dat))))
  fml <- y ~ mo(x) + z + w
  environment(fml) <- list2env(list(mo = mo_brms_like),
                               parent = environment(fml))
  refm <- suppressWarnings(init_refmodel(
    list(data = dat), data = dat, formula = fml,
    family = MASS::negative.binomial(theta = 20),
    ref_predfun = function(fit, newdata = NULL) {
      eta_fun(if (is.null(newdata)) fit$data else newdata)
    },
    dis = rep(20, S), cvfun = function(folds) NULL,
    cvrefbuilder = function(cvfit) NULL
  ))
  terms_sub <- c("mo(x)", "z")
  # The responses of the fits with `projpred_mo_force = TRUE` (the draws in a
  # cycle):
  fitter_orig <- fit_glm_ridge_callback
  forced <- character()
  fitter_rec <- function(...) {
    args <- list(...)
    if (isTRUE(args$projpred_mo_force)) {
      forced <<- c(forced, deparse(args$formula[[2]]))
    }
    fitter_orig(...)
  }
  expect_no_warning(prj <- with_mocked_bindings(
    project(refm, predictor_terms = terms_sub, ndraws = S,
            thresh_conv = 1e-12, verbose = FALSE),
    fit_glm_ridge_callback = fitter_rec
  ))
  # Only the 2 draws in a cycle get the constraint for good (the other draws
  # that change the decision once converge without it):
  expect_setequal(forced, c(".y.10", ".y.11"))
  options(projpred.mo_monotone = FALSE)
  prj_full <- project(refm, predictor_terms = c(terms_sub, "w"), ndraws = S,
                      verbose = FALSE)
  options(projpred.mo_monotone = TRUE)
  s_full <- ifelse(rowSums(prj_coefs(prj_full)[, 1:4]) >= 0, 1, -1)
  expect_true(all(s_full == 1))
  b <- prj_coefs(prj)
  expect_true(all(is_mono(b[, 1:4])))
  # Each draw is the unconstrained or the constrained glm_ridge() fit with its
  # projected shape fixed:
  x <- cbind(strip_attr(mo(dat$x)), z = dat$z)
  for (s in seq_len(S)) {
    args_fit <- list(x, refm$mu[, s],
                     family = refm$family$fixed_dis_family(prj$dis[s]),
                     weights = refm$wobs, lambda = 1e-4, thresh = 1e-12)
    if (isTRUE(prj$outdmin[[s]]$mo_constrained)) {
      args_fit <- c(args_fit, list(cons_cols = 1:4, cons_signs = rep(1, 4)))
    }
    fit_s <- do.call(glm_ridge, args_fit)
    expect_equal(unname(c(prj$outdmin[[s]]$alpha, b[s, ])),
                 unname(c(fit_s$beta0, drop(fit_s$beta))), tolerance = 1e-4,
                 info = paste("draw", s))
  }
  # The parallel path of divmin() gives the same projection:
  opts_par <- options(projpred.parallel_proj_trigger = 1)
  on.exit(options(opts_par), add = TRUE)
  n_par <- 0
  expect_no_warning(prj_par <- with_mocked_bindings(
    project(refm, predictor_terms = terms_sub, ndraws = S,
            thresh_conv = 1e-12, verbose = FALSE),
    par_backend = function(...) "future",
    par_lapply = function(.X, .FUN, ..., .backend, .rng = FALSE,
                          .progress = FALSE) {
      n_par <<- n_par + 1
      par_chunk(list(xs = .X, seeds = NULL),
                list(fun = .FUN, args = list(...), opts = list(),
                     globs = list()))
    }
  ))
  expect_gt(n_par, 0)
  expect_equal(prj_coefs(prj_par), b, tolerance = 1e-12)
  expect_equal(prj_par$dis, prj$dis, tolerance = 1e-12)
})
