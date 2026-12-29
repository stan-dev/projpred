# The scales of the draws for the SDs of the group-level effects (see
# draw_scales()).

test_that("draw_scales() finds the minima of the criteria", {
  # With df = 1, this gives the criterion 5 * (exp(l - l_true) - (l - l_true)):
  l_true <- c(-2.3, 0.02, 1.7, 3.33)
  n_eval <- 0L
  eval_l <- function(l) {
    n_eval <<- n_eval + 1L
    list(pwrss = exp(5 * exp(l - l_true) + 5 * l_true), logdet = -5 * l)
  }
  scales <- draw_scales(eval_l, df = 1, n_s = 4L)
  expect_equal(scales$l, l_true, tolerance = 0.02)
  expect_equal(log(scales$sig2_ratio), 5 * (1 - exp(-l_true)),
               tolerance = 0.03)
  # If the scales are close to 0, the grid does not grow:
  l_true <- c(-0.1, 0, 0.05, 0.1)
  n_eval <- 0L
  scales <- draw_scales(eval_l, df = 1, n_s = 4L)
  expect_lt(max(abs(scales$l - l_true)), 0.02)
  expect_identical(n_eval, 5L)
  # One draw: the shared factor is that of the draw, without a constraint:
  no_eval <- function(l) stop("not used")
  expect_identical(draw_scales(no_eval, df = 1, n_s = 1L),
                   list(l = 0, sig2_ratio = 1))
  # With `add`, the criterion of this draw is l + 3 * log(exp(-2 l) + add), with
  # its minimum at exp(-2 l) = add / 5:
  scales <- draw_scales(function(l) list(pwrss = exp(-2 * l), logdet = l),
                        df = 3, n_s = 1L, add = 2)
  expect_equal(scales$l, -0.5 * log(2 / 5), tolerance = 0.02)
  expect_equal(scales$sig2_ratio, (2 / 5 + 2) / (1 + 2), tolerance = 0.01)
  # A minimum outside of the grid gives the end of the grid. A criterion that
  # is not finite or does not depend on l gives the shared factor:
  l_max <- draw_scales_step * draw_scales_max
  scales <- draw_scales(function(l) list(pwrss = exp(c(l, -l)), logdet = 0),
                        df = 1, n_s = 2L)
  expect_equal(scales$l, c(-l_max, l_max))
  scales <- draw_scales(function(l) list(pwrss = c(Inf, NaN, 3), logdet = 0),
                        df = 1, n_s = 3L)
  expect_identical(scales, list(l = c(0, 0, 0), sig2_ratio = c(1, 1, 1)))
  # These draws do not make the grid grow for the other draws:
  l_true <- 0.1
  n_eval <- 0L
  scales <- draw_scales(function(l) {
    e <- eval_l(l)
    list(pwrss = c(e$pwrss, Inf, exp(-e$logdet)), logdet = e$logdet)
  }, df = 1, n_s = 3L)
  expect_lt(max(abs(scales$l - c(0.1, 0, 0))), 0.02)
  expect_identical(n_eval, 5L)
  # Grid points with an error are left out:
  l_true <- c(-2.3, 0.02, 1.7, 2.5)
  eval_err <- function(l) if (l > 4) stop("a test") else eval_l(l)
  expect_equal(draw_scales(eval_err, df = 1, n_s = 4L)$l, l_true,
               tolerance = 0.02)
})

test_that("draw_scales_cov() interpolates between the grid points", {
  # One level with n_j = 1 and a ratio of 1 has C = exp(2 l) / (exp(2 l) + 1):
  v <- function(l) exp(2 * l) / (exp(2 * l) + 1)
  cov_fun <- function(l) {
    m <- diag(c(v(l), 4 * v(l + 1)))
    m[1, 2] <- m[2, 1] <- 0.5 / (1 + exp(l)) * sqrt(m[1, 1] * m[2, 2])
    list(m, NULL, c(v(l), 0))
  }
  l_s <- c(-2.3, 0.35, 0.02, 1.7)
  covs <- draw_scales_cov(cov_fun, list(l = l_s, sig2_ratio = 1:4))
  for (s in 1:4) {
    expect_length(covs[[s]], 3)
    expect_null(covs[[s]][[2]])
    expect_equal(covs[[s]][[1]], s * cov_fun(l_s[s])[[1]], tolerance = 0.02)
    expect_equal(covs[[s]][[3]], s * cov_fun(l_s[s])[[3]], tolerance = 0.02)
  }
  # Exact at the grid points, without calls at other points:
  l_grid <- draw_scales_step * c(0, 1, -2)
  calls <- numeric()
  covs <- draw_scales_cov(function(l) {
    calls <<- c(calls, l)
    cov_fun(l)
  }, list(l = l_grid, sig2_ratio = c(1, 1, 1)))
  expect_equal(calls, l_grid)
  expect_equal(covs, lapply(l_grid, cov_fun), tolerance = 1e-12)
  # After an error, the next grid point towards 0:
  cov_err <- function(l) {
    if (l > 1.5 * draw_scales_step) stop("a test")
    cov_fun(l)
  }
  covs <- draw_scales_cov(cov_err, list(l = draw_scales_step * c(3, 2.4),
                                        sig2_ratio = c(1, 1)))
  expect_equal(covs[[1]], cov_fun(draw_scales_step), tolerance = 1e-12)
  expect_equal(covs[[2]], cov_fun(draw_scales_step), tolerance = 1e-12)
  # Between the last grid point without an error and the one before, the
  # interpolation uses three different grid points:
  covs <- draw_scales_cov(cov_err, list(l = 0.7 * draw_scales_step,
                                        sig2_ratio = 1))
  expect_equal(covs[[1]], cov_fun(0.7 * draw_scales_step), tolerance = 0.005)
  # An error only at the grid point 3, and only at the grid points -1 and 1:
  cov_err_at <- function(l_err) {
    function(l) {
      if (any(abs(l - l_err) < 1e-9)) stop("a test")
      cov_fun(l)
    }
  }
  covs <- draw_scales_cov(cov_err_at(3 * draw_scales_step),
                          list(l = draw_scales_step * c(2.8, 3, 1.8),
                               sig2_ratio = c(1, 1, 1)))
  expect_equal(covs[[1]], cov_fun(2 * draw_scales_step), tolerance = 1e-12)
  expect_equal(covs[[2]], cov_fun(2 * draw_scales_step), tolerance = 1e-12)
  expect_equal(covs[[3]], cov_fun(1.8 * draw_scales_step), tolerance = 0.02)
  covs <- draw_scales_cov(cov_err_at(draw_scales_step * c(-1, 1)),
                          list(l = 0.2 * draw_scales_step, sig2_ratio = 1))
  expect_equal(covs[[1]], cov_fun(0), tolerance = 1e-12)
  # No calls outside of the grid:
  l_max <- draw_scales_step * draw_scales_max
  calls <- numeric()
  covs <- draw_scales_cov(function(l) {
    calls <<- c(calls, l)
    cov_fun(l)
  }, list(l = c(-1, 1) * (l_max - 0.1), sig2_ratio = c(1, 1)))
  expect_lte(max(abs(calls)), l_max)
  expect_equal(covs[[1]], cov_fun(0.1 - l_max), tolerance = 0.02)
  expect_equal(covs[[2]], cov_fun(l_max - 0.1), tolerance = 0.02)
  # A variance of 0:
  expect_equal(draw_scales_interp(rep(list(diag(c(0, 1))), 3), d = 0.2),
               diag(c(0, 1)), tolerance = 1e-12)
  # The parabola gives a matrix that is not positive semidefinite, so the
  # correlations are interpolated linearly:
  cor_3 <- function(r) {
    m <- matrix(r, 3, 3)
    m[2, 3] <- m[3, 2] <- -r
    diag(m) <- 1
    m
  }
  m <- draw_scales_interp(list(cor_3(0), cor_3(0.49), cor_3(0.5)), d = 0.5)
  expect_equal(m, cor_3(0.495), tolerance = 1e-12)
  expect_gte(min(eigen(m, only.values = TRUE)$values), 0)
})

test_that(paste(
  "the group SDs are close to those of draw-wise REML fits if the submodel",
  "nearly reproduces some draws"
), {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  withr::local_seed(35)
  n <- 240
  dat <- data.frame(x1 = rnorm(n), x2 = runif(n, -2, 2),
                    g = factor(sample(paste0("g", 1:10), n, TRUE)),
                    h = factor(sample(paste0("h", 1:6), n, TRUE)))
  u_g <- rnorm(10, 0, 0.6)
  u_x <- rnorm(10, 0, 0.4)
  u_h <- rnorm(6, 0, 0.5)
  # (The submodel reproduces the first draw almost exactly.)
  noise <- c(0.001, 0.05, 0.3)
  cases <- list(
    int = list(rhs = "x1 + (1 | g) + (1 | h)", smooth = FALSE),
    int_smooth = list(rhs = "x1 + s(x2) + (1 | g) + (1 | h)", smooth = TRUE),
    slope = list(rhs = "x1 + (x1 | g)", smooth = FALSE),
    slope_smooth = list(rhs = "x1 + s(x2) + (x1 | g)", smooth = TRUE)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    eta <- 0.5 * dat$x1 + u_g[dat$g] +
      (if (cs$smooth) sin(1.5 * dat$x2) else 0) +
      (if (grepl("slope", nm)) u_x[dat$g] * dat$x1 else u_h[dat$h])
    for (s in 1:3) dat[[paste0(".y.", s)]] <- eta + rnorm(n, 0, noise[s])
    fit <- function() {
      suppressWarnings(suppressMessages(divmin(
        formula = as.formula(paste("cbind(.y.1, .y.2, .y.3) ~", cs$rhs)),
        data = dat, family = extend_family(gaussian()), weights = rep(1, n),
        projpred_var = matrix(1, n, 3), projpred_ws_aug = matrix(NA, n, 3),
        verbose_divmin = FALSE
      )))
    }
    sds <- function(fits) {
      vapply(fits, function(fit) {
        sp <- get_subparams(fit, nm_scheme = "brms")
        sp[grep("^sd_", names(sp))]
      }, numeric(2))
    }
    sds_shared <- sds(fit())
    withr::with_options(list(projpred.mlvl_fixed_basis = FALSE), {
      sds_dw <- sds(fit())
    })
    expect_identical(rownames(sds_shared), rownames(sds_dw), info = nm)
    # (The columns are the draws. In the first draw, the ridge `regul` is larger
    # than the penalties of the group-level effects. In the last draw, the
    # effects are shrunk less than in its own fit.)
    diffs <- abs(sds_shared / sds_dw - 1)
    expect_all_true_tst(diffs[, c(1, 3)] < 0.1, info = nm)
    expect_all_true_tst(diffs[, 2] < 0.05, info = nm)
  }
})

test_that(paste(
  "the group SDs of draws with a binding constraint of a mo() term are close",
  "to those of single constrained fits"
), {
  skip_on_cran()
  withr::local_seed(36)
  n <- 240
  dat <- data.frame(x = sample(0:3, n, TRUE), x2 = runif(n, -2, 2),
                    g = factor(sample(paste0("g", 1:10), n, TRUE)))
  eta <- c(0, 0.8, 0, 0.9)[dat$x + 1] + rnorm(10, 0, 0.6)[dat$g]
  noise <- c(0.001, 0.1, 0.3)
  fit <- function(rhs, resp) {
    divmin(formula = mo_formula_env(as.formula(paste(resp, "~", rhs))),
           data = dat, family = extend_family(gaussian()), weights = rep(1, n),
           projpred_var = matrix(1, n, 1), projpred_ws_aug = matrix(NA, n, 1),
           verbose_divmin = FALSE,
           projpred_mo_signs = matrix(numeric(), length(resp_nms(resp)), 0))
  }
  resp_nms <- function(resp) all.vars(str2lang(resp))
  for (rhs in c("mo(x) + (1 | g)", "mo(x) + s(x2) + (1 | g)")) {
    for (s in 1:3) {
      dat[[paste0(".y.", s)]] <- eta + rnorm(n, 0, noise[s]) +
        if (grepl("s(", rhs, fixed = TRUE)) sin(1.5 * dat$x2) else 0
    }
    fits <- fit(rhs, "cbind(.y.1, .y.2, .y.3)")
    for (s in 1:3) {
      y_s <- dat[[paste0(".y.", s)]]
      # The constrained effect of `x` is 0 from level 1 to level 2, so the
      # unconstrained REML fit with this restriction is the reference:
      dat$x_1 <- 1 * (dat$x >= 1)
      dat$x_3 <- 1 * (dat$x >= 3)
      dat$y_s <- y_s
      b <- fits[[s]]$coefficients
      expect_identical(unname(b[["mo(x)2"]]), 0, info = paste(rhs, s))
      fit_ref <- fit(sub("mo(x)", "x_1 + x_3", rhs, fixed = TRUE), "y_s")[[1]]
      expect_equal(fits[[s]]$sd[["g"]], fit_ref$sd[["g"]], tolerance = 0.05,
                   info = paste(rhs, s))
    }
  }
})
