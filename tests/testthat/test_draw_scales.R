# The scales of the draws for the SDs of the group-level effects (see
# draw_scales()).

test_that("draw_scales() finds the minima of the criteria", {
  l_true <- c(-2.3, 0.02, 1.7, 3.33)
  n_eval <- 0L
  crit <- function(l) {
    n_eval <<- n_eval + 1L
    5 * (exp(l - l_true) - (l - l_true))
  }
  expect_equal(draw_scales(crit, 4L), l_true, tolerance = 0.02)
  # If the scales are close to 0, the grid does not grow:
  l_true <- c(-0.1, 0, 0.05, 0.1)
  n_eval <- 0L
  expect_lt(max(abs(draw_scales(crit, 4L) - l_true)), 0.02)
  expect_identical(n_eval, 5L)
  # One draw: the shared factor is that of the draw:
  expect_identical(draw_scales(function(l) stop("not used"), 1L), 0)
  # A minimum outside of the grid gives the end of the grid. A criterion that
  # is not finite or does not depend on l gives the shared factor:
  l_max <- draw_scales_step * draw_scales_max
  expect_equal(draw_scales(function(l) c(l, -l), 2L), c(-l_max, l_max))
  expect_identical(draw_scales(function(l) c(Inf, NaN, 3), 3L), c(0, 0, 0))
  # Grid points with an error are left out:
  l_true <- c(-2.3, 0.02, 1.7, 2.5)
  crit_err <- function(l) if (l > 4) stop("a test") else crit(l)
  expect_equal(draw_scales(crit_err, 4L), l_true, tolerance = 0.02)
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
  covs <- draw_scales_cov(cov_fun, l_s)
  for (s in 1:4) {
    expect_length(covs[[s]], 3)
    expect_null(covs[[s]][[2]])
    expect_equal(covs[[s]][[1]], cov_fun(l_s[s])[[1]], tolerance = 0.02)
    expect_equal(covs[[s]][[3]], cov_fun(l_s[s])[[3]], tolerance = 0.02)
  }
  # Exact at the grid points, without calls at other points:
  l_grid <- draw_scales_step * c(0, 1, -2)
  calls <- numeric()
  covs <- draw_scales_cov(function(l) {
    calls <<- c(calls, l)
    cov_fun(l)
  }, l_grid)
  expect_equal(calls, l_grid)
  expect_equal(covs, lapply(l_grid, cov_fun), tolerance = 1e-12)
  # After an error, the next grid point towards 0:
  cov_err <- function(l) {
    if (l > 1.5 * draw_scales_step) stop("a test")
    cov_fun(l)
  }
  covs <- draw_scales_cov(cov_err, draw_scales_step * c(3, 2.4))
  expect_equal(covs[[1]], cov_fun(draw_scales_step), tolerance = 1e-12)
  expect_equal(covs[[2]], cov_fun(draw_scales_step), tolerance = 1e-12)
  # A variance of 0:
  expect_equal(draw_scales_interp(rep(list(diag(c(0, 1))), 3),
                                  wts = c(-0.08, 0.96, 0.12)),
               diag(c(0, 1)), tolerance = 1e-12)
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
  noise <- c(0.01, 0.05, 0.3)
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
    expect_all_true_tst(abs(sds_shared / sds_dw - 1) < 0.05, info = nm)
  }
})
