# The scales of the draws for the SDs of the group-level effects (see
# draw_scales()).

test_that("draw_scales() finds the minima and draw_scales_cov() interpolates", {
  l_true <- c(-2.3, 0.02, 1.7, 3.33)
  crit <- function(l) 5 * (exp(l - l_true) - (l - l_true))
  expect_equal(draw_scales(crit, 4L), l_true, tolerance = 0.02)
  # One draw: the shared factor is that of the draw:
  expect_identical(draw_scales(function(l) stop("not used"), 1L), 0)
  # A minimum outside of the grid gives the end of the grid, and a criterion
  # that is not finite gives the shared factor:
  expect_identical(draw_scales(function(l) c(l, -l), 2L),
                   range(draw_scales_grid))
  expect_identical(draw_scales(function(l) c(Inf, NaN), 2L), c(0, 0))
  # Grid points with an error are left out:
  crit_err <- function(l) if (l > 4.5) stop("a test") else crit(l)
  expect_equal(draw_scales(crit_err, 4L), l_true, tolerance = 0.02)
  # C(l) = exp(2 l) (a + b exp(-l)), and a term without a matrix:
  cov_fun <- function(l) {
    list(exp(2 * l) * (diag(2) + 0.2 * exp(-l)), NULL)
  }
  covs <- draw_scales_cov(cov_fun, l_true)
  for (s in 1:4) {
    expect_null(covs[[s]][[2]])
    expect_equal(covs[[s]][[1]], cov_fun(l_true[s])[[1]], tolerance = 0.05)
  }
  expect_identical(draw_scales_cov(cov_fun, 0), list(cov_fun(0)))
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
    expect_lt(max(abs(sds_shared / sds_dw - 1)), 0.05)
  }
})
