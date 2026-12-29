# Scales of the draws for the covariance matrices of the group-level effects
# --------------------------------------------------------------------------
#
# The Gaussian fits with shared penalties (mlvl_fixed_pls(), gamm_fixed_pls())
# or with a shared relative covariance factor (slopes_fixed_theta()) use one
# ratio of the group-level SDs to the residual SD for all projected draws. If
# the submodel nearly reproduces some draws, the residual SD differs much
# between the draws, and the shared ratio is too large for the draws with a
# large residual SD. The projected coefficients depend little on this ratio,
# but the covariance matrix of a group-level term in draw s,
#   Sigma_ks = mean_j(b_kjs b_kjs') + sigma_s^2 mean_j(C_kj),
# contains the conditional covariance sigma_s^2 C_kj, which grows with the
# ratio. So C_kj is computed for the relative covariance factor of draw s,
# exp(l_s) times the shared one, where l_s minimizes the REML criterion of draw
# s over a grid. One factorization per grid point serves all draws. The
# projected coefficients stay those at the shared factor.

# The step of the grid of l_s and the largest number of steps from l = 0 (the
# shared factor):
draw_scales_step <- 0.5
draw_scales_max <- 10L

# The scales l_s of the `n_s` draws. `crit(l)` gives the REML criteria of the
# draws for the shared factor times exp(l) (values that are not finite, and an
# error, exclude the grid point). The grid starts around 0 and grows until each
# draw has two grid points on both sides of its minimum. l_s is the minimum of
# a spline through the criteria at the grid points.
draw_scales <- function(crit, n_s) {
  if (n_s == 1L) {
    # The shared factor is that of the draw.
    return(0)
  }
  crit_i <- function(i) {
    v <- tryCatch(crit(i * draw_scales_step), error = function(e) NULL)
    if (is.null(v)) {
      return(rep(Inf, n_s))
    }
    v[!is.finite(v)] <- Inf
    v
  }
  idx <- -2:2
  vals <- vapply(idx, crit_i, numeric(n_s))
  repeat {
    i_min <- apply(vals, 1, which.min)
    n_i <- length(idx)
    lower <- any(i_min <= 2L) && idx[1] > -draw_scales_max &&
      any(is.finite(vals[, 1]))
    upper <- any(i_min >= n_i - 1L) && idx[n_i] < draw_scales_max &&
      any(is.finite(vals[, n_i]))
    if (!lower && !upper) {
      break
    }
    if (lower) {
      idx <- c(idx[1] - 1L, idx)
      vals <- cbind(crit_i(idx[1]), vals)
    }
    if (upper) {
      idx <- c(idx, idx[length(idx)] + 1L)
      vals <- cbind(vals, crit_i(idx[length(idx)]))
    }
  }
  grid <- idx * draw_scales_step
  apply(vals, 1, function(v) {
    ok <- is.finite(v)
    # (A criterion that does not depend on l, for example with a factor of 0,
    # keeps the shared factor.)
    if (!any(ok) || max(v[ok]) - min(v[ok]) <= 1e-8 * max(1, abs(min(v[ok])))) {
      return(0)
    }
    i <- which.min(v)
    if (i == 1L || i == length(v) || !all(ok[i + c(-1, 1)])) {
      return(grid[i])
    }
    stats::optimize(stats::splinefun(grid[ok], v[ok], method = "fmm"),
                    grid[i + c(-1, 1)], tol = 1e-3)$minimum
  })
}

# The matrices mean_j(C_kj) (see above) for the scales `l_s` of the draws.
# `cov_fun(l)` gives them for the shared factor times exp(l), as a list with one
# element per term: a covariance matrix, a vector of variances, or `NULL`. They
# are interpolated between the grid points of draw_scales() (see
# draw_scales_interp()). If `cov_fun` stops at a grid point, the next grid point
# towards 0 is used instead. Returns a list with one element per draw, each a
# list as from `cov_fun`.
draw_scales_cov <- function(cov_fun, l_s) {
  covs <- list()
  cov_i <- function(i) {
    key <- as.character(i)
    if (is.null(covs[[key]])) {
      out <- if (i == 0) {
        cov_fun(0)
      } else {
        tryCatch(cov_fun(i * draw_scales_step), error = function(e) NULL)
      }
      covs[[key]] <<- out %||% cov_i(i - sign(i))
    }
    covs[[key]]
  }
  lapply(l_s, function(l) {
    i <- round(l / draw_scales_step)
    d <- l / draw_scales_step - i
    if (abs(d) < 1e-9) {
      return(cov_i(i))
    }
    covs_3 <- lapply(i + (-1:1), cov_i)
    wts <- c(d * (d - 1) / 2, 1 - d^2, d * (d + 1) / 2)
    lapply(seq_along(covs_3[[1]]), function(k) {
      draw_scales_interp(lapply(covs_3, `[[`, k), wts = wts)
    })
  })
}

# Interpolates between the covariance matrices (or vectors of variances) `ms` of
# three grid points with the weights `wts` (sum 1) of a parabola: on the scale
# of the log variances and of the correlations. The variances grow with exp(2 l)
# for a small factor and reach a constant if the data dominate, so their logs
# are close to linear in l in both cases.
draw_scales_interp <- function(ms, wts) {
  if (is.null(ms[[1]])) {
    return(NULL)
  }
  mix <- function(vs) {
    vs <- do.call(cbind, vs)
    pos <- rowSums(vs <= 0) == 0
    out <- numeric(nrow(vs))
    out[pos] <- exp(drop(log(vs[pos, , drop = FALSE]) %*% wts))
    out
  }
  if (!is.matrix(ms[[1]])) {
    return(mix(ms))
  }
  sds <- sqrt(mix(lapply(ms, diag)))
  cors <- lapply(ms, function(m) {
    s <- sqrt(diag(m))
    s[s == 0] <- 1
    m / tcrossprod(s)
  })
  out <- Reduce(`+`, Map(`*`, cors, wts))
  diag(out) <- 1
  # (The parabola can give a correlation just outside of [-1, 1].)
  out[] <- pmin(pmax(out, -1), 1)
  out * tcrossprod(sds)
}
