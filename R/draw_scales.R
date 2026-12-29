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
# s over a grid. One factorization per grid point serves all draws.

# The grid of l_s (with l = 0, the shared factor):
draw_scales_grid <- 0.7 * (-7:7)

# The scales of the draws. `crit(l)` gives the REML criteria of the `n_s` draws
# for the shared factor times exp(l) (`Inf` if they are not finite). Returns
# l_s, refined by a parabola through the three grid points around the minimum.
draw_scales <- function(crit, n_s) {
  if (n_s == 1L) {
    # The shared factor is that of the draw.
    return(0)
  }
  grid <- draw_scales_grid
  vals <- vapply(grid, function(l) {
    v <- tryCatch(crit(l), error = function(e) NULL)
    if (is.null(v)) {
      return(rep(Inf, n_s))
    }
    v[!is.finite(v)] <- Inf
    v
  }, numeric(n_s))
  apply(vals, 1, function(v) {
    i <- which.min(v)
    if (!is.finite(v[i])) {
      return(0)
    }
    if (i == 1L || i == length(v) || any(!is.finite(v[i + c(-1, 1)]))) {
      return(grid[i])
    }
    curv <- v[i - 1L] - 2 * v[i] + v[i + 1L]
    if (curv <= 0) {
      return(grid[i])
    }
    grid[i] + 0.5 * (v[i - 1L] - v[i + 1L]) / curv * (grid[2] - grid[1])
  })
}

# The matrices mean_j(C_kj) (see above) for the scales `l_s` of the draws.
# `cov_fun(l)` gives them for the shared factor times exp(l), as a list with one
# numeric object (or `NULL`) per term. C divided by exp(2 l) changes slowly
# with l, so it is interpolated linearly between the grid points. Returns a
# list with one element per draw, each a list as from `cov_fun`.
draw_scales_cov <- function(cov_fun, l_s) {
  if (length(l_s) == 1L && l_s == 0) {
    return(list(cov_fun(0)))
  }
  grid <- draw_scales_grid
  lo <- pmin(findInterval(l_s, grid, all.inside = TRUE), length(grid) - 1L)
  wt <- (l_s - grid[lo]) / (grid[2] - grid[1])
  used <- sort(unique(c(lo, lo + 1L)))
  covs <- vector("list", length(grid))
  covs[used] <- lapply(grid[used], function(l) {
    lapply(cov_fun(l), function(m) if (is.null(m)) NULL else m / exp(2 * l))
  })
  lapply(seq_along(l_s), function(s) {
    Map(function(a, b) {
      if (is.null(a)) {
        return(NULL)
      }
      ((1 - wt[s]) * a + wt[s] * b) * exp(2 * l_s[s])
    }, covs[[lo[s]]], covs[[lo[s] + 1L]])
  })
}
